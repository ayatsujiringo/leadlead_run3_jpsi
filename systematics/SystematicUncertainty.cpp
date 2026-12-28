#include "SystematicUncertainty.h"
#include "../common/RootIO.h"
#include "../efficiency/ComputeYields.h"

#include <TDirectory.h>
#include <TH3.h>
#include <THnBase.h>
#include <TNamed.h>
#include <TParameter.h>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>

namespace {
constexpr double invalid = std::numeric_limits<double>::quiet_NaN();

using rootio::Directory;
using rootio::Save;

void SavePtEfficiencies(TDirectory &dir, const std::vector<double> &edges,
                        const std::vector<SignalExtraction::EfficiencyResult> &slices)
{
  TH1D efficiency("ptEfficiency", ";p_{T} (GeV/c);A #times #epsilon", slices.size(), edges.data());
  efficiency.SetDirectory(nullptr);
  for (std::size_t i = 0; i < slices.size(); ++i) {
    efficiency.SetBinContent(i + 1, slices[i].efficiency);
    efficiency.SetBinError(i + 1, slices[i].efficiencyError);
  }
  Save(dir, efficiency);
}

// Matching array sizes are enforced by N. Both scans keep their nominal range at index 0.
template <std::size_t N>
void SelectRange(double &low, double &high, const double (&minima)[N], const double (&maxima)[N],
                 std::size_t variation)
{
  if (variation >= N) throw std::out_of_range("Unknown range variation");
  if (low != minima[0] || high != maxima[0])
    throw std::logic_error("Range 0 must match the nominal fit settings");
  low = minima[variation];
  high = maxima[variation];
}

TString RecoList(const TString &tag)
{
  return "PairsBarrelSEPM_" + tag + "_eeFromJpsi";
}
} // namespace

SystematicUncertainty::SystematicUncertainty(const TString &output, const TString &generatedHistogram,
                                           std::vector<FitSpectrum> binning)
    : SignalExtraction(output),
      generatedPairs{constants::pair_output, constants::generated_list, generatedHistogram},
      spectra(std::move(binning))
{
  if (spectra.empty()) throw std::invalid_argument("Empty systematic binning");
  bool integrate = false;
  std::set<TString> paths;
  for (const auto &s : spectra) {
    if (!s.integrationEdges.empty()) integrate = true;
    if (!s.versusPt || !(s.fixedLow < s.fixedHigh) || s.edges.size() < 2 ||
        s.path.IsNull() || !paths.insert(s.path).second)
      throw std::invalid_argument("Invalid systematic pT spectrum: " + std::string(s.path.Data()));
    for (std::size_t i = 1; i < s.edges.size(); ++i)
      if (!(s.edges[i - 1] < s.edges[i])) throw std::invalid_argument("Invalid pT edges");
  }
  if (integrate)
    Save(OutputRootFile(), TNamed("CentralityPtCorrection", constants::CentralityPtCorrection().Data()));
}

void SystematicUncertainty::setInputData(const TString &fileName)
{
  eventCentrality.reset();
  SignalExtraction::setInputData(fileName);
  // Count events in the same data sample as the raw signal.
  eventCentrality = ReadEventHistogram();
}

void SystematicUncertainty::loadfile(const TString &dataFile, const TString &mcFile)
{
  SetInputMC(mcFile);
  setInputData(dataFile);
  // Track and PID studies replace these nominal paths for each of their selections.
  SetPairInputPaths(PairInputPaths::ForCut(constants::pair_cut));
  SetMCInputPath(constants::pair_output, constants::signal_mc_list, constants::signal_mc_histogram);

  // The two generated samples have different axis orders and pT granularity.
  auto *generated = MCInputObject(generatedPairs);
  const bool valid = generatedPairs.histogram == constants::generated_histogram
                         ? dynamic_cast<THnBase *>(generated) != nullptr
                         : dynamic_cast<TH3 *>(generated) != nullptr;
  if (!valid)
    throw std::runtime_error("Missing or incompatible generated MC histogram " +
                             std::string(generatedPairs.FullName().Data()));
}

void SystematicUncertainty::RunScan(const TString &sourceName, std::size_t selectionCount)
{
  if (selectionCount < 2)
    throw std::invalid_argument("A scan needs a nominal selection and at least one variation");
  std::vector<YieldSpectra> yields;
  yields.reserve(selectionCount);
  for (std::size_t i = 0; i < selectionCount; ++i)
    yields.push_back(CalculateYield(i));
  WriteYieldRMS(sourceName, yields);
}

SystematicUncertainty::YieldSpectra SystematicUncertainty::CalculateFitYield(
    FitOptions options, const TString &sourceName, std::size_t variation, const TString &cutTag)
{
  if (!eventCentrality) throw std::logic_error("Load the data and MC files before calculating yields");

  TDirectory::TContext context;
  auto &source = Directory(OutputRootFile(), sourceName);
  // A direct call to CalculateYield also invalidates the previous scan.
  Save(source, TParameter<int>("ScanComplete", 0));
  auto &selection = Directory(source, variation == 0 ? "nominal" : Form("variation_%02zu", variation));
  if (!cutTag.IsNull()) Save(selection, TNamed("CutTag", cutTag.Data()));

  options.savePlots = false;
  YieldSpectra yields;
  for (const auto &spectrum : spectra) {
    auto &series = Directory(selection, spectrum.path);
    yields.push_back(CalculateSpectrum(series, spectrum, options));
    Save(series, *yields.back());
  }
  return yields;
}

std::unique_ptr<TH1D> SystematicUncertainty::CalculateSpectrum(
    TDirectory &series, const FitSpectrum &spectrum, const FitOptions &options)
{
  const auto &edges = spectrum.edges;
  auto yield = std::make_unique<TH1D>("yield", ";p_{T} (GeV/c);d^{2}N/(dy dp_{T})",
                                      edges.size() - 1, edges.data());
  yield->SetDirectory(nullptr);

  // All pT bins in this centrality interval share the same event count.
  const double centLow = spectrum.fixedLow, centHigh = spectrum.fixedHigh;
  const auto events = yields::CountEvents(*eventCentrality, centLow, centHigh);
  const bool validEvents = events.value > 0. && std::isfinite(events.value) && std::isfinite(events.error);
  const auto &slices = spectrum.integrationEdges;

  for (int bin = 1; bin <= yield->GetNbinsX(); ++bin) {
    const double ptLow = edges[bin - 1], ptHigh = edges[bin];
    auto &dir = Directory(series, Form("fits/bin_%02d", bin));
    TDirectory::TContext context(&dir);
    const auto fit = slices.empty()
        ? ExtractLikeSignSignal(ptLow, ptHigh, centLow, centHigh, true, "", &options)
        : FitPtSlices(slices, centLow, centHigh, options);
    if (!validEvents || !fit.valid || !std::isfinite(fit.value[0]) ||
        !std::isfinite(fit.error[0]) || fit.error[0] < 0.) {
      yield->SetBinContent(bin, invalid);
      yield->SetBinError(bin, invalid);
      continue;
    }

    const auto corrected = CalculateCorrectedCounts(fit, ptLow, ptHigh, centLow, centHigh, generatedPairs);
    if (!slices.empty()) SavePtEfficiencies(dir, slices, corrected.ptEfficiencies);

    // The centrality scan stores the pT integral as a density over the full interval.
    const auto density = yields::PerEventYield({corrected.value, corrected.error}, events, ptHigh - ptLow);
    yield->SetBinContent(bin, density.value);
    yield->SetBinError(bin, density.stat);
  }
  return yield;
}

SystematicUncertainty::YieldSpectra mass_window::CalculateYield(std::size_t window)
{
  FitOptions options;
  SelectRange(options.countLow, options.countHigh, constants::mass_window_min_sys,
              constants::mass_window_max_sys, window);
  return CalculateFitYield(options, "mass_window", window);
}

void mass_window::CalculateMasswindowUncertainty()
{
  RunScan("mass_window", std::size(constants::mass_window_min_sys));
}

SystematicUncertainty::YieldSpectra fit_range::CalculateYield(std::size_t variation)
{
  FitOptions options;
  SelectRange(options.fitLow, options.fitHigh, constants::fit_range_min_sys,
              constants::fit_range_max_sys, variation);
  return CalculateFitYield(options, "fit_range", variation);
}

void fit_range::CalculateFitrangeUncertainty()
{
  RunScan("fit_range", std::size(constants::fit_range_min_sys));
}

SystematicUncertainty::YieldSpectra residual_bkg::CalculateYield(std::size_t variation)
{
  FitOptions options;
  if (variation > std::size(constants::fit_residual_poly_sys))
    throw std::out_of_range("Residual-background index exceeds the configured variation array");
  // The nominal model comes from FitOptions. The array contains only variations.
  if (variation > 0)
    options.polynomialOrder = constants::fit_residual_poly_sys[variation - 1];
  return CalculateFitYield(options, "residual_bkg", variation);
}

void residual_bkg::CalculateResidualbkgUncertainty()
{
  RunScan("residual_bkg", 1 + std::size(constants::fit_residual_poly_sys));
}

void track_sys::validateSelection(const TString &tag)
{
  if (tag.IsNull()) throw std::invalid_argument("Missing track cut tag");
  const auto paths = PairInputPaths::ForCut(tag);
  for (const auto *path : paths.Channels()) {
    if (!dynamic_cast<THnBase *>(DataInputObject(*path)))
      throw std::runtime_error("Missing data histogram " + std::string(path->FullName().Data()));
  }
  const HistogramInputPath path{constants::pair_output, RecoList(tag), constants::signal_mc_histogram};
  auto *matched = dynamic_cast<THnBase *>(MCInputObject(path));
  if (!matched || (matched->GetNdimensions() != 3 && matched->GetNdimensions() != 4))
    throw std::runtime_error("Expected reconstructed MC (mass,pT,centrality[,y]) at " +
                             std::string(path.FullName().Data()));
}

SystematicUncertainty::YieldSpectra track_sys::CalculateYield(std::size_t variation)
{
  const auto &tag = tags.at(variation);
  SetPairInputPaths(PairInputPaths::ForCut(tag));
  SetMCInputPath(constants::pair_output, RecoList(tag), constants::signal_mc_histogram);
  return CalculateFitYield({}, "track_sys/" + cutName, variation, tag);
}

void track_sys::CalculateTrackUncertainty(const TString &name, const TString &nominal,
                                          const std::vector<TString> &variations)
{
  if (!InputData || variations.empty())
    throw std::logic_error("Load the track files and specify at least one variation");
  const std::string group(name.Data());
  if (group.empty() || group == "." || group == ".." || group.find_first_of("/;*?[]") != std::string::npos)
    throw std::invalid_argument("Track cut name must be a single ROOT directory name");

  // Validate the whole list before deleting a previously saved scan.
  std::vector<TString> selections{nominal};
  selections.insert(selections.end(), variations.begin(), variations.end());
  std::set<TString> unique;
  for (const auto &tag : selections) {
    if (!unique.insert(tag).second)
      throw std::invalid_argument("Duplicate track cut: " + std::string(tag.Data()));
    validateSelection(tag);
  }
  tags = std::move(selections);
  cutName = name;
  TDirectory::TContext context;
  Directory(OutputRootFile(), "track_sys").Delete(cutName + ";*");
  RunScan("track_sys/" + cutName, tags.size());
}

void SystematicUncertainty::WriteYieldRMS(const TString &sourceName, const std::vector<YieldSpectra> &yields)
{
  TDirectory::TContext context(nullptr);
  auto &source = Directory(OutputRootFile(), sourceName);
  for (std::size_t i = 0; i < spectra.size(); ++i) {
    const TH1D &nominal = *yields.front()[i];
    TH1D absolute(nominal);
    absolute.Reset();
    TH1D relative(absolute);
    absolute.SetName("absoluteRMS");
    relative.SetName("relativeRMS");
    absolute.GetYaxis()->SetTitle("Absolute RMS of yield");
    relative.GetYaxis()->SetTitle("Relative RMS of yield");
    for (int bin = 1; bin <= nominal.GetNbinsX(); ++bin) {
      const double reference = nominal.GetBinContent(bin);
      double sum = 0.;
      for (std::size_t variation = 1; variation < yields.size(); ++variation) {
        const double difference = yields[variation][i]->GetBinContent(bin) - reference;
        sum += difference * difference;
      }
      // An invalid nominal or variation propagates NaN through the full RMS.
      const double rms = std::sqrt(sum / (yields.size() - 1));
      absolute.SetBinContent(bin, rms);
      relative.SetBinContent(bin, reference == 0. ? invalid : rms / std::abs(reference));
    }
    auto &series = Directory(source, "yield_systematics/" + spectra[i].path);
    Save(series, absolute);
    Save(series, relative);
  }
  Save(source, TParameter<int>("ScanComplete", 1));
}
