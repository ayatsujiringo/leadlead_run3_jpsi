#include "SystematicUncertainty.h"
#include "../common/HistogramUtils.h"

#include <TDirectory.h>
#include <TH3.h>
#include <THnBase.h>
#include <TNamed.h>
#include <TParameter.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>

namespace {
SignalExtraction::PairInputPaths TrackPairPaths(const TString &tag)
{
  const auto channel = [&](const char *charge) -> SignalExtraction::HistogramInputPath {
    return {constants::pair_output, TString("PairsBarrel") + charge + "_" + tag, constants::mix_categories_histogram_name};
  };
  return {channel("SEPM"), channel("SEPP"), channel("SEMM"),
          channel("MEPM"), channel("MEPP"), channel("MEMM")};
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
  std::set<TString> paths;
  for (const auto &s : spectra) {
    if (!s.versusPt || !(s.fixedLow < s.fixedHigh) || s.edges.size() < 2 ||
        s.path.IsNull() || !paths.insert(s.path).second)
      throw std::invalid_argument("Invalid systematic pT spectrum: " + std::string(s.path.Data()));
    for (std::size_t i = 1; i < s.edges.size(); ++i)
      if (!(s.edges[i - 1] < s.edges[i])) throw std::invalid_argument("Invalid pT edges");
  }
}

void SystematicUncertainty::setInputData(const TString &fileName)
{
  eventCentrality.reset();
  SignalExtraction::setInputData(fileName);
  if (!InputData)
    throw std::runtime_error("Cannot open yield data file: " + std::string(fileName.Data()));

  // Count events in the same data sample as the raw signal.
  eventCentrality = ReadEventHistogram();
}

void SystematicUncertainty::loadfile(const TString &dataFile, const TString &mcFile)
{
  SetInputMC(mcFile);
  setInputData(dataFile);
  // Track and PID studies replace these nominal paths for each of their selections.
  SetPairInputPaths(TrackPairPaths(constants::pair_cut));
  SetMCInputPath(constants::pair_output, constants::signal_mc_list, constants::signal_mc_histogram);

  // The two generated samples have different axis orders and pT granularity.
  auto *generated = MCInputObject(generatedPairs);
  const bool valid = generatedPairs.histogram == constants::generated_histogram
                         ? dynamic_cast<THnBase *>(generated) != nullptr
                         : dynamic_cast<TH3 *>(generated) != nullptr;
  if (!valid)
    throw std::runtime_error("Missing or incompatible generated MC histogram " +
                             std::string((generatedPairs.list + "/" + generatedPairs.histogram).Data()));
}

SignalExtraction::FitOptions SystematicUncertainty::NominalFitOptions()
{
  FitOptions options;
  options.savePlots = false;
  return options;
}

SystematicUncertainty::YieldSpectra SystematicUncertainty::CalculateFitYield(
    FitOptions options, const TString &sourceName, std::size_t variation, const TString &cutTag)
{
  if (!eventCentrality)
    throw std::runtime_error("Load the data and MC files before calculating yields");

  const double deltaY = constants::yield_rapidity_max - constants::yield_rapidity_min;
  const double invalid = std::numeric_limits<double>::quiet_NaN();
  TDirectory::TContext context;
  TFile &output = OutputRootFile();
  TString directory = variation == 0 ? "nominal" : Form("variation_%02zu", variation);
  if (!sourceName.IsNull()) {
    // Replacing one yield invalidates this source's saved RMS until its scan finishes.
    auto *source = output.mkdir(sourceName, "", kTRUE);
    TParameter<int> complete("ScanComplete", 0);
    if (!source || source->WriteTObject(&complete, complete.GetName(), "Overwrite") <= 0)
      throw std::runtime_error("Cannot start yield calculation for " + std::string(sourceName.Data()));
    directory = sourceName + "/" + directory;
  }
  if (!cutTag.IsNull()) {
    auto *selection = output.mkdir(directory, "", kTRUE);
    TNamed tag("CutTag", cutTag.Data());
    if (!selection || selection->WriteTObject(&tag, tag.GetName(), "Overwrite") <= 0)
      throw std::runtime_error("Cannot save track cut tag " + std::string(cutTag.Data()));
  }
  YieldSpectra yields;

  for (const auto &spectrum : spectra) {
    auto *series = output.mkdir(directory + "/" + spectrum.path, "", kTRUE);
    if (!series) throw std::runtime_error("Cannot create yield spectrum directory");
    const char *title = ";p_{T} (GeV/c);d^{2}N/(dy dp_{T})";
    auto yield = std::make_unique<TH1D>("yield", title, spectrum.edges.size() - 1, spectrum.edges.data());
    yield->SetDirectory(nullptr);
    const double centLow = spectrum.fixedLow, centHigh = spectrum.fixedHigh;
    const auto bins = histogram::AlignedBins(*eventCentrality->GetXaxis(), centLow, centHigh);
    double eventsError = 0.;
    const double events = eventCentrality->IntegralAndError(bins.first, bins.second, eventsError);

    for (int bin = 1; bin <= yield->GetNbinsX(); ++bin) {
      const double ptLow = spectrum.edges[bin - 1], ptHigh = spectrum.edges[bin];
      auto *fitDirectory = series->mkdir(Form("fits/bin_%02d", bin), "", kTRUE);
      if (!fitDirectory) throw std::runtime_error("Cannot create fit directory");
      fitDirectory->cd();
      const auto fit = ExtractLikeSignSignal(ptLow, ptHigh, centLow, centHigh, true, "", &options);

      yield->SetBinContent(bin, invalid);
      yield->SetBinError(bin, invalid);
      if (!fit.valid || !std::isfinite(fit.value[0]) || !std::isfinite(fit.error[0]) || fit.error[0] < 0.)
        continue;

      // The fit aligns the requested window to data mass bins. Integrate MC over those same edges.
      const auto mc = CalculateEfficiency(ptLow, ptHigh, centLow, centHigh, fit.low, fit.high, generatedPairs);
      if (!(mc.efficiency > 0. && mc.efficiency <= 1.) || !std::isfinite(mc.efficiencyError) ||
          !(events > 0.) || !std::isfinite(events) || !std::isfinite(eventsError))
        continue;

      const double width = ptHigh - ptLow;
      const double norm = mc.efficiency * events * deltaY * constants::jpsi_dielectron_br * width;
      const double value = fit.value[0] / norm;
      const double error = std::hypot(fit.error[0] / norm, value * mc.efficiencyError / mc.efficiency,
                                      value * eventsError / events);
      yield->SetBinContent(bin, value);
      yield->SetBinError(bin, error);
    }
    if (series->WriteTObject(yield.get(), "yield", "Overwrite") <= 0)
      throw std::runtime_error("Cannot write yield spectrum");
    yields.push_back(std::move(yield));
  }
  return yields;
}

SystematicUncertainty::YieldSpectra mass_window::CalculateYield(std::size_t window)
{
  FitOptions options = NominalFitOptions();
  static_assert(std::size(constants::mass_window_min_sys) == std::size(constants::mass_window_max_sys));
  if (window >= std::size(constants::mass_window_min_sys))
    throw std::out_of_range("Mass-window index exceeds the configured variation array");
  if (options.countLow != constants::mass_window_min_sys[0] || options.countHigh != constants::mass_window_max_sys[0])
    throw std::logic_error("Mass-window index 0 must match the nominal counting window");
  options.countLow = constants::mass_window_min_sys[window];
  options.countHigh = constants::mass_window_max_sys[window];

  return CalculateFitYield(options, "mass_window", window);
}

void mass_window::CalculateMasswindowUncertainty()
{
  std::vector<YieldSpectra> yields;
  for (std::size_t window = 0; window < std::size(constants::mass_window_min_sys); ++window)
    yields.push_back(CalculateYield(window));
  WriteYieldRMS("mass_window", yields);
}

SystematicUncertainty::YieldSpectra fit_range::CalculateYield(std::size_t variation)
{
  FitOptions options = NominalFitOptions();
  static_assert(std::size(constants::fit_range_min_sys) == std::size(constants::fit_range_max_sys));
  if (variation >= std::size(constants::fit_range_min_sys))
    throw std::out_of_range("Fit-range index exceeds the configured variation array");
  if (options.fitLow != constants::fit_range_min_sys[0] || options.fitHigh != constants::fit_range_max_sys[0])
    throw std::logic_error("Fit-range index 0 must match the nominal fit range");
  options.fitLow = constants::fit_range_min_sys[variation];
  options.fitHigh = constants::fit_range_max_sys[variation];
  return CalculateFitYield(options, "fit_range", variation);
}

void fit_range::CalculateFitrangeUncertainty()
{
  std::vector<YieldSpectra> yields;
  for (std::size_t range = 0; range < std::size(constants::fit_range_min_sys); ++range)
    yields.push_back(CalculateYield(range));
  WriteYieldRMS("fit_range", yields);
}

SystematicUncertainty::YieldSpectra residual_bkg::CalculateYield(std::size_t variation)
{
  FitOptions options = NominalFitOptions();
  if (variation > std::size(constants::fit_residual_poly_sys))
    throw std::out_of_range("Residual-background index exceeds the configured variation array");
  // The nominal model comes from FitOptions. The array contains only variations.
  if (variation > 0)
    options.polynomialOrder = constants::fit_residual_poly_sys[variation - 1];
  return CalculateFitYield(options, "residual_bkg", variation);
}

void residual_bkg::CalculateResidualbkgUncertainty()
{
  std::vector<YieldSpectra> yields;
  for (std::size_t variation = 0; variation <= std::size(constants::fit_residual_poly_sys); ++variation)
    yields.push_back(CalculateYield(variation));
  WriteYieldRMS("residual_bkg", yields);
}

void track_sys::validateSelection(const TString &tag)
{
  if (tag.IsNull()) throw std::invalid_argument("Missing track cut tag");
  const auto paths = TrackPairPaths(tag);
  for (const auto *path : {&paths.sePM, &paths.sePP, &paths.seMM, &paths.mePM, &paths.mePP, &paths.meMM}) {
    if (!dynamic_cast<THnBase *>(DataInputObject(*path)))
      throw std::runtime_error("Missing data histogram " + std::string((path->list + "/" + path->histogram).Data()) +
                               " in " + InputData->GetName());
  }
  auto *matched = dynamic_cast<THnBase *>(MCInputObject({constants::pair_output, RecoList(tag), constants::signal_mc_histogram}));
  if (!matched || (matched->GetNdimensions() != 3 && matched->GetNdimensions() != 4))
    throw std::runtime_error("Expected reconstructed MC (mass,pT,centrality[,y]) for " +
                             std::string(RecoList(tag).Data()) + " in " + RawMCTemplateFile().Data());
}

SystematicUncertainty::YieldSpectra track_sys::CalculateYield(std::size_t variation)
{
  const auto &tag = tags.at(variation);
  SetPairInputPaths(TrackPairPaths(tag));
  SetMCInputPath(constants::pair_output, RecoList(tag), constants::signal_mc_histogram);
  return CalculateFitYield(NominalFitOptions(), "track_sys/" + cutName, variation, tag);
}

void track_sys::CalculateTrackUncertainty(const TString &name, const TString &nominal,
                                          const std::vector<TString> &variations)
{
  if (!InputData || variations.empty())
    throw std::logic_error("Load the track files and specify at least one variation");
  const std::string group(name.Data());
  if (group.empty() || group == "." || group == ".." || group.find_first_of("/;*?[]") != std::string::npos)
    throw std::invalid_argument("Track cut name must be a single ROOT directory name");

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
  auto *tracks = OutputRootFile().mkdir("track_sys", "", kTRUE);
  if (!tracks) throw std::runtime_error("Cannot create track systematic directory");
  tracks->Delete(cutName + ";*");

  std::vector<YieldSpectra> yields;
  for (std::size_t i = 0; i < tags.size(); ++i)
    yields.push_back(CalculateYield(i));
  WriteYieldRMS("track_sys/" + cutName, yields);
}

void SystematicUncertainty::WriteYieldRMS(const TString &sourceName, const std::vector<YieldSpectra> &yields)
{
  if (yields.size() < 2)
    throw std::logic_error("A yield RMS requires a nominal selection and at least one variation");
  TDirectory::TContext context;
  auto *source = OutputRootFile().GetDirectory(sourceName);
  if (!source) throw std::runtime_error("Missing systematic yield directory: " + std::string(sourceName.Data()));
  for (std::size_t i = 0; i < spectra.size(); ++i) {
    const TH1D &nominal = *yields.front()[i];
    TH1D absolute("absoluteRMS", nominal.GetTitle(), nominal.GetNbinsX(), spectra[i].edges.data());
    TH1D relative("relativeRMS", nominal.GetTitle(), nominal.GetNbinsX(), spectra[i].edges.data());
    absolute.SetDirectory(nullptr);
    relative.SetDirectory(nullptr);
    absolute.GetXaxis()->SetTitle(nominal.GetXaxis()->GetTitle());
    relative.GetXaxis()->SetTitle(nominal.GetXaxis()->GetTitle());
    absolute.GetYaxis()->SetTitle("Absolute RMS of yield");
    relative.GetYaxis()->SetTitle("Relative RMS of yield");
    absolute.Sumw2();
    relative.Sumw2();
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
      relative.SetBinContent(bin, reference == 0. ? std::numeric_limits<double>::quiet_NaN()
                                                  : rms / std::abs(reference));
    }
    auto *series = source->mkdir("yield_systematics/" + spectra[i].path, "", kTRUE);
    if (!series) throw std::runtime_error("Cannot create yield RMS directory");
    if (series->WriteTObject(&absolute, absolute.GetName(), "Overwrite") <= 0 ||
        series->WriteTObject(&relative, relative.GetName(), "Overwrite") <= 0)
      throw std::runtime_error("Cannot write yield RMS");
  }
  TParameter<int> complete("ScanComplete", 1);
  if (source->WriteTObject(&complete, complete.GetName(), "Overwrite") <= 0)
    throw std::runtime_error("Cannot mark systematic scan complete");
}
