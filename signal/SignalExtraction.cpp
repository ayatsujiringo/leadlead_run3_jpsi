#include "SignalExtraction.h"
#include "../common/HistogramUtils.h"
#include "../common/RootIO.h"

#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TNamed.h>
#include <TObjArray.h>
#include <TParameter.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <THnSparse.h>
#include <filesystem>

using namespace constants;

namespace
{
constexpr const char *kFitMetricNames[] = {
    "signalCounts", "signalToBackground", "significance", "chi2OverNDF", "massShift",
    "addedSigma", "signalAmplitude", "fitSignalCounts", "residualBackground"};

TObject *FindInputObject(TObject *container, const SignalExtraction::HistogramInputPath &path)
{
  auto find = [](TObject *parent, const TString &name) -> TObject * {
    if (auto *directory = dynamic_cast<TDirectory *>(parent)) return directory->Get(name);
    if (auto *list = dynamic_cast<TCollection *>(parent)) return list->FindObject(name);
    return nullptr;
  };
  if (!path.list.IsNull()) container = find(container, path.list);
  return find(container, path.histogram);
}

TObject *InputContainer(TFile &file, const TString &output,
                        std::map<TString, std::unique_ptr<TCollection>> &lists)
{
  // ROOT owns input directories. Collection keys are streamed anew on each Get,
  // so retain their contents as long as the input file is selected.
  auto &list = lists[output];
  if (list) return list.get();
  if (auto *directory = file.GetDirectory(output)) return directory;
  list.reset(file.Get<TCollection>(output));
  return list.get();
}

// R-factor correction visits the full mass/pT/centrality/category grid. A dense
// working copy avoids sparse coordinate lookups. Keep large or range-selected inputs in place.
bool UseDenseRFactorInput(const THnSparse &source)
{
  constexpr Long64_t maxCells = 8 * 1024 * 1024;
  Long64_t cells = 1;
  for (int i = 0; i < source.GetNdimensions(); ++i) {
    const TAxis *axis = source.GetAxis(i);
    const Long64_t bins = axis->GetNbins() + 2LL;
    if (axis->TestBit(TAxis::kAxisRange) || cells > maxCells / bins) return false;
    cells *= bins;
  }
  return true;
}

// Advance in ROOT coordinate order, with the last axis varying fastest.
bool NextCell(std::vector<int> &cell, const std::vector<int> &first, const std::vector<int> &last)
{
  for (size_t i = cell.size(); i-- > 0;) {
    if (++cell[i] <= last[i]) return true;
    cell[i] = first[i];
  }
  return false;
}

struct BinLimits {
  double ptLow, ptHigh, centLow, centHigh;
};

BinLimits Limits(const SignalExtraction::FitSpectrum &s, size_t bin)
{
  if (s.versusPt) return {s.edges[bin - 1], s.edges[bin], s.fixedLow, s.fixedHigh};
  return {s.fixedLow, s.fixedHigh, s.edges[bin - 1], s.edges[bin]};
}

} // namespace

void SignalExtraction::FitResult::WriteHistograms(TObjArray *spectra, int bin) const
{
  // There is no single fitted peak, background or chi2 for a sum of pT fits.
  const int metrics = ptCounts.empty() ? value.size() : 1;
  TH1D summary("fitSummary", "Values and statistical errors", metrics, 0., metrics);
  summary.SetDirectory(nullptr);

  for (int i = 0; i < metrics; ++i) {
    const char *name = kFitMetricNames[i];
    summary.GetXaxis()->SetBinLabel(i + 1, name);
    summary.SetBinContent(i + 1, value[i]);
    summary.SetBinError(i + 1, error[i]);

    if (!spectra)
      continue;
    auto *histogram = dynamic_cast<TH1 *>(spectra->FindObject(name));
    if (!histogram || bin < 1 || bin > histogram->GetNbinsX())
      throw std::runtime_error(std::string("Invalid output histogram or bin for ") + name);
    histogram->SetBinContent(bin, value[i]);
    histogram->SetBinError(bin, error[i]);
  }
  summary.Write();
}

// Constructor
SignalExtraction::SignalExtraction(const TString &fileName) : SignalHistogramManager(fileName)
{
  if (fileName.IsNull()) return; // MC-only efficiency calculation.
  TString dirName = gSystem->DirName(fileName.Data());
  if (dirName != "." && dirName != "") {
    gSystem->mkdir(dirName.Data(), kTRUE);
  }
  Output = new TFile(fileName.Data(), "UPDATE");
}

SignalExtraction::~SignalExtraction()
{
  ClearPairInputCache();
  delete Output;
}

void SignalExtraction::setInputData(const TString &fileName)
{
  ClearPairInputCache();
  mDataOutputLists.clear();
  const auto path = std::filesystem::weakly_canonical(std::filesystem::absolute(fileName.Data()));
  SignalHistogramManager::setInputData(path.c_str());
}

TObject *SignalExtraction::DataInputContainer(const TString &output)
{
  return InputData ? InputContainer(*InputData, output, mDataOutputLists) : nullptr;
}

TObject *SignalExtraction::DataInputObject(const HistogramInputPath &path)
{
  return FindInputObject(DataInputContainer(path.output), path);
}

std::unique_ptr<TH1> SignalExtraction::ReadEventHistogram()
{
  TDirectory::TContext context(nullptr);
  auto *events = dynamic_cast<TH1 *>(DataInputObject({pair_output, event_list, event_histogram}));
  if (!events || events->GetDimension() != 1)
    throw std::runtime_error("Missing event histogram " + std::string((event_list + "/" + event_histogram).Data()));

  std::unique_ptr<TH1> copy(static_cast<TH1 *>(events->Clone()));
  copy->SetDirectory(nullptr);
  return copy;
}

TFile &SignalExtraction::OutputRootFile()
{
  if (!Output || Output->IsZombie() || !Output->IsOpen() || !Output->IsWritable())
    throw std::runtime_error("Signal extraction output file is not writable");
  return *Output;
}

void SignalExtraction::ClearPairInputCache()
{
  mCategoryCorrectedLikeSignReady = false;
  mTRPMAlreadyNormalizedToLikeSign = false;
  mActivePairInputPaths = {};
  mh6SEPM = mh6SEPP = mh6SEMM = mh6MEPM = mh6MEPP = mh6MEMM = nullptr;
  mh6TRPM = nullptr;
  mCorrectedLikeSign.reset();
  for (auto &input : mConvertedPairInputs) input.reset();
}

SignalExtraction::PairInputPaths SignalExtraction::PairInputPaths::ForCut(const TString &tag)
{
  auto channel = [&](const char *charge) -> HistogramInputPath {
    return {pair_output, TString("PairsBarrel") + charge + "_" + tag, mix_categories_histogram_name};
  };
  return {channel("SEPM"), channel("SEPP"), channel("SEMM"),
          channel("MEPM"), channel("MEPP"), channel("MEMM")};
}

void SignalExtraction::SetPairInputPaths(const PairInputPaths &paths)
{
  for (const auto *path : paths.Channels())
    if (path->output.IsNull() || path->list.IsNull() || path->histogram.IsNull())
      throw std::invalid_argument("Each of the six SE/ME inputs requires explicit output, list and histogram names");
  ClearPairInputCache();
  mPairInputPaths = paths;
  mHasPairInputPaths = true;
}

void SignalExtraction::ResetPairInputPaths()
{
  ClearPairInputCache();
  mPairInputPaths = {};
  mHasPairInputPaths = false;
}

void SignalExtraction::SetMCInputPath(const TString &output, const TString &list, const TString &histogram)
{
  if (output.IsNull() || histogram.IsNull())
    throw std::invalid_argument("MC input requires an output path and histogram name");
  mMCInputPath = {output, list, histogram};
  mHasMCInputPath = true;
  // No MC projection is cached; the next projection reads this exact object.
}

void SignalExtraction::ResetMCInputPath()
{
  mMCInputPath = {};
  mHasMCInputPath = false;
}

void SignalExtraction::SetInputMC(TString fileName)
{
  TDirectory::TContext context;
  const auto path = std::filesystem::weakly_canonical(std::filesystem::absolute(fileName.Data()));
  auto file = std::unique_ptr<TFile>(TFile::Open(path.c_str(), "READ"));
  if (!file || file->IsZombie())
    throw std::runtime_error("Cannot open signal MC: " + std::string(fileName.Data()));
  mMCOutputLists.clear();
  mRawMCFile = std::move(file);
}

TObject *SignalExtraction::MCInputObject(const HistogramInputPath &path)
{
  if (!mRawMCFile)
    SetInputMC(constants::input_signal_mc_file);
  return FindInputObject(InputContainer(*mRawMCFile, path.output, mMCOutputLists), path);
}

SignalExtraction::HistogramInputPath SignalExtraction::ReconstructedMCInputPath() const
{
  if (mHasMCInputPath)
    return mMCInputPath;
  return {constants::pair_output, constants::signal_mc_list,
          constants::signal_mc_histogram};
}

TString SignalExtraction::RawMCTemplateFile() const
{
  return mRawMCFile ? TString(mRawMCFile->GetName()) : constants::input_signal_mc_file;
}

TString SignalExtraction::RawMCFileUUID() const
{
  if (!mRawMCFile)
    throw std::runtime_error("Open the signal MC before reading its UUID");
  return mRawMCFile->GetUUID().AsString();
}

TString SignalExtraction::LikeSignHistogramName()
{
  if (!PrepareCategoryCorrectedLikeSign())
    throw std::runtime_error("Cannot prepare category-corrected like-sign input");
  return mh6SEPM->GetName();
}

SignalExtraction::FitResult SignalExtraction::ExtractLikeSignSignal(
    double ptLow, double ptHigh, double centLow, double centHigh, bool versusPt,
    const TString &plotDirectory, const FitOptions *options)
{
  // Single-bin entry for independent selections and systematic variations.
  return PlotRFactorResult(ptLow, ptHigh, centLow, centHigh, versusPt, plotDirectory, options);
}

void SignalExtraction::SELShistogramRFactorCorrection()
{
  if (!mh6SEPM || mh6SEPM->GetNdimensions() < 3)
    throw std::runtime_error("R-factor input must have mass, pT and centrality axes");
  for (THnBase *input : {mh6SEPP, mh6SEMM, mh6MEPM, mh6MEPP, mh6MEMM})
    if (!input || !histogram::SameBinning(*mh6SEPM, *input))
      throw std::runtime_error("All six R-factor inputs must have identical axes and bin edges");

  mCorrectedLikeSign.reset(static_cast<THnBase *>(mh6SEPP->Clone("mh6SEPPMM")));
  mCorrectedLikeSign->Add(mh6SEMM);
  std::unique_ptr<THnBase> mixed(static_cast<THnBase *>(mh6MEPP->Clone("mh6MEPPMM")));
  mixed->Add(mh6MEMM);

  // Only mixing-category axes include underflow and overflow.
  const int dimensions = mh6SEPM->GetNdimensions();
  std::vector<int> first(dimensions), last(dimensions);
  for (int i = 0; i < dimensions; ++i) {
    first[i] = i < 3 ? 1 : 0;
    last[i] = mh6SEPM->GetAxis(i)->GetNbins() + (i >= 3);
  }
  auto cell = first;
  Long64_t empty = 0;
  do {
    const auto *index = cell.data();
    const double denominator = mixed->GetBinContent(index);
    if (denominator == 0.) {
      ++empty; // The clone still contains SEPP + SEMM, equivalent to R = 1.
      continue;
    }
    const double numerator = mh6MEPM->GetBinContent(index);
    const double r = numerator / denominator;
    const double rError = std::sqrt(std::pow(mh6MEPM->GetBinError(index) / denominator, 2) +
        std::pow(numerator * mixed->GetBinError(index) / (denominator * denominator), 2));
    const double ls = mCorrectedLikeSign->GetBinContent(index);
    const double lsError = mCorrectedLikeSign->GetBinError(index);
    mCorrectedLikeSign->SetBinContent(index, ls * r);
    mCorrectedLikeSign->SetBinError(index, std::sqrt(std::pow(lsError * r, 2) + std::pow(ls * rError, 2)));
  } while (NextCell(cell, first, last));

  if (empty)
    std::cout << "Kept R=1 for " << empty << " bins with empty mixed-event like-sign content." << std::endl;
  for (auto *hist : {mh6SEPM, mCorrectedLikeSign.get()})
    for (int i = 0; i < dimensions; ++i)
      hist->GetAxis(i)->SetRange(0, 0);
}

bool SignalExtraction::PrepareCategoryCorrectedLikeSign()
{
  if (mCategoryCorrectedLikeSignReady) return true;
  if (mHasPairInputPaths && (!InputData || InputData->IsZombie()))
    throw std::runtime_error("Open the data file before selecting pair inputs");

  // Preserve the historical list names for callers without explicit paths.
  auto legacy = [](const char *channel) -> HistogramInputPath {
    return {"analysis-same-event-pairing/output",
            TString("PairsBarrel") + channel + "_ElectronTrackSelection_Final", mix_categories_histogram_name};
  };
  mActivePairInputPaths = mHasPairInputPaths ? mPairInputPaths :
      PairInputPaths{legacy("SEPM"), legacy("SEPP"), legacy("SEMM"),
                     legacy("MEPM"), legacy("MEPP"), legacy("MEMM")};
  const auto paths = mActivePairInputPaths.Channels();
  THnBase **sources[] = {&mh6SEPM, &mh6SEPP, &mh6SEMM, &mh6MEPM, &mh6MEPP, &mh6MEMM};
  for (size_t i = 0; i < paths.size(); ++i) {
    auto *source = dynamic_cast<THnBase *>(DataInputObject(*paths[i]));
    if (!mHasPairInputPaths && (!source || (i && !histogram::SameBinning(*mh6SEPM, *source)))) {
      std::cerr << "Category SE/ME inputs are missing or have different binning." << std::endl;
      return false;
    }
    if (!source)
      throw std::runtime_error("Missing configured THn pair input: " + std::string(paths[i]->FullName().Data()));
    // Only the five background channels need repeated coordinate lookups.
    auto *sparse = dynamic_cast<THnSparse *>(source);
    if (mHasPairInputPaths && i && sparse && UseDenseRFactorInput(*sparse)) {
      mConvertedPairInputs[i].reset(THn::CreateHn(source->GetName(), source->GetTitle(), sparse));
      source = mConvertedPairInputs[i].get();
      if (!source) throw std::runtime_error("Cannot copy sparse R-factor input " + std::string(sparse->GetName()));
    }
    *sources[i] = source;
  }
  mh6TRPM = !mHasPairInputPaths && enable_track_rotation
                ? dynamic_cast<THnBase *>(DataInputObject(legacy("TRPM"))) : nullptr;
  std::cout << "Applying R factor in " << mh6SEPM->GetNdimensions() << "D input cells" << std::endl;
  SELShistogramRFactorCorrection();
  mCategoryCorrectedLikeSignReady = true;
  return true;
}

SignalExtraction::FitResult SignalExtraction::PlotRFactorResult(
    double ptLow, double ptHigh, double centLow, double centHigh, bool versusPt,
    const TString &plotDirectory, const FitOptions *options, TObjArray *spectra, int bin,
    std::pair<double, double> rapidity, TH1F *unlike, TH1F *background,
    const TString &backgroundTitle, const TString &prefix, bool mixedEvent)
{
  const FitOptions settings = options ? *options : FitOptions{};
  TDirectory::TContext context;
  TDirectory *destination = gDirectory;
  const bool likeSign = !unlike && !background;
  if (!likeSign && (!unlike || !background))
    throw std::invalid_argument("Provide both projected data spectra");

  // Nominal LS uses the corrected data. ME and track-rotation comparisons supply their own pair.
  std::unique_ptr<TH1F> sameEvent, likeSignBackground;
  if (likeSign) {
    if (!destination || !destination->GetFile() || !destination->GetFile()->IsWritable())
      throw std::runtime_error("Select a writable ROOT directory before extracting a signal");
    if (!PrepareCategoryCorrectedLikeSign())
      throw std::runtime_error("Cannot prepare category-corrected like-sign input");

    sameEvent = histogram::ProjectMass(*mh6SEPM, ptLow, ptHigh, centLow, centHigh, "unlike_input");
    likeSignBackground = histogram::ProjectMass(*mCorrectedLikeSign, ptLow, ptHigh, centLow, centHigh,
                                               "LS_RFactor_input");
    unlike = sameEvent.get();
    background = likeSignBackground.get();
    destination->cd();
  }

  const TString tag = likeSign ? Form("pT_%.6g_%.6g_cent_%.6g_%.6g", ptLow, ptHigh, centLow, centHigh)
                              : Form("pT_%.1f_%.1f_cent_%.1f_%.1f", ptLow, ptHigh, centLow, centHigh);
  const TString label = Form("%.6g < p_{T} < %.6g GeV/#it{c}, %.0f-%.0f%%",
                             ptLow, ptHigh, centLow, centHigh);
  if (settings.savePlots)
    gSystem->mkdir(plotDirectory, kTRUE);

  // One fit for this selection, using the original reconstructed MC mass bins.
  FitResult result;
  if (constants::use_raw_mc_template) {
    auto mc = ProjectRawMCTemplate(ptLow, ptHigh, centLow, centHigh, versusPt,
                                   rapidity.first, rapidity.second);
    histogram::RebinMass(*unlike, settings.massBinWidth);
    histogram::RebinMass(*background, settings.massBinWidth);
    result = FitRawMCTemplate(*unlike, *background, *mc, settings.polynomialOrder, 0.,
                              mixedEvent, prefix + "_" + tag, label, backgroundTitle,
                              plotDirectory, versusPt, &settings, spectra, bin);
  } else {
    result = FitCrystalBallSpectrum(unlike, background, tag, label, backgroundTitle,
                                    plotDirectory, prefix, mixedEvent, settings, spectra, bin);
  }

  if (!likeSign)
    return result;

  destination->cd();
  WriteFitSettings(*destination, settings);
  if (constants::use_raw_mc_template) TNamed("MCFile", RawMCTemplateFile().Data()).Write();
  TParameter<double>("MassBinWidth", settings.massBinWidth).Write();
  TParameter<double>("RequestedFitLow", settings.fitLow).Write();
  TParameter<double>("RequestedFitHigh", settings.fitHigh).Write();
  TParameter<double>("RequestedCountLow", settings.countLow).Write();
  TParameter<double>("RequestedCountHigh", settings.countHigh).Write();
  TNamed("RFactorInputMode", "native_THn_cells").Write();
  TNamed("RFactorDefinition", "MEPM/(MEPP+MEMM) times (SEPP+SEMM) in each existing input cell; empty denominator keeps R=1").Write();
  TParameter<int>("RFactorDimensions", mh6SEPM->GetNdimensions()).Write();
  const auto paths = mActivePairInputPaths.Channels();
  const char *keys[] = {"Input_SEPM", "Input_SEPP", "Input_SEMM", "Input_MEPM", "Input_MEPP", "Input_MEMM"};
  for (int i = 0; i < 6; ++i) TNamed(keys[i], paths[i]->FullName().Data()).Write();
  if (constants::use_raw_mc_template) {
    const HistogramInputPath path = ReconstructedMCInputPath();
    TNamed("MCInputObject", path.FullName().Data()).Write();
  }
  for (auto item : {std::make_pair("pt_low", ptLow), {"pt_high", ptHigh},
                   {"cent_low", centLow}, {"cent_high", centHigh}})
    TParameter<double>(item.first, item.second).Write();
  return result;
}

void SignalExtraction::PlotLikeSignMultiDimensionalCompare()
{
  PlotLikeSignRFactorResults();
}

void SignalExtraction::PlotLikeSignRFactorResultsVsPt()
{
  PlotLikeSignRFactorResults(true, false);
}

std::vector<SignalExtraction::FitSpectrum> SignalExtraction::FitBinning(bool matched, bool systematics)
{
  const auto integrationEdges = [](double low, double high) {
    std::vector<double> edges{low};
    for (double split : centrality_pt_splits) {
      if (split <= low || split >= high) continue;
      if (!(split > edges.back())) throw std::invalid_argument("Invalid centrality pT subdivisions");
      edges.push_back(split);
    }
    if (edges.size() < 2) throw std::invalid_argument("No internal pT boundary for centrality correction");
    edges.push_back(high);
    return edges;
  };
  std::vector<FitSpectrum> spectra;
  std::vector<double> centralityBins;
  Double_t ptMin = 0., ptMax = 0.;

  for (size_t icent = 0; icent < std::size(centrality_ranges); ++icent) {
    const Double_t centMin = centrality_ranges[icent][0];
    const Double_t centMax = centrality_ranges[icent][1];
    const auto &edges = pt_edges[icent];
    if (centMin >= centMax || edges.size() < 2)
      throw std::runtime_error(Form("Invalid centrality or pT range in row %zu", icent));

    // Scan inclusive pT and centrality in current, differential pT in matched.
    const bool differential = icent > 0 && edges.size() > 2;
    if (systematics && matched != differential)
      continue;

    std::vector<double> ptBins;
    for (size_t ipt = 0; ipt < edges.size(); ++ipt) {
      Double_t pt = edges.begin()[ipt];
      if (matched && ipt == 0 && pt == 0.)
        pt = matched_pt_min;
      if (pt < 0. || (ipt > 0 && pt <= ptBins.back()))
        throw std::runtime_error(Form("Invalid pT edge %zu in centrality row %zu", ipt, icent));
      ptBins.push_back(pt);
    }

    // In a scan each centrality bin is stored as one pT interval.
    // For dN/dy the same rows are collected into a single centrality axis.
    if (!systematics && icent > 0 && ptBins.size() == 2) {
      if (centralityBins.empty()) {
        ptMin = ptBins.front();
        ptMax = ptBins.back();
        centralityBins.push_back(centMin);
      }
      if (centralityBins.back() != centMin || ptMin != ptBins.front() || ptMax != ptBins.back())
        throw std::runtime_error("Centrality bins must be contiguous and use the same pT interval");
      centralityBins.push_back(centMax);
      continue;
    }

    const TString path = Form("pT/cent_%g_%g", centMin, centMax);
    spectra.push_back({path, true, ptBins, centMin, centMax, {}});
    if (systematics && icent > 0 && ptBins.size() == 2)
      spectra.back().integrationEdges = integrationEdges(ptBins.front(), ptBins.back());
  }

  if (!centralityBins.empty()) {
    const TString path = Form("centrality/pt_%g_%g", ptMin, ptMax);
    spectra.push_back({path, false, centralityBins, ptMin, ptMax, {}, integrationEdges(ptMin, ptMax)});
  }
  return spectra;
}

SignalExtraction::FitResult SignalExtraction::FitPtSlices(
    const std::vector<double> &edges, double centLow, double centHigh, FitOptions options,
    double rapidityLow, double rapidityHigh)
{
  TDirectory::TContext context;
  TDirectory *parent = gDirectory;
  if (!parent || edges.size() < 3) throw std::invalid_argument("Missing pT integration bins or directory");
  options.savePlots = false; // Each slice keeps its fit_canvas in the ROOT file.
  FitResult sum;
  sum.valid = true;
  sum.status = 0;
  for (size_t i = 1; i < edges.size(); ++i) {
    auto *directory = parent->mkdir(Form("pt_bins/bin_%02zu", i), "", kTRUE);
    if (!directory) throw std::runtime_error("Cannot create pT fit directory");
    directory->cd();
    const auto fit = PlotRFactorResult(edges[i - 1], edges[i], centLow, centHigh, true, "", &options,
                                       nullptr, 0, {rapidityLow, rapidityHigh});
    if (!fit.valid || !std::isfinite(fit.value[0]) || !std::isfinite(fit.error[0]) || !(fit.error[0] > 0.))
      throw std::runtime_error(std::string("Invalid pT subfit at ") + directory->GetPath() +
                               Form(" (pT %g-%g, cent %g-%g, status %d, cov %d)",
                                    edges[i - 1], edges[i], centLow, centHigh, fit.status, fit.covarianceStatus));
    if (i == 1) {
      sum.low = fit.low;
      sum.high = fit.high;
      sum.covarianceStatus = fit.covarianceStatus;
    } else if (sum.low != fit.low || sum.high != fit.high) {
      throw std::runtime_error("Inconsistent counting windows in pT integration");
    }
    sum.covarianceStatus = std::min(sum.covarianceStatus, fit.covarianceStatus);
    sum.value[0] += fit.value[0];
    sum.error[0] = std::hypot(sum.error[0], fit.error[0]);
    sum.ptCounts.push_back({edges[i - 1], edges[i], fit.value[0], fit.error[0]});
  }
  parent->cd();
  TNamed("CountsDefinition", "Sum of independent pT fits in pt_bins; covariance status is the minimum").Write();
  TParameter<double>("cent_low", centLow).Write();
  TParameter<double>("cent_high", centHigh).Write();
  TParameter<double>("pt_low", edges.front()).Write();
  TParameter<double>("pt_high", edges.back()).Write();
  return sum;
}

void SignalExtraction::PlotLikeSignRFactorResults(bool versusPt, bool versusCentrality,
                                                 const TString &plotDirectory,
                                                 std::vector<FitSpectrum> *fittedSpectra)
{
  std::vector<FitSpectrum> series;
  for (const auto &spectrum : FitBinning()) {
    if (spectrum.versusPt ? versusPt : versusCentrality)
      series.push_back(spectrum);
  }
  FitLikeSignSpectra(series, plotDirectory);
  if (fittedSpectra) *fittedSpectra = std::move(series);
}

namespace {
constexpr const char *diagnostics[] = {"fitStatus", "covarianceStatus", "validFit", "massWindowLow",
                                       "massWindowHigh", "massPeak"};
constexpr const char *plotTitles[] = {"N_{J/#psi} (raw counts)", "S/B", "S/#sqrt{S+2B}", "#chi^{2}/ndf"};

void MakeFitHistograms(TObjArray &histograms, const SignalExtraction::FitSpectrum &item)
{
  // A sum of independent fits has one signal count and no single peak position.
  const bool integrate = !item.integrationEdges.empty();
  const int nPlots = integrate ? 1 : 4;
  std::vector<const char *> names(std::begin(kFitMetricNames),
                                 integrate ? std::begin(kFitMetricNames) + 1 : std::end(kFitMetricNames));
  names.insert(names.end(), diagnostics, diagnostics + (integrate ? 5 : 6));
  histograms.SetOwner(kTRUE);
  for (size_t metric = 0; metric < names.size(); ++metric) {
    auto *histogram = new TH1D(names[metric], "", item.edges.size() - 1, item.edges.data());
    histogram->SetDirectory(nullptr);
    histogram->Sumw2();
    histogram->GetXaxis()->SetTitle(item.versusPt ? "p_{T} (GeV/c)" : "Centrality (%)");
    histogram->GetYaxis()->SetTitle(metric < static_cast<size_t>(nPlots) ? plotTitles[metric] : names[metric]);
    histograms.Add(histogram);
  }
}

void FillDiagnostics(TObjArray &histograms, int bin, const SignalExtraction::FitResult &fit)
{
  const double values[] = {double(fit.status), double(fit.covarianceStatus), double(fit.valid),
                           fit.low, fit.high, fit.massPeak};
  const bool integrate = !fit.ptCounts.empty();
  for (int i = 0; i < (integrate ? 5 : 6); ++i)
    static_cast<TH1 *>(histograms.FindObject(diagnostics[i]))->SetBinContent(bin, values[i]);
  if (!integrate)
    static_cast<TH1 *>(histograms.FindObject("massPeak"))->SetBinError(bin, fit.massPeakError);
}
} // namespace

void SignalExtraction::WriteFitSettings(TDirectory &dir, const FitOptions &settings)
{
  using rootio::Save;
  Save(dir, TNamed("SignalModel", use_raw_mc_template ? "fixed_original_MC" : "CrystalBall"));
  Save(dir, TNamed("DataFile", InputData->GetName()));
  Save(dir, TNamed("InputHistogram", mh6SEPM->GetName()));
  Save(dir, TParameter<int>("PolynomialOrder", settings.polynomialOrder));
  Save(dir, TNamed("ResidualBackgroundModel", ResidualBackgroundName(settings.polynomialOrder).Data()));
}

void SignalExtraction::FitOneSpectrum(FitSpectrum &item, TDirectory &directory, const TString &plotPath,
                                      const FitOptions &settings, double rapidityLow, double rapidityHigh)
{
  const bool integrate = !item.integrationEdges.empty();
  if (integrate) std::filesystem::create_directories(plotPath.Data());
  directory.cd();
  WriteFitSettings(directory, settings);
  if (use_raw_mc_template) {
    TNamed("MCFile", RawMCTemplateFile().Data()).Write();
    TNamed("RawCountErrorModel", RawCountErrorModelFor(settings.polynomialOrder)).Write();
  }
  TParameter<double>(item.versusPt ? "centralityLow" : "ptLow", item.fixedLow).Write();
  TParameter<double>(item.versusPt ? "centralityHigh" : "ptHigh", item.fixedHigh).Write();
  TParameter<double>("RequestedFitLow", settings.fitLow).Write();
  TParameter<double>("RequestedFitHigh", settings.fitHigh).Write();
  TParameter<double>("RequestedCountLow", settings.countLow).Write();
  TParameter<double>("RequestedCountHigh", settings.countHigh).Write();

  TObjArray histograms;
  MakeFitHistograms(histograms, item);
  item.fits.clear();
  for (size_t i = 1; i < item.edges.size(); ++i) {
    const auto [pl, ph, cl, ch] = Limits(item, i);
    auto &bin = rootio::Directory(directory, Form("fits/bin_%02zu", i));
    bin.cd();
    const FitResult result = integrate
        ? FitPtSlices(item.integrationEdges, cl, ch, settings, rapidityLow, rapidityHigh)
        : PlotRFactorResult(pl, ph, cl, ch, item.versusPt, plotPath + "/fits",
                            &settings, &histograms, i, {rapidityLow, rapidityHigh});
    if (integrate) result.WriteHistograms(&histograms, i);
    item.fits.push_back(result);
    FillDiagnostics(histograms, i, result);
  }

  directory.cd();
  for (auto *histogram : histograms) histogram->Write();
  for (int metric = 0; metric < (integrate ? 1 : 4); ++metric)
    PlotFitMetric(*static_cast<TH1D *>(histograms.At(metric)), item, plotPath, settings.polynomialOrder);
}

void SignalExtraction::FitLikeSignSpectra(std::vector<FitSpectrum> &series, const TString &plotDirectory)
{
  FitLikeSignSpectra(series, plotDirectory, constants::yield_rapidity_min, constants::yield_rapidity_max);
}

void SignalExtraction::FitLikeSignSpectra(std::vector<FitSpectrum> &series, const TString &plotDirectory,
                                         double rapidityLow, double rapidityHigh)
{
  if (series.empty()) return;
  TDirectory::TContext context;
  auto &output = OutputRootFile();
  if (!PrepareCategoryCorrectedLikeSign())
    throw std::runtime_error("Cannot prepare category-corrected like-sign input");
  const FitOptions settings;

  // Validate all intervals before replacing any series in the output file.
  for (const auto &item : series) {
    if (!std::isfinite(item.fixedLow) || !std::isfinite(item.fixedHigh) ||
        !(item.fixedHigh > item.fixedLow) || item.edges.size() < 2)
      throw std::runtime_error("Invalid R-factor projection selection");
    for (size_t i = 1; i < item.edges.size(); ++i) {
      if (!std::isfinite(item.edges[i]) || !(item.edges[i] > item.edges[i - 1]))
        throw std::runtime_error("Projection edges must increase");
      const auto [pl, ph, cl, ch] = Limits(item, i);
      histogram::AlignedBins(*mh6SEPM->GetAxis(1), pl, ph);
      histogram::AlignedBins(*mh6SEPM->GetAxis(2), cl, ch);
      if (constants::use_raw_mc_template)
        ProjectRawMCTemplate(pl, ph, cl, ch, item.versusPt, rapidityLow, rapidityHigh);
    }
  }

  auto &root = rootio::Directory(output, "LS_RFactor");
  root.cd();
  // Clear only the axes being replaced when called from a comparison macro.
  if (std::any_of(series.begin(), series.end(), [](const FitSpectrum &s) { return s.versusPt; }))
    root.Delete("pT;*");
  if (std::any_of(series.begin(), series.end(), [](const FitSpectrum &s) { return !s.versusPt; }))
    root.Delete("centrality;*");
  WriteFitSettings(root, settings);
  rootio::Save(root, TNamed("CountsDefinition", "Window sum(SEPM-LS^R) minus fitted residual background; bin errors are statistical; no efficiency/event/bin-width correction"));
  const TString plots = plotDirectory.IsNull() ? constants::output_picture_path + "/fit_results_compare_LS"
                                              : plotDirectory;
  for (auto &item : series) {
    auto &directory = rootio::Directory(root, item.path);
    FitOneSpectrum(item, directory, plots + "/" + item.path, settings, rapidityLow, rapidityHigh);
  }
  output.Flush();
  if (output.TestBit(TFile::kWriteError))
    throw std::runtime_error("Failed to write R-factor fit histograms");
  std::cout << "[R-factor LS] Saved spectra in " << output.GetName() << ":LS_RFactor" << std::endl;
}

void SignalExtraction::PlotFitMetric(TH1D &h, const FitSpectrum &item, const TString &plotPath,
                                     int backgroundModel)
{
  TCanvas canvas(TString("canvas_") + h.GetName(), "R-factor LS", 900, 700);
  SetgPad(.15, .04, .08, .14);
  h.SetStats(false);
  h.SetMarkerStyle(20);
  double lower = 0., upper = 0.;
  for (int bin = 1; bin <= h.GetNbinsX(); ++bin) {
    lower = std::min(lower, h.GetBinContent(bin) - h.GetBinError(bin));
    upper = std::max(upper, h.GetBinContent(bin) + h.GetBinError(bin));
  }
  h.SetMinimum(1.15 * lower);
  h.SetMaximum(upper > 0. ? 1.4 * upper : 1.);
  h.Draw("E1");
  DrawLatex(item.versusPt ? Form("%.0f-%.0f%% centrality", item.fixedLow, item.fixedHigh)
                   : Form("%.6g < p_{T} < %.6g GeV/c", item.fixedLow, item.fixedHigh),
            .18, .85, 22, .04, 1);
  DrawLatex(Form("%s + %s%s", constants::use_raw_mc_template ? "Original MC" : "CB",
                 ResidualBackgroundName(backgroundModel).Data(),
                 !item.integrationEdges.empty() ? ", sum of p_{T} fits" : ""), .18, .79, 22, .035, 1);
  canvas.SaveAs(plotPath + "/" + h.GetName() + ".png");
  canvas.SaveAs(plotPath + "/" + h.GetName() + ".pdf");
  canvas.Write(TString("canvas_") + h.GetName());
}
