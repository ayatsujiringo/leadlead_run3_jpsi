// Yield calculation and ROOT/CSV output for runYield.C.
#include "../signal/SignalExtraction.h"
#include "../common/HistogramUtils.h"
#include "../common/constants.h"
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TUUID.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace yields
{
namespace fs = std::filesystem;

using namespace constants;

constexpr double NaN = std::numeric_limits<double>::quiet_NaN();
bool Same(double a, double b)
{
  return std::abs(a - b) < 1.e-7;
}
void Require(bool ok, const TString &message)
{
  if (!ok)
    throw std::runtime_error(message.Data());
}
TString Canonical(const TString &path)
{
  return fs::weakly_canonical(fs::absolute(path.Data())).string();
}
void SaveText(const char *key, const TString &value)
{
  TNamed(key, value.Data()).Write();
}
void SaveNumber(const char *key, double value)
{
  TParameter<double>(key, value).Write();
}
TDirectory &Directory(TDirectory &parent, const TString &path)
{
  auto *d = parent.mkdir(path, "", kTRUE);
  Require(d, "Cannot create directory " + path);
  return *d;
}
struct Selection {
  double ptLow, ptHigh, centLow, centHigh;
};
struct Measurement {
  double value, error = 0.;
};

struct YieldValue {
  double value, stat, br;
  double TotalError() const { return std::hypot(stat, br); }
};

struct Bin {
  Selection selection{};
  double massLow = NaN, massHigh = NaN;
  int status = -1, covarianceStatus = -1;
  bool validFit = false, validYield = false;
  SignalExtraction::EfficiencyResult mc;
  Measurement raw{NaN, NaN}, corrected{NaN, NaN}, events{0.};
  YieldValue yield{NaN, NaN, NaN};
};
struct Series {
  TString name, sourceFile, sourceHistogram;
  bool versusPt = true;
  std::vector<double> edges;
  std::vector<Bin> bins;
};
struct Spectra {
  std::vector<Series> series;
  TString inputHistogram, mcUUID;
};

// Efficiency-only runs can reuse the physical counting windows saved by a previous fit.
// Normal yield runs always obtain both the counts and the windows from fresh fits.
bool ReadFitWindows(const TString &filename,
                    std::vector<SignalExtraction::FitSpectrum> &spectra)
{
  if (gSystem->AccessPathName(filename))
    return false;
  TDirectory::TContext context;
  TFile file(filename);
  if (file.IsZombie() || file.TestBit(TFile::kRecovered))
    return false;
  const SignalExtraction::FitOptions settings;
  const TString dataFile = Canonical(input_data_file);
  const TString mcFile = Canonical(input_signal_mc_file);
  for (auto &s : spectra) {
    auto *d = file.GetDirectory("LS_RFactor/" + s.path);
    if (!d)
      return false;
    auto *source = d->Get<TNamed>("DataFile");
    auto *mc = d->Get<TNamed>("MCFile");
    if (!source || Canonical(source->GetTitle()) != dataFile ||
        (constants::use_raw_mc_template && (!mc || Canonical(mc->GetTitle()) != mcFile)))
      return false;
    auto *counts = d->Get<TH1>("signalCounts");
    auto *valid = d->Get<TH1>("validFit");
    auto *low = d->Get<TH1>("massWindowLow");
    auto *high = d->Get<TH1>("massWindowHigh");
    if (!counts || !valid || !low || !high || low->GetNbinsX() != int(s.edges.size() - 1) ||
        counts->GetNbinsX() != low->GetNbinsX() || valid->GetNbinsX() != low->GetNbinsX() ||
        low->GetNbinsX() != high->GetNbinsX())
      return false;
    s.fits.clear();
    for (size_t i = 1; i < s.edges.size(); ++i) {
      auto *bin = d->GetDirectory(Form("fits/bin_%02zu", i));
      if (!bin || valid->GetBinContent(i) != 1. || !std::isfinite(counts->GetBinContent(i)) ||
          !std::isfinite(counts->GetBinError(i)) || counts->GetBinError(i) <= 0. ||
          !Same(low->GetBinLowEdge(i), s.edges[i - 1]) ||
          !Same(low->GetBinLowEdge(i + 1), s.edges[i]))
        return false;
      if (constants::use_raw_mc_template) {
        auto *covariance = bin->Get<TParameter<double>>("window_residual_covariance");
        auto *variance = bin->Get<TParameter<double>>("window_count_variance");
        if (!covariance || !variance || !std::isfinite(covariance->GetVal()) ||
            !std::isfinite(variance->GetVal()) || variance->GetVal() < 0.)
          return false;
      }
      auto matches = [&](const char *key, double expected) {
        auto *number = bin->Get<TParameter<double>>(key);
        return number && Same(number->GetVal(), expected);
      };
      if (!matches("MassBinWidth", settings.massBinWidth) ||
          !matches("RequestedCountLow", settings.countLow) ||
          !matches("RequestedCountHigh", settings.countHigh))
        return false;
      SignalExtraction::FitResult fit;
      fit.low = low->GetBinContent(i);
      fit.high = high->GetBinContent(i);
      if (!std::isfinite(fit.low) || !std::isfinite(fit.high) || !(fit.high > fit.low))
        return false;
      s.fits.push_back(fit);
    }
  }
  return true;
}

YieldValue PerEventYield(Measurement corrected, Measurement events)
{
  const double norm = events.value * (yield_rapidity_max - yield_rapidity_min) * jpsi_dielectron_br;
  const double value = corrected.value / norm;
  return {value, std::hypot(corrected.error / norm, value * events.error / events.value),
          std::abs(value) * jpsi_dielectron_br_error / jpsi_dielectron_br};
}

void Normalize(Bin &b)
{
  const auto [raw, rawError] = b.raw;
  const double eff = b.mc.efficiency;
  b.validYield = b.validFit && std::isfinite(raw) && std::isfinite(rawError) && rawError >= 0. &&
                 eff > 0. && eff <= 1. && b.events.value > 0.;
  if (!b.validYield) return;

  b.corrected = {raw / eff, std::hypot(rawError / eff, raw * b.mc.efficiencyError / (eff * eff))};
  b.yield = PerEventYield(b.corrected, b.events);
}

Spectra CalculateEfficiency(SignalExtraction &Jpsi,
                            const std::vector<SignalExtraction::FitSpectrum> &spectra,
                            const SignalExtraction::HistogramInputPath &generated,
                            const TString &rawFile)
{
  Spectra result;
  result.mcUUID = Jpsi.RawMCFileUUID();
  for (const auto &s : spectra) {
    Series series{s.path, rawFile, "LS_RFactor/" + s.path + "/signalCounts", s.versusPt, s.edges, {}};
    for (size_t ibin = 0; ibin < s.fits.size(); ++ibin) {
      const auto &fit = s.fits[ibin];
      auto &bin = series.bins.emplace_back();
      if (s.versusPt)
        bin.selection = {s.edges[ibin], s.edges[ibin + 1], s.fixedLow, s.fixedHigh};
      else
        bin.selection = {s.fixedLow, s.fixedHigh, s.edges[ibin], s.edges[ibin + 1]};

      const auto &r = bin.selection;
      bin.massLow = fit.low;
      bin.massHigh = fit.high;
      bin.raw = {fit.value[0], fit.error[0]};
      bin.validFit = fit.valid;
      bin.status = fit.status;
      bin.covarianceStatus = fit.covarianceStatus;
      bin.mc = Jpsi.CalculateEfficiency(r.ptLow, r.ptHigh, r.centLow, r.centHigh,
                                        fit.low, fit.high, generated);
      Require(bin.mc.efficiency > 0. && bin.mc.efficiency <= 1. && std::isfinite(bin.mc.efficiencyError),
              TString::Format("Invalid efficiency in %s bin %zu", s.path.Data(), ibin + 1));
    }
    result.series.push_back(std::move(series));
  }
  // Keep the original CSV order, inclusive pT, centrality, then differential pT.
  std::stable_partition(result.series.begin(), result.series.end(),
                        [&](const Series &s) { return !s.versusPt || s.name == spectra.front().path; });
  return result;
}

void CalculateYields(Spectra &result, TH1 &events)
{
  for (auto &series : result.series) {
    for (auto &bin : series.bins) {
      const auto &r = bin.selection;
      const auto [first, last] = histogram::AlignedBins(*events.GetXaxis(), r.centLow, r.centHigh);
      bin.events.value = events.IntegralAndError(first, last, bin.events.error);
      Normalize(bin);
      Require(bin.validYield && std::isfinite(bin.yield.value) && std::isfinite(bin.yield.stat),
              TString::Format("Invalid yield in %s at pT %g, cent %g", series.name.Data(), r.ptLow, r.centLow));
    }
  }
}

struct Metric {
  const char *name;
  Measurement (*read)(const Bin &);
  const char *plotTitle = nullptr;
};
void WriteMetric(const Series &s, const Metric &metric, const TString &out = "")
{
  TH1D h(metric.name, "", s.edges.size() - 1, s.edges.data());
  h.SetDirectory(nullptr);
  h.GetXaxis()->SetTitle(s.versusPt ? "p_{T} (GeV/c)" : "Centrality (%)");
  h.GetYaxis()->SetTitle(metric.name);
  for (size_t i = 0; i < s.bins.size(); ++i) {
    const auto [value, error] = metric.read(s.bins[i]);
    h.SetBinContent(i + 1, value);
    h.SetBinError(i + 1, error);
  }
  h.Write();
  if (!metric.plotTitle || out.IsNull())
    return;

  h.GetYaxis()->SetTitle(metric.plotTitle);
  const TString name = metric.name;
  const TString folder = out + "/" + s.name;
  gSystem->mkdir(folder, kTRUE);
  TCanvas canvas("yield_" + name, name, 900, 650);
  canvas.SetLeftMargin(.17);
  canvas.SetRightMargin(.04);
  canvas.SetBottomMargin(.13);
  canvas.SetTopMargin(.14);
  bool positive = true;
  double minimum = std::numeric_limits<double>::infinity(), maximum = 0.;
  double linearMinimum = 0.;
  for (int bin = 1; bin <= h.GetNbinsX(); ++bin) {
    const double value = h.GetBinContent(bin), error = h.GetBinError(bin);
    positive = positive && std::isfinite(value) && value > 0.;
    if (!std::isfinite(value) || !std::isfinite(error))
      continue;
    if (value > 0.)
      minimum = std::min(minimum, value - error > 0. ? value - error : .2 * value);
    linearMinimum = std::min(linearMinimum, value - error);
    maximum = std::max(maximum, value + error);
  }
  const bool logarithmic = s.versusPt && positive && (name == "dNdy" || name == "d2NdydpT");
  canvas.SetLogy(logarithmic);
  h.SetMinimum(logarithmic ? .5 * minimum : 1.15 * linearMinimum);
  h.SetMaximum(maximum > 0. ? maximum * (logarithmic ? 2. : 1.25) : 1.);
  h.SetStats(false);
  h.SetMarkerStyle(20);
  h.SetMarkerSize(1.);
  h.SetMarkerColor(kBlue + 1);
  h.SetLineColor(kBlue + 1);
  h.SetLineWidth(2);
  for (TAxis *axis : {h.GetXaxis(), h.GetYaxis()}) {
    axis->SetTitleSize(.043);
    axis->SetLabelSize(.038);
  }
  h.GetYaxis()->SetTitleOffset(1.65);
  h.GetXaxis()->SetTitleOffset(1.15);
  h.Draw("E");
  const auto &selection = s.bins.front().selection;
  const TString label =
      s.versusPt
          ? Form("Inclusive J/#psi, %.0f-%.0f%% centrality", selection.centLow, selection.centHigh)
          : Form("Inclusive J/#psi, %.6g < p_{T} < %.6g GeV/c", selection.ptLow, selection.ptHigh);
  TLatex text;
  text.SetNDC();
  text.SetTextSize(.038);
  text.DrawLatex(.17, .92, label);
  canvas.SaveAs(folder + "/" + name + ".png");
  canvas.SaveAs(folder + "/" + name + ".pdf");
}

const Metric selectionMetrics[] = {
    {"massWindowLow",  [](const Bin &b) { return Measurement{b.massLow}; }},
    {"massWindowHigh", [](const Bin &b) { return Measurement{b.massHigh}; }},
    {"ptLow",          [](const Bin &b) { return Measurement{b.selection.ptLow}; }},
    {"ptHigh",         [](const Bin &b) { return Measurement{b.selection.ptHigh}; }},
    {"centralityLow",  [](const Bin &b) { return Measurement{b.selection.centLow}; }},
    {"centralityHigh", [](const Bin &b) { return Measurement{b.selection.centHigh}; }}};

const Metric mcMetrics[] = {
    {"generated",     [](const Bin &b) { return Measurement{b.mc.generated, b.mc.generatedError}; }},
    {"reconstructed", [](const Bin &b) { return Measurement{b.mc.reconstructed, b.mc.reconstructedError}; }},
    {"efficiency",    [](const Bin &b) { return Measurement{b.mc.efficiency, b.mc.efficiencyError}; },
     "A #times #epsilon"}};

void EfficiencyMetadata(const TString &uuid)
{
  SaveText("MCFile", Canonical(input_signal_mc_file));
  SaveText("MCFileUUID", uuid);
  SaveText("GeneratedSource", pair_output + "/" + generated_list + "/" + generated_histogram);
  SaveText("ReconstructedSource",
           pair_output + "/" + signal_mc_list + "/" + signal_mc_histogram);
  SaveNumber("RapidityLow", yield_rapidity_min);
  SaveNumber("RapidityHigh", yield_rapidity_max);
  SaveText(
      "EfficiencyDefinition",
      "reconstructed in the fitted counting mass window / generated in selected pT, centrality and rapidity; weighted-binomial errors");
  SaveText(
      "SelectionCaveat",
      "A fourth reconstructed axis selects pair rapidity when present. For 3D reconstructed input, rapidity coverage follows the production selection. Bin-by-bin correction without unfolding.");
}

void WriteEfficiency(const TString &directory, const Spectra &spectra)
{
  TFile output(directory + "/efficiency.root", "RECREATE");
  Require(!output.IsZombie(), "Cannot create efficiency.root");
  EfficiencyMetadata(spectra.mcUUID);
  for (const auto &s : spectra.series) {
    Directory(output, s.name).cd();
    for (const auto &metric : selectionMetrics)
      WriteMetric(s, metric);
    for (const auto &metric : mcMetrics)
      WriteMetric(s, metric);
  }
  output.Close();
  Require(!output.TestBit(TFile::kWriteError), "Error writing efficiency.root");
}

void WriteCovariances(const Series &s, TH1 &events)
{
  const int n = s.bins.size();
  const double *edges = s.edges.data();
  TH2D br("BR_covariance_dNdy", "", n, edges, n, edges);
  TH2D eventCov("event_covariance_dNdy", "", n, edges, n, edges);
  br.SetDirectory(nullptr);
  eventCov.SetDirectory(nullptr);
  const double relativeBRVariance = std::pow(jpsi_dielectron_br_error / jpsi_dielectron_br, 2);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      const auto &a = s.bins[i], &b = s.bins[j];
      if (!a.validYield || !b.validYield)
        continue;
      br.SetBinContent(i + 1, j + 1, a.yield.value * b.yield.value * relativeBRVariance);
      const double low = std::max(a.selection.centLow, b.selection.centLow),
                   high = std::min(a.selection.centHigh, b.selection.centHigh);
      if (high > low) {
        const auto bins = histogram::AlignedBins(*events.GetXaxis(), low, high);
        double error = 0.;
        events.IntegralAndError(bins.first, bins.second, error);
        eventCov.SetBinContent(i + 1, j + 1,
                               a.yield.value * b.yield.value * error * error / (a.events.value * b.events.value));
      }
    }
  }
  br.Write();
  eventCov.Write();
}

Measurement YieldPerPt(const Bin &b, double error)
{
  const double width = b.selection.ptHigh - b.selection.ptLow;
  return {b.yield.value / width, error / width};
}

// Preserve the full raw-file reference when a directory name contains CSV delimiters.
TString CsvPath(TString path)
{
  if (!path.Contains(",") && !path.Contains("\"") && !path.Contains("\n") && !path.Contains("\r"))
    return path;
  path.ReplaceAll("\"", "\"\"");
  return "\"" + path + "\"";
}

void WriteYieldRows(const Series &s, std::ofstream &csv)
{
  for (const auto &b : s.bins) {
    const auto &r = b.selection;
    const auto perPt = s.versusPt ? YieldPerPt(b, b.yield.stat) : Measurement{NaN, NaN};
    csv << s.name << ',' << CsvPath(s.sourceFile) << ',' << s.sourceHistogram << ',' << r.ptLow << ','
        << r.ptHigh << ',' << r.centLow << ',' << r.centHigh << ',' << b.massLow << ','
        << b.massHigh << ',' << b.status << ',' << b.covarianceStatus << ',' << b.validFit << ','
        << b.validYield << ',' << b.raw.value << ',' << b.raw.error << ',' << b.mc.generated << ','
        << b.mc.generatedError << ',' << b.mc.reconstructed << ',' << b.mc.reconstructedError << ','
        << b.mc.efficiency << ',' << b.mc.efficiencyError << ',' << b.events.value << ',' << b.events.error
        << ',' << b.corrected.value << ',' << b.corrected.error << ',' << b.yield.value << ',' << b.yield.stat << ','
        << b.yield.br << ',' << b.yield.TotalError() << ','
        << perPt.value << ',' << perPt.error << '\n';
  }
}

void WriteSeries(const TString &directory, const Series &s, TFile &output, TH1 &events, std::ofstream &csv)
{
  Directory(output, s.name).cd();
  SaveText("RawCountsFile", s.sourceFile);
  SaveText("RawCountsHistogram", s.sourceHistogram);

  const Metric yieldMetrics[] = {
      {"rawCounts", [](const Bin &b) { return b.raw; }, "Raw J/#psi counts"},
      {"correctedCounts", [](const Bin &b) { return b.corrected; },
       "Efficiency-corrected J/#psi counts"},
      {"events", [](const Bin &b) { return b.events; }, "Selected events"},
      {"dNdy", [](const Bin &b) { return Measurement{b.yield.value, b.yield.stat}; }, "1/N_{ev} dN/dy"},
      {"dNdy_BR", [](const Bin &b) { return Measurement{b.yield.value, b.yield.br}; }},
      {"dNdy_stat_BR", [](const Bin &b) { return Measurement{b.yield.value, b.yield.TotalError()}; }},
      {"validFit", [](const Bin &b) { return Measurement{double(b.validFit)}; }},
      {"validYield", [](const Bin &b) { return Measurement{double(b.validYield)}; }},
      {"fitStatus", [](const Bin &b) { return Measurement{double(b.status)}; }},
      {"covarianceStatus", [](const Bin &b) { return Measurement{double(b.covarianceStatus)}; }}};
  for (const auto &metric : yieldMetrics)
    WriteMetric(s, metric, directory);
  for (const auto &metric : mcMetrics)
    WriteMetric(s, metric, directory);
  for (const auto &metric : selectionMetrics)
    WriteMetric(s, metric);

  if (s.versusPt) {
    const Metric ptMetrics[] = {
        {"d2NdydpT", [](const Bin &b) { return YieldPerPt(b, b.yield.stat); },
         "1/N_{ev} d^{2}N/(dy dp_{T}) [(GeV/c)^{-1}]"},
        {"d2NdydpT_BR", [](const Bin &b) { return YieldPerPt(b, b.yield.br); }},
        {"d2NdydpT_stat_BR", [](const Bin &b) { return YieldPerPt(b, b.yield.TotalError()); }}};
    for (const auto &metric : ptMetrics)
      WriteMetric(s, metric, directory);
  }
  WriteCovariances(s, events);
  WriteYieldRows(s, csv);
}

void WriteYieldMetadata(const TString &rawFile, const TString &efficiencyFile,
                        const TString &inputHistogram, const TString &mcUUID)
{
  const SignalExtraction::FitOptions settings;
  SaveText("RawCountsFile", rawFile);
  SaveText("DataFile", Canonical(input_data_file));
  SaveText("PairDataFile", Canonical(input_data_file));
  SaveText("EfficiencyFile", efficiencyFile);
  SaveText("EventSource", pair_output + "/" + event_list + "/" + event_histogram);
  SaveText("DataCategoryHistogram", inputHistogram);
  EfficiencyMetadata(mcUUID);
  SaveNumber("BR", jpsi_dielectron_br);
  SaveNumber("BRError", jpsi_dielectron_br_error);
  SaveNumber("CollisionEnergyTeV", collision_energy_TeV);
  TParameter<int>("PolynomialOrder", settings.polynomialOrder).Write();
  SaveText("ResidualBackgroundModel", SignalExtraction::ResidualBackgroundName(settings.polynomialOrder));
  SaveNumber("FitLow", settings.fitLow);
  SaveNumber("FitHigh", settings.fitHigh);
  SaveNumber("CountingLowRequested", settings.countLow);
  SaveNumber("CountingHighRequested", settings.countHigh);
  SaveText("CountsDefinition",
           "signalCounts: sum(SEPM-LS^R) minus fitted residual background in the counting window");
  SaveText("RawCountErrorModel", constants::use_raw_mc_template
                                     ? SignalExtraction::RawCountErrorModelFor(settings.polynomialOrder)
                                     : "CrystalBall_window_counting");
  SaveText("Normalization",
           "corrected=raw/(Aepsilon); dNdy=corrected/(Nev*DeltaY*BR); d2NdydpT=dNdy/DeltaPt");
  SaveText(
      "ErrorModel",
      "Statistical raw counts, weighted-binomial efficiency and event errors; BR separate and fully correlated. No complete systematics, unfolding, template-shape MC statistics or raw/event cross covariance.");
}

void WriteYields(const TString &directory, const Spectra &spectra, TH1 &events, const fs::path &target)
{
  TFile output(directory + "/yields.root", "RECREATE");
  Require(!output.IsZombie(), "Cannot create yields.root");
  WriteYieldMetadata((target / "signal/result.root").c_str(), (target / "efficiency.root").c_str(),
                     spectra.inputHistogram, spectra.mcUUID);

  std::ofstream csv((directory + "/yields.csv").Data());
  csv.exceptions(std::ios::failbit | std::ios::badbit);
  csv << std::setprecision(17)
      << "series,raw_file,raw_histogram,pt_low,pt_high,cent_low,cent_high,mass_low,mass_high,"
         "fit_status,covariance_status,valid_fit,valid_yield,raw,raw_error,generated,generated_error,"
         "reconstructed,reconstructed_error,efficiency,efficiency_error,events,events_error,"
         "corrected,corrected_error,dNdy,dNdy_stat_error,dNdy_BR_error,dNdy_stat_BR_error,"
         "d2NdydpT,d2NdydpT_stat_error\n";
  for (const auto &s : spectra.series)
    WriteSeries(directory, s, output, events, csv);
  csv.close();

  output.Close();
  Require(!output.TestBit(TFile::kWriteError), "Error writing yields.root");
}

// Collect new results separately so an interrupted fit leaves the previous analysis in place.
struct YieldOutput {
  fs::path target, staging;
  TString rawFile, signalFile, directory;

  explicit YieldOutput(const TString &folder)
  {
    target = fs::absolute(folder.Data()).lexically_normal();
    for (const auto *name : {"signal/result.root", "efficiency.root", "yields.root"}) {
      const auto out = Canonical((target / name).c_str());
      Require(out != Canonical(input_data_file) && out != Canonical(input_signal_mc_file),
              "Output would overwrite input " + out);
    }
    staging = target / (std::string(".yield-") + TUUID().AsString());
    Require(fs::create_directories(staging), "Cannot create " + TString(staging.c_str()));
    directory = staging.c_str();
    rawFile = (target / "signal/result.root").c_str();
    signalFile = directory + "/signal/result.root";
  }

  ~YieldOutput()
  {
    std::error_code ec;
    fs::remove_all(staging, ec);
  }

  void Publish(std::vector<SignalExtraction::FitSpectrum> &spectra, bool reuseFits) const
  {
    if (!reuseFits)
      Require(ReadFitWindows(signalFile, spectra), "Missing or invalid fitted counts in result.root");

    std::vector<fs::path> files;
    for (const auto &entry : fs::recursive_directory_iterator(staging))
      if (entry.is_regular_file())
        files.push_back(entry.path());
    for (const auto &file : files) {
      const auto dest = target / file.lexically_relative(staging);
      fs::create_directories(dest.parent_path());
      fs::rename(file, dest);
    }
  }
};
} // namespace yields
