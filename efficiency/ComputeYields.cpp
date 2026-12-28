// Yield calculation and ROOT/CSV output for runYield.C.
#include "ComputeYields.h"
#include "../common/RootIO.h"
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
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace yields
{
namespace fs = std::filesystem;

using namespace constants;
using FitResult = SignalExtraction::FitResult;
using FitSpectrum = SignalExtraction::FitSpectrum;
using FitOptions = SignalExtraction::FitOptions;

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
using rootio::Directory;

struct Selection {
  double ptLow, ptHigh, centLow, centHigh;
};
struct Bin {
  Selection selection{};
  double massLow = NaN, massHigh = NaN;
  int status = -1, covarianceStatus = -1;
  bool validFit = false, validYield = false;
  SignalExtraction::EfficiencyResult mc;
  std::vector<SignalExtraction::EfficiencyResult> ptEfficiencies;
  Measurement raw{NaN, NaN}, corrected{NaN, NaN}, events{0.};
  YieldValue yield{NaN, NaN, NaN};
};
struct Series {
  TString name, sourceFile, sourceHistogram;
  bool versusPt = true;
  std::vector<double> edges;
  std::vector<Bin> bins;
  std::vector<double> integrationEdges;
};
struct Spectra {
  std::vector<Series> series;
  TString inputHistogram, mcUUID;
};

bool ReadFitPart(TDirectory &part, const FitOptions &settings,
                 const FitResult &fit, double pl, double ph, double cl, double ch)
{
  auto matches = [&](const char *key, double expected) {
    auto *number = part.Get<TParameter<double>>(key);
    return number && Same(number->GetVal(), expected);
  };
  if (constants::use_raw_mc_template) {
    auto *covariance = part.Get<TParameter<double>>("window_residual_covariance");
    auto *variance = part.Get<TParameter<double>>("window_count_variance");
    if (!covariance || !variance || !std::isfinite(covariance->GetVal()) ||
        !std::isfinite(variance->GetVal()) || variance->GetVal() < 0.)
      return false;
  }
  auto *valid = part.Get<TParameter<int>>("valid_fit");
  auto *order = part.Get<TParameter<int>>("PolynomialOrder");
  return valid && valid->GetVal() == 1 && order && order->GetVal() == settings.polynomialOrder &&
         matches("pt_low", pl) && matches("pt_high", ph) && matches("cent_low", cl) && matches("cent_high", ch) &&
         matches("MassBinWidth", settings.massBinWidth) &&
         matches("RequestedFitLow", settings.fitLow) && matches("RequestedFitHigh", settings.fitHigh) &&
         matches("RequestedCountLow", settings.countLow) && matches("RequestedCountHigh", settings.countHigh) &&
         matches("mass_window_low", fit.low) && matches("mass_window_high", fit.high);
}

// Effective efficiency needs each signed pT count. A single whole-range fit is insufficient.
bool ReadPtCounts(TDirectory &bin, const FitOptions &settings, const std::vector<double> &edges,
                  double centLow, double centHigh, FitResult &fit)
{
  double sum = 0., error = 0.;
  for (size_t k = 1; k < edges.size(); ++k) {
    auto *part = bin.GetDirectory(Form("pt_bins/bin_%02zu", k));
    if (!part || !ReadFitPart(*part, settings, fit, edges[k - 1], edges[k], centLow, centHigh))
      return false;
    auto *summary = part->Get<TH1>("fitSummary");
    if (!summary) return false;
    const double raw = summary->GetBinContent(1), stat = summary->GetBinError(1);
    if (!std::isfinite(raw) || !std::isfinite(stat) || stat <= 0.) return false;

    fit.ptCounts.push_back({edges[k - 1], edges[k], raw, stat});
    sum += raw;
    error = std::hypot(error, stat);
  }
  return Same(sum, fit.value[0]) && Same(error, fit.error[0]);
}

bool ReadFitSeries(TDirectory &directory, FitSpectrum &s)
{
  auto *counts = directory.Get<TH1>("signalCounts");
  auto *valid = directory.Get<TH1>("validFit");
  auto *low = directory.Get<TH1>("massWindowLow");
  auto *high = directory.Get<TH1>("massWindowHigh");
  for (const auto *h : {counts, valid, low, high}) {
    if (!h || h->GetNbinsX() + 1 != int(s.edges.size())) return false;
    for (size_t i = 0; i < s.edges.size(); ++i)
      if (!Same(h->GetBinLowEdge(i + 1), s.edges[i])) return false;
  }

  const FitOptions settings;
  s.fits.clear();
  for (size_t i = 1; i < s.edges.size(); ++i) {
    auto *bin = directory.GetDirectory(Form("fits/bin_%02zu", i));
    if (!bin || valid->GetBinContent(i) != 1.) return false;

    FitResult fit;
    fit.low = low->GetBinContent(i);
    fit.high = high->GetBinContent(i);
    fit.value[0] = counts->GetBinContent(i);
    fit.error[0] = counts->GetBinError(i);
    if (!std::isfinite(fit.low) || !std::isfinite(fit.high) || fit.high <= fit.low ||
        !std::isfinite(fit.value[0]) || !std::isfinite(fit.error[0]) || fit.error[0] <= 0.)
      return false;

    const double start = s.edges[i - 1], end = s.edges[i];
    const bool matches = s.versusPt
        ? ReadFitPart(*bin, settings, fit, start, end, s.fixedLow, s.fixedHigh)
        : ReadPtCounts(*bin, settings, s.integrationEdges, start, end, fit);
    if (!matches) return false;
    fit.valid = true;
    s.fits.push_back(std::move(fit));
  }
  return true;
}

// Only the efficiency step may reuse saved fits. On a cache miss run all fits again.
bool ReadFitWindows(const TString &filename, std::vector<FitSpectrum> &spectra)
{
  if (gSystem->AccessPathName(filename)) return false;
  TDirectory::TContext context;
  TFile file(filename);
  if (file.IsZombie() || file.TestBit(TFile::kRecovered)) return false;

  const TString dataFile = Canonical(input_data_file);
  const TString mcFile = Canonical(input_signal_mc_file);
  for (auto &s : spectra) {
    auto *directory = file.GetDirectory("LS_RFactor/" + s.path);
    if (!directory) return false;
    auto *source = directory->Get<TNamed>("DataFile");
    auto *mc = directory->Get<TNamed>("MCFile");
    if (!source || Canonical(source->GetTitle()) != dataFile ||
        (use_raw_mc_template && (!mc || Canonical(mc->GetTitle()) != mcFile)))
      return false;
    if (!ReadFitSeries(*directory, s)) return false;
  }
  return true;
}

YieldValue PerEventYield(Measurement corrected, Measurement events, double ptWidth)
{
  const double norm = events.value * (yield_rapidity_max - yield_rapidity_min) * jpsi_dielectron_br * ptWidth;
  const double value = corrected.value / norm;
  return {value, std::hypot(corrected.error / norm, value * events.error / events.value),
          std::abs(value) * jpsi_dielectron_br_error / jpsi_dielectron_br};
}

Measurement CountEvents(TH1 &events, double centLow, double centHigh)
{
  const auto [first, last] = histogram::AlignedBins(*events.GetXaxis(), centLow, centHigh);
  double error = 0.;
  const double count = events.IntegralAndError(first, last, error);
  return {count, error};
}

Spectra CalculateEfficiency(SignalExtraction &Jpsi,
                            const std::vector<FitSpectrum> &spectra,
                            const SignalExtraction::HistogramInputPath &generated,
                            const TString &rawFile)
{
  Spectra result;
  result.mcUUID = Jpsi.RawMCFileUUID();
  for (const auto &s : spectra) {
    Series series{s.path, rawFile, "LS_RFactor/" + s.path + "/signalCounts", s.versusPt, s.edges, {},
                  s.integrationEdges};
    Require(s.fits.size() + 1 == s.edges.size(), "Missing fitted bins in " + s.path);
    series.bins.reserve(s.fits.size());
    const size_t slices = s.integrationEdges.empty() ? 0 : s.integrationEdges.size() - 1;
    for (size_t i = 0; i < s.fits.size(); ++i) {
      const auto &fit = s.fits[i];
      Require(fit.valid && fit.ptCounts.size() == slices,
              TString::Format("Invalid or missing fits in %s bin %zu", s.path.Data(), i + 1));

      auto &bin = series.bins.emplace_back();
      bin.selection = s.versusPt ? Selection{s.edges[i], s.edges[i + 1], s.fixedLow, s.fixedHigh}
                                 : Selection{s.fixedLow, s.fixedHigh, s.edges[i], s.edges[i + 1]};
      bin.massLow = fit.low;
      bin.massHigh = fit.high;
      bin.raw = {fit.value[0], fit.error[0]};
      bin.validFit = fit.valid;
      bin.status = fit.status;
      bin.covarianceStatus = fit.covarianceStatus;

      const auto &r = bin.selection;
      auto corrected = Jpsi.CalculateCorrectedCounts(fit, r.ptLow, r.ptHigh, r.centLow, r.centHigh, generated);
      bin.corrected = {corrected.value, corrected.error};
      bin.mc = corrected.mc;
      bin.ptEfficiencies = std::move(corrected.ptEfficiencies);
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
      bin.events = CountEvents(events, r.centLow, r.centHigh);
      const auto error = TString::Format("Invalid yield in %s at pT %g, cent %g",
                                         series.name.Data(), r.ptLow, r.centLow);
      Require(bin.events.value > 0. && std::isfinite(bin.raw.value) &&
              std::isfinite(bin.raw.error) && bin.raw.error >= 0., error);
      bin.yield = PerEventYield(bin.corrected, bin.events);
      Require(std::isfinite(bin.yield.value) && std::isfinite(bin.yield.stat), error);
      bin.validYield = true;
    }
  }
}

struct Metric {
  const char *name;
  Measurement (*read)(const Bin &);
  const char *plotTitle = nullptr;
};
void SetPlotRange(TH1D &h, TCanvas &canvas, bool allowLog)
{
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
  const bool logarithmic = allowLog && positive;
  canvas.SetLogy(logarithmic);
  h.SetMinimum(logarithmic ? .5 * minimum : 1.15 * linearMinimum);
  h.SetMaximum(maximum > 0. ? maximum * (logarithmic ? 2. : 1.25) : 1.);
}

void PlotMetric(TH1D &h, const Series &s, const Metric &metric, const TString &out)
{
  h.GetYaxis()->SetTitle(metric.plotTitle);
  const TString name = metric.name;
  const TString folder = out + "/" + s.name;
  gSystem->mkdir(folder, kTRUE);
  TCanvas canvas("yield_" + name, name, 900, 650);
  canvas.SetLeftMargin(.17);
  canvas.SetRightMargin(.04);
  canvas.SetBottomMargin(.13);
  canvas.SetTopMargin(.14);
  SetPlotRange(h, canvas, s.versusPt && (name == "dNdy" || name == "d2NdydpT"));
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
  if (metric.plotTitle && !out.IsNull()) PlotMetric(h, s, metric, out);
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
  SaveText("CentralityPtCorrection", CentralityPtCorrection());
  SaveText("MCFile", Canonical(input_signal_mc_file));
  SaveText("MCFileUUID", uuid);
  SaveText("GeneratedSource", pair_output + "/" + generated_list + "/" + generated_histogram);
  SaveText("ReconstructedSource",
           pair_output + "/" + signal_mc_list + "/" + signal_mc_histogram);
  SaveNumber("RapidityLow", yield_rapidity_min);
  SaveNumber("RapidityHigh", yield_rapidity_max);
  SaveText(
      "EfficiencyDefinition",
      "pT: e_i = reconstructed in mass window / generated. Centrality: effective efficiency = sum(raw_i) / sum(raw_i/e_i), correlated with raw. MC counts are sums over pT.");
  SaveText(
      "SelectionCaveat",
      "A fourth reconstructed axis selects pair rapidity when present. For 3D reconstructed input, rapidity coverage follows the production selection. Bin-by-bin correction without unfolding.");
}

void WriteMC(const Series &s, const TString &plots = "")
{
  for (const auto &metric : mcMetrics)
    WriteMetric(s, metric, plots);
  if (s.integrationEdges.empty()) return;

  // Preserve the actual MC inputs used to form each centrality point.
  TH2D efficiency("ptEfficiency", ";p_{T} (GeV/c);Centrality (%);A #times #epsilon",
                  s.integrationEdges.size() - 1, s.integrationEdges.data(), s.edges.size() - 1, s.edges.data());
  efficiency.SetDirectory(nullptr);
  TH2D generated(efficiency), reconstructed(efficiency);
  generated.SetName("ptGenerated");
  generated.GetZaxis()->SetTitle("Generated");
  reconstructed.SetName("ptReconstructed");
  reconstructed.GetZaxis()->SetTitle("Reconstructed");
  for (size_t i = 0; i < s.bins.size(); ++i) {
    const auto &slices = s.bins[i].ptEfficiencies;
    Require(slices.size() + 1 == s.integrationEdges.size(), "Incomplete pT correction in " + s.name);
    for (size_t k = 0; k < slices.size(); ++k) {
      const auto &mc = slices[k];
      efficiency.SetBinContent(k + 1, i + 1, mc.efficiency);
      efficiency.SetBinError(k + 1, i + 1, mc.efficiencyError);
      generated.SetBinContent(k + 1, i + 1, mc.generated);
      generated.SetBinError(k + 1, i + 1, mc.generatedError);
      reconstructed.SetBinContent(k + 1, i + 1, mc.reconstructed);
      reconstructed.SetBinError(k + 1, i + 1, mc.reconstructedError);
    }
  }
  efficiency.Write();
  generated.Write();
  reconstructed.Write();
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
    WriteMC(s);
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
      br.SetBinContent(i + 1, j + 1, a.yield.value * b.yield.value * relativeBRVariance);
      const double low = std::max(a.selection.centLow, b.selection.centLow),
                   high = std::min(a.selection.centHigh, b.selection.centHigh);
      if (high > low) {
        const double error = CountEvents(events, low, high).error;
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
  WriteMC(s, directory);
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
  const FitOptions settings;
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
           "corrected=sum_i(raw_i/efficiency_i) over pT, adding independent raw and MC variances; dNdy=corrected/(Nev*DeltaY*BR); d2NdydpT=dNdy/DeltaPt");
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
    const TString data = Canonical(input_data_file), mc = Canonical(input_signal_mc_file);
    for (const auto *name : {"signal/result.root", "efficiency.root", "yields.root"}) {
      const auto out = Canonical((target / name).c_str());
      Require(out != data && out != mc, "Output would overwrite input " + out);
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

  void Publish(std::vector<FitSpectrum> &spectra, bool reuseFits) const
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

TString ReadPairHistograms(SignalExtraction &Jpsi)
{
  using namespace constants;
  Jpsi.setInputData(input_data_file);
  Jpsi.SetPairInputPaths(SignalExtraction::PairInputPaths::ForCut(pair_cut));
  return Jpsi.LikeSignHistogramName(); // Load all six channels and prepare the R-corrected background.
}

SignalExtraction::HistogramInputPath ReadMCHistograms(SignalExtraction &Jpsi)
{
  using namespace constants;
  Jpsi.SetInputMC(input_signal_mc_file);
  Jpsi.SetMCInputPath(pair_output, signal_mc_list, signal_mc_histogram);
  return {pair_output, generated_list, generated_histogram};
}

// The signal file must be closed before YieldOutput validates and publishes it.
void RunSteps(const TString &step, const YieldOutput &output,
              std::vector<SignalExtraction::FitSpectrum> &spectra, bool reuseFits)
{
  SignalExtraction Jpsi(reuseFits ? TString("") : output.signalFile);
  const auto generated = ReadMCHistograms(Jpsi);
  TString pairHistogram;
  if (!reuseFits) {
    pairHistogram = ReadPairHistograms(Jpsi);
    Jpsi.FitLikeSignSpectra(spectra, output.directory + "/signal");
  }
  if (step == "signal") return;

  // Correct each pT interval in its fitted counting window before summing.
  auto results = CalculateEfficiency(Jpsi, spectra, generated, output.rawFile);
  WriteEfficiency(output.directory, results);
  if (step == "efficiency") return;

  results.inputHistogram = pairHistogram;
  auto events = Jpsi.ReadEventHistogram();
  CalculateYields(results, *events);
  WriteYields(output.directory, results, *events, output.target);
}

void Run(bool matched, const TString &step, const TString &outputDirectory)
{
  if (step != "yield" && step != "signal" && step != "efficiency")
    throw std::invalid_argument("Choose yield, signal or efficiency");

  const TString mode = matched ? "matched" : "current";
  YieldOutput output(outputDirectory + "/yields/" + mode);
  auto spectra = SignalExtraction::FitBinning(matched);
  const bool reuseFits = step == "efficiency" && ReadFitWindows(output.rawFile, spectra);

  RunSteps(step, output, spectra, reuseFits);
  output.Publish(spectra, reuseFits);
  std::cout << "Saved " << step << " results in " << output.target << std::endl;
}
} // namespace yields
