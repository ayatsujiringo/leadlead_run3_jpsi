// Both modes use the same nominal ROOT histograms and the same seven-source calculation.
#include "Combination.h"
#include "../common/RootIO.h"

#include <TFile.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TUUID.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>

namespace systematics
{
namespace fs = std::filesystem;

// Variations have equal weight, including small pulls. Subtract the average
// variance difference once, after summing all squared shifts for this cut.
TrackRMS CalculateBarlow(const TH1D &nominal, const std::vector<TH1D *> &variations, int bin)
{
  const long double y0 = nominal.GetBinContent(bin), s0 = nominal.GetBinError(bin);
  if (!(y0 > 0.) || variations.empty())
    throw std::runtime_error("Missing tracking reference or variations");

  TrackRMS result{};
  long double sumShift2 = 0., sumNoise2 = 0.;
  for (const auto *variation : variations) {
    const long double delta = variation->GetBinContent(bin) - y0;
    const long double stat = variation->GetBinError(bin);
    const long double sigma = std::sqrt(std::abs(stat - s0) * (stat + s0));
    const long double shiftPct = 100 * delta / y0;
    const long double noisePct = 100 * sigma / y0;
    const double pull =
        sigma > 0. ? double(delta / sigma) : std::numeric_limits<double>::quiet_NaN();
    result.variations.push_back({double(shiftPct), double(noisePct), pull});
    sumShift2 += shiftPct * shiftPct;
    sumNoise2 += noisePct * noisePct;
  }
  if (!std::isfinite(sumShift2 + sumNoise2))
    throw std::runtime_error("Invalid tracking yield or uncertainty");
  const long double n = variations.size();
  result.observedPct = std::sqrt(sumShift2 / n);
  result.statisticalPct = std::sqrt(sumNoise2 / n);
  result.correctedPct = std::sqrt(std::max(0.L, (sumShift2 - sumNoise2) / n));
  return result;
}

namespace
{
using rootio::Get;

void CheckSame(double a, double b, const TString &label)
{
  const double tolerance = std::max(1.e-14, 1.e-8 * std::max(std::abs(a), std::abs(b)));
  if (!std::isfinite(a) || !std::isfinite(b) || std::abs(a - b) > tolerance)
    throw std::runtime_error(Form("%s: %.17g differs from %.17g", label.Data(), a, b));
}

void CheckInput(TFile &file, bool integrated)
{
  if (file.IsZombie() || file.TestBit(TFile::kRecovered))
    throw std::runtime_error(std::string("Missing or damaged ROOT file: ") + file.GetName());
  if (!integrated)
    return;
  auto *method = file.Get<TNamed>("CentralityPtCorrection");
  if (!method || constants::CentralityPtCorrection() != method->GetTitle())
    throw std::runtime_error(std::string("Incompatible pT integration in ") + file.GetName() +
                             ". Run make current");
}

TDirectory &ScanGroup(TFile &file, const TString &group, bool integrated)
{
  CheckInput(file, integrated);
  auto &dir = Get<TDirectory>(file, group);
  if (Get<TParameter<int>>(dir, "ScanComplete").GetVal() != 1)
    throw std::runtime_error(std::string("Incomplete scan in ") + file.GetName());
  return dir;
}

// Every scan stores a pT histogram, including one-bin integrated projections.
TH1D &ScanHistogram(TDirectory &group, const TString &path, const std::vector<double> &edges)
{
  auto &h = Get<TH1D>(group, path);
  if (h.GetNbinsX() + 1 != static_cast<int>(edges.size()))
    throw std::runtime_error("Wrong number of bins at " + std::string(path.Data()));
  for (size_t i = 0; i < edges.size(); ++i)
    CheckSame(h.GetBinLowEdge(i + 1), edges[i], path);
  return h;
}

TH1D &RelativeRMS(TDirectory &group, const SignalExtraction::FitSpectrum &s)
{
  auto &h = ScanHistogram(group, "yield_systematics/" + s.path + "/relativeRMS", s.edges);
  for (int i = 1; i <= h.GetNbinsX(); ++i) {
    const double rms = h.GetBinContent(i);
    if (!std::isfinite(rms) || rms < 0.)
      throw std::runtime_error(
          Form("Invalid RMS in %s/%s bin %d", group.GetPath(), s.path.Data(), i));
  }
  return h;
}

// The independent nominal production stores centrality as a nine-bin axis.
// Match both physical intervals, not a row number or the order of ROOT keys.
Spectrum ReadNominal(TFile &file, const SignalExtraction::FitSpectrum &s)
{
  Spectrum spectrum{s, {}};
  const bool integrated = spectrum.IsCentrality();
  const TString path =
      integrated ? TString::Format("centrality/pt_%g_%g", s.edges.front(), s.edges.back()) : s.path;
  auto &dir = Get<TDirectory>(file, path);
  const TString quantity = integrated ? "dNdy" : "d2NdydpT";
  auto &yield = Get<TH1D>(dir, quantity);
  auto &br = Get<TH1D>(dir, quantity + "_BR");
  auto &valid = Get<TH1D>(dir, "validYield");
  auto &ptLow = Get<TH1D>(dir, "ptLow");
  auto &ptHigh = Get<TH1D>(dir, "ptHigh");
  auto &centLow = Get<TH1D>(dir, "centralityLow");
  auto &centHigh = Get<TH1D>(dir, "centralityHigh");
  for (auto *h : {&br, &valid, &ptLow, &ptHigh, &centLow, &centHigh})
    if (TH1::CheckConsistency(&yield, h) != TH1::kFullyConsistent)
      throw std::runtime_error("Inconsistent nominal axes in " + std::string(path.Data()));

  for (size_t k = 1; k < s.edges.size(); ++k) {
    const double pl = s.edges[k - 1], ph = s.edges[k];
    const double low = integrated ? s.fixedLow : pl;
    const double high = integrated ? s.fixedHigh : ph;
    const int i = yield.FindFixBin((low + high) / 2.);
    if (i < 1 || i > yield.GetNbinsX() || valid.GetBinContent(i) != 1.)
      throw std::runtime_error("Invalid nominal yield at " + std::string(path.Data()));
    CheckSame(yield.GetBinLowEdge(i), low, path);
    CheckSame(yield.GetBinLowEdge(i + 1), high, path);
    CheckSame(br.GetBinContent(i), yield.GetBinContent(i), path);
    CheckSame(ptLow.GetBinContent(i), pl, path);
    CheckSame(ptHigh.GetBinContent(i), ph, path);
    CheckSame(centLow.GetBinContent(i), s.fixedLow, path);
    CheckSame(centHigh.GetBinContent(i), s.fixedHigh, path);
    spectrum.bins.push_back(
        {pl, ph, yield.GetBinContent(i), yield.GetBinError(i), br.GetBinError(i)});
  }
  return spectrum;
}

void ReadSignal(TDirectory &group, Spectrum &spectrum, size_t source)
{
  const auto &s = spectrum.selection;
  auto &nominal = ScanHistogram(group, "nominal/" + s.path + "/yield", s.edges);
  auto &rms = RelativeRMS(group, s);
  auto &absolute = ScanHistogram(group, "yield_systematics/" + s.path + "/absoluteRMS", s.edges);
  for (size_t i = 0; i < spectrum.bins.size(); ++i) {
    auto &bin = spectrum.bins[i];
    const double width = spectrum.IsCentrality() ? bin.ptHigh - bin.ptLow : 1.;
    CheckSame(nominal.GetBinContent(i + 1) * width, bin.yield, s.path + " nominal yield");
    CheckSame(nominal.GetBinError(i + 1) * width, bin.stat, s.path + " nominal stat");
    auto &density = bin.density;
    if (source == 0) {
      density.value = nominal.GetBinContent(i + 1);
      density.stat = nominal.GetBinError(i + 1);
    }
    density.errors[source] = absolute.GetBinContent(i + 1);
    bin.signalSources[source] = rms.GetBinContent(i + 1);
    CheckSame(density.errors[source], std::abs(density.value) * bin.signalSources[source],
              s.path + " RMS");
  }
}

TH1D &ReadCut(TDirectory &group, const SignalExtraction::FitSpectrum &s, const TString &name,
              const TString &tag)
{
  if (tag != Get<TNamed>(group, name + "/CutTag").GetTitle())
    throw std::runtime_error("Unexpected cut tag at " + std::string(group.GetPath()) + "/" +
                             name.Data());
  const TString path = name + "/" + s.path;
  const TString fit = path + "/fits/bin_01/";
  CheckSame(Get<TParameter<double>>(group, fit + "cent_low").GetVal(), s.fixedLow, path);
  CheckSame(Get<TParameter<double>>(group, fit + "cent_high").GetVal(), s.fixedHigh, path);
  return ScanHistogram(group, path + "/yield", s.edges);
}

void ReadTracking(TDirectory &group, Spectrum &spectrum, size_t source, const TrackStudy &cut,
                  bool applyBarlow)
{
  const auto &s = spectrum.selection;
  auto &nominal = ReadCut(group, s, "nominal", cut.nominal);
  std::vector<TH1D *> variations;
  for (size_t v = 0; v < cut.variations.size(); ++v)
    variations.push_back(&ReadCut(group, s, Form("variation_%02zu", v + 1), cut.variations[v]));

  auto &rms = RelativeRMS(group, s);
  for (size_t i = 0; i < spectrum.bins.size(); ++i) {
    auto &track = spectrum.bins[i].tracks[source];
    if (!applyBarlow) {
      track.observedPct = 100. * rms.GetBinContent(i + 1);
      continue;
    }
    track = CalculateBarlow(nominal, variations, i + 1);
    CheckSame(track.observedPct / 100., rms.GetBinContent(i + 1),
              cut.name + "/" + s.path + " observed RMS");
  }
}

void CombineErrors(Bin &bin, bool applyBarlow)
{
  const auto &s = bin.signalSources;
  bin.signal = std::hypot(s[0], s[1], s[2]);
  double tracking2 = 0.;
  for (const auto &track : bin.tracks) {
    const double fraction = track.Fraction(applyBarlow);
    tracking2 += fraction * fraction;
  }
  bin.tracking = std::sqrt(tracking2);
  bin.total = std::hypot(bin.signal, bin.tracking);
  if (!std::isfinite(bin.total) || !std::isfinite(bin.br) || bin.yield < 0.)
    throw std::runtime_error("Invalid yield or combined uncertainty");
}

Results ReadResults(bool matched, const fs::path &nominalPath, const fs::path &scans,
                    const TrackStudies &cuts, bool applyBarlow)
{
  TFile nominal(nominalPath.c_str(), "READ");
  CheckInput(nominal, !matched);
  Results results;
  std::set<TString> paths;
  for (const auto &s : SignalExtraction::FitBinning(matched, true)) {
    if (!paths.insert(s.path).second)
      throw std::runtime_error("Duplicate spectrum " + std::string(s.path.Data()));
    results.push_back(ReadNominal(nominal, s));
  }
  if (results.empty())
    throw std::runtime_error("No spectra selected for combination");

  for (size_t i = 0; i < signalStudies.size(); ++i) {
    const auto &study = signalStudies[i];
    TFile input((scans / (std::string(study.name.Data()) + ".root")).c_str(), "READ");
    auto &group = ScanGroup(input, study.group, !matched);
    for (auto &s : results)
      ReadSignal(group, s, i);
  }
  for (size_t i = 0; i < cuts.size(); ++i) {
    const auto &cut = cuts[i];
    TFile input((scans / (std::string(cut.name.Data()) + ".root")).c_str(), "READ");
    auto &group = ScanGroup(input, "track_sys/" + cut.name, !matched);
    if (group.GetDirectory(Form("variation_%02zu", cut.variations.size() + 1)))
      throw std::runtime_error("Variation list changed. Rerun " + std::string(cut.name.Data()));
    for (auto &s : results)
      ReadTracking(group, s, i, cut, applyBarlow);
  }
  for (auto &s : results)
    for (auto &bin : s.bins)
      CombineErrors(bin, applyBarlow);
  return results;
}

void WriteTable(const Results &results, const fs::path &path, const TrackStudies &cuts, bool applyBarlow)
{
  std::ofstream csv(path);
  csv.exceptions(std::ios::failbit | std::ios::badbit);
  csv << "axis,cent_low,cent_high,pt_low,pt_high,yield,stat,br";
  for (const auto &signal : signalStudies)
    csv << ',' << signal.group;
  for (const auto &cut : cuts)
    csv << ',' << cut.name;
  csv << ",signal,tracking,total\n" << std::setprecision(17);
  for (const auto &s : results) {
    const char *axis = s.IsCentrality() ? "centrality" : "pT";
    for (const auto &bin : s.bins) {
      csv << axis << ',' << s.selection.fixedLow << ',' << s.selection.fixedHigh << ',' << bin.ptLow
          << ',' << bin.ptHigh << ',' << bin.yield << ',' << bin.stat << ',' << bin.br;
      for (double rms : bin.signalSources)
        csv << ',' << rms;
      for (const auto &track : bin.tracks)
        csv << ',' << track.Fraction(applyBarlow);
      csv << ',' << bin.signal << ',' << bin.tracking << ',' << bin.total << '\n';
    }
  }
  csv.close();
}
} // namespace

void CheckScan(const fs::path &path, const TString &groupName, const Binning &binning)
{
  TFile input(path.c_str(), "READ");
  const bool integrated = std::any_of(binning.begin(), binning.end(),
                                      [](const auto &s) { return !s.integrationEdges.empty(); });
  auto &group = ScanGroup(input, groupName, integrated);
  for (const auto &s : binning)
    RelativeRMS(group, s);
}

void CombineSystematics(bool matched, const fs::path &output, const TrackStudies &cuts, bool applyBarlow)
{
  TDirectory::TContext context;
  const std::string mode = matched ? "matched" : "current";
  const auto scans = output / "systematics" / mode;
  const auto results = ReadResults(matched, output / "yields" / mode / "yields.root", scans, cuts, applyBarlow);
  const auto table = scans.parent_path() / (mode + (applyBarlow ? "_bins.csv" : "_bins_uncorrected.csv"));
  const auto stage = scans / TUUID().AsString();
  fs::create_directory(stage);
  try {
    if (!matched && applyBarlow)
      WriteCurrentQA(results, stage, cuts);
    WriteTable(results, stage / table.filename(), cuts, applyBarlow);
    for (const auto &file : fs::directory_iterator(stage)) {
      if (file.path().filename() != table.filename())
        fs::rename(file.path(), scans / file.path().filename());
    }
    fs::rename(stage / table.filename(), table);
    fs::remove(stage);
  } catch (...) {
    std::error_code ignored;
    fs::remove_all(stage, ignored);
    throw;
  }
  std::cout << "Saved " << table << std::endl;
}
} // namespace systematics
