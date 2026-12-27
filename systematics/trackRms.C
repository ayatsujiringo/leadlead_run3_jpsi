// Compute the statistically corrected track and PID RMS for the current projections.
#include <TCanvas.h>
#include <TColor.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TKey.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TPad.h>
#include <TParameter.h>
#include <TString.h>
#include <TUUID.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace track_rms {
struct InputBin {
  double low, high, nominal, statNominal;
  std::vector<double> varied, statVaried;
};

struct Scan {
  std::vector<std::string> names, labels;
  std::vector<InputBin> pt, centrality;
  double centLow, centHigh, ptLow, ptHigh;
};

template <typename T>
T &ReadObject(TDirectory &parent, const std::string &path)
{
  auto *obj = parent.Get<T>(path.c_str());
  if (!obj) throw std::runtime_error(std::string(parent.GetPath()) + "/" + path + " missing or wrong type");
  return *obj;
}

std::vector<std::string> Directories(TDirectory &parent, const std::string &prefix = "")
{
  std::vector<std::string> names;
  TIter next(parent.GetListOfKeys());
  while (auto *key = static_cast<TKey *>(next())) {
    const std::string type = key->GetClassName(), name = key->GetName();
    if ((type == "TDirectoryFile" || type == "TDirectory") && name.compare(0, prefix.size(), prefix) == 0)
      names.push_back(name);
  }
  std::sort(names.begin(), names.end());
  names.erase(std::unique(names.begin(), names.end()), names.end());
  return names;
}

Scan ReadScan(const std::filesystem::path &inputPath, const std::string &cut)
{
  TDirectory::TContext context;
  TFile input(inputPath.c_str(), "READ");
  if (input.IsZombie()) throw std::runtime_error("Cannot open " + inputPath.string());
  auto &source = ReadObject<TDirectory>(input, "track_sys/" + cut);
  if (ReadObject<TParameter<int>>(source, "ScanComplete").GetVal() != 1)
    throw std::runtime_error("Incomplete scan for " + cut);
  Scan scan{};
  scan.names = Directories(source, "variation_");
  if (scan.names.empty()) throw std::runtime_error("No variations for " + cut);
  const auto spectra = Directories(ReadObject<TDirectory>(source, "nominal/pT"));
  for (const auto &v : scan.names) {
    if (Directories(ReadObject<TDirectory>(source, v + "/pT")) != spectra)
      throw std::runtime_error("Inconsistent projection selections for " + cut + "/" + v);
    scan.labels.emplace_back(ReadObject<TNamed>(source, v + "/CutTag").GetTitle());
  }

  for (const auto &spectrum : spectra) {
    const std::string path = "/pT/" + spectrum;
    auto &nominal = ReadObject<TH1D>(source, "nominal" + path + "/yield");
    const std::string fit = path + "/fits/bin_01/";
    const double centLow = ReadObject<TParameter<double>>(source, "nominal" + fit + "cent_low").GetVal();
    const double centHigh = ReadObject<TParameter<double>>(source, "nominal" + fit + "cent_high").GetVal();
    if (!(centLow < centHigh)) throw std::runtime_error("Invalid centrality interval for " + cut + path);

    std::vector<TH1D *> variations;
    for (const auto &v : scan.names) {
      auto &h = ReadObject<TH1D>(source, v + path + "/yield");
      if (TH1::CheckConsistency(&nominal, &h) != TH1::kFullyConsistent ||
          centLow != ReadObject<TParameter<double>>(source, v + fit + "cent_low").GetVal() ||
          centHigh != ReadObject<TParameter<double>>(source, v + fit + "cent_high").GetVal())
        throw std::runtime_error("Different yield bins for " + cut + "/" + v + path);
      variations.push_back(&h);
    }

    const auto *axis = nominal.GetXaxis();
    const bool versusPt = nominal.GetNbinsX() > 1;
    if (versusPt) {
      if (!scan.pt.empty()) throw std::runtime_error("Multiple inclusive pT projections for " + cut);
      scan.centLow = centLow;
      scan.centHigh = centHigh;
    } else {
      if (!scan.centrality.empty() && (scan.ptLow != axis->GetXmin() || scan.ptHigh != axis->GetXmax()))
        throw std::runtime_error("Different integrated pT selections for " + cut + path);
      scan.ptLow = axis->GetXmin();
      scan.ptHigh = axis->GetXmax();
    }

    for (int i = 1; i <= nominal.GetNbinsX(); ++i) {
      InputBin bin{versusPt ? axis->GetBinLowEdge(i) : centLow,
                   versusPt ? axis->GetBinUpEdge(i) : centHigh,
                   nominal.GetBinContent(i), nominal.GetBinError(i), {}, {}};
      for (const auto *h : variations) {
        bin.varied.push_back(h->GetBinContent(i));
        bin.statVaried.push_back(h->GetBinError(i));
      }
      (versusPt ? scan.pt : scan.centrality).push_back(std::move(bin));
    }
  }
  if (scan.pt.empty() || scan.centrality.empty()) throw std::runtime_error("Missing projections for " + cut);
  std::sort(scan.centrality.begin(), scan.centrality.end(),
            [](const InputBin &a, const InputBin &b) { return a.low < b.low; });
  for (std::size_t i = 1; i < scan.centrality.size(); ++i)
    if (scan.centrality[i - 1].high != scan.centrality[i].low)
      throw std::runtime_error("Non-contiguous centrality bins for " + cut);
  if (scan.centLow != scan.centrality.front().low || scan.centHigh != scan.centrality.back().high ||
      scan.ptLow != scan.pt.front().low || scan.ptHigh != scan.pt.back().high)
    throw std::runtime_error("Integrated selections differ from differential coverage for " + cut);
  return scan;
}
} // namespace track_rms

namespace track_rms_plot {
using track_rms::ReadObject;

void DrawPanel(TVirtualPad &pad, TDirectory &source, const std::string &cut, const std::string &axis)
{
  auto &data = ReadObject<TDirectory>(source, axis);
  const std::array<const TH1D *, 3> series{
      &ReadObject<TH1D>(data, "rms_observed"),
      &ReadObject<TH1D>(data, "rms_statistical"),
      &ReadObject<TH1D>(data, "rms_excess")};
  const std::array<const char *, 3> labels{"Observed RMS", "Statistical RMS", "Corrected RMS"};
  const std::array<int, 3> colors{kRed + 1, kBlue + 1, kBlack};
  const std::array<int, 3> markers{24, 25, 20};

  pad.cd();
  pad.SetFillColor(kWhite);
  pad.SetFrameFillColor(kWhite);
  pad.SetTicks(1, 1);
  pad.SetLeftMargin(.16);
  pad.SetRightMargin(.04);
  pad.SetBottomMargin(.14);
  pad.SetTopMargin(.09);
  const auto *x = series.front()->GetXaxis();
  double high = 0.;
  for (const auto *h : series) high = std::max(high, h->GetMaximum());
  if (high <= 0.) high = 1.;
  auto *frame = pad.DrawFrame(x->GetXmin(), -.035 * high, x->GetXmax(), 1.345 * high);
  const std::string name = cut == "TPCkaisquare" ? "TPC #chi^{2}" : cut == "TPCncls" ? "TPC clusters" : cut;
  const std::string slice = ReadObject<TNamed>(data, "IntegratedSelection").GetTitle();
  frame->SetTitle((name + " (" + slice + ")").c_str());
  frame->GetXaxis()->SetTitle(axis == "pt" ? "p_{T} (GeV/c)" : "Centrality (%)");
  frame->GetYaxis()->SetTitle("Relative RMS (%)");
  for (auto *ax : {frame->GetXaxis(), frame->GetYaxis()}) {
    ax->SetTitleFont(42);
    ax->SetLabelFont(42);
    ax->SetTitleSize(.045);
    ax->SetLabelSize(.038);
  }
  frame->GetXaxis()->SetNdivisions(axis == "pt" ? 510 : 509);
  frame->GetXaxis()->SetTitleOffset(1.15);
  frame->GetYaxis()->SetTitleOffset(1.55);
  TLegend legend(.57, .76, .947, .89);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  legend.SetTextFont(42);
  legend.SetTextSize(.032);
  legend.SetMargin(.18);
  for (std::size_t i = 0; i < series.size(); ++i) {
    const auto *h = series[i];
    TGraphErrors points;
    points.SetName((std::string(h->GetName()) + "_" + std::to_string(i)).c_str());
    const int color = colors[i];
    points.SetLineColor(color);
    points.SetMarkerColor(color);
    points.SetMarkerStyle(markers[i]);
    points.SetMarkerSize(.67);
    for (int b = 1; b <= h->GetNbinsX(); ++b) {
      const double y = h->GetBinContent(b);
      if (!std::isfinite(y)) continue;
      const int n = points.GetN();
      points.SetPoint(n, h->GetBinCenter(b), y);
      points.SetPointError(n, h->GetBinWidth(b) / 2., 0.);
    }
    auto *drawn = points.DrawClone("PZ SAME");
    legend.AddEntry(drawn, labels[i], "lp");
  }
  legend.DrawClone();
  pad.RedrawAxis();
}

void DrawCut(TDirectory &source, const std::string &cut, const std::filesystem::path &folder)
{
  TCanvas canvas((cut + "_projections").c_str(), "", 1300, 580);
  canvas.Divide(2, 1, .006, .006);
  DrawPanel(*canvas.cd(1), source, cut, "pt");
  DrawPanel(*canvas.cd(2), source, cut, "centrality");
  canvas.Update();
  const auto pdf = folder / (cut + ".pdf");
  canvas.Print(pdf.c_str());
  if (!std::filesystem::is_regular_file(pdf) || std::filesystem::file_size(pdf) == 0)
    throw std::runtime_error("Missing plot: " + pdf.string());
  if (source.WriteTObject(&canvas, "canvas_rms", "Overwrite") <= 0)
    throw std::runtime_error("Cannot save RMS canvas for " + cut);
}
} // namespace track_rms_plot

namespace track_rms {
namespace fs = std::filesystem;

struct TableRow {
  double low, high;
  std::vector<double> excess;
};

void Save(TDirectory &dir, const TObject &object)
{
  if (dir.WriteTObject(&object) <= 0)
    throw std::runtime_error(std::string("Cannot write ") + dir.GetPath() + "/" + object.GetName());
}

TDirectory &MakeDirectory(TDirectory &parent, const std::string &name)
{
  auto *dir = parent.mkdir(name.c_str());
  if (!dir) throw std::runtime_error(std::string("Cannot create ") + parent.GetPath() + "/" + name);
  return *dir;
}

void Calculate(const Scan &scan, const std::string &cut, bool versusPt, TDirectory &cutDir,
               std::vector<TableRow> &table)
{
  const auto &bins = versusPt ? scan.pt : scan.centrality;
  const std::string axis = versusPt ? "pt" : "centrality";
  auto &out = MakeDirectory(cutDir, axis);
  TDirectory::TContext context(nullptr);
  std::vector<double> edges{bins.front().low};
  for (const auto &bin : bins) edges.push_back(bin.high);
  const std::string xlabel = versusPt ? "p_{T} (GeV/c)" : "Centrality (%)";
  auto histogram = [&](const char *name, const std::string &quantity) {
    TH1D h(name, (";" + xlabel + ";" + quantity).c_str(), bins.size(), edges.data());
    h.SetDirectory(nullptr);
    h.Sumw2();
    return h;
  };
  auto observed = histogram("rms_observed", "Observed RMS (%)");
  auto statistical = histogram("rms_statistical", "Statistical RMS (%)");
  auto excess = histogram("rms_excess", "Corrected systematic uncertainty (%)");
  std::vector<long double> shift2(bins.size()), noise2(bins.size());
  for (std::size_t v = 0; v < scan.names.size(); ++v) {
    auto &dir = MakeDirectory(out, scan.names[v]);
    Save(dir, TNamed("CutTag", scan.labels[v].c_str()));
    auto shift = histogram("relative_deviation_pct", "Signed relative shift (%)");
    auto noise = histogram("sigma_delta_pct", "Statistical error of the shift (%)");
    auto pull = histogram("barlow_pull", "Signed Barlow pull (variance-difference approximation)");
    for (std::size_t i = 0; i < bins.size(); ++i) {
      const auto &b = bins[i];
      const long double y0 = b.nominal, yv = b.varied[v];
      const long double s0 = b.statNominal, sv = b.statVaried[v];
      if (!std::isfinite(y0) || y0 == 0 || !std::isfinite(yv) || !std::isfinite(s0) ||
          !std::isfinite(sv) || s0 < 0 || sv < 0)
        throw std::runtime_error("Invalid yield or error: " + cut + "/" + axis + "/" +
                                 scan.names[v] + ", bin " + std::to_string(i + 1));
      // Track-cut approximation: Cov(Yv,Y0) = min(s0^2,sv^2).
      const long double sigmaDelta = std::sqrt(std::abs(sv - s0) * (sv + s0));
      const long double delta = yv - y0;
      const long double shiftPct = 100 * delta / y0;
      const long double noisePct = 100 * sigmaDelta / std::abs(y0);
      shift.SetBinContent(i + 1, shiftPct);
      noise.SetBinContent(i + 1, noisePct);
      pull.SetBinContent(i + 1, sigmaDelta > 0 ? delta / sigmaDelta : std::numeric_limits<double>::quiet_NaN());
      shift2[i] += shiftPct * shiftPct;
      noise2[i] += noisePct * noisePct;
    }
    Save(dir, shift);
    Save(dir, noise);
    Save(dir, pull);
  }

  // All non-nominal variations have equal weight, including those with |B| < 1.
  const long double n = scan.names.size();
  if (table.empty())
    for (const auto &b : bins) table.push_back({b.low, b.high, {}});
  if (table.size() != bins.size()) throw std::runtime_error("Mismatched bin count: " + cut + "/" + axis);
  for (std::size_t i = 0; i < bins.size(); ++i) {
    if (table[i].low != bins[i].low || table[i].high != bins[i].high)
      throw std::runtime_error("Mismatched bins: " + cut + "/" + axis);
    observed.SetBinContent(i + 1, std::sqrt(shift2[i] / n));
    statistical.SetBinContent(i + 1, std::sqrt(noise2[i] / n));
    const double corrected = std::sqrt(std::max(0.L, (shift2[i] - noise2[i]) / n));
    excess.SetBinContent(i + 1, corrected);
    table[i].excess.push_back(corrected);
  }
  Save(out, observed);
  Save(out, statistical);
  Save(out, excess);
  const std::string slice = versusPt ? Form("Centrality %g-%g%%", scan.centLow, scan.centHigh)
                                     : Form("p_{T} %g-%g GeV/c", scan.ptLow, scan.ptHigh);
  Save(out, TNamed("IntegratedSelection", slice.c_str()));
}

void WriteTable(const fs::path &path, const std::string &axis, const std::vector<std::string> &cuts,
                const std::vector<TableRow> &table)
{
  std::ofstream csv(path);
  csv.exceptions(std::ios::failbit | std::ios::badbit);
  csv << axis << "_low," << axis << "_high";
  for (const auto &cut : cuts) csv << ',' << cut << "_excess_pct";
  csv << '\n' << std::setprecision(15);
  for (const auto &row : table) {
    csv << row.low << ',' << row.high;
    for (double value : row.excess) csv << ',' << value;
    csv << '\n';
  }
  csv.close();
}
} // namespace track_rms

void trackRms(const std::filesystem::path &dest)
{
  namespace fs = std::filesystem;
  const auto stage = dest / TUUID().AsString();
  fs::create_directories(stage);
  try {
    const std::vector<std::string> cuts{"DCA", "PID", "TPCkaisquare", "TPCncls"};
    TFile output((stage / "corrected_track_sys.root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot create ROOT output in " + stage.string());
    track_rms::Save(output, TNamed("Method", "Values in percent. Mean over all non-nominal variations. "
                  "RMSobs^2 = mean((100*(Yv-Y0)/Y0)^2); RMSstat^2 = mean((100*sigmaDelta/Y0)^2); "
                  "RMSexcess = sqrt(max(0,RMSobs^2-RMSstat^2)). "
                  "sigmaDelta^2 = abs(sv^2-s0^2) is a track-cut approximation; nominal denominator fixed."));
    std::vector<track_rms::TableRow> pt, centrality;
    for (const auto &cut : cuts) {
      const auto scan = track_rms::ReadScan(dest / (cut + ".root"), cut);
      auto &dir = track_rms::MakeDirectory(output, cut);
      track_rms::Calculate(scan, cut, true, dir, pt);
      track_rms::Calculate(scan, cut, false, dir, centrality);
      track_rms_plot::DrawCut(dir, cut, stage);
    }
    output.Close();
    if (output.TestBit(TFile::kWriteError)) throw std::runtime_error("Failed writing ROOT file");
    track_rms::WriteTable(stage / "corrected_pt.csv", "pt", cuts, pt);
    track_rms::WriteTable(stage / "corrected_centrality.csv", "centrality", cuts, centrality);
    for (const auto &entry : fs::directory_iterator(stage))
      fs::rename(entry.path(), dest / entry.path().filename());
    fs::remove(stage);
  } catch (...) {
    std::error_code ignored;
    fs::remove_all(stage, ignored);
    throw;
  }
}
