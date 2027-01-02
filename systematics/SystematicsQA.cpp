// Additional figures and percent tables kept for the original current projections.
// All uncertainty calculations are in CombineSystematics.cpp.
#include "Combination.h"
#include "../common/RootIO.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TNamed.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace systematics
{
namespace fs = std::filesystem;
namespace
{
using rootio::Directory;
using rootio::Get;
using rootio::Save;

void SavePlot(TCanvas &canvas, const fs::path &path)
{
  canvas.Print(path.c_str());
  if (!fs::is_regular_file(path) || fs::file_size(path) == 0)
    throw std::runtime_error("Missing plot: " + path.string());
}

void SignalPanel(TVirtualPad *pad, const Spectrum &spectrum, TFile &out, bool first)
{
  const auto &edges = spectrum.selection.edges;
  TH1D yield("yield", ";p_{T} (GeV/c);d^{2}N/(dy dp_{T})", edges.size() - 1, edges.data());
  yield.Sumw2();
  TH1D absolute(yield), relative(yield), band(yield);
  absolute.SetNameTitle("absoluteRMS",
                        ";#it{p}_{T} (GeV/#it{c});Absolute signal extraction uncertainty");
  relative.SetNameTitle("relativeRMS",
                        ";#it{p}_{T} (GeV/#it{c});Relative signal extraction uncertainty");
  band.SetName("yieldWithSignalExtractionSyst");
  double low = std::numeric_limits<double>::infinity(), high = -low;
  for (size_t i = 0; i < spectrum.bins.size(); ++i) {
    const auto &density = spectrum.bins[i].density;
    const double y = density.value, stat = density.stat;
    const double syst = density.AbsoluteRMS();
    yield.SetBinContent(i + 1, y);
    yield.SetBinError(i + 1, stat);
    absolute.SetBinContent(i + 1, syst);
    relative.SetBinContent(i + 1, syst / std::abs(y));
    band.SetBinContent(i + 1, y);
    band.SetBinError(i + 1, syst);
    low = std::min(low, y - std::max(stat, syst));
    high = std::max(high, y + std::max(stat, syst));
  }
  auto &dir = Directory(out, spectrum.selection.path);
  for (const TH1D *h : {&yield, &band, &absolute, &relative})
    Save(dir, *h);

  pad->SetMargin(.17, .045, .14, .10);
  pad->SetTicks(1, 1);
  pad->SetLogy(low > 0.);
  band.SetStats(false);
  band.SetTitle(Form(
      "Centrality %g#minus%g%%;#it{p}_{T} (GeV/#it{c});(1/N_{ev}) d^{2}N/(dy d#it{p}_{T}) [(GeV/#it{c})^{-1}]",
      spectrum.selection.fixedLow, spectrum.selection.fixedHigh));
  band.SetMinimum(low > 0. ? 0.55 * low : low - .1 * (high - low));
  band.SetMaximum(low > 0. ? 5. * high : high + .4 * (high - low));
  band.GetYaxis()->SetTitleOffset(1.65);
  band.SetFillColor(kAzure - 9);
  band.SetLineColor(kAzure + 1);
  auto *boxes = band.DrawCopy("E2");
  yield.SetMarkerStyle(20);
  yield.SetMarkerSize(.85);
  auto *points = yield.DrawCopy("E1 X0 SAME");
  if (first) {
    TLegend legend(.41, .74, .94, .88);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextSize(.032);
    legend.AddEntry(points, "Yield (stat.)", "pe");
    legend.AddEntry(boxes, "Signal extraction syst.", "f");
    legend.DrawClone();
  }
  pad->RedrawAxis();
}

void WriteSignalQA(const Results &results, const fs::path &folder)
{
  TFile out((folder / "signalextraction.root").c_str(), "RECREATE");
  TDirectory::TContext context(nullptr);
  Save(out, TNamed("CentralityPtCorrection", constants::CentralityPtCorrection().Data()));
  const int n = results.size(), columns = std::min(5, n), rows = (n + columns - 1) / columns;
  TCanvas canvas("yieldSystematics", "Signal extraction uncertainty", 480 * columns, 480 * rows);
  canvas.Divide(columns, rows, .002, .002);
  for (int i = 0; i < n; ++i)
    SignalPanel(canvas.cd(i + 1), results[i], out, i == 0);
  SavePlot(canvas, folder / "yield_with_systematics.pdf");
  out.Close();
  if (out.TestBit(TFile::kWriteError))
    throw std::runtime_error("Failed to write signalextraction.root");
}

void DrawPanel(TVirtualPad &pad, TDirectory &source, const std::string &cut,
               const std::string &axis)
{
  auto &data = Get<TDirectory>(source, axis.c_str());
  const std::array<const TH1D *, 3> series{&Get<TH1D>(data, "rms_observed"),
                                           &Get<TH1D>(data, "rms_statistical"),
                                           &Get<TH1D>(data, "rms_excess")};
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
  for (const auto *h : series)
    high = std::max(high, h->GetMaximum());
  if (high <= 0.)
    high = 1.;
  auto *frame = pad.DrawFrame(x->GetXmin(), -.035 * high, x->GetXmax(), 1.345 * high);
  const std::string name = cut == "TPCkaisquare" ? "TPC #chi^{2}"
                           : cut == "TPCncls"    ? "TPC clusters"
                                                 : cut;
  const std::string slice = Get<TNamed>(data, "IntegratedSelection").GetTitle();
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
      if (!std::isfinite(y))
        continue;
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
  SavePlot(canvas, pdf);
  if (source.WriteTObject(&canvas, "canvas_rms", "Overwrite") <= 0)
    throw std::runtime_error("Cannot save RMS canvas for " + cut);
}

// The current report has two views: the inclusive pT spectrum and its centrality bins.
struct Projection {
  std::string axis, label;
  std::vector<double> edges;
  std::vector<const Bin *> bins;
};

std::array<Projection, 2> CurrentProjections(const Results &results)
{
  const auto &inclusive = results.front();
  const auto &s = inclusive.selection;
  Projection pt{"pt", Form("Centrality %g-%g%%", s.fixedLow, s.fixedHigh), s.edges, {}};
  for (const auto &bin : inclusive.bins)
    pt.bins.push_back(&bin);

  Projection cent{
      "centrality", Form("p_{T} %g-%g GeV/c", s.edges.front(), s.edges.back()), {s.fixedLow}, {}};
  for (size_t i = 1; i < results.size(); ++i) {
    const auto &item = results[i];
    const auto &bin = item.bins.front();
    if (!item.IsCentrality() || item.selection.fixedLow != cent.edges.back() ||
        bin.ptLow != pt.edges.front() || bin.ptHigh != pt.edges.back())
      throw std::runtime_error("Mismatched current pT and centrality projections");
    cent.edges.push_back(item.selection.fixedHigh);
    cent.bins.push_back(&bin);
  }
  if (cent.edges.back() != s.fixedHigh)
    throw std::runtime_error("Incomplete current centrality coverage");
  return {pt, cent};
}

template <class Value>
void SaveSeries(TDirectory &dir, const Projection &view, const char *name, const char *label,
                Value value)
{
  const TString axis = view.axis == "pt" ? "p_{T} (GeV/c)" : "Centrality (%)";
  TH1D h(name, ";" + axis + ";" + label, view.bins.size(), view.edges.data());
  h.SetDirectory(nullptr);
  h.Sumw2();
  for (size_t i = 0; i < view.bins.size(); ++i)
    h.SetBinContent(i + 1, value(*view.bins[i]));
  Save(dir, h);
}

void WriteProjection(TDirectory &cutDir, const Projection &view, size_t index,
                     const TrackStudy &cut)
{
  auto &out = Directory(cutDir, view.axis.c_str());
  for (size_t v = 0; v < cut.variations.size(); ++v) {
    auto &dir = Directory(out, Form("variation_%02zu", v + 1));
    Save(dir, TNamed("CutTag", cut.variations[v].Data()));
    SaveSeries(dir, view, "relative_deviation_pct", "Signed relative shift (%)",
               [=](const Bin &b) { return b.tracks[index].variations[v].shiftPct; });
    SaveSeries(dir, view, "sigma_delta_pct", "Statistical error of the shift (%)",
               [=](const Bin &b) { return b.tracks[index].variations[v].noisePct; });
    SaveSeries(dir, view, "barlow_pull", "Signed Barlow pull (variance-difference approximation)",
               [=](const Bin &b) { return b.tracks[index].variations[v].pull; });
  }
  SaveSeries(out, view, "rms_observed", "Observed RMS (%)",
             [=](const Bin &b) { return b.tracks[index].observedPct; });
  SaveSeries(out, view, "rms_statistical", "Statistical RMS (%)",
             [=](const Bin &b) { return b.tracks[index].statisticalPct; });
  SaveSeries(out, view, "rms_excess", "Corrected systematic uncertainty (%)",
             [=](const Bin &b) { return b.tracks[index].correctedPct; });
  Save(out, TNamed("IntegratedSelection", view.label.c_str()));
}

// Preserve the original DCA, PID, TPC chi2, TPC cluster order of the percent tables.
constexpr std::array<size_t, 4> reportOrder{0, 3, 1, 2};

void WritePercentTable(const Projection &view, const fs::path &folder, const TrackStudies &cuts)
{
  std::ofstream csv(folder / ("corrected_" + view.axis + ".csv"));
  csv.exceptions(std::ios::failbit | std::ios::badbit);
  csv << view.axis << "_low," << view.axis << "_high";
  for (size_t i : reportOrder)
    csv << ',' << cuts[i].name << "_excess_pct";
  csv << '\n' << std::setprecision(15);
  for (size_t k = 0; k < view.bins.size(); ++k) {
    csv << view.edges[k] << ',' << view.edges[k + 1];
    for (size_t i : reportOrder)
      csv << ',' << view.bins[k]->tracks[i].correctedPct;
    csv << '\n';
  }
  csv.close();
}

void WriteTrackingQA(const Results &results, const fs::path &folder, const TrackStudies &cuts)
{
  const auto views = CurrentProjections(results);
  TFile output((folder / "corrected_track_sys.root").c_str(), "RECREATE");
  TDirectory::TContext context(nullptr);
  Save(output, TNamed("CentralityPtCorrection", constants::CentralityPtCorrection().Data()));
  Save(
      output,
      TNamed(
          "Method",
          "Values in percent. Mean over all non-nominal variations. "
          "RMSobs^2 = mean((100*(Yv-Y0)/Y0)^2); RMSstat^2 = mean((100*sigmaDelta/Y0)^2); "
          "RMSexcess = sqrt(max(0,RMSobs^2-RMSstat^2)). "
          "sigmaDelta^2 = abs(sv^2-s0^2) is a track-cut approximation; nominal denominator fixed."));
  for (size_t i : reportOrder) {
    auto &dir = Directory(output, cuts[i].name);
    for (const auto &view : views)
      WriteProjection(dir, view, i, cuts[i]);
    DrawCut(dir, cuts[i].name.Data(), folder);
  }
  output.Close();
  if (output.TestBit(TFile::kWriteError))
    throw std::runtime_error("Failed to write corrected_track_sys.root");
  for (const auto &view : views)
    WritePercentTable(view, folder, cuts);
}
} // namespace

void WriteCurrentQA(const Results &results, const fs::path &directory, const TrackStudies &cuts)
{
  WriteSignalQA(results, directory);
  WriteTrackingQA(results, directory, cuts);
}
} // namespace systematics
