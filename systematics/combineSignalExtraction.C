// Combine the three signal-extraction scans for the current projections.
#include "../signal/SignalExtraction.h"
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TParameter.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <stdexcept>

namespace {
TH1D &ReadSpectrum(TFile &file, const TString &key)
{
  auto *hist = file.Get<TH1D>(key);
  if (!hist) throw std::runtime_error(Form("Missing %s in %s", key.Data(), file.GetName()));
  return *hist;
}
}

void combineSignalExtraction(const std::filesystem::path &results)
{
  namespace fs = std::filesystem;
  TFile mass((results / "masswindow.root").c_str());
  TFile fit((results / "fitrange.root").c_str());
  TFile bkg((results / "residualbkg.root").c_str());
  TFile *files[] = {&mass, &fit, &bkg};
  const TString sources[] = {"mass_window", "fit_range", "residual_bkg"};
  for (size_t s = 0; s < std::size(files); ++s) {
    auto *done = files[s]->Get<TParameter<int>>(sources[s] + "/ScanComplete");
    if (!done || done->GetVal() != 1)
      throw std::runtime_error(Form("Incomplete scan in %s", files[s]->GetName()));
  }

  const fs::path tempRoot = results / Form("signalextraction.%d.tmp.root", gSystem->GetPid());
  const fs::path tempPlot = results / Form("yield_with_systematics.%d.tmp.pdf", gSystem->GetPid());
  TFile output(tempRoot.c_str(), "RECREATE");
  if (output.IsZombie()) throw std::runtime_error("Cannot create signal extraction output");
  TDirectory::TContext context(nullptr);
  const auto spectra = SignalExtraction::FitBinning(false, true); // current systematic spectra
  const int nCent = spectra.size();
  if (!nCent) throw std::runtime_error("No centrality ranges for signal-extraction systematics");
  const int columns = std::min(5, nCent), rows = (nCent + columns - 1) / columns;
  TCanvas canvas("yieldSystematics", "Signal extraction uncertainty", 480 * columns, 480 * rows);
  canvas.Divide(columns, rows, .002, .002);

  for (int i = 0; i < nCent; ++i) {
    const auto &spectrum = spectra[i];
    const TString &path = spectrum.path;
    TH1D yield(ReadSpectrum(mass, "mass_window/nominal/" + path + "/yield"));
    TH1D *rms[3];
    for (size_t s = 0; s < std::size(files); ++s) {
      rms[s] = &ReadSpectrum(*files[s], sources[s] + "/yield_systematics/" + path + "/absoluteRMS");
      if (TH1::CheckConsistency(&yield, rms[s]) != TH1::kFullyConsistent)
        throw std::runtime_error(Form("Incompatible pT bins in %s, %s", sources[s].Data(), path.Data()));
    }

    TH1D absolute(yield), relative(yield), band(yield);
    absolute.Reset();
    relative.Reset();
    absolute.SetNameTitle("absoluteRMS", ";#it{p}_{T} (GeV/#it{c});Absolute signal extraction uncertainty");
    relative.SetNameTitle("relativeRMS", ";#it{p}_{T} (GeV/#it{c});Relative signal extraction uncertainty");
    band.SetName("yieldWithSignalExtractionSyst");
    double low = std::numeric_limits<double>::infinity(), high = -low;
    for (int bin = 1; bin <= yield.GetNbinsX(); ++bin) {
      const double y = yield.GetBinContent(bin), stat = yield.GetBinError(bin);
      // Treat the mass-window, fit-range and residual-background sources as uncorrelated.
      const double syst = std::hypot(rms[0]->GetBinContent(bin), rms[1]->GetBinContent(bin),
                                     rms[2]->GetBinContent(bin));
      if (!std::isfinite(y) || !std::isfinite(stat) || !std::isfinite(syst))
        throw std::runtime_error(Form("Invalid yield or uncertainty in %s, bin %d", path.Data(), bin));
      absolute.SetBinContent(bin, syst);
      relative.SetBinContent(bin, y == 0. ? std::numeric_limits<double>::quiet_NaN() : syst / std::abs(y));
      band.SetBinError(bin, syst);
      low = std::min(low, y - std::max(stat, syst));
      high = std::max(high, y + std::max(stat, syst));
    }

    auto *dir = output.mkdir(path, "", kTRUE);
    if (!dir) throw std::runtime_error("Cannot create spectrum directory");
    for (const TH1D *h : {&yield, &band, &absolute, &relative})
      if (dir->WriteTObject(h) <= 0) throw std::runtime_error("Cannot write combined spectrum");

    auto *pad = canvas.cd(i + 1);
    pad->SetMargin(.17, .045, .14, .10);
    pad->SetTicks(1, 1);
    pad->SetLogy(low > 0.);
    band.SetStats(false);
    band.SetTitle(Form("Centrality %g#minus%g%%;#it{p}_{T} (GeV/#it{c});(1/N_{ev}) d^{2}N/(dy d#it{p}_{T}) [(GeV/#it{c})^{-1}]", spectrum.fixedLow, spectrum.fixedHigh));
    band.SetMinimum(low > 0. ? 0.55 * low : low - .1 * (high - low));
    band.SetMaximum(low > 0. ? 5. * high : high + .4 * (high - low));
    band.GetYaxis()->SetTitleOffset(1.65);
    band.SetFillColor(kAzure - 9);
    band.SetLineColor(kAzure + 1);
    auto *boxes = band.DrawCopy("E2");
    yield.SetMarkerStyle(20);
    yield.SetMarkerSize(.85);
    auto *points = yield.DrawCopy("E1 X0 SAME");
    if (i == 0) {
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
  canvas.Print(tempPlot.c_str());
  output.Close();
  if (output.TestBit(TFile::kWriteError) || !fs::is_regular_file(tempPlot) || !fs::file_size(tempPlot))
    throw std::runtime_error("Cannot save combined signal-extraction results");
  fs::rename(tempRoot, results / "signalextraction.root");
  fs::rename(tempPlot, results / "yield_with_systematics.pdf");
}
