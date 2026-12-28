// Optional SE, ME and track-rotation comparisons. Production fits are in SignalFit.cpp.
#include "SignalExtraction.h"
#include "../common/HistogramUtils.h"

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
#include "FuncLib.h"
#include <TGaxis.h>
#include <TMath.h>
#include <TStyle.h>
#include <fstream>
#include <functional>
#include <iomanip>

using namespace constants;

namespace
{
constexpr bool useMixedScale = scale_method >= 1 && scale_method <= 4;

// Only used by the optional smeared-template methods.
const char *SmearTemplateFile(bool allPt = false)
{
  const char *variable = allPt ? "JPSI_SMEAR_MC_ALL_PT_FILE" : "JPSI_SMEAR_MC_FILE";
  const char *file = gSystem->Getenv(variable);
  if (!file || !*file)
    throw std::runtime_error(std::string("Missing smeared MC template path in ") + variable);
  return file;
}

TH1F *RemapMassToReference(const TH1F *source, const TH1F *reference, const TString &name)
{
  if (!source || !reference)
    return nullptr;
  TH1F *target = static_cast<TH1F *>(reference->Clone(name));
  target->Reset("ICES");
  target->SetDirectory(nullptr);
  target->Sumw2();
  for (Int_t sourceBin = 1; sourceBin <= source->GetNbinsX(); ++sourceBin) {
    const Int_t targetBin =
        target->GetXaxis()->FindFixBin(source->GetXaxis()->GetBinCenter(sourceBin));
    if (targetBin < 1 || targetBin > target->GetNbinsX())
      continue;
    const Double_t oldContent = target->GetBinContent(targetBin);
    const Double_t oldError = target->GetBinError(targetBin);
    target->SetBinContent(targetBin, oldContent + source->GetBinContent(sourceBin));
    target->SetBinError(targetBin, std::hypot(oldError, source->GetBinError(sourceBin)));
  }
  return target;
}

// These comparison spectra use the original mass bins and all mixing categories.
TH1F *ComparisonMass(THnBase &source, double ptMin, double ptMax, double centMin,
                     double centMax, const TString &name)
{
  auto &pt = *source.GetAxis(1);
  auto &cent = *source.GetAxis(2);
  pt.SetRange(pt.FindBin(ptMin + 1.e-6), pt.FindBin(ptMax - 1.e-6));
  cent.SetRange(cent.FindBin(centMin + 1.e-6), cent.FindBin(centMax - 1.e-6));
  std::unique_ptr<TH1D> mass(source.Projection(0, "E"));
  pt.SetRange(0, 0);
  cent.SetRange(0, 0);
  return histogram::CopyBins(*mass, name);
}

TH1F *CloneProjection(TH1F *const *pt, TH1F *const *cent, int bin, const char *name)
{
  TH1F *source = projection_type == 0 ? pt[bin] : cent[bin];
  return static_cast<TH1F *>(source->Clone(Form("%s_%d", name, bin)));
}

TH1F *ProjectionSummary(const char *name)
{
  if (projection_type == 0)
    return new TH1F(name, name, NpTbin, pTRange);
  return new TH1F(name, name, Ncentralitybin, centralityRange);
}

TF1 *SmearTemplateForBin(TFile &file, int bin)
{
  const bool pt = projection_type == 0;
  const auto &limits = pt ? pTLims[bin] : centralityLims[bin];
  const auto &name = pt ? smear_mc_template_pt_histogram_name
                        : smear_mc_template_centrality_histogram_name;
  return file.Get<TF1>(Form("pol%d/%s/%s_%.1f_%.1f", static_cast<int>(Fit_function_index) + 1,
                             pt ? "ptbin" : "centralitybin", name.Data(), limits[0], limits[1]));
}

struct Components {
  TF1 *signal;
  TF1 *background;
  double mean, meanError, sigma, sigmaError;
};

Components FitComponents(TF1 &fit, TF1 *smear, double low, double high,
                         bool smeared)
{
  // Background coefficients follow one template scale or five Crystal Ball parameters.
  const double *p = fit.GetParameters();
  auto *signal = smeared
      ? FuncLib::SmearMCTemplate("fSig", smear, low, high, p[0])
      : FuncLib::CrystalBallLeft_Jpsi("fSig", low, high, p[0], p[1], p[2], p[3], p[4]);
  auto *background = new TF1("fBkg", Form("pol%d", static_cast<int>(Fit_function_index) + 1),
                             low, high);
  background->SetParameters(p + (smeared ? 1 : 5));
  signal->SetNpx(1000);
  background->SetNpx(1000);
  fit.SetLineColor(kBlack);
  fit.SetLineWidth(2);
  signal->SetLineColor(kRed + 1);
  signal->SetLineStyle(2);
  signal->SetLineWidth(3);
  background->SetLineColor(kBlue + 1);
  background->SetLineStyle(3);
  background->SetLineWidth(3);
  if (smeared)
    return {signal, background, 0., 0., 0., 0.};
  return {signal, background, p[1], fit.GetParError(1), p[2], fit.GetParError(2)};
}

// Optional comparison sequence: select the old seeds and parameter limits,
// fit the subtracted mass spectrum, draw its components, then count the window.
// SE and track rotation share the same per-bin fit and significance convention.
enum class Comparison { AllPt, AllPtSE, MixedBin, SameOrRotatedBin };

TF1 *ComparisonModel(TH1F &data, TF1 *smear, double mean, double sigma, bool mixed)
{
  const double low = fit_range_min, high = fit_range_max;
  const int degree = static_cast<int>(Fit_function_index) + 1;
  TF1 *model = nullptr;
  if (smear) {
    const double amp = mixed ? data.GetMaximum() / smear->GetMaximum() : 1.;
    switch (degree) {
    case 1: model = FuncLib::SmearMCTemplate_plus_pol1("fSMPL1", smear, low, high, amp); break;
    case 2: model = FuncLib::SmearMCTemplate_plus_pol2("fSMPL2", smear, low, high, amp); break;
    case 3: model = FuncLib::SmearMCTemplate_plus_pol3("fSMPL3", smear, low, high, amp); break;
    }
  } else {
    const double amp = data.GetMaximum();
    switch (degree) {
    case 1: model = FuncLib::CBLeftPlusPol1_Jpsi("fCBL1", low, high, amp, mean, sigma); break;
    case 2: model = FuncLib::CBLeftPlusPol2_Jpsi("fCBL2", low, high, amp, mean, sigma); break;
    case 3: model = FuncLib::CBLeftPlusPol3_Jpsi("fCBL3", low, high, amp, mean, sigma); break;
    }
  }
  if (!model) throw std::invalid_argument("Comparison fits require pol1, pol2 or pol3");
  model->SetNpx(1000);
  return model;
}

TFitResultPtr FitComparisonMass(TH1F &data, TF1 &model, bool smeared, bool mixed, bool allPt)
{
  const double width = fit_range_max - fit_range_min;
  if (!smeared && mixed) {
    model.SetParLimits(1, 3., 3.2);
    model.SetParLimits(2, .0005, width);
    model.SetParLimits(4, 1.01, 1000.);
  } else if (!smeared) {
    model.SetParLimits(2, 1.e-6, allPt ? width : width / 2.);
  }

  // Count every attempt, including a fit that returns zero amplitude.
  auto result = data.Fit(&model, "RS");
  if (!mixed) return result;
  for (int retry = 0; retry < 10 && result->Chi2() / result->Ndf() > 1.8; ++retry)
    result = data.Fit(&model, "RS");
  return result;
}

void DrawComparisonWindow(TH1F &data, int first, int last)
{
  const double low = data.GetXaxis()->GetBinLowEdge(first);
  const double high = data.GetXaxis()->GetBinUpEdge(last);
  for (auto *line : {new TLine(low, data.GetMinimum(), low, data.GetMaximum()),
                     new TLine(high, data.GetMinimum(), high, data.GetMaximum()),
                     new TLine(fit_range_min, 0., fit_range_max, 0.)}) {
    line->SetLineColor(6);
    line->SetLineStyle(7);
    line->SetLineWidth(2);
    line->Draw("SAME");
  }
}

void DrawComparisonFit(SignalHistogramManager &graphics, TH1F &data, TF1 &total,
                       const Components &parts, bool smeared, bool mixed, bool allPt)
{
  const int first = data.FindBin(mass_ex_min), last = data.FindBin(mass_ex_max);
  std::cout << "Counts in " << mass_ex_min << "–" << mass_ex_max
            << " GeV/c^2 = " << data.Integral(first, last) << std::endl;
  const bool drawWindow = allPt || mixed;
  if (!drawWindow) {
    gStyle->SetOptStat(0);
    data.SetMarkerStyle(20);
    data.SetMarkerSize(.9);
    data.SetLineColor(kBlack);
  }
  if (mixed) data.GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);
  data.Draw("E");
  if (!mixed) data.GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);
  total.Draw("SAME");
  parts.background->Draw("SAME");
  parts.signal->Draw("SAME");

  auto *legend = drawWindow ? new TLegend(.17, .59, .65, .79) : new TLegend(.17, .67, .65, .77);
  if (drawWindow) {
    DrawComparisonWindow(data, first, last);
    graphics.SetLegend(legend, 22, .035, 0, 0, .05);
    legend->AddEntry(&data, mixed ? "SEUS-MEUS" : "SEUS-LSUS", "p");
  } else {
    graphics.SetLegend(legend, 22, .030, 0, 0, .12);
  }
  const int degree = static_cast<int>(Fit_function_index) + 1;
  legend->AddEntry(&total, Form(smeared ? "Total fit: SmearMC template + pol%d"
                                        : "Total fit: CB(left)+pol%d", degree), "l");
  legend->AddEntry(parts.signal, smeared ? "Signal: SmearMC template" : "Signal: CB(left)", "l");
  legend->AddEntry(parts.background, Form("Background: pol%d", degree), "l");
  legend->Draw(drawWindow ? "" : "same");
}

struct ComparisonResult {
  Components parts;
  double chi2Ndf;
  double signal, signalError, significance, significanceError, ratio, ratioError;
  double fitSignal, fitSignalError, fitAllMass, fitAllMassError;
};

ComparisonResult CompareMass(SignalExtraction &analysis, Comparison mode, TH1F *unlike,
                             TH1F *data, TH1F *background, TF1 *smear,
                             double scale = 1., double scaleError = 0.)
{
  const bool allPt = mode == Comparison::AllPt || mode == Comparison::AllPtSE;
  const bool mixed = mode == Comparison::AllPt || mode == Comparison::MixedBin;
  const bool smeared = use_smear_mc_template && mode != Comparison::AllPtSE;
  if (smeared && !smear) throw std::runtime_error("Missing smeared MC comparison template");
  TF1 *model = ComparisonModel(*data, smeared ? smear : nullptr,
                               allPt ? 3.096 : analysis.mean_initial_value,
                               allPt ? .03 : analysis.sigma_initial_value, mixed);
  const auto fit = FitComparisonMass(*data, *model, smeared, mixed, allPt);
  ComparisonResult out{};
  out.parts = FitComponents(*model, smear, fit_range_min, fit_range_max, smeared);
  DrawComparisonFit(analysis, *data, *model, out.parts, smeared, mixed, allPt);

  double total, totalError, residual, residualError;
  analysis.CalculateSignalExtractionResults(
      unlike, data, background, fit, mass_ex_min, mass_ex_max, mixed ? scale_method : 0,
      scale, scaleError, total, totalError, residual, residualError, out.fitSignal,
      out.fitSignalError, out.fitAllMass, out.fitAllMassError, out.signal, out.signalError,
      out.significance, out.significanceError, out.ratio, out.ratioError);
  out.chi2Ndf = fit->Chi2() / fit->Ndf();
  if (mode != Comparison::AllPt)
    std::cout << "signalCounts=" << out.signal << std::endl;
  analysis.DrawLatex(Form("N_{J/#psi}: %.3f #pm %.3f", out.signal, out.signalError), .17, .9, 22, .035, 1);
  analysis.DrawLatex(Form("S/B: %.3f #pm %.3f", out.ratio, out.ratioError), .17, .85, 22, .035, 1);
  analysis.DrawLatex(Form(mixed ? "S/#sqrt{S+B}: %.3f" : "S/#sqrt{S+2B}: %.3f",
                          out.significance), .17, .80, 22, .035, 1);
  analysis.DrawLatex(Form("#chi^{2}/ndf: %.3f", out.chi2Ndf), .70, .9, 22, .035, 1);
  if (smeared) {
    analysis.DrawLatex(Form("%s: %.3f #pm %.3f", mixed ? "Amp" : "Amplitude",
                            model->GetParameter(0), model->GetParError(0)), .70, .825, 22, .035, 1);
  } else {
    analysis.DrawLatex(Form("#mu: %.3f #pm %.3f", out.parts.mean, out.parts.meanError),
                       .70, .85, 22, .035, 1);
    analysis.DrawLatex(Form("#sigma: %.3f #pm %.3f", out.parts.sigma, out.parts.sigmaError),
                       .70, .80, 22, .035, 1);
  }
  analysis.DrawLatex(Form("Fit all: %.3f #pm %.3f", total, totalError), .70, .75, 22, .035, 1);
  analysis.DrawLatex(Form("Fit bg: %.3f #pm %.3f", residual, residualError), .70, .70, 22, .035, 1);
  analysis.DrawLatex(Form("Fit all - Fit bg: %.3f #pm %.3f", total - residual, out.fitSignalError),
                     .70, .65, 22, .035, 1);
  analysis.DrawLatex(Form("Fit sg: %.3f #pm %.3f", out.fitSignal, out.fitSignalError),
                     .70, .60, 22, .035, 1);
  return out;
}

void SaveComparisonBin(TCanvas &canvas, const TString &directory, const char *prefix, int bin)
{
  const bool pt = projection_type == 0;
  const auto &limits = pt ? pTLims[bin] : centralityLims[bin];
  const TString path = Form("%s/%s_%s_%.1f_%.1f", directory.Data(), prefix,
                            pt ? "pT" : "centrality", limits[0], limits[1]);
  canvas.SaveAs(path + ".pdf");
  canvas.SaveAs(path + ".png");
}

void FillSummary(TH1F *hist, int bin, double value, double error)
{
  hist->SetBinContent(bin, value);
  hist->SetBinError(bin, error);
}

double FiniteValue(double value, const char *name, int bin)
{
  if (std::isfinite(value)) return value;
  std::cerr << Form("[SignalExtraction] WARNING: %s is NaN/Inf for pT bin %d, forcing to 0.\n",
                    name, bin);
  return 0.;
}

void SetComparisonRange(SignalHistogramManager &graphics, TH1F *h,
                        double lower, double upper, double peak = 3.1)
{
  const double left = h->GetBinContent(h->FindBin(2.1));
  const double center = h->GetBinContent(h->FindBin(peak));
  const double right = h->GetBinContent(h->FindBin(3.6));
  const double high = std::max(left, std::max(center, right));
  const double low = lower < 0. ? high : std::min(left, std::min(center, right));
  graphics.SetAxisRange(h, mass_min, mass_max, lower * low, upper * high);
}

} // namespace

bool SignalExtraction::LoadScaledTRPM(const TString &inputFile,
                                      const std::vector<double> &categoryScales,
                                      const TString &histogramName, const TString &directoryName,
                                      const TString &hashListName, const TString &listName)
{
  if (!constants::enable_track_rotation)
    return false;

  TFile input(inputFile, "READ");
  TDirectory *directory = input.IsZombie() ? nullptr : input.GetDirectory(directoryName);
  THashList *hashList =
      directory ? dynamic_cast<THashList *>(directory->Get(hashListName)) : nullptr;
  TList *list = hashList ? dynamic_cast<TList *>(hashList->FindObject(listName)) : nullptr;
  THnBase *source = list ? dynamic_cast<THnBase *>(list->FindObject(histogramName)) : nullptr;
  if (!source || source->GetNdimensions() < 5) {
    std::cerr << "[LoadScaledTRPM] Cannot find compatible THn " << histogramName << std::endl;
    return false;
  }

  Long64_t nCategories = 1;
  for (Int_t axis = 3; axis < source->GetNdimensions(); ++axis)
    nCategories *= source->GetAxis(axis)->GetNbins();
  if (categoryScales.empty() ||
      (categoryScales.size() != 1 && static_cast<Long64_t>(categoryScales.size()) != nCategories)) {
    std::cerr << "[LoadScaledTRPM] Need 1 or " << nCategories << " scales, got "
              << categoryScales.size() << std::endl;
    return false;
  }

  const Int_t projectedAxis = constants::projection_type == 0 ? 1 : 2;
  TH2D *sum = nullptr;
  for (Long64_t category = 0; category < nCategories; ++category) {
    Long64_t index = category;
    for (Int_t axis = source->GetNdimensions() - 1; axis >= 3; --axis) {
      const Int_t nBins = source->GetAxis(axis)->GetNbins();
      const Int_t bin = index % nBins + 1;
      index /= nBins;
      source->GetAxis(axis)->SetRange(bin, bin);
    }
    TH2D *part = source->Projection(projectedAxis, 0, "E");
    part->Scale(categoryScales.size() == 1 ? categoryScales[0] : categoryScales[category]);
    if (!sum) {
      sum = static_cast<TH2D *>(part->Clone("h2TRPM_scaled_sum"));
      sum->SetDirectory(nullptr);
    } else
      sum->Add(part);
    delete part;
  }
  for (Int_t axis = 0; axis < source->GetNdimensions(); ++axis)
    source->GetAxis(axis)->SetRange(0, 0);
  if (!sum)
    return false;

  const TArrayD *xb = sum->GetXaxis()->GetXbins();
  const TArrayD *yb = sum->GetYaxis()->GetXbins();
  const TString name =
      constants::projection_type == 0 ? "mh2TRPM_scaled_mass_pt" : "mh2TRPM_scaled_mass_centrality";
  TH2F *result = nullptr;
  if (xb->GetSize() && yb->GetSize())
    result = new TH2F(name, sum->GetTitle(), sum->GetNbinsX(), xb->GetArray(), sum->GetNbinsY(),
                      yb->GetArray());
  else if (xb->GetSize())
    result = new TH2F(name, sum->GetTitle(), sum->GetNbinsX(), xb->GetArray(), sum->GetNbinsY(),
                      sum->GetYaxis()->GetXmin(), sum->GetYaxis()->GetXmax());
  else if (yb->GetSize())
    result = new TH2F(name, sum->GetTitle(), sum->GetNbinsX(), sum->GetXaxis()->GetXmin(),
                      sum->GetXaxis()->GetXmax(), sum->GetNbinsY(), yb->GetArray());
  else
    result = new TH2F(name, sum->GetTitle(), sum->GetNbinsX(), sum->GetXaxis()->GetXmin(),
                      sum->GetXaxis()->GetXmax(), sum->GetNbinsY(), sum->GetYaxis()->GetXmin(),
                      sum->GetYaxis()->GetXmax());
  result->SetDirectory(nullptr);
  result->Sumw2();
  result->GetXaxis()->SetTitle(sum->GetXaxis()->GetTitle());
  result->GetYaxis()->SetTitle(sum->GetYaxis()->GetTitle());
  for (Int_t x = 0; x <= sum->GetNbinsX() + 1; ++x)
    for (Int_t y = 0; y <= sum->GetNbinsY() + 1; ++y) {
      result->SetBinContent(x, y, sum->GetBinContent(x, y));
      result->SetBinError(x, y, sum->GetBinError(x, y));
    }
  delete sum;
  mh2TRPM = result;
  mTRPMAlreadyNormalizedToLikeSign = false;
  std::cout << "[LoadScaledTRPM] Scaled " << nCategories << " categories; created "
            << mh2TRPM->GetName() << std::endl;
  return true;
}

bool SignalExtraction::LoadTRPMScaledToLikeSign(
    const TString &inputFile, const TString &histogramName, Double_t normalizationMassMin,
    Double_t normalizationMassMax, const TString &directoryName, const TString &hashListName)
{
  if (!constants::enable_track_rotation)
    return false;

  TFile input(inputFile, "READ");
  TDirectory *directory = input.IsZombie() ? nullptr : input.GetDirectory(directoryName);
  THashList *hashList =
      directory ? dynamic_cast<THashList *>(directory->Get(hashListName)) : nullptr;
  auto getTHn = [&](const TString &listName) -> THnBase * {
    TList *list = hashList ? dynamic_cast<TList *>(hashList->FindObject(listName)) : nullptr;
    return list ? dynamic_cast<THnBase *>(list->FindObject(histogramName)) : nullptr;
  };
  THnBase *tr = getTHn("PairsBarrelTRPM_ElectronTrackSelection_Final");
  THnBase *pp = getTHn("PairsBarrelSEPP_ElectronTrackSelection_Final");
  THnBase *mm = getTHn("PairsBarrelSEMM_ElectronTrackSelection_Final");
  if (!tr || !pp || !mm || tr->GetNdimensions() < 5 ||
      pp->GetNdimensions() != tr->GetNdimensions() ||
      mm->GetNdimensions() != tr->GetNdimensions()) {
    std::cerr << "[LoadTRPMScaledToLikeSign] Missing/incompatible TRPM, SEPP or SEMM THn."
              << std::endl;
    return false;
  }

  const Int_t projectedAxis = constants::projection_type == 0 ? 1 : 2;
  Long64_t nCategories = 1;
  for (Int_t axis = 3; axis < tr->GetNdimensions(); ++axis)
    nCategories *= tr->GetAxis(axis)->GetNbins();
  const TAxis *massAxis = tr->GetAxis(0);
  const TAxis *sliceAxis = tr->GetAxis(projectedAxis);
  const TArrayD *xb = massAxis->GetXbins();
  const TArrayD *yb = sliceAxis->GetXbins();
  const TString name = constants::projection_type == 0 ? "mh2TRPM_LS_scaled_mass_pt"
                                                       : "mh2TRPM_LS_scaled_mass_centrality";
  TH2F *result = nullptr;
  if (xb->GetSize() && yb->GetSize())
    result = new TH2F(name, tr->GetTitle(), massAxis->GetNbins(), xb->GetArray(),
                      sliceAxis->GetNbins(), yb->GetArray());
  else if (xb->GetSize())
    result = new TH2F(name, tr->GetTitle(), massAxis->GetNbins(), xb->GetArray(),
                      sliceAxis->GetNbins(), sliceAxis->GetXmin(), sliceAxis->GetXmax());
  else if (yb->GetSize())
    result = new TH2F(name, tr->GetTitle(), massAxis->GetNbins(), massAxis->GetXmin(),
                      massAxis->GetXmax(), sliceAxis->GetNbins(), yb->GetArray());
  else
    result = new TH2F(name, tr->GetTitle(), massAxis->GetNbins(), massAxis->GetXmin(),
                      massAxis->GetXmax(), sliceAxis->GetNbins(), sliceAxis->GetXmin(),
                      sliceAxis->GetXmax());
  result->SetDirectory(nullptr);
  result->Sumw2();
  result->GetXaxis()->SetTitle(massAxis->GetTitle());
  result->GetYaxis()->SetTitle(sliceAxis->GetTitle());
  const Bool_t oldAddDirectory = TH1::AddDirectoryStatus();
  TH1::AddDirectory(kFALSE);
  Long64_t normalizedSlices = 0;
  for (Long64_t category = 0; category < nCategories; ++category) {
    Long64_t index = category;
    for (Int_t axis = tr->GetNdimensions() - 1; axis >= 3; --axis) {
      const Int_t nBins = tr->GetAxis(axis)->GetNbins();
      const Int_t bin = index % nBins + 1;
      index /= nBins;
      tr->GetAxis(axis)->SetRange(bin, bin);
      pp->GetAxis(axis)->SetRange(bin, bin);
      mm->GetAxis(axis)->SetRange(bin, bin);
    }
    for (Int_t slice = 1; slice <= tr->GetAxis(projectedAxis)->GetNbins(); ++slice) {
      tr->GetAxis(projectedAxis)->SetRange(slice, slice);
      pp->GetAxis(projectedAxis)->SetRange(slice, slice);
      mm->GetAxis(projectedAxis)->SetRange(slice, slice);
      TH1D *trMass = tr->Projection(0, "E");
      TH1D *ppMass = pp->Projection(0, "E");
      TH1D *mmMass = mm->Projection(0, "E");
      const Int_t lowBin = trMass->GetXaxis()->FindBin(normalizationMassMin);
      const Int_t highBin = trMass->GetXaxis()->FindBin(normalizationMassMax);
      Double_t trError = 0.0, ppError = 0.0, mmError = 0.0;
      const Double_t trCounts = trMass->IntegralAndError(lowBin, highBin, trError);
      const Double_t lsCounts = ppMass->IntegralAndError(lowBin, highBin, ppError) +
                                mmMass->IntegralAndError(lowBin, highBin, mmError);
      const Double_t lsError = std::hypot(ppError, mmError);
      delete ppMass;
      delete mmMass;
      if (trCounts <= 0.0 || lsCounts <= 0.0) {
        std::cerr << "[LoadTRPMScaledToLikeSign] Skip empty category " << category << ", slice "
                  << slice << std::endl;
        delete trMass;
        continue;
      }
      const Double_t scale = lsCounts / trCounts;
      const Double_t scaleError = scale * std::hypot(lsError / lsCounts, trError / trCounts);
      for (Int_t massBin = 0; massBin <= trMass->GetNbinsX() + 1; ++massBin) {
        const Double_t value = trMass->GetBinContent(massBin);
        const Double_t error = trMass->GetBinError(massBin);
        const Double_t scaledError = std::hypot(scale * error, scaleError * value);
        const Double_t oldValue = result->GetBinContent(massBin, slice);
        const Double_t oldError = result->GetBinError(massBin, slice);
        result->SetBinContent(massBin, slice, oldValue + scale * value);
        result->SetBinError(massBin, slice, std::hypot(oldError, scaledError));
      }
      delete trMass;
      ++normalizedSlices;
    }
  }
  for (THnBase *histogram : {tr, pp, mm})
    for (Int_t axis = 0; axis < histogram->GetNdimensions(); ++axis)
      histogram->GetAxis(axis)->SetRange(0, 0);
  TH1::AddDirectory(oldAddDirectory);
  if (normalizedSlices == 0) {
    delete result;
    return false;
  }
  mh2TRPM = result;
  mTRPMAlreadyNormalizedToLikeSign = true;
  std::cout << "[LoadTRPMScaledToLikeSign] Normalized " << normalizedSlices
            << " category/projection-bin slices to SEPP+SEMM in [" << normalizationMassMin << ", "
            << normalizationMassMax << "]." << std::endl;
  return true;
}

double SignalExtraction::smear_func(double *x, double *par, TH1D *histo, double smear_factor)
{
  if (!histo) {
    std::cerr << "Error: Null histogram passed to smear_func." << std::endl;
    return 0.0;
  }

  if (smear_factor <= 0) {
    std::cerr << "Error: Smear factor must be positive." << std::endl;
    return 0.0;
  }

  double sum = 0.0;
  for (int i = 1; i <= histo->GetNbinsX(); ++i) {
    double bin_center = histo->GetBinCenter(i);
    double bin_content = histo->GetBinContent(i);
    double smeared_value = bin_content * TMath::Gaus(x[0], bin_center, smear_factor, true);
    sum += smeared_value;
  }

  // normalization
  double bin_width = histo->GetBinWidth(1); // Assuming uniform bin width
  sum *= bin_width; // Scale by bin width to get the integral over the smeared
                    // function

  return par[0] * sum;
}

void SignalExtraction::AllpTinvmass()
{
  if (constants::projection_type == 1)
    return;

  if (constants::use_smear_mc_template) {
    file_smear_mc_template = new TFile(SmearTemplateFile(true));
  }

  constants::use_all_pT_invmass = true;
  mh1SEPM_AllpT = histogram::TakeProjection(
      mh2SEPM->ProjectionX("mh1SEPM_AllpT", 1, mh2SEPM->GetNbinsY(), "e"));
  mh1SEPP_AllpT = histogram::TakeProjection(
      mh2SEPP->ProjectionX("mh1SEPP_AllpT", 1, mh2SEPP->GetNbinsY(), "e"));
  mh1SEMM_AllpT = histogram::TakeProjection(
      mh2SEMM->ProjectionX("mh1SEMM_AllpT", 1, mh2SEMM->GetNbinsY(), "e"));
  mh1SEPPMM_AllpT = (TH1F *)mh1SEPP_AllpT->Clone("mh1SEPPMM_AllpT");
  mh1SEPPMM_AllpT->Add(mh1SEMM_AllpT);
  mh1SEPM_Minus_PPMM_AllpT = (TH1F *)mh1SEPM_AllpT->Clone("mh1SEPM_Minus_PPMM_AllpT");
  mh1SEPM_Minus_PPMM_AllpT->Add(mh1SEPPMM_AllpT, -1);

  mh1MEPM_AllpT = histogram::TakeProjection(
      mh2MEPM->ProjectionX("mh1MEPM_AllpT", 1, mh2MEPM->GetNbinsY(), "e"));
  mh1MEPP_AllpT = histogram::TakeProjection(
      mh2MEPP->ProjectionX("mh1MEPP_AllpT", 1, mh2MEPP->GetNbinsY(), "e"));
  mh1MEMM_AllpT = histogram::TakeProjection(
      mh2MEMM->ProjectionX("mh1MEMM_AllpT", 1, mh2MEMM->GetNbinsY(), "e"));
  mh1MEPPMM_AllpT = (TH1F *)mh1MEPP_AllpT->Clone("mh1MEPPMM_AllpT");
  mh1MEPPMM_AllpT->Add(mh1MEMM_AllpT);
  // mh1MEPPMM_AllpT->Scale(0.5);

  TGaxis::SetMaxDigits(3);
  TString OutputDir = Form("%s/fit_results", constants::output_picture_path.Data());
  gSystem->mkdir(OutputDir, kTRUE);
  gStyle->SetOptStat(0);
  TCanvas *c = new TCanvas(Form("cSEMass_AllpT"), "SE mass projections", 800, 1200);
  TPad *pad1 = new TPad("pad1", "", 0, 0.4, 1, 1);
  TPad *pad2 = new TPad("pad2", "", 0, 0., 1, 0.4);
  SetPad(pad1, 0.14, 0.01, 0.06, 0.0);
  SetPad(pad2, 0.14, 0.01, 0.0, 0.14);
  pad1->Draw();
  pad2->Draw();
  pad1->cd();

  double rebin_factor = 0.04 / mh1SEPM_AllpT->GetBinWidth(1);

  mh1SEPM_AllpT->Rebin(rebin_factor);
  mh1SEPPMM_AllpT->Rebin(rebin_factor);
  mh1SEPM_Minus_PPMM_AllpT->Rebin(rebin_factor);
  mh1MEPM_AllpT->Rebin(rebin_factor);
  mh1MEPPMM_AllpT->Rebin(rebin_factor);

  SetHistogram(mh1SEPM_AllpT, 20, 1, 1.4, 1, 1, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_Entries_title(), "");
  SetHistogram(mh1SEPPMM_AllpT, 20, 3, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_Entries_title(), "");
  SetHistogram(mh1SEPM_Minus_PPMM_AllpT, 20, 2, 1.4, 1, 2, 2.0, 505, 505,
               Histogram_invmass_title(), Histogram_Entries_title(), "");
  SetHistogram(mh1MEPM_AllpT, 20, 1, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_Entries_title(), "");
  SetHistogram(mh1MEPPMM_AllpT, 20, 2, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_Entries_title(), "");

  SetComparisonRange(*this, mh1SEPM_AllpT, 1., 1.1, 3.06);
  SetComparisonRange(*this, mh1SEPPMM_AllpT, 1., 1.1);
  SetComparisonRange(*this, mh1SEPM_Minus_PPMM_AllpT, 1., 1.);
  SetComparisonRange(*this, mh1MEPM_AllpT, 1., 1.);
  SetComparisonRange(*this, mh1MEPPMM_AllpT, 1., 1.);

  SetAxisSize(mh1SEPM_AllpT, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
  SetAxisSize(mh1SEPPMM_AllpT, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
  SetAxisSize(mh1SEPM_Minus_PPMM_AllpT, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
  SetAxisSize(mh1MEPM_AllpT, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
  SetAxisSize(mh1MEPPMM_AllpT, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);

  mh1_ratio_SEPM_to_SEPPMM = (TH1F *)mh1SEPM_AllpT->Clone("mh1_ratio_SEPM_to_SEPPMM");
  mh1_ratio_SEPM_to_SEPPMM->Divide(mh1SEPPMM_AllpT);
  mh1_ratio_MEPM_to_MEPPMM = (TH1F *)mh1MEPM_AllpT->Clone("mh1_ratio_MEPM_to_MEPPMM");
  mh1_ratio_MEPM_to_MEPPMM->Divide(mh1MEPPMM_AllpT);
  mh1_ratio_SEPM_to_MEPM = (TH1F *)mh1SEPM_AllpT->Clone("mh1_ratio_SEPM_to_MEPM");
  mh1_ratio_SEPM_to_MEPM->Divide(mh1MEPM_AllpT);
  mh1_ratio_SEPPMM_to_MEPPMM = (TH1F *)mh1SEPPMM_AllpT->Clone("mh1_ratio_SEPPMM_to_MEPPMM");
  mh1_ratio_SEPPMM_to_MEPPMM->Divide(mh1MEPPMM_AllpT);

  SetHistogram(mh1_ratio_SEPM_to_SEPPMM, 20, 2, 1.4, 1, 2, 2.0, 505, 505,
               Histogram_invmass_title(), "SEUS/SELS", "");
  SetHistogram(mh1_ratio_MEPM_to_MEPPMM, 20, 4, 1.4, 1, 4, 2.0, 505, 505,
               Histogram_invmass_title(), "MEUS/MELS", "");
  SetHistogram(mh1_ratio_SEPM_to_MEPM, 20, 2, 1.4, 1, 2, 2.0, 505, 505, Histogram_invmass_title(),
               "SEUS/MEUS", "");
  SetHistogram(mh1_ratio_SEPPMM_to_MEPPMM, 20, 4, 1.4, 1, 4, 2.0, 505, 505,
               Histogram_invmass_title(), "SELS/MELS", "");

  SetAxisRange(mh1_ratio_SEPM_to_SEPPMM, mass_min, mass_max, 0, 4);
  SetAxisRange(mh1_ratio_MEPM_to_MEPPMM, mass_min, mass_max, 0, 4);
  SetAxisRange(mh1_ratio_SEPM_to_MEPM, mass_min, mass_max, 0, 4);
  SetAxisRange(mh1_ratio_SEPPMM_to_MEPPMM, mass_min, mass_max, 0, 4);

  SetAxisSize(mh1_ratio_SEPM_to_SEPPMM, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
  SetAxisSize(mh1_ratio_MEPM_to_MEPPMM, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
  SetAxisSize(mh1_ratio_SEPM_to_MEPM, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
  SetAxisSize(mh1_ratio_SEPPMM_to_MEPPMM, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);

  double mixed_event_scale = -999.0;
  double mixed_event_scale_err = -999.0;

  // Calculate the mixed event scale factor
  Calculate_mix_scale_factor(mh1SEPM_AllpT, mh1SEPPMM_AllpT, mh1MEPM_AllpT, mh1MEPPMM_AllpT,
                             mass_min, mass_max, mass_ex_min, mass_ex_max, mixed_event_scale,
                             mixed_event_scale_err, scale_method);

  if (constants::scale_method == 0) {
    mh1_bkg_shape_AllpT = (TH1F *)mh1SEPPMM_AllpT->Clone(Form("mh1_bkg_shape_AllpT"));
    mixed_event_scale = 1.0;
    mixed_event_scale_err = 0.0;
  }

  if (useMixedScale) {
    mh1_bkg_shape_AllpT = (TH1F *)mh1MEPM_AllpT->Clone(Form("mh1_bkg_shape_AllpT"));
    mh1_bkg_shape_AllpT->Scale(mixed_event_scale);
  } else {
    std::cout << " the input scale method is not corretct, please double check !!!!!! "
              << std::endl;
  }

  std::cout << " mixed events scale factor for method " << constants::scale_method << " "
            << mixed_event_scale << " +-" << mixed_event_scale_err << std::endl;

  mh1_ratio_SEPM_to_SEPPMM->Scale(1.0);
  mh1_ratio_MEPM_to_MEPPMM->Scale(1.0);
  // mh1_ratio_SEPM_to_MEPM->Scale(1./mixed_event_scale);
  // mh1_ratio_SEPPMM_to_MEPPMM->Scale(1./mixed_event_scale);
  mh1_ratio_SEPM_to_MEPM->Scale(1.0);
  mh1_ratio_SEPPMM_to_MEPPMM->Scale(1.0);

  SetHistogram(mh1_bkg_shape_AllpT, 20, 3, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_Entries_title(), "");
  SetAxisSize(mh1_bkg_shape_AllpT, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);

  // mh1_bkg_shape_pT[ipt]->Rebin(4);

  mh1SEPM_AllpT->Draw("PE");
  mh1SEPM_AllpT->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);
  mh1_bkg_shape_AllpT->Draw("SAMEPE");

  // Correct ctor: (x1, y1, x2, y2, header, options)
  TLegend *legend = new TLegend(0.55, 0.68, 0.85, 0.90, "", "brNDC");
  legend->SetName("legend"); // optional
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.03);

  // Add entries (use "lep" so points+lines+errors show properly)
  legend->AddEntry(mh1SEPM_AllpT, "Unlike-sign same event", "p");
  if (useMixedScale) {
    legend->AddEntry(mh1_bkg_shape_AllpT, "Unlike-sign Mixed events", "p");
  }
  if (constants::scale_method == 0) {
    legend->AddEntry(mh1_bkg_shape_AllpT, "Like-sign same event", "p");
  }

  // legend->AddEntry(bkg_shape,                 "Mixed events",           "lep");
  // legend->AddEntry(mh1SEPM_Minus_PPMM_pT[ipt],  "Raw J/#psi signal",      "lep");

  legend->Draw();
  DrawLatex(Form("%s,%s", collision_system_PbPb().Data(), collision_energy_1().Data()), 0.17, 0.8,
            22, 0.05, 1);
  DrawLatex("Inclusive J/#psi #rightarrow e^{+}e^{-}", 0.17, 0.75, 22, 0.035, 1);
  DrawLatex(Form("p_{T} > 0 GeV/c, %s", rapidity_center_2().Data()), 0.17, 0.70, 42, 0.035,
            kBlack);

  pad2->cd();

  if (useMixedScale) {
    mh1_Signal_Minus_Bkg_AllpT = (TH1F *)mh1SEPM_AllpT->Clone(Form("mh1_Signal_Minus_Bkg_AllpT"));
    mh1_Signal_Minus_Bkg_AllpT->Add(mh1_bkg_shape_AllpT, -1);
  } else {
    mh1_Signal_Minus_Bkg_AllpT =
        (TH1F *)mh1SEPM_Minus_PPMM_AllpT->Clone(Form("mh1_Signal_Minus_Bkg_AllpT"));
  }

  if (constants::use_smear_mc_template) {
    f_smear_mc_template_for_all_pt = file_smear_mc_template->Get<TF1>(
        Form("pol%d/all_pt/fSignal_all_pt", static_cast<int>(Fit_function_index) + 1));
    if (!f_smear_mc_template_for_all_pt) throw std::runtime_error("Missing all-pT MC template");
    f_smear_mc_template = (TF1 *)f_smear_mc_template_for_all_pt->Clone("f_smear_mc_template");
  }

  CompareMass(*this, Comparison::AllPt, mh1SEPM_AllpT, mh1_Signal_Minus_Bkg_AllpT,
              mh1_bkg_shape_AllpT, f_smear_mc_template_for_all_pt, mixed_event_scale,
              mixed_event_scale_err);

  // name and save
  TString hname = "Signalextraction_pT_All";

  if (constants::save_signal_extraction_fit_results_mixed && useMixedScale) {
    c->SaveAs(Form("%s/%s_mixed.pdf", OutputDir.Data(), hname.Data()));
    c->SaveAs(Form("%s/%s_mixed.png", OutputDir.Data(), hname.Data()));
  } else if (constants::save_signal_extraction_fit_results_same &&
             constants::projection_type == 0) {
    c->SaveAs(Form("%s/%s_same.pdf", OutputDir.Data(), hname.Data()));
    c->SaveAs(Form("%s/%s_same.png", OutputDir.Data(), hname.Data()));
  }

  delete c; // Clean up to avoid memory issues
}

void SignalExtraction::AllpTinvmass_SE()
{
  mh1SEPM_AllpT = histogram::TakeProjection(
      mh2SEPM->ProjectionX("mh1SEPM_AllpT", 1, mh2SEPM->GetNbinsY(), "e"));
  mh1SEPP_AllpT = histogram::TakeProjection(
      mh2SEPP->ProjectionX("mh1SEPP_AllpT", 1, mh2SEPP->GetNbinsY(), "e"));
  mh1SEMM_AllpT = histogram::TakeProjection(
      mh2SEMM->ProjectionX("mh1SEMM_AllpT", 1, mh2SEMM->GetNbinsY(), "e"));
  mh1SEPPMM_AllpT = (TH1F *)mh1SEPP_AllpT->Clone("mh1SEPPMM_AllpT");
  mh1SEPPMM_AllpT->Add(mh1SEMM_AllpT);
  mh1SEPM_Minus_PPMM_AllpT = (TH1F *)mh1SEPM_AllpT->Clone("mh1SEPM_Minus_PPMM_AllpT");
  mh1SEPM_Minus_PPMM_AllpT->Add(mh1SEPPMM_AllpT, -1);

  TGaxis::SetMaxDigits(3);
  TString OutputDir = Form("%s/fit_results", constants::output_picture_path.Data());
  gSystem->mkdir(OutputDir, kTRUE);
  gStyle->SetOptStat(0);
  TCanvas *c = new TCanvas(Form("cSEMass_AllpT"), "SE mass projections", 800, 1200);
  TPad *pad1 = new TPad("pad1", "", 0, 0.4, 1, 1);
  TPad *pad2 = new TPad("pad2", "", 0, 0., 1, 0.4);
  SetPad(pad1, 0.14, 0.01, 0.06, 0.0);
  SetPad(pad2, 0.14, 0.01, 0.0, 0.14);
  pad1->Draw();
  pad2->Draw();
  pad1->cd();

  double rebin_factor = 0.04 / mh1SEPM_AllpT->GetBinWidth(1);

  mh1SEPM_AllpT->Rebin(rebin_factor);
  mh1SEPPMM_AllpT->Rebin(rebin_factor);
  mh1SEPM_Minus_PPMM_AllpT->Rebin(rebin_factor);

  SetHistogram(mh1SEPM_AllpT, 20, 1, 1.4, 1, 1, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_Entries_title(), "");
  SetHistogram(mh1SEPPMM_AllpT, 20, 3, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_Entries_title(), "");
  SetHistogram(mh1SEPM_Minus_PPMM_AllpT, 20, 2, 1.4, 1, 2, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_Entries_title(), "");

  SetAxisRange(mh1SEPM_AllpT, mass_min, mass_max,
               mh1SEPM_AllpT->GetMinimum() -
                   (mh1SEPM_AllpT->GetMaximum() - mh1SEPM_AllpT->GetMinimum()) / 5,
               mh1SEPM_AllpT->GetMaximum() +
                   (mh1SEPM_AllpT->GetMaximum() - mh1SEPM_AllpT->GetMinimum()) / 3);
  SetAxisRange(mh1SEPPMM_AllpT, mass_min, mass_max,
               mh1SEPPMM_AllpT->GetMinimum() -
                   (mh1SEPPMM_AllpT->GetMaximum() - mh1SEPPMM_AllpT->GetMinimum()) / 5,
               mh1SEPPMM_AllpT->GetMaximum() +
                   (mh1SEPPMM_AllpT->GetMaximum() - mh1SEPPMM_AllpT->GetMinimum()) / 3);
  SetAxisRange(
      mh1SEPM_Minus_PPMM_AllpT, mass_min, mass_max,
      mh1SEPM_Minus_PPMM_AllpT->GetMinimum() -
          (mh1SEPM_Minus_PPMM_AllpT->GetMaximum() - mh1SEPM_Minus_PPMM_AllpT->GetMinimum()) / 5,
      mh1SEPM_Minus_PPMM_AllpT->GetMaximum() +
          (mh1SEPM_Minus_PPMM_AllpT->GetMaximum() - mh1SEPM_Minus_PPMM_AllpT->GetMinimum()) / 3);

  SetAxisSize(mh1SEPM_AllpT, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
  SetAxisSize(mh1SEPPMM_AllpT, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
  SetAxisSize(mh1SEPM_Minus_PPMM_AllpT, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);

  double mixed_event_scale = -999.0;
  double mixed_event_scale_err = -999.0;

  mh1_bkg_shape_AllpT = (TH1F *)mh1SEPPMM_AllpT->Clone(Form("mh1_bkg_shape_AllpT"));
  mixed_event_scale = 1.0;
  mixed_event_scale_err = 0.0;

  SetHistogram(mh1_bkg_shape_AllpT, 20, 3, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_Entries_title(), "");
  SetAxisSize(mh1_bkg_shape_AllpT, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);

  // mh1_bkg_shape_pT[ipt]->Rebin(4);

  mh1SEPM_AllpT->Draw("PE");
  mh1SEPM_AllpT->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);
  mh1_bkg_shape_AllpT->Draw("SAMEPE");

  // Correct ctor: (x1, y1, x2, y2, header, options)
  TLegend *legend = new TLegend(0.55, 0.68, 0.85, 0.90, "", "brNDC");
  legend->SetName("legend"); // optional
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.03);

  // Add entries (use "lep" so points+lines+errors show properly)
  legend->AddEntry(mh1SEPM_AllpT, "Unlike-sign same event", "p");
  legend->AddEntry(mh1_bkg_shape_AllpT, "Like-sign same event", "p");

  // legend->AddEntry(bkg_shape,                 "Mixed events",           "lep");
  // legend->AddEntry(mh1SEPM_Minus_PPMM_pT[ipt],  "Raw J/#psi signal",      "lep");

  legend->Draw();
  DrawLatex(Form("%s,%s", collision_system_PbPb().Data(), collision_energy_1().Data()), 0.17, 0.8,
            22, 0.05, 1);
  DrawLatex("Inclusive J/#psi #rightarrow e^{+}e^{-}", 0.17, 0.75, 22, 0.035, 1);
  DrawLatex(Form("p_{T} > 0 GeV/c, %s", rapidity_center_2().Data()), 0.17, 0.70, 42, 0.035, kBlack);

  pad2->cd();

  mh1_Signal_Minus_Bkg_AllpT = (TH1F *)mh1SEPM_AllpT->Clone(Form("mh1_Signal_Minus_Bkg_AllpT"));
  mh1_Signal_Minus_Bkg_AllpT->Add(mh1_bkg_shape_AllpT, -1);

  CompareMass(*this, Comparison::AllPtSE, mh1SEPM_AllpT, mh1_Signal_Minus_Bkg_AllpT,
              mh1_bkg_shape_AllpT, nullptr, mixed_event_scale, mixed_event_scale_err);

  // name and save
  TString hname = "Signalextraction_pT_All_same_event";

  if (constants::save_signal_extraction_fit_results_same) {
    c->SaveAs(Form("%s/%s.pdf", OutputDir.Data(), hname.Data()));
    c->SaveAs(Form("%s/%s.png", OutputDir.Data(), hname.Data()));
  }

  delete c; // Clean up to avoid memory issues
}

void SignalExtraction::ProjectTo1DpTbin()
{

  for (int ipt = 0; ipt < NpTbin; ++ipt) {

    int pTlow_bin = mh2SEPM->GetYaxis()->FindBin(pTLims[ipt][0] + 1e-6);
    int pThigh_bin = mh2SEPM->GetYaxis()->FindBin(pTLims[ipt][1] - 1e-6);

    // int pTlow_bin=pt_bin_low(ipt);
    // int pThigh_bin=pt_bin_high(ipt);

    // Expect TH1D* from ProjectionX
    mh1SEPM_pT[ipt] = histogram::TakeProjection(
        mh2SEPM->ProjectionX(Form("mh1SEPM_pT_%d", ipt), pTlow_bin, pThigh_bin, "e"));
    mh1SEPP_pT[ipt] = histogram::TakeProjection(
        mh2SEPP->ProjectionX(Form("mh1SEPP_pT_%d", ipt), pTlow_bin, pThigh_bin, "e"));
    mh1SEMM_pT[ipt] = histogram::TakeProjection(
        mh2SEMM->ProjectionX(Form("mh1SEMM_pT_%d", ipt), pTlow_bin, pThigh_bin, "e"));

    if (constants::enable_track_rotation && mh2TRPM) {
      const int low = mh2TRPM->GetYaxis()->FindBin(pTLims[ipt][0] + 1e-6);
      const int high = mh2TRPM->GetYaxis()->FindBin(pTLims[ipt][1] - 1e-6);
      mh1TRPM_pT[ipt] = histogram::TakeProjection(
          mh2TRPM->ProjectionX(Form("mh1TRPM_pT_%d", ipt), low, high, "e"));
    }

    mh1SEPPMM_pT[ipt] = (TH1F *)mh1SEPP_pT[ipt]->Clone(Form("mh1SEPPMM_pT_%d", ipt));
    mh1SEPM_Minus_PPMM_pT[ipt] =
        (TH1F *)mh1SEPM_pT[ipt]->Clone(Form("mh1SEPM_Minus_PPMM_pT_%d", ipt));
    mh1SEPPMM_pT[ipt]->Add(mh1SEMM_pT[ipt]);
    mh1SEPM_Minus_PPMM_pT[ipt]->Add(mh1SEPPMM_pT[ipt], -1);

    // Mixed event histograms
    if (useMixedScale) {
      mh1MEPM_pT[ipt] = histogram::TakeProjection(
          mh2MEPM->ProjectionX(Form("mh1MEPM_pT_%d", ipt), pTlow_bin, pThigh_bin, "e"));
      mh1MEPP_pT[ipt] = histogram::TakeProjection(
          mh2MEPP->ProjectionX(Form("mh1MEPP_pT_%d", ipt), pTlow_bin, pThigh_bin, "e"));
      mh1MEMM_pT[ipt] = histogram::TakeProjection(
          mh2MEMM->ProjectionX(Form("mh1MEMM_pT_%d", ipt), pTlow_bin, pThigh_bin, "e"));

      mh1MEPPMM_pT[ipt] = (TH1F *)mh1MEPP_pT[ipt]->Clone(Form("mh1MEPPMM_pT_%d", ipt));
      mh1MEPPMM_pT[ipt]->Add(mh1MEMM_pT[ipt]);
    }
  }
}

void SignalExtraction::ProjectTo1Dcentralitybin()
{

  for (int icentrality = 0; icentrality < Ncentralitybin; ++icentrality) {

    int centralitylow_bin = mh2SEPM->GetYaxis()->FindBin(centralityLims[icentrality][0] + 1e-6);
    int centralityhigh_bin = mh2SEPM->GetYaxis()->FindBin(centralityLims[icentrality][1] - 1e-6);

    // Expect TH1D* from ProjectionX
    mh1SEPM_centrality[icentrality] = histogram::TakeProjection(mh2SEPM->ProjectionX(
        Form("mh1SEPM_centrality_%d", icentrality), centralitylow_bin, centralityhigh_bin, "e"));
    mh1SEPP_centrality[icentrality] = histogram::TakeProjection(mh2SEPP->ProjectionX(
        Form("mh1SEPP_centrality_%d", icentrality), centralitylow_bin, centralityhigh_bin, "e"));
    mh1SEMM_centrality[icentrality] = histogram::TakeProjection(mh2SEMM->ProjectionX(
        Form("mh1SEMM_centrality_%d", icentrality), centralitylow_bin, centralityhigh_bin, "e"));

    if (constants::enable_track_rotation && mh2TRPM) {
      const int low = mh2TRPM->GetYaxis()->FindBin(centralityLims[icentrality][0] + 1e-6);
      const int high = mh2TRPM->GetYaxis()->FindBin(centralityLims[icentrality][1] - 1e-6);
      mh1TRPM_centrality[icentrality] = histogram::TakeProjection(mh2TRPM->ProjectionX(
          Form("mh1TRPM_centrality_%d", icentrality), low, high, "e"));
    }

    mh1SEPPMM_centrality[icentrality] = (TH1F *)mh1SEPP_centrality[icentrality]->Clone(
        Form("mh1SEPPMM_centrality_%d", icentrality));
    mh1SEPM_Minus_PPMM_centrality[icentrality] = (TH1F *)mh1SEPM_centrality[icentrality]->Clone(
        Form("mh1SEPM_Minus_PPMM_centrality_%d", icentrality));

    mh1SEPPMM_centrality[icentrality]->Add(mh1SEMM_centrality[icentrality]);
    mh1SEPM_Minus_PPMM_centrality[icentrality]->Add(mh1SEPPMM_centrality[icentrality], -1);

    // Mixed event histograms
    if (useMixedScale) {
      mh1MEPM_centrality[icentrality] = histogram::TakeProjection(mh2MEPM->ProjectionX(
          Form("mh1MEPM_centrality_%d", icentrality), centralitylow_bin, centralityhigh_bin, "e"));
      mh1MEPP_centrality[icentrality] = histogram::TakeProjection(mh2MEPP->ProjectionX(
          Form("mh1MEPP_centrality_%d", icentrality), centralitylow_bin, centralityhigh_bin, "e"));
      mh1MEMM_centrality[icentrality] = histogram::TakeProjection(mh2MEMM->ProjectionX(
          Form("mh1MEMM_centrality_%d", icentrality), centralitylow_bin, centralityhigh_bin, "e"));

      mh1MEPPMM_centrality[icentrality] = (TH1F *)mh1MEPP_centrality[icentrality]->Clone(
          Form("mh1MEPPMM_centrality_%d", icentrality));
      mh1MEPPMM_centrality[icentrality]->Add(mh1MEMM_centrality[icentrality]);
    }
  }
}

void SignalExtraction::ProcessMixedEvent()
{
  if (constants::scale_method == 0) {
    return;
  }
  TString OutputDir = Form("%s/fit_results", constants::output_picture_path.Data());
  gSystem->mkdir(OutputDir, kTRUE);

  gStyle->SetOptStat(0);

  if (constants::use_smear_mc_template) {
    file_smear_mc_template = new TFile(SmearTemplateFile());
  }

  constexpr int Nbin = kProjectionBins;
  for (int nbin = 0; nbin < Nbin; ++nbin) {
    mh1SEPM_mixed[nbin] = CloneProjection(mh1SEPM_pT, mh1SEPM_centrality, nbin, "mh1SEPM_mixed");
    mh1SEPP_mixed[nbin] = CloneProjection(mh1SEPP_pT, mh1SEPP_centrality, nbin, "mh1SEPP_mixed");
    mh1SEMM_mixed[nbin] = CloneProjection(mh1SEMM_pT, mh1SEMM_centrality, nbin, "mh1SEMM_mixed");
    mh1SEPPMM_mixed[nbin] = CloneProjection(mh1SEPPMM_pT, mh1SEPPMM_centrality, nbin, "mh1SEPPMM_mixed");
    mh1SEPM_Minus_PPMM_mixed[nbin] =
        CloneProjection(mh1SEPM_Minus_PPMM_pT, mh1SEPM_Minus_PPMM_centrality, nbin, "mh1SEPM_Minus_PPMM_mixed");
    mh1MEPM_mixed[nbin] = CloneProjection(mh1MEPM_pT, mh1MEPM_centrality, nbin, "mh1MEPM_mixed");
    mh1MEPP_mixed[nbin] = CloneProjection(mh1MEPP_pT, mh1MEPP_centrality, nbin, "mh1MEPP_mixed");
    mh1MEMM_mixed[nbin] = CloneProjection(mh1MEMM_pT, mh1MEMM_centrality, nbin, "mh1MEMM_mixed");
    mh1MEPPMM_mixed[nbin] = CloneProjection(mh1MEPPMM_pT, mh1MEPPMM_centrality, nbin, "mh1MEPPMM_mixed");
  }
  mh1significance_mixed = ProjectionSummary("mh1significance_mixed");
  mh1signalToBkgRatio_mixed = ProjectionSummary("mh1signalToBkgRatio_mixed");
  mh1signalCounts_mixed = ProjectionSummary("mh1signalCounts_mixed");
  mh1Chi2OverNDF_mixed = ProjectionSummary("mh1Chi2OverNDF_mixed");
  mh1signalmean_mixed = ProjectionSummary("mh1signalmean_mixed");
  mh1signalsigma_mixed = ProjectionSummary("mh1signalsigma_mixed");
  mh1masswindowcounts_cb = ProjectionSummary("mh1masswindowcounts_cb");
  mh1masswindowcounts_smear_mc = ProjectionSummary("mh1masswindowcounts_smear_mc");
  mh1allcounts_cb = ProjectionSummary("mh1allcounts_cb");
  mh1allcounts_smear_mc = ProjectionSummary("mh1allcounts_smear_mc");
  mh1masswindowefficiency_cb = ProjectionSummary("mh1masswindowefficiency_cb");
  mh1masswindowefficiency_smear_mc = ProjectionSummary("mh1masswindowefficiency_smear_mc");

  for (int nbin = 0; nbin < Nbin; ++nbin) {
    if (constants::use_smear_mc_template)
      f_smear_mc_template = SmearTemplateForBin(*file_smear_mc_template, nbin);

    TCanvas *c =
        new TCanvas(Form("cMixedEventMass%d", nbin), "Mixed event mass projections", 800, 1200);
    TPad *pad1 = new TPad("pad1", "", 0, 0.4, 1, 1);
    TPad *pad2 = new TPad("pad2", "", 0, 0., 1, 0.4);
    SetPad(pad1, 0.14, 0.01, 0.06, 0.0);
    SetPad(pad2, 0.14, 0.01, 0.0, 0.14);
    pad1->Draw();
    pad2->Draw();
    pad1->cd();

    double rebin_factor =
        0.04 / mh1SEPM_mixed[nbin]->GetBinWidth(1); // 0.4 is the mass width in MeV/c^2

    mh1SEPM_mixed[nbin]->Rebin(rebin_factor);
    mh1SEPPMM_mixed[nbin]->Rebin(rebin_factor);
    mh1SEPM_Minus_PPMM_mixed[nbin]->Rebin(rebin_factor);

    mh1MEPM_mixed[nbin]->Rebin(rebin_factor);
    mh1MEPPMM_mixed[nbin]->Rebin(rebin_factor);

    // marker styles (pick any styles you like: 1 = dot, 2 = cross, 3 = star, etc.)
    SetHistogram(mh1SEPM_mixed[nbin], 20, 1, 1.4, 1, 1, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_count_title(), "");
    SetHistogram(mh1SEPPMM_mixed[nbin], 20, 3, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_count_title(), "");
    SetHistogram(mh1SEPM_Minus_PPMM_mixed[nbin], 20, 2, 1.4, 1, 2, 2.0, 505, 505,
                 Histogram_invmass_title(), Histogram_count_title(), "");

    SetHistogram(mh1MEPM_mixed[nbin], 20, 1, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_Entries_title(), "");
    SetHistogram(mh1MEPPMM_mixed[nbin], 20, 2, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_Entries_title(), "");

    SetComparisonRange(*this, mh1SEPM_mixed[nbin], .2, 1.6);
    SetComparisonRange(*this, mh1SEPPMM_mixed[nbin], .2, 1.6);
    SetComparisonRange(*this, mh1SEPM_Minus_PPMM_mixed[nbin], -.4, 1.6);

    SetAxisRange(mh1MEPM_mixed[nbin], mass_min, mass_max,
                 mh1MEPM_mixed[nbin]->GetMinimum() -
                     (mh1MEPM_mixed[nbin]->GetMaximum() - mh1MEPM_mixed[nbin]->GetMinimum()) / 5,
                 mh1MEPM_mixed[nbin]->GetMaximum() +
                     (mh1MEPM_mixed[nbin]->GetMaximum() - mh1MEPM_mixed[nbin]->GetMinimum()) / 3);
    SetAxisRange(
        mh1MEPPMM_mixed[nbin], mass_min, mass_max,
        mh1MEPPMM_mixed[nbin]->GetMinimum() -
            (mh1MEPPMM_mixed[nbin]->GetMaximum() - mh1MEPPMM_mixed[nbin]->GetMinimum()) / 5,
        mh1MEPPMM_mixed[nbin]->GetMaximum() +
            (mh1MEPPMM_mixed[nbin]->GetMaximum() - mh1MEPPMM_mixed[nbin]->GetMinimum()) / 3);

    SetAxisSize(mh1SEPM_mixed[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
    SetAxisSize(mh1SEPPMM_mixed[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
    SetAxisSize(mh1SEPM_Minus_PPMM_mixed[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);

    SetAxisSize(mh1MEPM_mixed[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
    SetAxisSize(mh1MEPPMM_mixed[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);

    double mixed_event_scale = -999.0;
    double mixed_event_scale_err = -999.0;

    Calculate_mix_scale_factor(mh1SEPM_mixed[nbin], mh1SEPPMM_mixed[nbin], mh1MEPM_mixed[nbin],
                               mh1MEPPMM_mixed[nbin], mass_min, mass_max, mass_ex_min, mass_ex_max,
                               mixed_event_scale, mixed_event_scale_err, scale_method);

    mh1_bkg_shape_mixed[nbin] =
        (TH1F *)mh1MEPM_mixed[nbin]->Clone(Form("mh1_bkg_shape_mixed_%d", nbin));
    mh1_bkg_shape_mixed[nbin]->Scale(mixed_event_scale);

    std::cout << " mixed events scale factor for method " << constants::scale_method << " "
              << mixed_event_scale << " +-" << mixed_event_scale_err << std::endl;

    SetHistogram(mh1_bkg_shape_mixed[nbin], 20, 3, 1.4, 1, 3, 2.0, 505, 505,
                 Histogram_invmass_title(), Histogram_Entries_title(), "");
    SetAxisRange(
        mh1_bkg_shape_mixed[nbin], fit_range_min, fit_range_max,
        mh1_bkg_shape_mixed[nbin]->GetMinimum() -
            (mh1_bkg_shape_mixed[nbin]->GetMaximum() - mh1_bkg_shape_mixed[nbin]->GetMinimum()) / 5,
        mh1_bkg_shape_mixed[nbin]->GetMaximum() +
            (mh1_bkg_shape_mixed[nbin]->GetMaximum() - mh1_bkg_shape_mixed[nbin]->GetMinimum()) /
                3);
    SetAxisSize(mh1_bkg_shape_mixed[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);

    mh1SEPM_mixed[nbin]->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);
    mh1SEPM_mixed[nbin]->Draw("PE");

    mh1_bkg_shape_mixed[nbin]->Draw("SAMEPE");

    TLegend *legend = new TLegend(0.55, 0.68, 0.85, 0.90, "", "brNDC");
    legend->SetName("legend"); // optional
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.03);

    legend->AddEntry(mh1SEPM_mixed[nbin], "Unlike-sign same event", "p");

    legend->AddEntry(mh1_bkg_shape_mixed[nbin], "Unlike-sign Mixed events", "p");

    legend->Draw();
    DrawLatex(Form("%s,%s", collision_system_PbPb().Data(), collision_energy_1().Data()), 0.17, 0.8,
              22, 0.05, 1);
    DrawLatex("Inclusive J/#psi #rightarrow e^{+}e^{-}", 0.17, 0.75, 22, 0.035, 1);
    if (projection_type == 0) {
      DrawLatex(Form("%s, %s", pT_Title[nbin].Data(), rapidity_center_2().Data()), 0.17, 0.70, 22,
                0.035, 1);
    } else if (projection_type == 1) {
      DrawLatex(Form("%s, %s", centrality_Title[nbin].Data(), rapidity_center_2().Data()), 0.17,
                0.70, 22, 0.035, 1);
    }

    pad2->cd();

    mh1_Signal_Minus_Bkg_mixed[nbin] =
        (TH1F *)mh1SEPM_mixed[nbin]->Clone(Form("mh1_Signal_Minus_Bkg_mixed_%d", nbin));
    mh1_Signal_Minus_Bkg_mixed[nbin]->Add(mh1_bkg_shape_mixed[nbin], -1);

    const auto fit = CompareMass(*this, Comparison::MixedBin, mh1SEPM_mixed[nbin],
                                 mh1_Signal_Minus_Bkg_mixed[nbin], mh1_bkg_shape_mixed[nbin],
                                 f_smear_mc_template, mixed_event_scale, mixed_event_scale_err);
    f_signal_shape_mixed[nbin] = fit.parts.signal;
    const int bin = nbin + 1;
    FillSummary(mh1significance_mixed, bin, FiniteValue(fit.significance, "significance", nbin),
                FiniteValue(fit.significanceError, "significance_err", nbin));
    FillSummary(mh1signalToBkgRatio_mixed, bin, FiniteValue(fit.ratio, "signalToBkgRatio", nbin),
                FiniteValue(fit.ratioError, "signalToBkgRatio_err", nbin));
    FillSummary(mh1signalCounts_mixed, bin, FiniteValue(fit.signal, "signalCounts", nbin),
                FiniteValue(fit.signalError, "signalCounts_err", nbin));
    mh1Chi2OverNDF_mixed->SetBinContent(bin, fit.chi2Ndf);
    FillSummary(mh1signalmean_mixed, bin, FiniteValue(fit.parts.mean, "Mean", nbin),
                FiniteValue(fit.parts.meanError, "Mean_err", nbin));
    FillSummary(mh1signalsigma_mixed, bin, FiniteValue(fit.parts.sigma, "Sigma", nbin),
                FiniteValue(fit.parts.sigmaError, "Sigma_err", nbin));

    FillSummary(use_smear_mc_template ? mh1masswindowcounts_smear_mc : mh1masswindowcounts_cb,
                bin, fit.fitSignal, fit.fitSignalError);
    FillSummary(use_smear_mc_template ? mh1allcounts_smear_mc : mh1allcounts_cb,
                bin, fit.fitAllMass, fit.fitAllMassError);

    if (constants::save_signal_extraction_fit_results_mixed)
      SaveComparisonBin(*c, OutputDir, "SignalExtraction", nbin);

    mean_initial_value = fit.parts.mean;
    sigma_initial_value = fit.parts.sigma;
    delete c;
  }

  if (constants::use_smear_mc_template) {
    mh1masswindowefficiency_smear_mc->Divide(mh1masswindowcounts_smear_mc, mh1allcounts_smear_mc, 1,
                                             1, "B");
  } else {
    mh1masswindowefficiency_cb->Divide(mh1masswindowcounts_cb, mh1allcounts_cb, 1, 1, "B");
  }
}

void SignalExtraction::Calculate_mix_scale_factor(
    const TH1F *mh1Mass_unlike_se, const TH1F *mh1Mass_like_se, const TH1F *mh1Mass_unlike_me,
    const TH1F *mh1Mass_like_me, Double_t mass_low, Double_t mass_high, Double_t mass_low_ex,
    Double_t mass_high_ex, Double_t &scale_factor, Double_t &scale_factor_err, Int_t scale_method)
{
  if (scale_method < 1 || scale_method > 4) {
    throw std::invalid_argument("Mixed-event scale method must be 1, 2, 3 or 4.");
  }
  const TH1F *signal = scale_method == 1 ? mh1Mass_like_se : mh1Mass_unlike_se;
  const TH1F *background = scale_method == 1 ? mh1Mass_like_me : mh1Mass_unlike_me;
  auto integral = [&](const TH1F &histogram, double &error) {
    const auto *axis = histogram.GetXaxis();
    const int first = axis->FindFixBin(scale_method == 4 ? mass_high_ex : mass_low);
    const int last = axis->FindFixBin(scale_method == 3 ? mass_low_ex : mass_high);
    double counts = 0.0, variance = 0.0;
    const int excluded_first = axis->FindFixBin(mass_low_ex);
    const int excluded_last = axis->FindFixBin(mass_high_ex);
    for (int bin = first; bin <= last; ++bin) {
      if (scale_method == 2 && bin >= excluded_first && bin <= excluded_last)
        continue;
      counts += histogram.GetBinContent(bin);
      variance += std::pow(histogram.GetBinError(bin), 2);
    }
    error = std::sqrt(variance);
    return counts;
  };
  double signal_error = 0.0, background_error = 0.0;
  const double signal_counts = integral(*signal, signal_error);
  const double background_counts = integral(*background, background_error);
  if (background_counts <= 0.0) {
    throw std::domain_error("Cannot normalize mixed events with an empty background window.");
  }
  scale_factor = signal_counts / background_counts;
  scale_factor_err = std::hypot(signal_error / background_counts,
                                scale_factor * background_error / background_counts);
  std::cout << "scale_method = " << scale_method << ", scale_factor = " << scale_factor << " +/- "
            << scale_factor_err << std::endl;
}

void SignalExtraction::PlotinvMassSE()
{

  TString OutputDir = Form("%s/fit_results", constants::output_picture_path.Data());
  gSystem->mkdir(OutputDir, kTRUE);

  gStyle->SetOptStat(0);

  if (constants::use_smear_mc_template) {
    file_smear_mc_template = new TFile(SmearTemplateFile());
  }
  constexpr int Nbin = kProjectionBins;
  for (int nbin = 0; nbin < Nbin; ++nbin) {
    mh1SEPM[nbin] = CloneProjection(mh1SEPM_pT, mh1SEPM_centrality, nbin, "mh1SEPM");
    mh1SEPP[nbin] = CloneProjection(mh1SEPP_pT, mh1SEPP_centrality, nbin, "mh1SEPP");
    mh1SEMM[nbin] = CloneProjection(mh1SEMM_pT, mh1SEMM_centrality, nbin, "mh1SEMM");
    mh1SEPPMM[nbin] = CloneProjection(mh1SEPPMM_pT, mh1SEPPMM_centrality, nbin, "mh1SEPPMM");
    mh1SEPM_Minus_PPMM[nbin] =
        CloneProjection(mh1SEPM_Minus_PPMM_pT, mh1SEPM_Minus_PPMM_centrality, nbin, "mh1SEPM_Minus_PPMM");
  }
  mh1significance = ProjectionSummary("mh1significance");
  mh1signalToBkgRatio = ProjectionSummary("mh1signalToBkgRatio");
  mh1signalCounts = ProjectionSummary("mh1signalCounts");
  mh1Chi2OverNDF = ProjectionSummary("mh1Chi2OverNDF");

  for (int nbin = 0; nbin < Nbin; ++nbin) {
    if (constants::use_smear_mc_template)
      f_smear_mc_template = SmearTemplateForBin(*file_smear_mc_template, nbin);

    TCanvas *c = new TCanvas(Form("cSEMass%d", nbin), "SE mass projections", 800, 1200);

    double rebin_factor = 0.04 / mh1SEPM[nbin]->GetBinWidth(1); // 0.4 is the mass width in MeV/c^2

    // if(projection_type==0){//Mass_pt mass width is 10MeV/c^2,Mass_centrality mass width is
    // 40MeV/c^2
    mh1SEPM[nbin]->Rebin(rebin_factor);
    mh1SEPPMM[nbin]->Rebin(rebin_factor);
    mh1SEPM_Minus_PPMM[nbin]->Rebin(rebin_factor);
    //}
    c->Divide(1, 2);

    // marker styles (pick any styles you like: 1 = dot, 2 = cross, 3 = star, etc.)
    SetHistogram(mh1SEPM[nbin], 20, 1, 1.4, 1, 1, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_count_title(), "");
    SetHistogram(mh1SEPPMM[nbin], 20, 3, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_count_title(), "");
    SetHistogram(mh1SEPM_Minus_PPMM[nbin], 20, 2, 1.4, 1, 2, 2.0, 505, 505,
                 Histogram_invmass_title(), Histogram_count_title(), "");

    // x-axis range on invariant mass
    SetComparisonRange(*this, mh1SEPM[nbin], .2, 1.6);
    SetComparisonRange(*this, mh1SEPPMM[nbin], .2, 1.6);
    SetComparisonRange(*this, mh1SEPM_Minus_PPMM[nbin], -.4, 1.6);

    SetAxisSize(mh1SEPM[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
    SetAxisSize(mh1SEPPMM[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
    SetAxisSize(mh1SEPM_Minus_PPMM[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);

    c->cd(1);
    SetgPad(0.14, 0.01, 0.06, 0.0);
    mh1SEPM[nbin]->Draw();
    mh1SEPM[nbin]->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);
    mh1SEPPMM[nbin]->Draw("same");

    TLegend *leg1 = new TLegend(0.65, 0.54, 0.85, 0.72);
    SetLegend(leg1, 22, 0.042, 0, 0, 0.18);
    leg1->AddEntry(mh1SEPM[nbin], "UnLikeSign", "l");
    leg1->AddEntry(mh1SEPPMM[nbin], "LikeSign", "l");
    leg1->Draw("same");

    DrawLatex(MainLatex(), 0.17, 0.84, 22, 0.057, 1);
    DrawLatex(SubLatex1(), 0.17, 0.76, 22, 0.047, 1);
    if (projection_type == 0) {
      DrawLatex(SubLatex2[nbin], 0.17, 0.68, 22, 0.047, 1);
    }
    if (projection_type == 1) {
      DrawLatex(Form("%s, %s", centrality_Title[nbin].Data(), rapidity_center_2().Data()), 0.17,
                0.70, 22, 0.035, 1);
    }

    c->cd(2);
    SetgPad(0.14, 0.01, 0.0, 0.14);
    mh1SEPM_Minus_PPMM[nbin]->Draw();

    const auto fit = CompareMass(*this, Comparison::SameOrRotatedBin, mh1SEPM[nbin],
                                 mh1SEPM_Minus_PPMM[nbin], mh1SEPPMM[nbin], f_smear_mc_template);
    f_signal_shape[nbin] = fit.parts.signal;
    FillSummary(mh1significance, nbin + 1, fit.significance, fit.significanceError);
    FillSummary(mh1signalToBkgRatio, nbin + 1, fit.ratio, fit.ratioError);
    FillSummary(mh1signalCounts, nbin + 1, fit.signal, fit.signalError);
    mh1Chi2OverNDF->SetBinContent(nbin + 1, fit.chi2Ndf);
    mean_initial_value = fit.parts.mean;
    sigma_initial_value = fit.parts.sigma;

    if (constants::save_signal_extraction_fit_results_same)
      SaveComparisonBin(*c, OutputDir, "invMass", nbin);

    delete c; // Clean up to avoid memory issues
  }
  TCanvas *c_counts = new TCanvas("c_counts", "J/psi Counts", 800, 600);
  c_counts->cd();
  mh1signalCounts->Draw("E");
  c_counts->SaveAs(
      Form("%s/signalCounts_%s.pdf", OutputDir.Data(), projection_type == 0 ? "pT" : "centrality"));
  c_counts->SaveAs(
      Form("%s/signalCounts_%s.png", OutputDir.Data(), projection_type == 0 ? "pT" : "centrality"));
  delete c_counts;
  h1_counts_SE = (TH1F *)mh1signalCounts->Clone("h1_counts_SE");
}

// xyhu_add
void SignalExtraction::PlotinvMassTR()
{
  if (!constants::enable_track_rotation)
    return;

  TString OutputDir = Form("%s/fit_results_track_rotation", constants::output_picture_path.Data());
  gSystem->mkdir(OutputDir, kTRUE);

  gStyle->SetOptStat(0);

  if (constants::use_smear_mc_template) {
    file_smear_mc_template = new TFile(SmearTemplateFile());
  }
  constexpr int Nbin = kProjectionBins;
  std::vector<bool> validTRBin(Nbin, true);
  for (int nbin = 0; nbin < Nbin; ++nbin) {
    mh1SEPM[nbin] = CloneProjection(mh1SEPM_pT, mh1SEPM_centrality, nbin, "mh1SEPM_TR");
    mh1TRPM[nbin] = CloneProjection(mh1TRPM_pT, mh1TRPM_centrality, nbin, "mh1TRPM");

    mh1SEPPMM[nbin] = CloneProjection(mh1SEPPMM_pT, mh1SEPPMM_centrality, nbin, "mh1SEPPMM");
    if (mTRPMAlreadyNormalizedToLikeSign) {
      TH1F *mappedSE =
          RemapMassToReference(mh1SEPM[nbin], mh1TRPM[nbin], Form("mh1SEPM_TR_mapped_%d", nbin));
      TH1F *mappedLS = RemapMassToReference(mh1SEPPMM[nbin], mh1TRPM[nbin],
                                            Form("mh1SEPPMM_TR_mapped_%d", nbin));
      delete mh1SEPM[nbin];
      delete mh1SEPPMM[nbin];
      mh1SEPM[nbin] = mappedSE;
      mh1SEPPMM[nbin] = mappedLS;
    } else {
      double mixed_event_scale = -999.0;
      double mixed_event_scale_err = -999.0;
      Calculate_mix_scale_factor(mh1SEPM[nbin], mh1SEPPMM[nbin], mh1TRPM[nbin], mh1TRPM[nbin],
                                 mass_min, mass_max, mass_ex_min, mass_ex_max, mixed_event_scale,
                                 mixed_event_scale_err, scale_method);
      mh1TRPM[nbin]->Scale(mixed_event_scale);
    }
    validTRBin[nbin] = mh1TRPM[nbin]->Integral() > 0.0;

    mh1SEPM_Minus_TR[nbin] = (TH1F *)mh1SEPM[nbin]->Clone(Form("mh1SEPM_Minus_TRPM_%d", nbin));
    mh1SEPM_Minus_TR[nbin]->Reset();
    mh1SEPM_Minus_TR[nbin]->Add(mh1SEPM[nbin], mh1TRPM[nbin], 1.0, -1.0);
    mh1MEPM_mixed[nbin] = CloneProjection(mh1MEPM_pT, mh1MEPM_centrality, nbin, "mh1MEPM");
    mh1MEPPMM_mixed[nbin] = CloneProjection(mh1MEPPMM_pT, mh1MEPPMM_centrality, nbin, "mh1MEPPMM_mixed");
    if (mTRPMAlreadyNormalizedToLikeSign) {
      TH1F *mappedME = RemapMassToReference(mh1MEPM_mixed[nbin], mh1TRPM[nbin],
                                            Form("mh1MEPM_TR_mapped_%d", nbin));
      delete mh1MEPM_mixed[nbin];
      mh1MEPM_mixed[nbin] = mappedME;
    }
  }
  mh1significance_TR = ProjectionSummary("mh1significance_TR");
  mh1signalToBkgRatio_TR = ProjectionSummary("mh1signalToBkgRatio_TR");
  mh1signalCounts_TR = ProjectionSummary("mh1signalCounts_TR");
  mh1Chi2OverNDF_TR = ProjectionSummary("mh1Chi2OverNDF_TR");

  for (int nbin = 0; nbin < Nbin; ++nbin) {
    if (!validTRBin[nbin]) {
      std::cerr << "[PlotinvMassTR] Skip bin " << nbin
                << ": outside the category-TRPM kinematic coverage or empty." << std::endl;
      mh1significance_TR->SetBinContent(nbin + 1, 0.0);
      mh1signalToBkgRatio_TR->SetBinContent(nbin + 1, 0.0);
      mh1signalCounts_TR->SetBinContent(nbin + 1, 0.0);
      mh1Chi2OverNDF_TR->SetBinContent(nbin + 1, 0.0);
      continue;
    }
    if (constants::use_smear_mc_template)
      f_smear_mc_template = SmearTemplateForBin(*file_smear_mc_template, nbin);

    TCanvas *c = new TCanvas(Form("cSEMass%d", nbin), "SE mass projections", 800, 1200);

    double rebin_factor = 0.04 / mh1SEPM[nbin]->GetBinWidth(1); // 0.4 is the mass width in MeV/c^2

    // if(projection_type==0){//Mass_pt mass width is 10MeV/c^2,Mass_centrality mass width is
    // 40MeV/c^2
    mh1SEPM[nbin]->Rebin(rebin_factor);
    mh1TRPM[nbin]->Rebin(rebin_factor);
    mh1SEPPMM[nbin]->Rebin(rebin_factor);
    mh1SEPM_Minus_TR[nbin]->Rebin(rebin_factor);
    mh1MEPM_mixed[nbin]->Rebin(rebin_factor);
    //}

    c->Divide(1, 2);

    // marker styles (pick any styles you like: 1 = dot, 2 = cross, 3 = star, etc.)
    SetHistogram(mh1SEPM[nbin], 20, 1, 1.4, 1, 1, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_count_title(), "");
    SetHistogram(mh1SEPPMM[nbin], 20, 3, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_count_title(), "");
    SetHistogram(mh1SEPM_Minus_TR[nbin], 20, 2, 1.4, 1, 2, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_count_title(), "");
    SetHistogram(mh1TRPM[nbin], 20, 3, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_count_title(), "");

    // x-axis range on invariant mass
    SetComparisonRange(*this, mh1SEPM[nbin], .2, 1.6);
    SetComparisonRange(*this, mh1SEPPMM[nbin], .2, 1.6);
    SetComparisonRange(*this, mh1SEPM_Minus_TR[nbin], -.4, 1.6);

    SetAxisSize(mh1SEPM[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
    SetAxisSize(mh1SEPPMM[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
    SetAxisSize(mh1SEPM_Minus_TR[nbin], 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);

    // xyhu_add
    TCanvas *c_ratio = new TCanvas(Form("cSEMass_ratio%d", nbin), "TR ratio", 800, 1200);
    c_ratio->Divide(1, 2);

    // Determine the ratio range from statistically useful bins instead of
    // using the broad fixed [0.9, 1.1] range.  Always keep unity visible.
    auto setRatioAxisRange = [&](TH1F *ratioHistogram) {
      double yMin = 1.0;
      double yMax = 1.0;
      bool foundValidBin = false;
      const int firstBin = ratioHistogram->GetXaxis()->FindBin(mass_min);
      const int lastBin = ratioHistogram->GetXaxis()->FindBin(mass_max);
      for (int ibin = firstBin; ibin <= lastBin; ++ibin) {
        const double value = ratioHistogram->GetBinContent(ibin);
        const double error = ratioHistogram->GetBinError(ibin);
        if (!std::isfinite(value) || !std::isfinite(error) || value <= 0.0 || error < 0.0 ||
            error > 0.25 * value) {
          continue;
        }
        yMin = std::min(yMin, value - error);
        yMax = std::max(yMax, value + error);
        foundValidBin = true;
      }

      if (!foundValidBin) {
        SetAxisRange(ratioHistogram, mass_min, mass_max, 0.9, 1.1);
        return;
      }
      const double halfSpan = std::max(0.01, 0.5 * (yMax - yMin));
      const double center = 0.5 * (yMax + yMin);
      const double padding = 1.20 * halfSpan;
      SetAxisRange(ratioHistogram, mass_min, mass_max, center - padding, center + padding);
    };

    c_ratio->cd(1);
    TH1F *h_TRoverlikesign = (TH1F *)mh1TRPM[nbin]->Clone(Form("h_TRoverlikesign_%d", nbin));
    h_TRoverlikesign->Divide(mh1SEPPMM[nbin]);
    SetHistogram(h_TRoverlikesign, 20, 1, 0.8, 1, 1, 2.0, 505, 505, Histogram_invmass_title(),
                 "TR / LikeSign", "");
    setRatioAxisRange(h_TRoverlikesign);
    h_TRoverlikesign->Draw("E");

    TLine *line1 = new TLine(2.0, 1.0, 4.0, 1.0);
    line1->SetLineColor(kRed + 1);
    line1->SetLineWidth(2);
    line1->Draw("same");

    if (projection_type == 1) {
      DrawLatex(Form("Centrality %.0f-%.0f%%", centralityLims[nbin][0], centralityLims[nbin][1]),
                0.20, 0.84, 22, 0.045, 1);
    } else if (projection_type == 0) {
      DrawLatex(Form("%.1f < p_{T} < %.1f GeV/#it{c}", pTLims[nbin][0], pTLims[nbin][1]), 0.20,
                0.84, 22, 0.045, 1);
    }

    c_ratio->cd(2);
    TH1F *h_TRoverunlike = (TH1F *)mh1TRPM[nbin]->Clone(Form("h_TRoverunlike_%d", nbin));
    h_TRoverunlike->Divide(mh1SEPM[nbin]);
    SetHistogram(h_TRoverunlike, 20, 1, 0.8, 1, 1, 2.0, 505, 505, Histogram_invmass_title(),
                 "TR / UnLikeSign", "");
    setRatioAxisRange(h_TRoverunlike);
    h_TRoverunlike->Draw("E");
    line1->Draw("same");

    c_ratio->SaveAs(Form("%s/TR_ratio_%s_%.1f_%.1f.pdf", OutputDir.Data(),
                         projection_type == 0 ? "pT" : "centrality",
                         projection_type == 0 ? pTLims[nbin][0] : centralityLims[nbin][0],
                         projection_type == 0 ? pTLims[nbin][1] : centralityLims[nbin][1]));
    c_ratio->SaveAs(Form("%s/TR_ratio_%s_%.1f_%.1f.png", OutputDir.Data(),
                         projection_type == 0 ? "pT" : "centrality",
                         projection_type == 0 ? pTLims[nbin][0] : centralityLims[nbin][0],
                         projection_type == 0 ? pTLims[nbin][1] : centralityLims[nbin][1]));
    delete c_ratio;

    // xyhu_add end

    c->cd(1);
    SetgPad(0.14, 0.01, 0.06, 0.0);
    mh1SEPM[nbin]->Draw();
    mh1SEPM[nbin]->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);
    mh1TRPM[nbin]->Draw("same");

    TLegend *leg1 = new TLegend(0.65, 0.54, 0.85, 0.72);
    SetLegend(leg1, 22, 0.042, 0, 0, 0.18);
    leg1->AddEntry(mh1SEPM[nbin], "UnLikeSign", "l");
    leg1->AddEntry(mh1TRPM[nbin], "TR likesign scaled", "l");
    leg1->Draw("same");

    DrawLatex(MainLatex(), 0.17, 0.84, 22, 0.057, 1);
    DrawLatex(SubLatex1(), 0.17, 0.76, 22, 0.047, 1);
    if (projection_type == 0) {
      DrawLatex(SubLatex2[nbin], 0.17, 0.68, 22, 0.047, 1);
    }
    if (projection_type == 1) {
      DrawLatex(Form("%s, %s", centrality_Title[nbin].Data(), rapidity_center_2().Data()), 0.17,
                0.70, 22, 0.035, 1);
    }

    c->cd(2);
    SetgPad(0.14, 0.01, 0.0, 0.14);
    mh1SEPM_Minus_TR[nbin]->Draw();

    const auto fit = CompareMass(*this, Comparison::SameOrRotatedBin, mh1SEPM[nbin],
                                 mh1SEPM_Minus_TR[nbin], mh1TRPM[nbin], f_smear_mc_template);
    f_signal_shape_TR[nbin] = fit.parts.signal;
    FillSummary(mh1significance_TR, nbin + 1, fit.significance, fit.significanceError);
    FillSummary(mh1signalToBkgRatio_TR, nbin + 1, fit.ratio, fit.ratioError);
    FillSummary(mh1signalCounts_TR, nbin + 1, fit.signal, fit.signalError);
    mh1Chi2OverNDF_TR->SetBinContent(nbin + 1, fit.chi2Ndf);
    mean_initial_value = fit.parts.mean;
    sigma_initial_value = fit.parts.sigma;

    if (constants::save_signal_extraction_fit_results_same)
      SaveComparisonBin(*c, OutputDir, "invMassTR", nbin);

    delete c; // Clean up to avoid memory issues
  }
  TCanvas *c_counts = new TCanvas("c_counts", "J/psi Counts", 800, 600);
  c_counts->cd();
  mh1signalCounts_TR->Draw("E");
  c_counts->SaveAs(
      Form("%s/signalCounts_%s.pdf", OutputDir.Data(), projection_type == 0 ? "pT" : "centrality"));
  c_counts->SaveAs(
      Form("%s/signalCounts_%s.png", OutputDir.Data(), projection_type == 0 ? "pT" : "centrality"));
  delete c_counts;

  h1_counts_TR = (TH1F *)mh1signalCounts_TR->Clone("h1_counts_TR");
}
// xyhu_end

void SignalExtraction::improved_mixed_event()
{
  if (constants::projection_type == 0 && constants::use_improved_mixed_event_method) {
    for (int ipt = 0; ipt < NpTbin; ipt++) {

      mh1scaled_MEPM[ipt] = new TH1F(
          Form("scaled_MEPM_pt_from_%f_to_%f", pTLims[ipt][0], pTLims[ipt][1]),
          Form("scaled_MEPM_pt_from_%f_to_%f", pTLims[ipt][0], pTLims[ipt][1]), 500, 0.0, 5.0);
      mh1scaled_MEPPMM[ipt] = new TH1F(
          Form("scaled_MEPPMM_pt_from_%f_to_%f", pTLims[ipt][0], pTLims[ipt][1]),
          Form("scaled_MEPPMM_pt_from_%f_to_%f", pTLims[ipt][0], pTLims[ipt][1]), 500, 0.0, 5.0);
      mh1scaled_MEPM[ipt]->Rebin(4);
      mh1scaled_MEPPMM[ipt]->Rebin(4);

      int number_of_histogram = 0;

      TAxis *axisCent_SEPM = mhnSEPM[ipt]->GetAxis(2);
      TAxis *axisVtxZ_SEPM = mhnSEPM[ipt]->GetAxis(3);
      TAxis *axisEP_SEPM = mhnSEPM[ipt]->GetAxis(4);
      TAxis *axisCent_SEPP = mhnSEPP[ipt]->GetAxis(2);
      TAxis *axisVtxZ_SEPP = mhnSEPP[ipt]->GetAxis(3);
      TAxis *axisEP_SEPP = mhnSEPP[ipt]->GetAxis(4);
      TAxis *axisCent_SEMM = mhnSEMM[ipt]->GetAxis(2);
      TAxis *axisVtxZ_SEMM = mhnSEMM[ipt]->GetAxis(3);
      TAxis *axisEP_SEMM = mhnSEMM[ipt]->GetAxis(4);

      TAxis *axisCent_MEPM = mhnMEPM[ipt]->GetAxis(2);
      TAxis *axisVtxZ_MEPM = mhnMEPM[ipt]->GetAxis(3);
      TAxis *axisEP_MEPM = mhnMEPM[ipt]->GetAxis(4);
      TAxis *axisCent_MEPP = mhnMEPP[ipt]->GetAxis(2);
      TAxis *axisVtxZ_MEPP = mhnMEPP[ipt]->GetAxis(3);
      TAxis *axisEP_MEPP = mhnMEPP[ipt]->GetAxis(4);
      TAxis *axisCent_MEMM = mhnMEMM[ipt]->GetAxis(2);
      TAxis *axisVtxZ_MEMM = mhnMEMM[ipt]->GetAxis(3);
      TAxis *axisEP_MEMM = mhnMEMM[ipt]->GetAxis(4);

      mh1mixedfactor_mixing_category[ipt].resize(
          axisVtxZ_SEPM->GetNbins() * axisEP_SEPM->GetNbins(), nullptr);
      for (int ivtxz = 0; ivtxz < axisVtxZ_SEPM->GetNbins(); ivtxz++) {

        for (int iep = 0; iep < axisEP_SEPM->GetNbins(); iep++) {

          mh1mixedfactor_mixing_category[ipt][number_of_histogram] = new TH1F(
              Form("mixedfactor_mixing_category_vtxz_%d_ep_%d_pt_%d", ivtxz + 1, iep + 1, ipt), "",
              axisCent_SEPM->GetNbins(), 0, axisCent_SEPM->GetNbins());
          for (int icent = 0; icent < axisCent_SEPM->GetNbins(); icent++) {
            axisCent_SEPM->SetRange(icent + 1, icent + 1);
            axisVtxZ_SEPM->SetRange(ivtxz + 1, ivtxz + 1);
            axisEP_SEPM->SetRange(iep + 1, iep + 1);

            axisCent_SEPP->SetRange(icent + 1, icent + 1);
            axisVtxZ_SEPP->SetRange(ivtxz + 1, ivtxz + 1);
            axisEP_SEPP->SetRange(iep + 1, iep + 1);

            axisCent_SEMM->SetRange(icent + 1, icent + 1);
            axisVtxZ_SEMM->SetRange(ivtxz + 1, ivtxz + 1);
            axisEP_SEMM->SetRange(iep + 1, iep + 1);

            axisCent_MEPM->SetRange(icent + 1, icent + 1);
            axisVtxZ_MEPM->SetRange(ivtxz + 1, ivtxz + 1);
            axisEP_MEPM->SetRange(iep + 1, iep + 1);

            axisCent_MEPP->SetRange(icent + 1, icent + 1);
            axisVtxZ_MEPP->SetRange(ivtxz + 1, ivtxz + 1);
            axisEP_MEPP->SetRange(iep + 1, iep + 1);

            axisCent_MEMM->SetRange(icent + 1, icent + 1);
            axisVtxZ_MEMM->SetRange(ivtxz + 1, ivtxz + 1);
            axisEP_MEMM->SetRange(iep + 1, iep + 1);

            TH1F *mh1_SEPM_tem = histogram::TakeProjection(mhnSEPM[ipt]->Projection(0));
            TH1F *mh1_SEPP_tem = histogram::TakeProjection(mhnSEPP[ipt]->Projection(0));
            TH1F *mh1_SEMM_tem = histogram::TakeProjection(mhnSEMM[ipt]->Projection(0));
            TH1F *mh1_MEPM_tem = histogram::TakeProjection(mhnMEPM[ipt]->Projection(0));
            TH1F *mh1_MEPP_tem = histogram::TakeProjection(mhnMEPP[ipt]->Projection(0));
            TH1F *mh1_MEMM_tem = histogram::TakeProjection(mhnMEMM[ipt]->Projection(0));

            TH1F *mh1_SEPPMM_tem = (TH1F *)mh1_SEPP_tem->Clone();
            TH1F *mh1_MEPPMM_tem = (TH1F *)mh1_MEPP_tem->Clone();

            mh1_SEPPMM_tem->Add(mh1_SEMM_tem);
            mh1_MEPPMM_tem->Add(mh1_MEMM_tem);

            mh1_SEPM_tem->Rebin(4);
            mh1_SEPPMM_tem->Rebin(4);
            mh1_MEPM_tem->Rebin(4);
            mh1_MEPPMM_tem->Rebin(4);

            double mixed_event_scale = -999.0;
            double mixed_event_scale_err = -999.0;

            Calculate_mix_scale_factor(mh1_SEPM_tem, mh1_SEPPMM_tem, mh1_MEPM_tem, mh1_MEPPMM_tem,
                                       mass_min, mass_max, mass_ex_min, mass_ex_max,
                                       mixed_event_scale, mixed_event_scale_err, scale_method);

            mh1mixedfactor_mixing_category[ipt][number_of_histogram]->GetXaxis()->SetBinLabel(
                icent + 1, Form("vtxz_%d_ep_%d_cent_%d", ivtxz + 1, iep + 1, icent + 1));
            mh1mixedfactor_mixing_category[ipt][number_of_histogram]->SetBinContent(
                icent + 1, mixed_event_scale);
            mh1mixedfactor_mixing_category[ipt][number_of_histogram]->SetBinError(
                icent + 1, mixed_event_scale_err);

            mh1_MEPM_tem->Scale(mixed_event_scale);
            mh1_MEPPMM_tem->Scale(mixed_event_scale);

            mh1scaled_MEPM[ipt]->Add(mh1_MEPM_tem);
            mh1scaled_MEPPMM[ipt]->Add(mh1_MEPPMM_tem);
            for (TH1F *temporary : {mh1_SEPM_tem, mh1_SEPP_tem, mh1_SEMM_tem, mh1_MEPM_tem,
                                    mh1_MEPP_tem, mh1_MEMM_tem, mh1_SEPPMM_tem, mh1_MEPPMM_tem}) {
              delete temporary;
            }
          }
          number_of_histogram++;
        }
      }
    }
  }

  if (constants::projection_type == 1 && constants::use_improved_mixed_event_method) {
    for (int icentrality = 0; icentrality < Ncentralitybin; icentrality++) {
      mh1scaled_MEPM[icentrality] =
          new TH1F(Form("scaled_MEPM_cent_from_%f_to_%f", centralityLims[icentrality][0],
                        centralityLims[icentrality][1]),
                   Form("scaled_MEPM_cent_from_%f_to_%f", centralityLims[icentrality][0],
                        centralityLims[icentrality][1]),
                   500, 0.0, 5.0);
      mh1scaled_MEPPMM[icentrality] =
          new TH1F(Form("scaled_MEPPMM_cent_from_%f_to_%f", centralityLims[icentrality][0],
                        centralityLims[icentrality][1]),
                   Form("scaled_MEPPMM_cent_from_%f_to_%f", centralityLims[icentrality][0],
                        centralityLims[icentrality][1]),
                   500, 0.0, 5.0);
      mh1scaled_MEPM[icentrality]->Rebin(4);
      mh1scaled_MEPPMM[icentrality]->Rebin(4);

      int number_of_histogram = 0;

      TAxis *axisvtxz_SEPM = mhnSEPM[icentrality]->GetAxis(2);
      TAxis *axisep_SEPM = mhnSEPM[icentrality]->GetAxis(3);
      TAxis *axisvtxz_SEPP = mhnSEPP[icentrality]->GetAxis(2);
      TAxis *axisep_SEPP = mhnSEPP[icentrality]->GetAxis(3);
      TAxis *axisvtxz_SEMM = mhnSEMM[icentrality]->GetAxis(2);
      TAxis *axisep_SEMM = mhnSEMM[icentrality]->GetAxis(3);

      TAxis *axisvtxz_MEPM = mhnMEPM[icentrality]->GetAxis(2);
      TAxis *axisep_MEPM = mhnMEPM[icentrality]->GetAxis(3);
      TAxis *axisvtxz_MEPP = mhnMEPP[icentrality]->GetAxis(2);
      TAxis *axisep_MEPP = mhnMEPP[icentrality]->GetAxis(3);
      TAxis *axisvtxz_MEMM = mhnMEMM[icentrality]->GetAxis(2);
      TAxis *axisep_MEMM = mhnMEMM[icentrality]->GetAxis(3);

      mh1mixedfactor_mixing_category[icentrality].resize(axisvtxz_SEPM->GetNbins(), nullptr);
      for (int ivtxz = 0; ivtxz < axisvtxz_SEPM->GetNbins(); ivtxz++) {
        mh1mixedfactor_mixing_category[icentrality][number_of_histogram] =
            new TH1F(Form("mixedfactor_mixing_category_vtxz_%d_cent_%d", ivtxz + 1, icentrality),
                     "", axisep_SEPM->GetNbins(), 0, axisep_SEPM->GetNbins());
        for (int iep = 0; iep < axisep_SEPM->GetNbins(); iep++) {
          axisvtxz_SEPM->SetRange(ivtxz + 1, ivtxz + 1);
          axisep_SEPM->SetRange(iep + 1, iep + 1);

          axisvtxz_SEPP->SetRange(ivtxz + 1, ivtxz + 1);
          axisep_SEPP->SetRange(iep + 1, iep + 1);

          axisvtxz_SEMM->SetRange(ivtxz + 1, ivtxz + 1);
          axisep_SEMM->SetRange(iep + 1, iep + 1);

          axisvtxz_MEPM->SetRange(ivtxz + 1, ivtxz + 1);
          axisep_MEPM->SetRange(iep + 1, iep + 1);

          axisvtxz_MEPP->SetRange(ivtxz + 1, ivtxz + 1);
          axisep_MEPP->SetRange(iep + 1, iep + 1);

          axisvtxz_MEMM->SetRange(ivtxz + 1, ivtxz + 1);
          axisep_MEMM->SetRange(iep + 1, iep + 1);

          TH1F *mh1_SEPM_tem = histogram::TakeProjection(mhnSEPM[icentrality]->Projection(0));
          TH1F *mh1_SEPP_tem = histogram::TakeProjection(mhnSEPP[icentrality]->Projection(0));
          TH1F *mh1_SEMM_tem = histogram::TakeProjection(mhnSEMM[icentrality]->Projection(0));
          TH1F *mh1_MEPM_tem = histogram::TakeProjection(mhnMEPM[icentrality]->Projection(0));
          TH1F *mh1_MEPP_tem = histogram::TakeProjection(mhnMEPP[icentrality]->Projection(0));
          TH1F *mh1_MEMM_tem = histogram::TakeProjection(mhnMEMM[icentrality]->Projection(0));

          TH1F *mh1_SEPPMM_tem = (TH1F *)mh1_SEPP_tem->Clone();
          TH1F *mh1_MEPPMM_tem = (TH1F *)mh1_MEPP_tem->Clone();

          mh1_SEPPMM_tem->Add(mh1_SEMM_tem);
          mh1_MEPPMM_tem->Add(mh1_MEMM_tem);

          mh1_SEPM_tem->Rebin(4);
          mh1_SEPPMM_tem->Rebin(4);
          mh1_MEPM_tem->Rebin(4);
          mh1_MEPPMM_tem->Rebin(4);

          double mixed_event_scale = -999.0;
          double mixed_event_scale_err = -999.0;

          Calculate_mix_scale_factor(mh1_SEPM_tem, mh1_SEPPMM_tem, mh1_MEPM_tem, mh1_MEPPMM_tem,
                                     mass_min, mass_max, mass_ex_min, mass_ex_max,
                                     mixed_event_scale, mixed_event_scale_err, scale_method);

          mh1mixedfactor_mixing_category[icentrality][number_of_histogram]->GetXaxis()->SetBinLabel(
              iep + 1, Form("vtxz_%d_ep_%d_cent_from_%f_to_%f", ivtxz + 1, iep + 1,
                            centralityLims[icentrality][0], centralityLims[icentrality][1]));
          mh1mixedfactor_mixing_category[icentrality][number_of_histogram]->SetBinContent(
              iep + 1, mixed_event_scale);
          mh1mixedfactor_mixing_category[icentrality][number_of_histogram]->SetBinError(
              iep + 1, mixed_event_scale_err);

          mh1_MEPM_tem->Scale(mixed_event_scale);
          mh1_MEPPMM_tem->Scale(mixed_event_scale);

          mh1scaled_MEPM[icentrality]->Add(mh1_MEPM_tem);
          mh1scaled_MEPPMM[icentrality]->Add(mh1_MEPPMM_tem);
          for (TH1F *temporary : {mh1_SEPM_tem, mh1_SEPP_tem, mh1_SEMM_tem, mh1_MEPM_tem,
                                  mh1_MEPP_tem, mh1_MEMM_tem, mh1_SEPPMM_tem, mh1_MEPPMM_tem}) {
            delete temporary;
          }
        }

        number_of_histogram++;
      }
    }
  }
}

void SignalExtraction::SaveResults()
{
  Output->cd();
  if (constants::projection_type == 0) {
    Output->mkdir("pT-results");
    Output->mkdir("pT-results/same-event-results");
    Output->cd("pT-results/same-event-results");
    for (int ipt = 0; ipt < NpTbin; ++ipt) {
      if (f_signal_shape[ipt] == nullptr || mh1SEPM_Minus_PPMM_pT[ipt] == nullptr)
        continue;
      f_signal_shape[ipt]->Write(Form("signal_shape_pT_%d", ipt));
      mh1SEPM_Minus_PPMM_pT[ipt]->Write();
    }
    if (constants::projection_type == 0) {
      if (mh1significance != nullptr) {
        mh1significance->Write();
        mh1signalToBkgRatio->Write();
        mh1signalCounts->Write();
        mh1Chi2OverNDF->Write();
      }
    }
    Output->cd("../../");

    if (constants::enable_track_rotation) {
      Output->mkdir("pT-results/track-rotation-results");
      Output->cd("pT-results/track-rotation-results");
      for (int ipt = 0; ipt < NpTbin; ++ipt) {
        if (f_signal_shape_TR[ipt] != nullptr)
          f_signal_shape_TR[ipt]->Write(Form("signal_shape_TR_pT_%d", ipt));
        if (mh1TRPM[ipt] != nullptr)
          mh1TRPM[ipt]->Write(Form("track_rotation_pT_%d", ipt));
        if (mh1SEPM_Minus_TR[ipt] != nullptr)
          mh1SEPM_Minus_TR[ipt]->Write(Form("unlike_minus_track_rotation_pT_%d", ipt));
      }
      if (mh1significance_TR != nullptr) {
        mh1significance_TR->Write();
        mh1signalToBkgRatio_TR->Write();
        mh1signalCounts_TR->Write();
        mh1Chi2OverNDF_TR->Write();
      }
      Output->cd("../../");
    }

    if (constants::scale_method == 0) {
      Output->Flush(); // Closed by the owner after subsequent LS outputs.
    } else {
      Output->mkdir("pT-results/mixed-event-results");
      Output->cd("pT-results/mixed-event-results");
      for (int ipt = 0; ipt < NpTbin; ++ipt) {
        f_signal_shape_mixed[ipt]->Write(Form("signal_shape_mixed_pT_%d", ipt));
      }
      mh1significance_mixed->Write();
      mh1signalToBkgRatio_mixed->Write();
      mh1signalCounts_mixed->Write();
      mh1Chi2OverNDF_mixed->Write();
      if (!constants::use_smear_mc_template) {
        mh1signalmean_mixed->Write();
        mh1signalsigma_mixed->Write();
        mh1masswindowefficiency_cb->Write();
        mh1masswindowcounts_cb->Write();
        mh1allcounts_cb->Write();
      } else {
        mh1masswindowefficiency_smear_mc->Write();
        mh1masswindowcounts_smear_mc->Write();
        mh1allcounts_smear_mc->Write();
      }
      Output->cd("../../");
      // Only write ratio histograms if they were initialized (i.e., if AllpTinvmass() was called)
      if (use_all_pT_invmass) {
        mh1_ratio_SEPM_to_SEPPMM->Write();
        mh1_ratio_MEPM_to_MEPPMM->Write();
        mh1_ratio_SEPM_to_MEPM->Write();
        mh1_ratio_SEPPMM_to_MEPPMM->Write();
      }

      // Only write improved mixed-event histograms if they were allocated (e.g. by AllpTinvmass();
      // skipped in sys runs)
      if (constants::use_improved_mixed_event_method && mh1scaled_MEPM[0] != nullptr) {
        Output->mkdir("pT-results/improved-mixed-event-results");
        Output->mkdir("pT-results/improved-mixed-event-results/mixedfactor-mixing-category");
        Output->cd("pT-results/improved-mixed-event-results");
        for (int ipt = 0; ipt < NpTbin; ++ipt) {
          mh1scaled_MEPM[ipt]->Write();
          mh1scaled_MEPPMM[ipt]->Write();
          Output->cd("pT-results/improved-mixed-event-results/mixedfactor-mixing-category");
          for (size_t i = 0; i < mh1mixedfactor_mixing_category[ipt].size(); ++i) {
            mh1mixedfactor_mixing_category[ipt][i]->Write();
          }
          Output->cd("pT-results/improved-mixed-event-results");
        }
      }
      Output->Flush(); // Closed by the owner after subsequent LS outputs.
    }
  } else {
    Output->mkdir("centrality-results");
    Output->mkdir("centrality-results/same-event-results");
    Output->cd("centrality-results/same-event-results");
    for (int icentrality = 0; icentrality < Ncentralitybin; ++icentrality) {
      if (f_signal_shape[icentrality] == nullptr ||
          mh1SEPM_Minus_PPMM_centrality[icentrality] == nullptr)
        continue;
      f_signal_shape[icentrality]->Write(Form("signal_shape_centrality_%d", icentrality));
      mh1SEPM_Minus_PPMM_centrality[icentrality]->Write();
    }
    if (constants::projection_type == 1) {
      if (mh1significance != nullptr) {
        mh1significance->Write();
        mh1signalToBkgRatio->Write();
        mh1signalCounts->Write();
        mh1Chi2OverNDF->Write();
      }
    }
    Output->cd("../../");

    if (constants::enable_track_rotation) {
      Output->mkdir("centrality-results/track-rotation-results");
      Output->cd("centrality-results/track-rotation-results");
      for (int icentrality = 0; icentrality < Ncentralitybin; ++icentrality) {
        if (f_signal_shape_TR[icentrality] != nullptr)
          f_signal_shape_TR[icentrality]->Write(Form("signal_shape_TR_centrality_%d", icentrality));
        if (mh1TRPM[icentrality] != nullptr)
          mh1TRPM[icentrality]->Write(Form("track_rotation_centrality_%d", icentrality));
        if (mh1SEPM_Minus_TR[icentrality] != nullptr)
          mh1SEPM_Minus_TR[icentrality]->Write(
              Form("unlike_minus_track_rotation_centrality_%d", icentrality));
      }
      if (mh1significance_TR != nullptr) {
        mh1significance_TR->Write();
        mh1signalToBkgRatio_TR->Write();
        mh1signalCounts_TR->Write();
        mh1Chi2OverNDF_TR->Write();
      }
      Output->cd("../../");
    }

    if (constants::scale_method == 0) {
      Output->Flush(); // Closed by the owner after subsequent LS outputs.
    } else {
      Output->mkdir("centrality-results/mixed-event-results");
      Output->cd("centrality-results/mixed-event-results");
      for (int icentrality = 0; icentrality < Ncentralitybin; ++icentrality) {
        f_signal_shape_mixed[icentrality]->Write(
            Form("signal_shape_mixed_centrality_%d", icentrality));
      }
      mh1significance_mixed->Write();
      mh1signalToBkgRatio_mixed->Write();
      mh1signalCounts_mixed->Write();
      mh1Chi2OverNDF_mixed->Write();
      if (!constants::use_smear_mc_template) {
        mh1signalmean_mixed->Write();
        mh1signalsigma_mixed->Write();
        mh1masswindowefficiency_cb->Write();
        mh1masswindowcounts_cb->Write();
        mh1allcounts_cb->Write();
      } else {
        mh1masswindowefficiency_smear_mc->Write();
        mh1masswindowcounts_smear_mc->Write();
        mh1allcounts_smear_mc->Write();
      }
      Output->cd("../../");

      // Only write improved mixed-event histograms if they were allocated
      if (constants::use_improved_mixed_event_method && mh1scaled_MEPM[0] != nullptr) {
        Output->mkdir("centrality-results/improved-mixed-event-results");
        Output->mkdir(
            "centrality-results/improved-mixed-event-results/mixedfactor-mixing-category");
        Output->cd("centrality-results/improved-mixed-event-results");
        for (int icentrality = 0; icentrality < Ncentralitybin; ++icentrality) {
          mh1scaled_MEPM[icentrality]->Write();
          mh1scaled_MEPPMM[icentrality]->Write();
          Output->cd("centrality-results/improved-mixed-event-results/mixedfactor-mixing-category");
          for (size_t i = 0; i < mh1mixedfactor_mixing_category[icentrality].size(); ++i) {
            mh1mixedfactor_mixing_category[icentrality][i]->Write();
          }
          Output->cd("centrality-results/improved-mixed-event-results");
        }
      }
      Output->Flush(); // Closed by the owner after subsequent LS outputs.
    }
  }
}

double SignalExtraction::ShiftHistogramPositive(TH1F *h, double margin)
{
  if (!h) {
    std::cerr << "Error: null histogram in ShiftHistogramPositive()" << std::endl;
    return 0.0;
  }

  double minVal = 1e30;

  for (int ibin = 1; ibin <= h->GetNbinsX(); ++ibin) {
    double c = h->GetBinContent(ibin);
    if (c < minVal) {
      minVal = c;
    }
  }

  double shift = 0.0;

  if (minVal < 0.0) {
    shift = -minVal + margin;

    for (int ibin = 1; ibin <= h->GetNbinsX(); ++ibin) {
      h->SetBinContent(ibin, h->GetBinContent(ibin) + shift);
      // error 不变
    }
  }

  return shift;
}

void SignalExtraction::draw2histcompare()
{
  if (!constants::enable_track_rotation)
    return;

  if (!h1_counts_SE || !h1_counts_TR) {
    std::cerr << "[draw2histcompare] Missing SE or TR counts histogram." << std::endl;
    return;
  }

  // Do not let a failed fit (and its invalid covariance error) determine the
  // plot scale.  Change this value if a looser/tighter selection is desired.
  constexpr double maxRelativeError = 0.50;

  TString OutputDir = Form("%s/fit_results_track_rotation", constants::output_picture_path.Data());
  TCanvas *c = new TCanvas("c", "Two Histograms", 800, 600);
  gStyle->SetOptStat(0);
  c->Divide(1, 2);

  std::vector<double> x, ex, se, ese, tr, etr, ratio, eratio;
  double countsMax = 0.0;
  double ratioMin = std::numeric_limits<double>::infinity();
  double ratioMax = -std::numeric_limits<double>::infinity();
  const int nBins = std::min(h1_counts_SE->GetNbinsX(), h1_counts_TR->GetNbinsX());

  for (int ibin = 1; ibin <= nBins; ++ibin) {
    const double seValue = h1_counts_SE->GetBinContent(ibin);
    const double seError = h1_counts_SE->GetBinError(ibin);
    const double trValue = h1_counts_TR->GetBinContent(ibin);
    const double trError = h1_counts_TR->GetBinError(ibin);
    const bool valid = std::isfinite(seValue) && std::isfinite(seError) && std::isfinite(trValue) &&
                       std::isfinite(trError) && seValue > 0.0 && trValue > 0.0 && seError >= 0.0 &&
                       trError >= 0.0 && seError / std::abs(seValue) <= maxRelativeError &&
                       trError / std::abs(trValue) <= maxRelativeError;
    if (!valid) {
      std::cerr << "[draw2histcompare] Skip bin " << ibin << ": SE = " << seValue << " +/- "
                << seError << ", TR = " << trValue << " +/- " << trError << std::endl;
      continue;
    }

    const double ratioValue = seValue / trValue;
    const double ratioError = ratioValue * std::hypot(seError / seValue, trError / trValue);
    x.push_back(h1_counts_SE->GetXaxis()->GetBinCenter(ibin));
    ex.push_back(0.0);
    se.push_back(seValue);
    ese.push_back(seError);
    tr.push_back(trValue);
    etr.push_back(trError);
    ratio.push_back(ratioValue);
    eratio.push_back(ratioError);
    countsMax = std::max(countsMax, std::max(seValue + seError, trValue + trError));
    ratioMin = std::min(ratioMin, ratioValue - ratioError);
    ratioMax = std::max(ratioMax, ratioValue + ratioError);
  }

  TH1F *countsFrame = static_cast<TH1F *>(h1_counts_SE->Clone("counts_compare_frame"));
  countsFrame->Reset("ICES");
  countsFrame->SetDirectory(nullptr);
  countsFrame->GetXaxis()->SetTitle(projection_type == 0 ? "p_{T}(GeV/c)" : "centrality");
  countsFrame->GetYaxis()->SetTitle("Counts");
  countsFrame->SetMinimum(0.0);
  countsFrame->SetMaximum(countsMax > 0.0 ? 1.15 * countsMax : 1.0);

  TGraphErrors *graphSE = new TGraphErrors(x.size(), x.data(), se.data(), ex.data(), ese.data());
  TGraphErrors *graphTR = new TGraphErrors(x.size(), x.data(), tr.data(), ex.data(), etr.data());
  graphSE->SetMarkerStyle(20);
  graphSE->SetMarkerSize(0.9);
  graphSE->SetMarkerColor(kBlack);
  graphSE->SetLineColor(kBlack);
  graphTR->SetMarkerStyle(21);
  graphTR->SetMarkerSize(0.9);
  graphTR->SetMarkerColor(kRed + 1);
  graphTR->SetLineColor(kRed + 1);

  c->cd(1);
  countsFrame->Draw();
  graphSE->Draw("P SAME");
  graphTR->Draw("P SAME");
  auto leg = new TLegend(0.57, 0.67, 0.95, 0.77);
  leg->SetBorderSize(0);
  leg->AddEntry(graphSE, "Counts_SE", "pe");
  leg->AddEntry(graphTR, "Counts_TR", "pe");
  leg->Draw("same");

  c->cd(2);
  TH1F *ratioFrame = static_cast<TH1F *>(countsFrame->Clone("ratio_compare_frame"));
  ratioFrame->GetYaxis()->SetTitle("Counts_SE / Counts_TR");
  const double ratioPadding = std::isfinite(ratioMin) && std::isfinite(ratioMax)
                                  ? std::max(0.10, 0.15 * (ratioMax - ratioMin))
                                  : 0.20;
  ratioFrame->SetMinimum(std::isfinite(ratioMin) ? std::max(0.0, ratioMin - ratioPadding) : 0.0);
  ratioFrame->SetMaximum(std::isfinite(ratioMax) ? ratioMax + ratioPadding : 2.0);
  ratioFrame->Draw();
  TGraphErrors *graphRatio =
      new TGraphErrors(x.size(), x.data(), ratio.data(), ex.data(), eratio.data());
  graphRatio->SetMarkerStyle(20);
  graphRatio->SetMarkerSize(0.9);
  graphRatio->SetMarkerColor(kBlack);
  graphRatio->SetLineColor(kBlack);
  graphRatio->Draw("P SAME");
  TLine *line1 =
      new TLine(ratioFrame->GetXaxis()->GetXmin(), 1.0, ratioFrame->GetXaxis()->GetXmax(), 1.0);
  line1->SetLineColor(kRed + 1);
  line1->SetLineWidth(2);
  line1->Draw("same");

  c->SaveAs(Form("%s/compare_%s_vs_%s.pdf", OutputDir.Data(), "Counts_SE", "Counts_TR"));
  c->SaveAs(Form("%s/compare_%s_vs_%s.png", OutputDir.Data(), "Counts_SE", "Counts_TR"));
  delete graphRatio;
  delete line1;
  delete ratioFrame;
  delete leg;
  delete graphTR;
  delete graphSE;
  delete countsFrame;
  delete c;
}

THnBase *SignalExtraction::TRhistogramRFactorCorrection()
{
  if (!constants::enable_track_rotation)
    return nullptr;

  TDirectory *directory = InputData->GetDirectory("analysis-same-event-pairing");
  THashList *hash_list = (THashList *)directory->Get("output");
  TList *list = (TList *)hash_list->FindObject("PairsBarrelTR_MEPM_ElectronTrackSelection_Final");
  THnBase *mh6TR_MEPM = list ? (THnBase *)list->FindObject(mh6TRPM->GetName()) : nullptr;

  if (!mh6TR_MEPM) {
    std::cout << "Cannot apply TR R-factor correction: missing "
              << "PairsBarrelTR_MEPM_ElectronTrackSelection_Final/" << mh6TRPM->GetName()
              << std::endl;
    return nullptr;
  }

  Int_t Ndim = mh6TRPM->GetNdimensions();
  for (THnBase *histogram : {mh6MEPM, mh6TR_MEPM}) {
    if (!histogram::SameBinning(*mh6TRPM, *histogram)) {
      std::cerr << "TR, MEPM and TR_MEPM must have identical binning." << std::endl;
      return nullptr;
    }
  }

  THnBase *mh6TRPM_corrected =
      (THnBase *)mh6TRPM->Clone(Form("%s_TR_RFactor_corrected", mh6TRPM->GetName()));
  mh6TRPM_corrected->Sumw2();
  std::vector<Int_t> coordinate(Ndim, 1);
  Long64_t empty_ME_bins = 0;

  std::function<void(Int_t)> correctBin;
  correctBin = [&](Int_t axis) {
    if (axis < Ndim) {
      Int_t Nbins = mh6TRPM->GetAxis(axis)->GetNbins();
      // Include mass flow bins because BuildCategoryScaledTR also returns them.
      Int_t bin_min = axis == 1 || axis == 2 ? 1 : 0;
      Int_t bin_max = axis == 1 || axis == 2 ? Nbins : Nbins + 1;
      for (Int_t ibin = bin_min; ibin <= bin_max; ++ibin) {
        coordinate[axis] = ibin;
        correctBin(axis + 1);
      }
      return;
    }

    Double_t TR_MEPM = mh6TR_MEPM->GetBinContent(coordinate.data());
    if (TR_MEPM == 0.0) {
      empty_ME_bins++;
      return;
    }

    Double_t TR_MEPM_err = mh6TR_MEPM->GetBinError(coordinate.data());
    Double_t MEPM = mh6MEPM->GetBinContent(coordinate.data());
    Double_t MEPM_err = mh6MEPM->GetBinError(coordinate.data());
    Double_t TR = mh6TRPM->GetBinContent(coordinate.data());
    Double_t TR_err = mh6TRPM->GetBinError(coordinate.data());
    Double_t R_factor = MEPM / TR_MEPM;
    Double_t R_factor_err = std::sqrt(std::pow(MEPM_err / TR_MEPM, 2) +
                                      std::pow(MEPM * TR_MEPM_err / (TR_MEPM * TR_MEPM), 2));

    mh6TRPM_corrected->SetBinContent(coordinate.data(), TR * R_factor);
    mh6TRPM_corrected->SetBinError(coordinate.data(), std::sqrt(std::pow(TR_err * R_factor, 2) +
                                                                std::pow(TR * R_factor_err, 2)));
  };

  correctBin(0);
  std::cout << "Applied TR correction MEPM/TR_MEPM using " << mh6TRPM->GetName()
            << "; kept R=1 for " << empty_ME_bins << " bins with empty TR_MEPM content."
            << std::endl;
  return mh6TRPM_corrected;
}

TH1F *SignalExtraction::BuildCategoryScaledTR(Double_t pt_min, Double_t pt_max,
                                              Double_t centrality_min, Double_t centrality_max,
                                              const TString &histogram_name, THnBase *histogram_TR)
{
  if (!constants::enable_track_rotation)
    return nullptr;

  return BuildCategoryScaledBackground(histogram_TR ? histogram_TR : mh6TRPM, mh6SEPM, true, pt_min,
                                       pt_max, centrality_min, centrality_max, histogram_name,
                                       "TRPM");
}

TH1F *SignalExtraction::BuildCategoryScaledBackground(
    THnBase *source, THnBase *normalization_target, bool use_sidebands, Double_t pt_min,
    Double_t pt_max, Double_t centrality_min, Double_t centrality_max,
    const TString &histogram_name, const TString &background_name, TGraphErrors *category_scales,
    const TString &qaOutputDirectory)
{
  // Only the requested ME/TR paths pass SEPM. Keep the raw-LS comparison
  // on its existing full-window normalization.
  const Double_t sideband_min = 1.8;
  const Double_t sideband_max = 4.2;
  TAxis *mass_axis = source->GetAxis(0);
  const TArrayD *mass_bins = mass_axis->GetXbins();
  TH1F *mh1Background_scaled = nullptr;

  if (mass_bins->GetSize() > 0) {
    mh1Background_scaled =
        new TH1F(Form("mh1%s_scaled_%s", background_name.Data(), histogram_name.Data()),
                 source->GetTitle(), mass_axis->GetNbins(), mass_bins->GetArray());
  } else {
    mh1Background_scaled = new TH1F(
        Form("mh1%s_scaled_%s", background_name.Data(), histogram_name.Data()), source->GetTitle(),
        mass_axis->GetNbins(), mass_axis->GetXmin(), mass_axis->GetXmax());
  }
  mh1Background_scaled->SetDirectory(nullptr);
  mh1Background_scaled->Sumw2();

  Int_t pt_bin_min = source->GetAxis(1)->FindBin(pt_min + 1e-6);
  Int_t pt_bin_max = source->GetAxis(1)->FindBin(pt_max - 1e-6);
  Int_t centrality_bin_min = source->GetAxis(2)->FindBin(centrality_min + 1e-6);
  Int_t centrality_bin_max = source->GetAxis(2)->FindBin(centrality_max - 1e-6);
  Int_t mass_bin_min = mass_axis->FindBin(use_sidebands ? sideband_min + 1e-6 : mass_min);
  Int_t mass_bin_max = mass_axis->FindBin(use_sidebands ? sideband_max - 1e-6 : mass_max);
  const Int_t excluded_bin_min = mass_axis->FindBin(mass_ex_min);
  const Int_t excluded_bin_max = mass_axis->FindBin(mass_ex_max);
  auto isSidebandBin = [&](Int_t bin) {
    return bin >= mass_bin_min && bin <= mass_bin_max &&
           (bin < excluded_bin_min || bin > excluded_bin_max);
  };

  Int_t Ndim = source->GetNdimensions();
  std::vector<Int_t> coordinate(Ndim, 1);
  Long64_t scaled_categories = 0;
  Long64_t skipped_categories = 0;
  Double_t scale_min = std::numeric_limits<Double_t>::infinity();
  Double_t scale_max = -std::numeric_limits<Double_t>::infinity();
  Double_t inclusive_sideband_counts = 0.0;
  TGraphErrors local_category_scales;
  TGraphErrors *scales = category_scales ? category_scales : &local_category_scales;
  if (use_sidebands) {
    scales->Set(0);
    if (!category_scales) {
      scales->SetName(Form("%s_category_scales_%s", background_name.Data(), histogram_name.Data()));
    }
    scales->SetTitle("SE unlike-sign sideband normalization;Category Index;#alpha_{c}");
  }

  Long64_t category = -1;
  std::function<void(Int_t)> scaleCategory;
  scaleCategory = [&](Int_t axis) {
    if (axis < Ndim) {
      Int_t Nbins = source->GetAxis(axis)->GetNbins();
      for (Int_t ibin = 0; ibin <= Nbins + 1; ++ibin) {
        coordinate[axis] = ibin;
        scaleCategory(axis + 1);
      }
      return;
    }

    ++category;
    Double_t background_counts = 0.0;
    Double_t background_counts_err2 = 0.0;
    Double_t target_counts = 0.0;
    Double_t target_counts_err2 = 0.0;

    for (Int_t imass = mass_bin_min; imass <= mass_bin_max; ++imass) {
      if (use_sidebands && !isSidebandBin(imass))
        continue;
      coordinate[0] = imass;
      for (Int_t ipt = pt_bin_min; ipt <= pt_bin_max; ++ipt) {
        coordinate[1] = ipt;
        for (Int_t icent = centrality_bin_min; icent <= centrality_bin_max; ++icent) {
          coordinate[2] = icent;

          Double_t background = source->GetBinContent(coordinate.data());
          Double_t background_err = source->GetBinError(coordinate.data());
          Double_t target = normalization_target->GetBinContent(coordinate.data());
          Double_t target_err = normalization_target->GetBinError(coordinate.data());

          background_counts += background;
          background_counts_err2 += background_err * background_err;
          target_counts += target;
          target_counts_err2 += target_err * target_err;
        }
      }
    }

    // The inclusive numerator also contains categories with no background
    // sideband support; beta restores their contribution to the total yield.
    if (use_sidebands)
      inclusive_sideband_counts += target_counts;
    if (background_counts <= 0.0 || target_counts <= 0.0) {
      skipped_categories++;
      return;
    }

    Double_t background_counts_err = std::sqrt(background_counts_err2);
    Double_t target_counts_err = std::sqrt(target_counts_err2);
    Double_t scale = target_counts / background_counts;
    // Eq. (6): the category QA uses the sideband-count Poisson error.
    Double_t scale_err =
        use_sidebands ? scale * std::sqrt(1.0 / target_counts + 1.0 / background_counts)
                      : scale * std::sqrt(std::pow(target_counts_err / target_counts, 2) +
                                          std::pow(background_counts_err / background_counts, 2));

    for (Int_t imass = 0; imass <= mass_axis->GetNbins() + 1; ++imass) {
      Double_t background = 0.0;
      Double_t background_err2 = 0.0;
      coordinate[0] = imass;

      for (Int_t ipt = pt_bin_min; ipt <= pt_bin_max; ++ipt) {
        coordinate[1] = ipt;
        for (Int_t icent = centrality_bin_min; icent <= centrality_bin_max; ++icent) {
          coordinate[2] = icent;
          Double_t content = source->GetBinContent(coordinate.data());
          Double_t error = source->GetBinError(coordinate.data());
          background += content;
          background_err2 += error * error;
        }
      }

      Double_t background_scaled = scale * background;
      Double_t background_scaled_err = std::sqrt(scale * scale * background_err2 +
                                                 scale_err * scale_err * background * background);
      Double_t old_content = mh1Background_scaled->GetBinContent(imass);
      Double_t old_error = mh1Background_scaled->GetBinError(imass);

      mh1Background_scaled->SetBinContent(imass, old_content + background_scaled);
      mh1Background_scaled->SetBinError(
          imass, std::sqrt(old_error * old_error + background_scaled_err * background_scaled_err));
    }

    if (category_scales || use_sidebands) {
      Int_t point = scales->GetN();
      scales->SetPoint(point, category, scale);
      scales->SetPointError(point, 0.0, scale_err);
    }
    scale_min = std::min(scale_min, scale);
    scale_max = std::max(scale_max, scale);
    scaled_categories++;
  };

  scaleCategory(3);

  if (use_sidebands) {
    Double_t summed_sideband_counts = 0.0;
    for (Int_t imass = mass_bin_min; imass <= mass_bin_max; ++imass) {
      if (isSidebandBin(imass)) {
        summed_sideband_counts += mh1Background_scaled->GetBinContent(imass);
      }
    }
    if (inclusive_sideband_counts <= 0.0 || summed_sideband_counts <= 0.0) {
      std::cerr << histogram_name << ": cannot normalize " << background_name
                << "; no positive SE/background sideband yield." << std::endl;
      delete mh1Background_scaled;
      return nullptr;
    }
    const Double_t beta = inclusive_sideband_counts / summed_sideband_counts;
    // beta is a closure normalization derived from these same counts, not
    // an independent measurement. Keep the existing diagonal-error model.
    mh1Background_scaled->Scale(beta);
    std::cout << histogram_name << ": " << background_name
              << " SE sidebands [1.8, 4.2], excluding [" << mass_ex_min << ", " << mass_ex_max
              << "], beta=" << Form("%.12g", beta) << ", SE=" << inclusive_sideband_counts
              << ", sum(alpha*B)=" << summed_sideband_counts << std::endl;

    const TString method = background_name == "TRPM" ? "TR" : "ME";
    const TString output_dir =
        !qaOutputDirectory.IsNull()
            ? qaOutputDirectory
            : Form("%s/%s", constants::output_picture_path.Data(),
                   method == "TR" ? "fit_results_compare_TR"
                                  : "fit_results_compare_ME_scaled_to_LS_RFactor");
    gSystem->mkdir(output_dir, kTRUE);
    const TString qa_name =
        Form("%s/%s_category_scales_%s", output_dir.Data(), method.Data(), histogram_name.Data());
    TCanvas canvas(Form("c_%s", scales->GetName()), "Sideband category scales", 900, 650);
    scales->SetMarkerStyle(20);
    scales->SetMarkerSize(0.7);
    scales->Draw("AP");
    DrawLatex(Form("%s, #beta = %.8g", histogram_name.Data(), beta), 0.15, 0.85, 22, 0.028, 1);
    canvas.SaveAs(qa_name + ".pdf");
    canvas.SaveAs(qa_name + ".png");
    // Persist alpha, its Eq. (6) error, and beta for both ME and TR QA.
    std::ofstream qa((qa_name + ".txt").Data());
    qa << std::setprecision(17) << "# beta " << beta << "\n# SE_sideband "
       << inclusive_sideband_counts << "\n# sum_alpha_background_sideband "
       << summed_sideband_counts << "\n# category alpha sigma_alpha\n";
    for (Int_t point = 0; point < scales->GetN(); ++point) {
      Double_t category_index, alpha;
      scales->GetPoint(point, category_index, alpha);
      qa << category_index << " " << alpha << " " << scales->GetErrorY(point) << "\n";
    }
  }

  std::cout << histogram_name << ": scaled " << scaled_categories << " " << background_name
            << " categories, scale range " << scale_min << "--" << scale_max << ", skipped "
            << skipped_categories << " empty categories." << std::endl;

  return mh1Background_scaled;
}

void SignalExtraction::PlotTRMultiDimensionalCompare()
{
  if (!constants::enable_track_rotation)
    return;

  if (!PrepareCategoryCorrectedLikeSign()) {
    return;
  }

  if (!mh6TRPM) {
    std::cout << "Cannot plot TR: missing category TR histogram." << std::endl;
    return;
  }

  THnBase *mh6TRPM_corrected = nullptr;
  if (constants::use_TR_R_factor_correction) {
    mh6TRPM_corrected = TRhistogramRFactorCorrection();
    if (!mh6TRPM_corrected) {
      return;
    }
  }

  TString OutputDir = Form("%s/fit_results_compare_TR", constants::output_picture_path.Data());
  gSystem->mkdir(OutputDir, kTRUE);
  gStyle->SetOptStat(0);

  for (Int_t ipt = 0; ipt < N_inclusive_pt; ++ipt) {
    for (Int_t icent = 0; icent < N_inclusive_centrality; ++icent) {
      Double_t pt_min = pt_edges[icent].begin()[ipt];
      Double_t pt_max = pt_edges[icent].begin()[ipt + 1];
      Double_t centrality_min = centrality_ranges[icent][0];
      Double_t centrality_max = centrality_ranges[icent][1];

      TString histogram_name =
          Form("pT_%.1f_%.1f_cent_%.1f_%.1f", pt_min, pt_max, centrality_min, centrality_max);

      // Use the same category-inclusive SE spectrum that defines alpha/beta.
      TH1F *mh1Unlike = ComparisonMass(*mh6SEPM, pt_min, pt_max, centrality_min, centrality_max,
                                       Form("mh1Unlike_TR_%s", histogram_name.Data()));
      mh1Unlike->SetDirectory(nullptr);
      TH1F *mh1TRPM_scaled = BuildCategoryScaledTR(pt_min, pt_max, centrality_min, centrality_max,
                                                   histogram_name, mh6TRPM_corrected);
      if (!mh1TRPM_scaled) {
        delete mh1Unlike;
        continue;
      }

      PlotRFactorResult(pt_min, pt_max, centrality_min, centrality_max, true, OutputDir,
                        nullptr, nullptr, 0, {constants::yield_rapidity_min, constants::yield_rapidity_max},
                        mh1Unlike, mh1TRPM_scaled,
                        constants::use_TR_R_factor_correction ? "TR (ME-corrected, SE sideband-scaled)"
                                                              : "TR (SE sideband-scaled)",
                        "TR_fit");

      delete mh1Unlike;
      delete mh1TRPM_scaled;
    }
  }
  delete mh6TRPM_corrected;
}

void SignalExtraction::PlotCategoryScaledMixedEvent(bool useRFactorCorrectedLikeSign)
{
  if (!PrepareCategoryCorrectedLikeSign()) {
    return;
  }

  THnBase *like_sign = mCorrectedLikeSign.get();
  if (!useRFactorCorrectedLikeSign) {
    like_sign = (THnBase *)mh6SEPP->Clone("mh6SEPPMM_ME_raw_target");
    like_sign->Add(mh6SEMM);
    for (Int_t axis = 0; axis < like_sign->GetNdimensions(); ++axis) {
      like_sign->GetAxis(axis)->SetRange(0, 0);
    }
  }
  TString target_name = useRFactorCorrectedLikeSign ? "LS_RFactor" : "LS_raw";
  // Retain the historical output directory and LS comparison plots; only
  // the requested RFactor branch changes its normalization target to SEPM.
  TString target_title = useRFactorCorrectedLikeSign ? "SE unlike-sign sidebands" : "LS";
  TString like_sign_title = useRFactorCorrectedLikeSign ? "LS^{R}" : "LS";
  TString OutputDir = Form("%s/fit_results_compare_ME_scaled_to_%s",
                           constants::output_picture_path.Data(), target_name.Data());
  TString SummaryDir = Form("%s/results_vs_pT", OutputDir.Data());
  gSystem->mkdir(SummaryDir, kTRUE);
  gStyle->SetOptStat(0);
  TDirectory::TContext directory_context;
  TFile output(Form("%s/ME_category_scaled_results.root", OutputDir.Data()), "RECREATE");
  if (output.IsZombie()) {
    if (!useRFactorCorrectedLikeSign)
      delete like_sign;
    return;
  }

  // Keep the starting fit parameters of other extraction methods unchanged.
  Double_t saved_mean = mean_initial_value;
  Double_t saved_sigma = sigma_initial_value;
  for (Int_t icent = 0; icent < N_inclusive_centrality; ++icent) {
    const std::vector<double> pt_bins(pt_edges[icent]);
    Double_t cent_min = centrality_ranges[icent][0];
    Double_t cent_max = centrality_ranges[icent][1];
    TString cent_tag = Form("cent_%.1f_%.1f", cent_min, cent_max);
    TH1F signal_counts(Form("signalCounts_ME_%s", cent_tag.Data()), "", N_inclusive_pt, pt_bins.data());
    TH1F signal_to_background(Form("signalToBkgRatio_ME_%s", cent_tag.Data()), "", N_inclusive_pt,
                              pt_bins.data());
    TH1F significance_hist(Form("significance_ME_%s", cent_tag.Data()), "", N_inclusive_pt,
                           pt_bins.data());
    TH1F chi2_ndf(Form("chi2OverNDF_ME_%s", cent_tag.Data()), "", N_inclusive_pt, pt_bins.data());
    TH1F fit_status(Form("fitStatus_ME_%s", cent_tag.Data()), "", N_inclusive_pt, pt_bins.data());
    for (TH1F *h :
         {&signal_counts, &signal_to_background, &significance_hist, &chi2_ndf, &fit_status}) {
      h->SetDirectory(nullptr);
      h->Sumw2();
    }

    for (Int_t ipt = 0; ipt < N_inclusive_pt; ++ipt) {
      Double_t pt_min = pt_edges[icent].begin()[ipt];
      Double_t pt_max = pt_edges[icent].begin()[ipt + 1];
      TString tag = Form("pT_%.1f_%.1f_cent_%.1f_%.1f", pt_min, pt_max, cent_min, cent_max);
      TString range_title =
          Form("%.1f < p_{T} < %.1f GeV/#it{c}, %.0f-%.0f%%", pt_min, pt_max, cent_min, cent_max);
      TDirectory *result_directory = output.mkdir(tag);
      result_directory->cd();

      TH1F *mh1Unlike = ComparisonMass(*mh6SEPM, pt_min, pt_max, cent_min, cent_max,
                                       Form("mh1Unlike_ME_%s", tag.Data()));
      TH1F *mh1LikeSign = ComparisonMass(*like_sign, pt_min, pt_max, cent_min, cent_max,
                                         Form("mh1LikeSign_ME_%s", tag.Data()));

      TGraphErrors category_scales;
      category_scales.SetName(Form("ME_category_scales_%s", tag.Data()));
      category_scales.SetTitle(
          Form("MEPM scaled to %s;Category Index;Scale Factor", target_title.Data()));
      TH1F *mh1ME_scaled = BuildCategoryScaledBackground(
          mh6MEPM, useRFactorCorrectedLikeSign ? mh6SEPM : like_sign, useRFactorCorrectedLikeSign,
          pt_min, pt_max, cent_min, cent_max, tag, "MEPM", &category_scales);
      if (!mh1ME_scaled) {
        fit_status.SetBinContent(ipt + 1, -1);
        delete mh1Unlike;
        delete mh1LikeSign;
        continue;
      }
      mh1Unlike->Write();
      mh1LikeSign->Write();
      mh1ME_scaled->Write();
      category_scales.Write();
      TH1F *mh1Subtracted = (TH1F *)mh1Unlike->Clone(Form("mh1Unlike_minus_ME_%s", tag.Data()));
      mh1Subtracted->SetDirectory(nullptr);
      mh1Subtracted->Add(mh1ME_scaled, -1.0);
      mh1Subtracted->Write();
      delete mh1Subtracted;

      auto drawRatio = [&](TH1F *numerator, TH1F *denominator, const TString &name,
                           const TString &y_title, Int_t color) {
        TH1F *ratio = (TH1F *)numerator->Clone(Form("%s_%s", name.Data(), tag.Data()));
        ratio->SetDirectory(nullptr);
        ratio->Divide(denominator);
        TGraphErrors points;
        points.SetName(Form("%s_valid_bins", ratio->GetName()));
        Double_t y_min = 1.0, y_max = 1.0;
        for (Int_t ibin = 1; ibin <= ratio->GetNbinsX(); ++ibin) {
          if (denominator->GetBinContent(ibin) <= 0.0)
            continue;
          Int_t point = points.GetN();
          Double_t value = ratio->GetBinContent(ibin);
          Double_t error = ratio->GetBinError(ibin);
          points.SetPoint(point, ratio->GetBinCenter(ibin), value);
          points.SetPointError(point, 0.0, error);
          y_min = std::min(y_min, value - error);
          y_max = std::max(y_max, value + error);
        }
        ratio->Write();
        points.Write();
        TCanvas *c =
            new TCanvas(Form("c_%s", ratio->GetName()), "Category-scaled ME mass ratio", 900, 650);
        SetgPad(0.18, 0.04, 0.08, 0.14);
        SetHistogram(ratio, 20, color, 0.7, 1, color, 1, 505, 505, Histogram_invmass_title(),
                     y_title, "");
        SetAxisSize(ratio, 0.050, 0.050, 1.1, 1.6, 0.045, 0.040, 0.01, 0.01);
        Double_t span = std::max(y_max - y_min, 0.01);
        ratio->SetMinimum(std::max(0.0, y_min - 0.15 * span));
        ratio->SetMaximum(y_max + 0.35 * span);
        ratio->SetStats(false);
        ratio->Draw("AXIS");
        TLine unity(ratio->GetXaxis()->GetXmin(), 1.0, ratio->GetXaxis()->GetXmax(), 1.0);
        unity.SetLineStyle(2);
        unity.SetLineColor(kGray + 1);
        unity.Draw();
        points.SetMarkerStyle(20);
        points.SetMarkerSize(0.7);
        points.SetMarkerColor(color);
        points.SetLineColor(color);
        points.Draw("P SAME");
        DrawLatex(range_title, 0.21, 0.86, 22, 0.035, 1);
        DrawLatex(useRFactorCorrectedLikeSign
                      ? Form("SE sidebands: 1.8-4.2, excluding %.2f-%.2f GeV/#it{c}^{2}",
                             mass_ex_min, mass_ex_max)
                      : Form("ME scaled to %s per category, norm: %.2f-%.2f GeV/#it{c}^{2}",
                             target_title.Data(), mass_min, mass_max),
                  0.21, 0.80, 22, 0.028, 1);
        c->SaveAs(Form("%s/%s_%s.pdf", OutputDir.Data(), name.Data(), tag.Data()));
        c->SaveAs(Form("%s/%s_%s.png", OutputDir.Data(), name.Data(), tag.Data()));
        delete c;
        delete ratio;
      };
      drawRatio(mh1LikeSign, mh1ME_scaled, "LS_over_ME_scaled",
                Form("%s / ME_{scaled}", like_sign_title.Data()), kGreen + 2);
      drawRatio(mh1ME_scaled, mh1Unlike, "ME_scaled_over_UnlikeSign", "ME_{scaled} / UnlikeSign",
                kBlue + 1);

      if (category_scales.GetN() > 0) {
        const FitResult result = PlotRFactorResult(
            pt_min, pt_max, cent_min, cent_max, true, OutputDir, nullptr, nullptr, 0,
            {constants::yield_rapidity_min, constants::yield_rapidity_max}, mh1Unlike, mh1ME_scaled,
            Form("ME (category-scaled to %s)", target_title.Data()), "ME_fit", true);
        signal_counts.SetBinContent(ipt + 1, result.value[0]);
        signal_counts.SetBinError(ipt + 1, result.error[0]);
        signal_to_background.SetBinContent(ipt + 1, result.value[1]);
        signal_to_background.SetBinError(ipt + 1, result.error[1]);
        significance_hist.SetBinContent(ipt + 1, result.value[2]);
        significance_hist.SetBinError(ipt + 1, result.error[2]);
        chi2_ndf.SetBinContent(ipt + 1, result.value[3]);
        fit_status.SetBinContent(ipt + 1, result.status);
        std::cout << tag << ": category-scaled ME fit status " << result.status << std::endl;
      } else {
        fit_status.SetBinContent(ipt + 1, -1);
      }
      delete mh1Unlike;
      delete mh1LikeSign;
      delete mh1ME_scaled;
    }

    output.cd();
    auto drawSummary = [&](TH1F *h, const TString &y_title) {
      h->Write();
      TCanvas *c = new TCanvas(Form("c_%s", h->GetName()), "Category-scaled ME result", 800, 600);
      SetgPad(0.14, 0.04, 0.08, 0.14);
      SetHistogram(h, 20, 1, 1.2, 1, 1, 2, 505, 505, "p_{T} (GeV/#it{c})", y_title, "");
      SetAxisSize(h, 0.055, 0.055, 1.1, 1.2, 0.045, 0.050, 0.01, 0.01);
      Double_t span = std::max(h->GetMaximum() - std::min(0.0, h->GetMinimum()), 1e-6);
      h->SetMaximum(h->GetMaximum() + 0.4 * span);
      h->Draw("AXIS");
      TGraphErrors points;
      for (Int_t ibin = 1; ibin <= h->GetNbinsX(); ++ibin) {
        Double_t value = h->GetBinContent(ibin);
        Double_t error = h->GetBinError(ibin);
        if (!std::isfinite(value) || !std::isfinite(error))
          continue;
        Int_t point = points.GetN();
        points.SetPoint(point, h->GetBinCenter(ibin), value);
        points.SetPointError(point, 0.0, error);
      }
      points.SetMarkerStyle(20);
      points.SetMarkerSize(1.2);
      points.Draw("P SAME");
      DrawLatex(Form("ME scaled to %s, %.0f-%.0f%%", target_title.Data(), cent_min, cent_max), 0.17,
                0.85, 22, 0.035, 1);
      c->SaveAs(Form("%s/%s.pdf", SummaryDir.Data(), h->GetName()));
      c->SaveAs(Form("%s/%s.png", SummaryDir.Data(), h->GetName()));
      delete c;
    };
    drawSummary(&signal_counts, "N_{J/#psi}");
    drawSummary(&signal_to_background, "S/B");
    drawSummary(&significance_hist, "S/#sqrt{S+B}");
    drawSummary(&chi2_ndf, "#chi^{2}/ndf");
    fit_status.Write();
  }
  mean_initial_value = saved_mean;
  sigma_initial_value = saved_sigma;
  if (!useRFactorCorrectedLikeSign)
    delete like_sign;
}
