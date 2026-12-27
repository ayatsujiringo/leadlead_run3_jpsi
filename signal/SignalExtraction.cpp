#include "SignalExtraction.h"
#include "../common/HistogramUtils.h"
#include <iostream>
#include "../common/constants.h"
#include "FuncLib.h"

#include "TH2F.h"
#include "TGaxis.h"
#include "TH1F.h"
#include "TH1D.h"
#include "THnSparse.h"
#include "TAxis.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TFitResult.h"
#include "TMatrixDSym.h"
#include "TVectorD.h"
#include "TDecompSVD.h"
#include "TSystem.h"
#include "TString.h"
#include "TLegend.h"
#include "TF1.h"
#include "TMath.h"
#include "Rtypes.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <vector>
#include <Fit/FitResult.h>
#include <Math/MinimizerOptions.h>
#include "TLine.h"
#include "TGraphErrors.h"
#include "TNamed.h"
#include "TObjString.h"
#include "TObjArray.h"
#include "TParameter.h"
#include <memory>
#include <array>
#include <stdexcept>

using namespace constants;

namespace
{
// Only used by the optional smeared-template methods.
const char *SmearTemplateFile(bool allPt = false)
{
  const char *variable = allPt ? "JPSI_SMEAR_MC_ALL_PT_FILE" : "JPSI_SMEAR_MC_FILE";
  const char *file = gSystem->Getenv(variable);
  if (!file || !*file)
    throw std::runtime_error(std::string("Missing smeared MC template path in ") + variable);
  return file;
}

// Original-MC density and exact integrals. The Gaussian integral is used for
// the normalization seed; the fit fixes the extra sigma and mass shift to zero.
constexpr double kPolynomialOrigin = 3.1;
constexpr char kResidualExponentialFormula[] = "exp([0]+[1]*(x-3.1))";
constexpr char kResidualPol1OverExpFormula[] = "([0]+[1]*(x-3.1))*exp(-[2]*(x-3.1))";
constexpr double kMaxTemplateAmplitude = 1.e6;
constexpr const char *kFitMetricNames[] = {
    "signalCounts", "signalToBackground", "significance", "chi2OverNDF", "massShift",
    "addedSigma", "signalAmplitude", "fitSignalCounts", "residualBackground"};

TString CBResidualFormula(int model)
{
  if (model == 0) return kResidualExponentialFormula;
  if (model == 5) return kResidualPol1OverExpFormula;
  // Center the quartic at the J/psi mass region for a well-conditioned fit.
  if (model == 4) return "[0]+(x-3.1)*([1]+(x-3.1)*([2]+(x-3.1)*([3]+(x-3.1)*[4])))";
  return TString::Format("pol%d", model);
}

int ResidualParameterCount(int model)
{
  if (model == 0) return 2;
  if (model == 5) return 3;
  return model + 1;
}

struct RawMCShape {
  std::vector<double> counts, lows, highs, widths;
  explicit RawMCShape(const TH1 &h)
  {
    if (h.Integral() <= 0.)
      throw std::runtime_error("Empty raw MC template");
    for (int b = 1; b <= h.GetNbinsX(); ++b) {
      const double low = h.GetBinLowEdge(b), width = h.GetBinWidth(b);
      if (!(width > 0.) || h.GetBinContent(b) < 0.)
        throw std::runtime_error("MC template requires positive bin widths and nonnegative counts");
      counts.push_back(h.GetBinContent(b));
      lows.push_back(low);
      highs.push_back(low + width);
      widths.push_back(width);
    }
  }
  static double cdfPrimitive(double z, double sigma)
  {
    return .5 * z * std::erfc(-z / (std::sqrt(2.) * sigma)) +
           sigma * std::exp(-.5 * z * z / (sigma * sigma)) / std::sqrt(2. * TMath::Pi());
  }
  // Exact integral over the requested mass interval.
  double integral(double low, double high, const double *p) const
  {
    if (p[1] < 0.) return 0.;
    if (p[1] == 0.) {
      double sum = 0.;
      for (size_t i = 0; i < counts.size(); ++i)
        sum += counts[i] / widths[i] *
               std::max(0., std::min(high + p[2], highs[i]) - std::max(low + p[2], lows[i]));
      return p[0] * sum;
    }
    double sum = 0.;
    for (size_t i = 0; i < counts.size(); ++i) {
      const double area = cdfPrimitive(high + p[2] - lows[i], p[1]) -
                          cdfPrimitive(low + p[2] - lows[i], p[1]) -
                          cdfPrimitive(high + p[2] - highs[i], p[1]) +
                          cdfPrimitive(low + p[2] - highs[i], p[1]);
      sum += counts[i] / widths[i] * std::max(0., area);
    }
    return p[0] * sum;
  }
};

double CenteredPolynomial(double x, const double *p, int order)
{
  double y = p[order];
  for (int i = order - 1; i >= 0; --i)
    y = y * (x - kPolynomialOrigin) + p[i];
  return y;
}

double RawMCPolynomialIntegral(double low, double high, const double *p, int order)
{
  double sum = 0.;
  for (int i = 0; i <= order; ++i)
    sum += p[i] *
           (std::pow(high - kPolynomialOrigin, i + 1) - std::pow(low - kPolynomialOrigin, i + 1)) /
           (i + 1);
  return sum;
}

// Window counts contributed by one unit of the selected polynomial coefficient.
double RawMCPolynomialWeight(double low, double high, int power, double binWidth)
{
  return (std::pow(high - kPolynomialOrigin, power + 1) -
          std::pow(low - kPolynomialOrigin, power + 1)) / ((power + 1) * binWidth);
}

// Residual model 0 uses the log of the background height at 3.1 GeV and its mass slope.
double ResidualExponential(double x, const double *p)
{
  return std::exp(p[0] + p[1] * (x - kPolynomialOrigin));
}

double ResidualPol1OverExp(double x, const double *p)
{
  const double t = x - kPolynomialOrigin;
  return (p[0] + p[1] * t) * std::exp(-p[2] * t);
}

// Integrals of t^j exp(-k*t), j=0,1,2, for the model and its three derivatives.
// Expand sinh(z)/z and its first two derivatives around zero for a flat slope.
std::array<double, 3> Pol1OverExpMoments(double low, double high, double k, double origin = kPolynomialOrigin)
{
  const double h = (high - low) / 2., t = (high + low) / 2. - origin;
  const double z = -k * h, z2 = z * z;
  double f, df, ddf;
  if (std::abs(z) < 0.05) {
    f = 1. + z2 * (1. / 6. + z2 * (1. / 120. + z2 / 5040.));
    df = z * (1. / 3. + z2 * (1. / 30. + z2 * (1. / 840. + z2 / 45360.)));
    ddf = 1. / 3. + z2 * (1. / 10. + z2 * (1. / 168. + z2 / 6480.));
  } else {
    f = std::sinh(z) / z;
    df = (std::cosh(z) - f) / z;
    ddf = f - 2. * df / z;
  }
  const double scale = (high - low) * std::exp(-k * t);
  return {scale * f, scale * (t * f + h * df),
          scale * (t * t * f + 2. * t * h * df + h * h * ddf)};
}

// Integral of the exponential, or its derivative with respect to the slope.
// sinh(z)/z and its derivative have regular limits at a flat slope.
double ResidualExponentialIntegral(double low, double high, const double *p, bool slopeDerivative = false)
{
  const double halfWidth = (high - low) / 2., center = (high + low) / 2.;
  const double z = p[1] * halfWidth, z2 = z * z;
  const double factor = std::abs(z) < 1.e-3 ? 1. + z2 * (1. / 6. + z2 / 120.) : std::sinh(z) / z;
  const double scale = (high - low) * ResidualExponential(center, p);
  if (!slopeDerivative) return scale * factor;
  const double derivative = std::abs(z) < 1.e-3 ? z * (1. / 3. + z2 / 30.) : (std::cosh(z) - factor) / z;
  return scale * ((center - kPolynomialOrigin) * factor + halfWidth * derivative);
}

double RawMCResidualIntegral(double low, double high, const double *p, int model, double origin = kPolynomialOrigin)
{
  if (model == 5) {
    const auto moment = Pol1OverExpMoments(low, high, p[2], origin);
    return p[0] * moment[0] + p[1] * moment[1];
  }
  return model == 0 ? ResidualExponentialIntegral(low, high, p)
                    : RawMCPolynomialIntegral(low, high, p, model);
}

std::array<double, 3> NonlinearResidualGradient(double low, double high, const double *p, int model)
{
  if (model == 0)
    return {ResidualExponentialIntegral(low, high, p), ResidualExponentialIntegral(low, high, p, true), 0.};
  const auto moment = Pol1OverExpMoments(low, high, p[2]);
  return {moment[0], moment[1], -p[0] * moment[1] - p[1] * moment[2]};
}

// At fixed k, the signal amplitude and both numerator coefficients are linear.
// Start the nonlinear fit on the best of several positive and negative trial slopes.
std::array<double, 4> Pol1OverExpFitSeed(const TH1 &data, double fitLow, double fitHigh,
                                        double averageWidth, const std::function<double(double)> &unitSignal)
{
  std::vector<int> bins;
  for (int b = data.GetXaxis()->GetFirst(); b <= data.GetXaxis()->GetLast(); ++b) {
    const double x = data.GetBinCenter(b);
    if (x >= fitLow && x <= fitHigh && data.GetBinError(b) > 0.) bins.push_back(b);
  }
  const int n = static_cast<int>(bins.size());
  if (n < 4) throw std::runtime_error("pol1/exp fit requires at least four bins with positive errors");
  TVectorD values(n);
  TMatrixD design(n, 3);
  for (int i = 0; i < n; ++i) {
    const int b = bins[i];
    const double error = data.GetBinError(b);
    values[i] = data.GetBinContent(b) / error;
    design(i, 0) = unitSignal(data.GetBinCenter(b)) / error;
  }
  double bestChi2 = std::numeric_limits<double>::infinity();
  std::array<double, 4> best{};
  auto trySlope = [&](double k) {
    for (int i = 0; i < n; ++i) {
      const int b = bins[i];
      const double x = data.GetBinCenter(b), error = data.GetBinError(b);
      const double t = x - kPolynomialOrigin;
      if (averageWidth > 0.) {
        const auto moments = Pol1OverExpMoments(x - averageWidth / 2., x + averageWidth / 2., k);
        design(i, 1) = moments[0] / (averageWidth * error);
        design(i, 2) = moments[1] / (averageWidth * error);
      } else {
        design(i, 1) = std::exp(-k * t) / error;
        design(i, 2) = design(i, 1) * t;
      }
    }
    Bool_t ok;
    TVectorD coeff = TDecompSVD(design).Solve(values, ok);
    if (!ok) return;
    const double amplitude = std::clamp(coeff[0], 0., kMaxTemplateAmplitude);
    if (amplitude != coeff[0]) {
      TVectorD residual(values);
      for (int i = 0; i < n; ++i) residual[i] -= amplitude * design(i, 0);
      const TMatrixD bkg = design.GetSub(0, n - 1, 1, 2);
      const TVectorD numerator = TDecompSVD(bkg).Solve(residual, ok);
      if (!ok) return;
      coeff[0] = amplitude;
      coeff[1] = numerator[0];
      coeff[2] = numerator[1];
    }
    const TVectorD residual = values - design * coeff;
    const double chi2 = residual.Norm2Sqr();
    if (chi2 < bestChi2) {
      bestChi2 = chi2;
      best = {coeff[0], coeff[1], coeff[2], k};
    }
  };
  for (double span : {-32., -24., -20., -16., -12., -8., -6., -4., -3., -2., -1., -.5, 0.,
                      .5, 1., 2., 3., 4., 6., 8., 12., 16., 20., 24., 32.})
    trySlope(span / (fitHigh - fitLow));
  if (!std::isfinite(bestChi2)) throw std::runtime_error("Cannot initialize pol1/exp fit");
  // Refine the best branch before Minuit varies all coefficients together.
  double step = 4. / (fitHigh - fitLow);
  for (int i = 0; i < 12; ++i) {
    const double k = best[3];
    trySlope(k - step);
    trySlope(k + step);
    step *= .5;
  }
  return best;
}

// Express a fit made around a local mass pivot in the common 3.1 GeV basis.
// ROOT exposes fit-result parameters and their packed covariance as protected data.
class ResidualFitAtReference : public TFitResult {
public:
  ResidualFitAtReference(const TFitResult &fit, const TF1 &model, double pivot) : TFitResult(fit)
  {
    constexpr int a = 3, b = 4, k = 5;
    const double d = kPolynomialOrigin - pivot, scale = std::exp(-fParams[k] * d);
    fParams[a] = (fParams[a] + fParams[b] * d) * scale;
    fParams[b] *= scale;
    TMatrixD jac(NPar(), NPar());
    jac.UnitMatrix();
    jac(a, a) = scale;
    jac(a, b) = d * scale;
    jac(a, k) = -d * fParams[a];
    jac(b, b) = scale;
    jac(b, k) = -d * fParams[b];
    auto cov = fit.GetCovarianceMatrix();
    cov.Similarity(jac);
    fParNames.clear();
    for (unsigned int i = 0; i < NPar(); ++i) {
      fParNames.emplace_back(model.GetParName(i));
      fErrors[i] = std::sqrt(std::max(0., cov(i, i)));
      for (unsigned int j = 0; j <= i; ++j) fCovMatrix[i * (i + 1) / 2 + j] = cov(i, j);
    }
    // The minimizer and its global correlations refer to the local coordinates.
    fMinimizer.reset();
    fObjFunc.reset();
    fFitFunc.reset();
    fGlobalCC.clear();
  }
};

// D is the sum of the fitted mass data in the counting window, and P is the
// integral of the polynomial fitted to that same spectrum. With fixed weights
// and a fixed MC shape, both are linear in the data on each amplitude branch.
struct WindowFitStatistics {
  double residualVariance = 0.;
  double windowResidualCovariance = 0.;
  double signalVariance = std::numeric_limits<double>::quiet_NaN();
  bool amplitudeAtBound = false;
};

WindowFitStatistics RawMCWindowStatistics(const TH1 &data, const RawMCShape &shape, int order,
                                          double fitLow, double fitHigh, int first, int last)
{
  std::vector<int> bins;
  for (int b = data.GetXaxis()->GetFirst(); b <= data.GetXaxis()->GetLast(); ++b) {
    const double x = data.GetBinCenter(b);
    if (x >= fitLow && x <= fitHigh && data.GetBinError(b) > 0.) bins.push_back(b);
  }
  const int n = static_cast<int>(bins.size()), npar = order + 2;
  WindowFitStatistics result;
  if (n < npar) return result;
  const double width = data.GetBinWidth(1);
  const double lo = data.GetXaxis()->GetBinLowEdge(first), hi = data.GetXaxis()->GetBinUpEdge(last);
  const double unitTemplate[] = {1., 0., 0.};
  TMatrixD design(n, npar);
  for (int i = 0; i < n; ++i) {
    const int b = bins[i];
    const double x = data.GetBinCenter(b), error = data.GetBinError(b);
    design(i, 0) = shape.integral(x - width / 2., x + width / 2., unitTemplate) / error;
    for (int j = 0; j <= order; ++j)
      design(i, j + 1) = RawMCPolynomialWeight(x - width / 2., x + width / 2., j, width) / error;
  }
  // The pseudoinverse maps independent unit-variance bin fluctuations to
  // fitted parameters. An active amplitude bound leaves only the polynomial free.
  for (int offset : {0, 1}) {
    TMatrixD freeDesign(n, npar - offset);
    for (int i = 0; i < n; ++i)
      for (int j = offset; j < npar; ++j) freeDesign(i, j - offset) = design(i, j);
    TDecompSVD svd(freeDesign);
    if (!svd.Decompose() || svd.GetSig()(npar - offset - 1) <= svd.GetTol() * svd.GetSig()(0))
      return result;
    Bool_t ok;
    const TMatrixD inverse = svd.Invert(ok);
    if (!ok) return result;
    if (offset == 0) {
      double amplitude = 0.;
      for (int i = 0; i < n; ++i)
        amplitude += inverse(0, i) * data.GetBinContent(bins[i]) / data.GetBinError(bins[i]);
      result.amplitudeAtBound = amplitude <= 0. || amplitude >= kMaxTemplateAmplitude;
      if (result.amplitudeAtBound) continue;
    }
    std::vector<double> influence(data.GetNbinsX() + 2, 0.);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j <= order; ++j)
        influence[bins[i]] += RawMCPolynomialWeight(lo, hi, j, width) * inverse(j + 1 - offset, i);
    result.signalVariance = 0.;
    for (int b = 0; b <= data.GetNbinsX() + 1; ++b) {
      const double window = b >= first && b <= last ? data.GetBinError(b) : 0.;
      result.residualVariance += influence[b] * influence[b];
      result.windowResidualCovariance += window * influence[b];
      result.signalVariance += std::pow(window - influence[b], 2);
    }
    break;
  }
  return result;
}

// Linearize the nonlinear least-squares score at its minimum. C is the Minuit
// covariance (inverse observed curvature of chi2/2); g is the residual integral
// gradient. Each independent unit fluctuation contributes g^T C J_bin / error.
WindowFitStatistics RawMCNonlinearWindowStatistics(
    const TH1 &data, const RawMCShape &shape, int model, const double *p, const TMatrixDSym &covariance,
    const TVectorD &windowGradient, double fitLow, double fitHigh, int first, int last)
{
  WindowFitStatistics result;
  result.signalVariance = 0.;
  TVectorD response = covariance * windowGradient;
  const double unitTemplate[] = {1., 0., 0.};
  const double width = data.GetBinWidth(1);
  // On an active normalization bound, propagate with only the background parameters free.
  result.amplitudeAtBound = p[0] <= 1.e-8 || p[0] >= kMaxTemplateAmplitude - 1.e-8;
  if (result.amplitudeAtBound) {
    if (covariance(0, 0) > 0.) {
      for (int j = 3; j < response.GetNrows(); ++j)
        response[j] -= covariance(j, 0) * response[0] / covariance(0, 0);
    }
    response[0] = 0.;
  }
  for (int b = 1; b <= data.GetNbinsX(); ++b) {
    const double x = data.GetBinCenter(b), error = data.GetBinError(b);
    double influence = 0.;
    if (b >= data.GetXaxis()->GetFirst() && b <= data.GetXaxis()->GetLast() &&
        x >= fitLow && x <= fitHigh && error > 0.) {
      const double lo = x - width / 2., hi = x + width / 2.;
      const auto derivatives = NonlinearResidualGradient(lo, hi, p + 3, model);
      double background = 0.;
      for (int j = 3; j < response.GetNrows(); ++j)
        background += response[j] * derivatives[j - 3];
      influence = (response[0] * shape.integral(lo, hi, unitTemplate) + background / width) / error;
    }
    const double window = b >= first && b <= last ? error : 0.;
    result.residualVariance += influence * influence;
    result.windowResidualCovariance += window * influence;
    result.signalVariance += (window - influence) * (window - influence);
  }
  return result;
}

// Restore the ROOT session settings even when a fit fails.
class RawMCMinimizerSettings
{
public:
  RawMCMinimizerSettings()
  {
    ROOT::Math::MinimizerOptions::SetDefaultTolerance(.0001);
    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(100000);
  }
  ~RawMCMinimizerSettings()
  {
    ROOT::Math::MinimizerOptions::SetDefaultTolerance(tolerance);
    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(maxCalls);
  }

private:
  double tolerance = ROOT::Math::MinimizerOptions::DefaultTolerance();
  int maxCalls = ROOT::Math::MinimizerOptions::DefaultMaxFunctionCalls();
};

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

TH1F *ConvertToTH1F(TH1D *source, const TString &name)
{
  const TArrayD *bins = source->GetXaxis()->GetXbins();
  TH1F *histogram = nullptr;

  if (bins->GetSize() > 0) {
    histogram = new TH1F(name, source->GetTitle(), source->GetNbinsX(), bins->GetArray());
  } else {
    histogram = new TH1F(name, source->GetTitle(), source->GetNbinsX(),
                         source->GetXaxis()->GetXmin(), source->GetXaxis()->GetXmax());
  }

  histogram->SetDirectory(nullptr);
  histogram->Sumw2();
  for (Int_t ibin = 0; ibin <= source->GetNbinsX() + 1; ++ibin) {
    histogram->SetBinContent(ibin, source->GetBinContent(ibin));
    histogram->SetBinError(ibin, source->GetBinError(ibin));
  }

  return histogram;
}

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

} // namespace

void SignalExtraction::FitResult::WriteHistograms(TObjArray *spectra, int bin) const
{
  const int metrics = value.size();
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
  mh6SEPPMM = mh6MEPPMM = mh6TRPM = nullptr;
  mCorrectedLikeSign.reset(); mMixedLikeSign.reset();
  for (auto &input : mConvertedPairInputs) input.reset();
  for (int pt = 0; pt < constants::N_inclusive_pt; ++pt)
    for (int cent = 0; cent < constants::N_inclusive_centrality; ++cent) {
      mh1SEPM_Compare[pt][cent] = mh1SEPPMM_Compare[pt][cent] = mh1SEPM_Minus_PPMM_Compare[pt][cent] = nullptr;
      mRFactorUnlikeProjections[pt][cent].reset();
      mRFactorLikeSignProjections[pt][cent].reset();
      mRFactorSignalProjections[pt][cent].reset();
    }
}

void SignalExtraction::SetPairInputPaths(const PairInputPaths &paths)
{
  for (const auto *path : {&paths.sePM, &paths.sePP, &paths.seMM, &paths.mePM, &paths.mePP, &paths.meMM})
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

std::unique_ptr<TH1F> SignalExtraction::ProjectRawMCTemplate(
    double ptLow, double ptHigh, double centLow, double centHigh, bool versusPt)
{
  return ProjectRawMCTemplate(ptLow, ptHigh, centLow, centHigh, versusPt,
                              constants::yield_rapidity_min, constants::yield_rapidity_max);
}

std::unique_ptr<TH1F> SignalExtraction::ProjectRawMCTemplate(
    double ptLow, double ptHigh, double centLow, double centHigh, bool versusPt,
    double rapidityLow, double rapidityHigh)
{
  TDirectory::TContext context;
  const HistogramInputPath path = ReconstructedMCInputPath();

  // Reconstructed truth-matched pairs. Project mass for the data pT and centrality interval.
  std::unique_ptr<TH1F> mc;
  auto *pairs = dynamic_cast<THnBase *>(MCInputObject(path));
  if (pairs) {
    mc = histogram::ProjectRecoMass(*pairs, ptLow, ptHigh, centLow, centHigh, "raw_mc",
                                    rapidityLow, rapidityHigh);
  } else {
    if (mHasMCInputPath)
      throw std::runtime_error("Missing configured THn MC input: " + std::string(path.FullName().Data()));

    // Older files stored 1D mass projections for inclusive centrality or inclusive pT only.
    if ((versusPt && (centLow != 0. || centHigh != 90.)) ||
        (!versusPt && (ptLow != 0. || ptHigh != 10.)))
      throw std::runtime_error("Legacy projected MC only covers centrality 0-90 / pT 0-10; use input_signal_mc_file");

    const TString name = versusPt ? Form("ptbin/h1_mc_SEPM_pt_%.1f_%.1f", ptLow, ptHigh)
                                  : Form("centralitybin/h1_mc_SEPM_centrality_%.1f_%.1f", centLow, centHigh);
    auto *saved = mRawMCFile->Get<TH1D>(name);
    if (!saved)
      throw std::runtime_error("Missing reconstructed MC template: " + std::string(name.Data()));
    auto *projection = static_cast<TH1D *>(saved->Clone("raw_mc"));
    mc.reset(histogram::TakeProjection(projection));
  }

  // Validate the native MC bins before any fit output is replaced.
  RawMCShape check(*mc);
  return mc;
}

SignalExtraction::FitResult SignalExtraction::ExtractLikeSignSignal(
    double ptLow, double ptHigh, double centLow, double centHigh, bool versusPt,
    const TString &plotDirectory, const FitOptions *options)
{
  // Single-bin entry for independent selections and systematic variations.
  return PlotRFactorResult(ptLow, ptHigh, centLow, centHigh, versusPt, plotDirectory, options);
}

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

  if (constants::projection_type == 1) {
    return;
  } else {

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

    double y_max_SEPM =
        std::max(mh1SEPM_AllpT->GetBinContent(mh1SEPM_AllpT->FindBin(2.1)),
                 std::max(mh1SEPM_AllpT->GetBinContent(mh1SEPM_AllpT->FindBin(3.06)),
                          mh1SEPM_AllpT->GetBinContent(mh1SEPM_AllpT->FindBin(3.6))));
    double y_min_SEPM =
        std::min(mh1SEPM_AllpT->GetBinContent(mh1SEPM_AllpT->FindBin(2.1)),
                 std::min(mh1SEPM_AllpT->GetBinContent(mh1SEPM_AllpT->FindBin(3.06)),
                          mh1SEPM_AllpT->GetBinContent(mh1SEPM_AllpT->FindBin(3.6))));
    double y_max_SEPPMM =
        std::max(mh1SEPPMM_AllpT->GetBinContent(mh1SEPPMM_AllpT->FindBin(2.1)),
                 std::max(mh1SEPPMM_AllpT->GetBinContent(mh1SEPPMM_AllpT->FindBin(3.1)),
                          mh1SEPPMM_AllpT->GetBinContent(mh1SEPPMM_AllpT->FindBin(3.6))));
    double y_min_SEPPMM =
        std::min(mh1SEPPMM_AllpT->GetBinContent(mh1SEPPMM_AllpT->FindBin(2.1)),
                 std::min(mh1SEPPMM_AllpT->GetBinContent(mh1SEPPMM_AllpT->FindBin(3.1)),
                          mh1SEPPMM_AllpT->GetBinContent(mh1SEPPMM_AllpT->FindBin(3.6))));
    double y_max_SEPM_Minus_PPMM = std::max(
        mh1SEPM_Minus_PPMM_AllpT->GetBinContent(mh1SEPM_Minus_PPMM_AllpT->FindBin(2.1)),
        std::max(mh1SEPM_Minus_PPMM_AllpT->GetBinContent(mh1SEPM_Minus_PPMM_AllpT->FindBin(3.1)),
                 mh1SEPM_Minus_PPMM_AllpT->GetBinContent(mh1SEPM_Minus_PPMM_AllpT->FindBin(3.6))));
    double y_min_SEPM_Minus_PPMM = std::min(
        mh1SEPM_Minus_PPMM_AllpT->GetBinContent(mh1SEPM_Minus_PPMM_AllpT->FindBin(2.1)),
        std::min(mh1SEPM_Minus_PPMM_AllpT->GetBinContent(mh1SEPM_Minus_PPMM_AllpT->FindBin(3.1)),
                 mh1SEPM_Minus_PPMM_AllpT->GetBinContent(mh1SEPM_Minus_PPMM_AllpT->FindBin(3.6))));
    double y_max_MEPM =
        std::max(mh1MEPM_AllpT->GetBinContent(mh1MEPM_AllpT->FindBin(2.1)),
                 std::max(mh1MEPM_AllpT->GetBinContent(mh1MEPM_AllpT->FindBin(3.1)),
                          mh1MEPM_AllpT->GetBinContent(mh1MEPM_AllpT->FindBin(3.6))));
    double y_min_MEPM =
        std::min(mh1MEPM_AllpT->GetBinContent(mh1MEPM_AllpT->FindBin(2.1)),
                 std::min(mh1MEPM_AllpT->GetBinContent(mh1MEPM_AllpT->FindBin(3.1)),
                          mh1MEPM_AllpT->GetBinContent(mh1MEPM_AllpT->FindBin(3.6))));
    double y_max_MEPPMM =
        std::max(mh1MEPPMM_AllpT->GetBinContent(mh1MEPPMM_AllpT->FindBin(2.1)),
                 std::max(mh1MEPPMM_AllpT->GetBinContent(mh1MEPPMM_AllpT->FindBin(3.1)),
                          mh1MEPPMM_AllpT->GetBinContent(mh1MEPPMM_AllpT->FindBin(3.6))));
    double y_min_MEPPMM =
        std::min(mh1MEPPMM_AllpT->GetBinContent(mh1MEPPMM_AllpT->FindBin(2.1)),
                 std::min(mh1MEPPMM_AllpT->GetBinContent(mh1MEPPMM_AllpT->FindBin(3.1)),
                          mh1MEPPMM_AllpT->GetBinContent(mh1MEPPMM_AllpT->FindBin(3.6))));

    SetAxisRange(mh1SEPM_AllpT, mass_min, mass_max, y_min_SEPM, 1.1 * y_max_SEPM);
    SetAxisRange(mh1SEPPMM_AllpT, mass_min, mass_max, y_min_SEPPMM, 1.1 * y_max_SEPPMM);
    SetAxisRange(mh1SEPM_Minus_PPMM_AllpT, mass_min, mass_max, y_min_SEPM_Minus_PPMM,
                 y_max_SEPM_Minus_PPMM);
    SetAxisRange(mh1MEPM_AllpT, mass_min, mass_max, y_min_MEPM, y_max_MEPM);
    SetAxisRange(mh1MEPPMM_AllpT, mass_min, mass_max, y_min_MEPPMM, y_max_MEPPMM);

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

    if (constants::scale_method == 1 || constants::scale_method == 2 ||
        constants::scale_method == 3 || constants::scale_method == 4) {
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
    if (constants::scale_method == 1 || constants::scale_method == 2 ||
        constants::scale_method == 3 || constants::scale_method == 4) {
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

    if (constants::scale_method == 1 || constants::scale_method == 2 ||
        constants::scale_method == 3 || constants::scale_method == 4) {
      mh1_Signal_Minus_Bkg_AllpT = (TH1F *)mh1SEPM_AllpT->Clone(Form("mh1_Signal_Minus_Bkg_AllpT"));
      mh1_Signal_Minus_Bkg_AllpT->Add(mh1_bkg_shape_AllpT, -1);
    } else {
      mh1_Signal_Minus_Bkg_AllpT =
          (TH1F *)mh1SEPM_Minus_PPMM_AllpT->Clone(Form("mh1_Signal_Minus_Bkg_AllpT"));
    }

    if (constants::use_smear_mc_template) {
      if (constants::Fit_function_index == 0) {
        f_smear_mc_template_for_all_pt =
            (TF1 *)file_smear_mc_template->Get("pol1/all_pt/fSignal_all_pt");
      } else if (constants::Fit_function_index == 1) {
        f_smear_mc_template_for_all_pt =
            (TF1 *)file_smear_mc_template->Get("pol2/all_pt/fSignal_all_pt");
      } else if (constants::Fit_function_index == 2) {
        f_smear_mc_template_for_all_pt =
            (TF1 *)file_smear_mc_template->Get("pol3/all_pt/fSignal_all_pt");
      }
      f_smear_mc_template = (TF1 *)f_smear_mc_template_for_all_pt->Clone("f_smear_mc_template");
    }

    // --- initial guesses (tune if needed) ---
    // const double amp0   = mh1_Signal_Minus_Bkg_AllpT->GetMaximum(); // scale of peak
    // const double mean0  = 3.096;           // J/psi mass [GeV/c^2]
    // const double sigma0 = 0.03;            // ~30 MeV (detector-dependent)
    // const double alpha0 = 1.5;             // left tail turn-on
    // const double n0     = 3.0;             // tail power
    // const double c0_0 = 0.0, c1_0 = 0.0, c2_0 = 0.0, c3_0 = 0.0;
    double amp0 = 0.0, mean0 = 0.0, sigma0 = 0.0, alpha0 = 0.0, n0 = 0.0, c0_0 = 0.0, c1_0 = 0.0,
           c2_0 = 0.0, c3_0 = 0.0;

    if (!constants::use_smear_mc_template) {
      amp0 = mh1_Signal_Minus_Bkg_AllpT->GetMaximum();
      mean0 = 3.096;
      sigma0 = 0.03;
      alpha0 = 1.5;
      n0 = 3.0;
      c0_0 = 0.0;
      c1_0 = 0.0;
      c2_0 = 0.0;
      c3_0 = 0.0;
    } else {
      amp0 =
          mh1_Signal_Minus_Bkg_AllpT->GetMaximum() / f_smear_mc_template_for_all_pt->GetMaximum();
      c0_0 = 0.0;
      c1_0 = 0.0;
      c2_0 = 0.0;
      c3_0 = 0.0;
    }

    TFitResultPtr r;

    const double fit_min = fit_range_min;
    const double fit_max = fit_range_max;
    const Double_t mass_window_min = mass_ex_min;
    const Double_t mass_window_max = mass_ex_max;

    TF1 *fTot = nullptr;
    if (!constants::use_smear_mc_template) {
      if (constants::Fit_function_index == 0) {
        fTot = FuncLib::CBLeftPlusPol1_Jpsi("fCBL1", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0);
      } else if (constants::Fit_function_index == 1) {
        fTot = FuncLib::CBLeftPlusPol2_Jpsi("fCBL2", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0, c2_0);
      } else if (constants::Fit_function_index == 2) {
        fTot = FuncLib::CBLeftPlusPol3_Jpsi("fCBL3", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0, c2_0, c3_0);
      }

      fTot->SetParLimits(1, 2.8, 3.2);                   // Mean > 0, keep reasonable
      fTot->SetParLimits(2, 0.005, (fit_max - fit_min)); // Sigma > 0, keep reasonable
      fTot->SetParLimits(4, 1.01, 1000.0);               // n > 1 for stability

    } else {
      if (constants::Fit_function_index == 0) {
        // f_smear_mc_template_for_all_pt = (TF1*)
        // file_smear_mc_template->Get("pol1/all_pt/fSignal_all_pt");
        fTot = FuncLib::SmearMCTemplate_plus_pol1("fSMPL1", f_smear_mc_template_for_all_pt, fit_min,
                                                  fit_max, amp0, c0_0, c1_0);
      } else if (constants::Fit_function_index == 1) {
        // f_smear_mc_template_for_all_pt = (TF1*)
        // file_smear_mc_template->Get("pol2/all_pt/fSignal_all_pt");
        fTot = FuncLib::SmearMCTemplate_plus_pol2("fSMPL2", f_smear_mc_template_for_all_pt, fit_min,
                                                  fit_max, amp0, c0_0, c1_0, c2_0);
      } else if (constants::Fit_function_index == 2) {
        // f_smear_mc_template_for_all_pt = (TF1*)
        // file_smear_mc_template->Get("pol3/all_pt/fSignal_all_pt");
        fTot = FuncLib::SmearMCTemplate_plus_pol3("fSMPL3", f_smear_mc_template_for_all_pt, fit_min,
                                                  fit_max, amp0, c0_0, c1_0, c2_0, c3_0);
      }
    }

    fTot->SetNpx(1000);

    double chi2_ndf = 999;
    int retry = 0;
    if (!constants::use_smear_mc_template) {
      fTot->SetParLimits(1, 3.0, 3.2);                    // Mean > 0, keep reasonable
      fTot->SetParLimits(2, 0.0005, (fit_max - fit_min)); // Sigma > 0, keep reasonable
      fTot->SetParLimits(4, 1.01, 1000);                  // n > 1 for stability
      while (chi2_ndf > 1.8) {
        r = mh1_Signal_Minus_Bkg_AllpT->Fit(fTot, "RS");
        chi2_ndf = r->Chi2() / r->Ndf();

        if ((amp0 = fTot->GetParameter(0))) {
          retry++;
          if (retry % 2 == 0) {
            amp0 = amp0 * 1.5;
            mean0 = mean0 + 0.01;
          } else {
            amp0 = amp0 * 0.5;
            mean0 = mean0 - 0.01;
          }
        } else {
          amp0 = fTot->GetParameter(0);
          mean0 = fTot->GetParameter(1);
          sigma0 = fTot->GetParameter(2);
          alpha0 = fTot->GetParameter(3);
          n0 = fTot->GetParameter(4);
          c0_0 = fTot->GetParameter(5);
          c1_0 = fTot->GetParameter(6);
        }
        if (retry > 10) {
          break;
        }
      }
    } else {
      while (chi2_ndf > 1.8) {
        r = mh1_Signal_Minus_Bkg_AllpT->Fit(fTot, "RS");
        chi2_ndf = r->Chi2() / r->Ndf();
        if ((amp0 = fTot->GetParameter(0))) {
          retry++;
          if (retry % 2 == 0) {
            amp0 = amp0 * 1.2;
          } else {
            amp0 = amp0 * 0.8;
          }
        } else {
          amp0 = fTot->GetParameter(0);
          c0_0 = fTot->GetParameter(1);
          c1_0 = fTot->GetParameter(2);
        }
        if (retry > 10) {
          break;
        }
      }
    }

    Int_t bin1 = mh1_Signal_Minus_Bkg_AllpT->FindBin(mass_window_min);
    Int_t bin2 = mh1_Signal_Minus_Bkg_AllpT->FindBin(mass_window_max);

    Double_t counts = mh1_Signal_Minus_Bkg_AllpT->Integral(bin1, bin2);
    std::cout << "Counts in " << mass_window_min << "–" << mass_window_max
              << " GeV/c^2 = " << counts << std::endl;

    double A = 0.0, Mean = 0.0, Mean_err = 0.0, Sigma = 0.0, Sigma_err = 0.0, Alpha = 0.0, n = 0.0,
           c0 = 0.0, c1 = 0.0, c2 = 0.0, c3 = 0.0;
    TF1 *fSig = nullptr;
    TF1 *fBkg = nullptr;
    if (!constants::use_smear_mc_template) {
      A = fTot->GetParameter(0);
      Mean = fTot->GetParameter(1);
      Mean_err = fTot->GetParError(1);
      Sigma = fTot->GetParameter(2);
      Sigma_err = fTot->GetParError(2);
      Alpha = fTot->GetParameter(3);
      n = fTot->GetParameter(4);
      if (constants::Fit_function_index == 0) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
      } else if (constants::Fit_function_index == 1) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
        c2 = fTot->GetParameter(7);
      } else if (constants::Fit_function_index == 2) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
        c2 = fTot->GetParameter(7);
        c3 = fTot->GetParameter(8);
      }
      fSig = FuncLib::CrystalBallLeft_Jpsi("fSig", fit_min, fit_max, A, Mean, Sigma, Alpha, n);
      fSig->SetNpx(1000);
    } else {
      A = fTot->GetParameter(0);
      if (constants::Fit_function_index == 0) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
      } else if (constants::Fit_function_index == 1) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
        c2 = fTot->GetParameter(3);
      } else if (constants::Fit_function_index == 2) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
        c2 = fTot->GetParameter(3);
        c3 = fTot->GetParameter(4);
      }
      fSig = FuncLib::SmearMCTemplate("fSig", f_smear_mc_template_for_all_pt, fit_min, fit_max, A);
      fSig->SetNpx(1000);
    }

    // --- 4) Build background-only (pol1, pol2, pol3)
    if (constants::Fit_function_index == 0) {
      fBkg = new TF1("fBkg", "pol1", fit_min, fit_max);
      fBkg->SetParameters(c0, c1);
      fBkg->SetNpx(1000);
    } else if (constants::Fit_function_index == 1) {
      fBkg = new TF1("fBkg", "pol2", fit_min, fit_max);
      fBkg->SetParameters(c0, c1, c2);
      fBkg->SetNpx(1000);
    } else if (constants::Fit_function_index == 2) {
      fBkg = new TF1("fBkg", "pol3", fit_min, fit_max);
      fBkg->SetParameters(c0, c1, c2, c3);
      fBkg->SetNpx(1000);
    }

    // --- 5) Styling
    fTot->SetLineColor(kBlack);
    fTot->SetLineWidth(2);

    fSig->SetLineColor(kRed + 1);
    fSig->SetLineStyle(2); // dashed
    fSig->SetLineWidth(3);

    fBkg->SetLineColor(kBlue + 1);
    fBkg->SetLineStyle(3); // dotted
    fBkg->SetLineWidth(3);
    mh1_Signal_Minus_Bkg_AllpT->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);
    mh1_Signal_Minus_Bkg_AllpT->Draw("E"); // histogram with error bars

    fTot->Draw("SAME");
    fBkg->Draw("SAME");
    fSig->Draw("SAME");

    double mass_window_min_real = mh1_Signal_Minus_Bkg_AllpT->GetXaxis()->GetBinLowEdge(bin1);
    double mass_window_max_real = mh1_Signal_Minus_Bkg_AllpT->GetXaxis()->GetBinUpEdge(bin2);
    // --- 6) Draw Lines
    TLine *line1 = new TLine(mass_window_min_real, mh1_Signal_Minus_Bkg_AllpT->GetMinimum(),
                             mass_window_min_real, mh1_Signal_Minus_Bkg_AllpT->GetMaximum());
    line1->SetLineColor(6);
    line1->SetLineStyle(7);
    line1->SetLineWidth(2);
    line1->Draw("SAME");

    TLine *line2 = new TLine(mass_window_max_real, mh1_Signal_Minus_Bkg_AllpT->GetMinimum(),
                             mass_window_max_real, mh1_Signal_Minus_Bkg_AllpT->GetMaximum());
    line2->SetLineColor(6);
    line2->SetLineStyle(7);
    line2->SetLineWidth(2);
    line2->Draw("SAME");

    TLine *line3 = new TLine(fit_range_min, 0, fit_range_max, 0);
    line3->SetLineColor(6);
    line3->SetLineStyle(7);
    line3->SetLineWidth(2);
    line3->Draw("SAME");

    // --- 7) Legend
    auto leg = new TLegend(0.17, 0.59, 0.65, 0.79);
    SetLegend(leg, 22, 0.035, 0, 0, 0.05);
    leg->AddEntry(mh1_Signal_Minus_Bkg_AllpT, "SEUS-MEUS", "p");

    if (!constants::use_smear_mc_template) {
      if (constants::Fit_function_index == 0) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol1", "l");
      } else if (constants::Fit_function_index == 1) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol2", "l");
      } else if (constants::Fit_function_index == 2) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol3", "l");
      }
      leg->AddEntry(fSig, "Signal: CB(left)", "l");
    } else {
      if (constants::Fit_function_index == 0) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol1", "l");
      } else if (constants::Fit_function_index == 1) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol2", "l");
      } else if (constants::Fit_function_index == 2) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol3", "l");
      }
      leg->AddEntry(fSig, "Signal: SmearMC template", "l");
    }

    if (constants::Fit_function_index == 0) {
      leg->AddEntry(fBkg, "Background: pol1", "l");
    } else if (constants::Fit_function_index == 1) {
      leg->AddEntry(fBkg, "Background: pol2", "l");
    } else if (constants::Fit_function_index == 2) {
      leg->AddEntry(fBkg, "Background: pol3", "l");
    }
    leg->Draw();

    double fit_all_counts = -999.0;
    double fit_all_error = -999.0;

    double fit_bg_counts = -999.0;
    double fit_bg_error = -999.0;

    double fit_sg_counts = -999.0;
    double fit_sg_error = -999.0;

    double fit_sg_all_counts = -999.0;
    double fit_sg_all_error = -999.0;

    double signalCounts = -999.0;
    double signalCounts_err = -999.0;

    double significance = -999.0;
    double significance_err = -999.0;

    double signalToBkgRatio = -999.0;
    double signalToBkgRatio_err = -999.0;

    CalculateSignalExtractionResults(mh1SEPM_AllpT, mh1_Signal_Minus_Bkg_AllpT, mh1_bkg_shape_AllpT,
                                     r, mass_window_min, mass_window_max, constants::scale_method,
                                     // icentrality,
                                     mixed_event_scale, mixed_event_scale_err, fit_all_counts,
                                     fit_all_error, fit_bg_counts, fit_bg_error, fit_sg_counts,
                                     fit_sg_error, fit_sg_all_counts, fit_sg_all_error,
                                     signalCounts, signalCounts_err, significance, significance_err,
                                     signalToBkgRatio, signalToBkgRatio_err);

    // std::cout<< "signalCounts=" << signalCounts << std::endl;
    DrawLatex(Form("N_{J/#psi}: %.3f #pm %.3f", signalCounts, signalCounts_err), 0.17, 0.9, 22,
              0.035, 1);
    DrawLatex(Form("S/B: %.3f #pm %.3f", signalToBkgRatio, signalToBkgRatio_err), 0.17, 0.85, 22,
              0.035, 1);
    DrawLatex(Form("S/#sqrt{S+B}: %.3f", significance), 0.17, 0.80, 22, 0.035, 1);
    DrawLatex(Form("#chi^{2}/ndf: %.3f", r->Chi2() / r->Ndf()), 0.70, 0.9, 22, 0.035, 1);
    if (!constants::use_smear_mc_template) {
      DrawLatex(Form("#mu: %.3f #pm %.3f", Mean, Mean_err), 0.70, 0.85, 22, 0.035, 1);
      DrawLatex(Form("#sigma: %.3f #pm %.3f", Sigma, Sigma_err), 0.70, 0.80, 22, 0.035, 1);
    } else {
      DrawLatex(Form("Amp: %.3f #pm %.3f", fTot->GetParameter(0), fTot->GetParError(0)), 0.70,
                0.825, 22, 0.035, 1);
    }
    DrawLatex(Form("Fit all: %.3f #pm %.3f", fit_all_counts, fit_all_error), 0.70, 0.75, 22, 0.035,
              1);
    DrawLatex(Form("Fit bg: %.3f #pm %.3f", fit_bg_counts, fit_bg_error), 0.70, 0.70, 22, 0.035, 1);
    DrawLatex(Form("Fit all - Fit bg: %.3f #pm %.3f", fit_all_counts - fit_bg_counts, fit_sg_error),
              0.70, 0.65, 22, 0.035, 1);
    DrawLatex(Form("Fit sg: %.3f #pm %.3f", fit_sg_counts, fit_sg_error), 0.70, 0.60, 22, 0.035, 1);

    // name and save
    TString hname = "Signalextraction_pT_All";

    if (constants::save_signal_extraction_fit_results_mixed &&
        (constants::scale_method == 1 || constants::scale_method == 2 ||
         constants::scale_method == 3 || constants::scale_method == 4)) {
      c->SaveAs(Form("%s/%s_mixed.pdf", OutputDir.Data(), hname.Data()));
      c->SaveAs(Form("%s/%s_mixed.png", OutputDir.Data(), hname.Data()));
    } else if (constants::save_signal_extraction_fit_results_same &&
               constants::projection_type == 0) {
      c->SaveAs(Form("%s/%s_same.pdf", OutputDir.Data(), hname.Data()));
      c->SaveAs(Form("%s/%s_same.png", OutputDir.Data(), hname.Data()));
    }

    delete c; // Clean up to avoid memory issues
  }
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

  // --- initial guesses (tune if needed) ---
  const double amp0 = mh1_Signal_Minus_Bkg_AllpT->GetMaximum(); // scale of peak
  const double mean0 = 3.096;                                   // J/psi mass [GeV/c^2]
  const double sigma0 = 0.03;                                   // ~30 MeV (detector-dependent)
  const double alpha0 = 1.5;                                    // left tail turn-on
  const double n0 = 3.0;                                        // tail power
  const double c0_0 = 0.0, c1_0 = 0.0, c2_0 = 0.0, c3_0 = 0.0;

  TFitResultPtr r;

  const double fit_min = fit_range_min;
  const double fit_max = fit_range_max;
  const Double_t mass_window_min = mass_ex_min;
  const Double_t mass_window_max = mass_ex_max;

  TF1 *fTot = nullptr;

  if (constants::Fit_function_index == 0) {
    fTot = FuncLib::CBLeftPlusPol1_Jpsi("fCBL1", fit_min, fit_max, amp0, mean0, sigma0, alpha0, n0,
                                        c0_0, c1_0);
  } else if (constants::Fit_function_index == 1) {
    fTot = FuncLib::CBLeftPlusPol2_Jpsi("fCBL2", fit_min, fit_max, amp0, mean0, sigma0, alpha0, n0,
                                        c0_0, c1_0, c2_0);
  } else if (constants::Fit_function_index == 2) {
    fTot = FuncLib::CBLeftPlusPol3_Jpsi("fCBL3", fit_min, fit_max, amp0, mean0, sigma0, alpha0, n0,
                                        c0_0, c1_0, c2_0, c3_0);
  }
  //// --- build composite: CB(left) + pol2 ---
  // TF1* fTot = FuncLib::CBLeftPlusPol2_Jpsi("fCBL2", fit_min, fit_max,amp0, mean0, sigma0, alpha0,
  // n0,c0_0, c1_0, c2_0);

  // optional cosmetics / constraints
  fTot->SetNpx(1000);
  fTot->SetParLimits(2, 1e-6, (fit_max - fit_min)); // Sigma > 0, keep reasonable
  // fTot->SetParLimits(4, 1.01, 200.0);        // n > 1 for stability

  r = mh1_Signal_Minus_Bkg_AllpT->Fit(fTot, "RS");

  Int_t bin1 = mh1_Signal_Minus_Bkg_AllpT->FindBin(mass_window_min);
  Int_t bin2 = mh1_Signal_Minus_Bkg_AllpT->FindBin(mass_window_max);

  Double_t counts = mh1_Signal_Minus_Bkg_AllpT->Integral(bin1, bin2);
  std::cout << "Counts in " << mass_window_min << "–" << mass_window_max << " GeV/c^2 = " << counts
            << std::endl;

  // --- 2) Extract fitted parameters
  const double A = fTot->GetParameter(0);
  const double Mean = fTot->GetParameter(1);
  const double Mean_err = fTot->GetParError(1);
  const double Sigma = fTot->GetParameter(2);
  const double Sigma_err = fTot->GetParError(2);
  const double Alpha = fTot->GetParameter(3);
  const double n = fTot->GetParameter(4);
  // const double c0    = fTot->GetParameter(5);
  // const double c1    = fTot->GetParameter(6);
  // const double c2    = fTot->GetParameter(7);
  double c0 = 0.0, c1 = 0.0, c2 = 0.0, c3 = 0.0;

  if (constants::Fit_function_index == 0) {
    c0 = fTot->GetParameter(5);
    c1 = fTot->GetParameter(6);
  } else if (constants::Fit_function_index == 1) {
    c0 = fTot->GetParameter(5);
    c1 = fTot->GetParameter(6);
    c2 = fTot->GetParameter(7);
  } else if (constants::Fit_function_index == 2) {
    c0 = fTot->GetParameter(5);
    c1 = fTot->GetParameter(6);
    c2 = fTot->GetParameter(7);
    c3 = fTot->GetParameter(8);
  }

  // --- 3) Build signal-only (left-tail CB) using fitted (A,Mean,Sigma,Alpha,n)
  TF1 *fSig = FuncLib::CrystalBallLeft_Jpsi("fSig", fit_min, fit_max, A, Mean, Sigma, Alpha, n);
  fSig->SetNpx(1000);

  // --- 4) Build background-only (pol1, pol2 or pol3)
  TF1 *fBkg = nullptr;
  if (constants::Fit_function_index == 0) {
    fBkg = new TF1("fBkg", "pol1", fit_min, fit_max);
    fBkg->SetParameters(c0, c1);
    fBkg->SetNpx(1000);
  } else if (constants::Fit_function_index == 1) {
    fBkg = new TF1("fBkg", "pol2", fit_min, fit_max);
    fBkg->SetParameters(c0, c1, c2);
    fBkg->SetNpx(1000);
  } else if (constants::Fit_function_index == 2) {
    fBkg = new TF1("fBkg", "pol3", fit_min, fit_max);
    fBkg->SetParameters(c0, c1, c2, c3);
    fBkg->SetNpx(1000);
  }

  //// --- 4) Build background-only (pol2) using fitted (c0,c1,c2)
  // TF1* fBkg = new TF1("fBkg", "pol2", fit_min, fit_max);
  // fBkg->SetParameters(c0, c1, c2);
  // fBkg->SetNpx(1000);

  // --- 5) Styling
  fTot->SetLineColor(kBlack);
  fTot->SetLineWidth(2);

  fSig->SetLineColor(kRed + 1);
  fSig->SetLineStyle(2); // dashed
  fSig->SetLineWidth(3);

  fBkg->SetLineColor(kBlue + 1);
  fBkg->SetLineStyle(3); // dotted
  fBkg->SetLineWidth(3);

  mh1_Signal_Minus_Bkg_AllpT->Draw("E"); // histogram with error bars
  mh1_Signal_Minus_Bkg_AllpT->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);

  fTot->Draw("SAME");
  fBkg->Draw("SAME");
  fSig->Draw("SAME");

  double mass_window_min_real = mh1_Signal_Minus_Bkg_AllpT->GetXaxis()->GetBinLowEdge(bin1);
  double mass_window_max_real = mh1_Signal_Minus_Bkg_AllpT->GetXaxis()->GetBinUpEdge(bin2);
  // --- 6) Draw Lines
  TLine *line1 = new TLine(mass_window_min_real, mh1_Signal_Minus_Bkg_AllpT->GetMinimum(),
                           mass_window_min_real, mh1_Signal_Minus_Bkg_AllpT->GetMaximum());
  line1->SetLineColor(6);
  line1->SetLineStyle(7);
  line1->SetLineWidth(2);
  line1->Draw("SAME");

  TLine *line2 = new TLine(mass_window_max_real, mh1_Signal_Minus_Bkg_AllpT->GetMinimum(),
                           mass_window_max_real, mh1_Signal_Minus_Bkg_AllpT->GetMaximum());
  line2->SetLineColor(6);
  line2->SetLineStyle(7);
  line2->SetLineWidth(2);
  line2->Draw("SAME");

  TLine *line3 = new TLine(fit_range_min, 0, fit_range_max, 0);
  line3->SetLineColor(6);
  line3->SetLineStyle(7);
  line3->SetLineWidth(2);
  line3->Draw("SAME");

  // --- 7) Legend
  auto leg = new TLegend(0.17, 0.59, 0.65, 0.79);
  SetLegend(leg, 22, 0.035, 0, 0, 0.05);
  leg->AddEntry(mh1_Signal_Minus_Bkg_AllpT, "SEUS-LSUS", "p");
  // leg->AddEntry(fTot, "Total fit: CB(left)+pol2", "l");
  if (constants::Fit_function_index == 0) {
    leg->AddEntry(fTot, "Total fit: CB(left)+pol1", "l");
  } else if (constants::Fit_function_index == 1) {
    leg->AddEntry(fTot, "Total fit: CB(left)+pol2", "l");
  } else if (constants::Fit_function_index == 2) {
    leg->AddEntry(fTot, "Total fit: CB(left)+pol3", "l");
  }
  leg->AddEntry(fSig, "Signal: CB(left)", "l");
  if (constants::Fit_function_index == 0) {
    leg->AddEntry(fBkg, "Background: pol1", "l");
  } else if (constants::Fit_function_index == 1) {
    leg->AddEntry(fBkg, "Background: pol2", "l");
  } else if (constants::Fit_function_index == 2) {
    leg->AddEntry(fBkg, "Background: pol3", "l");
  }
  // leg->AddEntry(fBkg, "Background: pol2", "l");
  leg->Draw();

  double fit_all_counts = -999.0;
  double fit_all_error = -999.0;

  double fit_bg_counts = -999.0;
  double fit_bg_error = -999.0;

  double fit_sg_counts = -999.0;
  double fit_sg_error = -999.0;

  double fit_sg_all_counts = -999.0;
  double fit_sg_all_error = -999.0;

  double signalCounts = -999.0;
  double signalCounts_err = -999.0;

  double significance = -999.0;
  double significance_err = -999.0;

  double signalToBkgRatio = -999.0;
  double signalToBkgRatio_err = -999.0;

  CalculateSignalExtractionResults(
      mh1SEPM_AllpT, mh1_Signal_Minus_Bkg_AllpT, mh1_bkg_shape_AllpT, r, mass_window_min,
      mass_window_max, 0,
      // 0,
      mixed_event_scale, mixed_event_scale_err, fit_all_counts, fit_all_error, fit_bg_counts,
      fit_bg_error, fit_sg_counts, fit_sg_error, fit_sg_all_counts, fit_sg_all_error, signalCounts,
      signalCounts_err, significance, significance_err, signalToBkgRatio, signalToBkgRatio_err);

  std::cout << "signalCounts=" << signalCounts << std::endl;
  DrawLatex(Form("N_{J/#psi}: %.3f #pm %.3f", signalCounts, signalCounts_err), 0.17, 0.9, 22, 0.035,
            1);
  DrawLatex(Form("S/B: %.3f #pm %.3f", signalToBkgRatio, signalToBkgRatio_err), 0.17, 0.85, 22,
            0.035, 1);
  DrawLatex(Form("S/#sqrt{S+2B}: %.3f", significance), 0.17, 0.80, 22, 0.035, 1);
  DrawLatex(Form("#chi^{2}/ndf: %.3f", r->Chi2() / r->Ndf()), 0.70, 0.9, 22, 0.035, 1);
  DrawLatex(Form("#mu: %.3f #pm %.3f", Mean, Mean_err), 0.70, 0.85, 22, 0.035, 1);
  DrawLatex(Form("#sigma: %.3f #pm %.3f", Sigma, Sigma_err), 0.70, 0.80, 22, 0.035, 1);
  DrawLatex(Form("Fit all: %.3f #pm %.3f", fit_all_counts, fit_all_error), 0.70, 0.75, 22, 0.035,
            1);
  DrawLatex(Form("Fit bg: %.3f #pm %.3f", fit_bg_counts, fit_bg_error), 0.70, 0.70, 22, 0.035, 1);
  DrawLatex(Form("Fit all - Fit bg: %.3f #pm %.3f", fit_all_counts - fit_bg_counts, fit_sg_error),
            0.70, 0.65, 22, 0.035, 1);
  DrawLatex(Form("Fit sg: %.3f #pm %.3f", fit_sg_counts, fit_sg_error), 0.70, 0.60, 22, 0.035, 1);
  // DrawLatex(Form("Bin Width: %.2f GeV/c^2",
  // mh1_Signal_Minus_Bkg_pT[ipt]->GetXaxis()->GetBinWidth(mh1_Signal_Minus_Bkg_pT[ipt]->GetXaxis()->FindBin(0.5
  // * (mass_window_min + mass_window_max)))), 0.70, 0.65, 22, 0.03, 1, ipt);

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
    if (constants::scale_method == 1 || constants::scale_method == 2 ||
        constants::scale_method == 3 || constants::scale_method == 4) {
      mh1MEPM_pT[ipt] = histogram::TakeProjection(
          mh2MEPM->ProjectionX(Form("mh1MEPM_pT_%d", ipt), pTlow_bin, pThigh_bin, "e"));
      mh1MEPP_pT[ipt] = histogram::TakeProjection(
          mh2MEPP->ProjectionX(Form("mh1MEPP_pT_%d", ipt), pTlow_bin, pThigh_bin, "e"));
      mh1MEMM_pT[ipt] = histogram::TakeProjection(
          mh2MEMM->ProjectionX(Form("mh1MEMM_pT_%d", ipt), pTlow_bin, pThigh_bin, "e"));

      mh1MEPPMM_pT[ipt] = (TH1F *)mh1MEPP_pT[ipt]->Clone(Form("mh1MEPPMM_pT_%d", ipt));
      mh1MEPPMM_pT[ipt]->Add(mh1MEMM_pT[ipt]);
      // mh1MEPPMM_pT[ipt]->Scale(0.5);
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
    if (constants::scale_method == 1 || constants::scale_method == 2 ||
        constants::scale_method == 3 || constants::scale_method == 4) {
      mh1MEPM_centrality[icentrality] = histogram::TakeProjection(mh2MEPM->ProjectionX(
          Form("mh1MEPM_centrality_%d", icentrality), centralitylow_bin, centralityhigh_bin, "e"));
      mh1MEPP_centrality[icentrality] = histogram::TakeProjection(mh2MEPP->ProjectionX(
          Form("mh1MEPP_centrality_%d", icentrality), centralitylow_bin, centralityhigh_bin, "e"));
      mh1MEMM_centrality[icentrality] = histogram::TakeProjection(mh2MEMM->ProjectionX(
          Form("mh1MEMM_centrality_%d", icentrality), centralitylow_bin, centralityhigh_bin, "e"));

      mh1MEPPMM_centrality[icentrality] = (TH1F *)mh1MEPP_centrality[icentrality]->Clone(
          Form("mh1MEPPMM_centrality_%d", icentrality));
      mh1MEPPMM_centrality[icentrality]->Add(mh1MEMM_centrality[icentrality]);
      // mh1MEPPMM_centrality[icentrality]->Scale(0.5);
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

  int Nbin = 0;
  if (projection_type == 0) {
    Nbin = NpTbin;
    for (int nbin = 0; nbin < Nbin; ++nbin) {
      mh1SEPM_mixed[nbin] = (TH1F *)mh1SEPM_pT[nbin]->Clone(Form("mh1SEPM_mixed_%d", nbin));
      mh1SEPP_mixed[nbin] = (TH1F *)mh1SEPP_pT[nbin]->Clone(Form("mh1SEPP_mixed_%d", nbin));
      mh1SEMM_mixed[nbin] = (TH1F *)mh1SEMM_pT[nbin]->Clone(Form("mh1SEMM_mixed_%d", nbin));
      mh1SEPPMM_mixed[nbin] = (TH1F *)mh1SEPPMM_pT[nbin]->Clone(Form("mh1SEPPMM_mixed_%d", nbin));
      mh1SEPM_Minus_PPMM_mixed[nbin] =
          (TH1F *)mh1SEPM_Minus_PPMM_pT[nbin]->Clone(Form("mh1SEPM_Minus_PPMM_mixed_%d", nbin));
      mh1MEPM_mixed[nbin] = (TH1F *)mh1MEPM_pT[nbin]->Clone(Form("mh1MEPM_mixed_%d", nbin));
      mh1MEPP_mixed[nbin] = (TH1F *)mh1MEPP_pT[nbin]->Clone(Form("mh1MEPP_mixed_%d", nbin));
      mh1MEMM_mixed[nbin] = (TH1F *)mh1MEMM_pT[nbin]->Clone(Form("mh1MEMM_mixed_%d", nbin));
      mh1MEPPMM_mixed[nbin] = (TH1F *)mh1MEPPMM_pT[nbin]->Clone(Form("mh1MEPPMM_mixed_%d", nbin));
    }
    mh1significance_mixed =
        new TH1F("mh1significance_mixed", "mh1significance_mixed", Nbin, pTRange);
    mh1signalToBkgRatio_mixed =
        new TH1F("mh1signalToBkgRatio_mixed", "mh1signalToBkgRatio_mixed", Nbin, pTRange);
    mh1signalCounts_mixed =
        new TH1F("mh1signalCounts_mixed", "mh1signalCounts_mixed", Nbin, pTRange);
    mh1Chi2OverNDF_mixed = new TH1F("mh1Chi2OverNDF_mixed", "mh1Chi2OverNDF_mixed", Nbin, pTRange);
    mh1signalmean_mixed = new TH1F("mh1signalmean_mixed", "mh1signalmean_mixed", Nbin, pTRange);
    mh1signalsigma_mixed = new TH1F("mh1signalsigma_mixed", "mh1signalsigma_mixed", Nbin, pTRange);
    mh1masswindowcounts_cb =
        new TH1F("mh1masswindowcounts_cb", "mh1masswindowcounts_cb", Nbin, pTRange);
    mh1masswindowcounts_smear_mc =
        new TH1F("mh1masswindowcounts_smear_mc", "mh1masswindowcounts_smear_mc", Nbin, pTRange);
    mh1allcounts_cb = new TH1F("mh1allcounts_cb", "mh1allcounts_cb", Nbin, pTRange);
    mh1allcounts_smear_mc =
        new TH1F("mh1allcounts_smear_mc", "mh1allcounts_smear_mc", Nbin, pTRange);
    mh1masswindowefficiency_cb =
        new TH1F("mh1masswindowefficiency_cb", "mh1masswindowefficiency_cb", Nbin, pTRange);
    mh1masswindowefficiency_smear_mc = new TH1F("mh1masswindowefficiency_smear_mc",
                                                "mh1masswindowefficiency_smear_mc", Nbin, pTRange);
  } else if (projection_type == 1) {
    Nbin = Ncentralitybin;
    for (int nbin = 0; nbin < Nbin; ++nbin) {
      mh1SEPM_mixed[nbin] = (TH1F *)mh1SEPM_centrality[nbin]->Clone(Form("mh1SEPM_mixed_%d", nbin));
      mh1SEPP_mixed[nbin] = (TH1F *)mh1SEPP_centrality[nbin]->Clone(Form("mh1SEPP_mixed_%d", nbin));
      mh1SEMM_mixed[nbin] = (TH1F *)mh1SEMM_centrality[nbin]->Clone(Form("mh1SEMM_mixed_%d", nbin));
      mh1SEPPMM_mixed[nbin] =
          (TH1F *)mh1SEPPMM_centrality[nbin]->Clone(Form("mh1SEPPMM_mixed_%d", nbin));
      mh1SEPM_Minus_PPMM_mixed[nbin] = (TH1F *)mh1SEPM_Minus_PPMM_centrality[nbin]->Clone(
          Form("mh1SEPM_Minus_PPMM_mixed_%d", nbin));
      mh1MEPM_mixed[nbin] = (TH1F *)mh1MEPM_centrality[nbin]->Clone(Form("mh1MEPM_mixed_%d", nbin));
      mh1MEPP_mixed[nbin] = (TH1F *)mh1MEPP_centrality[nbin]->Clone(Form("mh1MEPP_mixed_%d", nbin));
      mh1MEMM_mixed[nbin] = (TH1F *)mh1MEMM_centrality[nbin]->Clone(Form("mh1MEMM_mixed_%d", nbin));
      mh1MEPPMM_mixed[nbin] =
          (TH1F *)mh1MEPPMM_centrality[nbin]->Clone(Form("mh1MEPPMM_mixed_%d", nbin));
    }
    mh1significance_mixed =
        new TH1F("mh1significance_mixed", "mh1significance_mixed", Nbin, centralityRange);
    mh1signalToBkgRatio_mixed =
        new TH1F("mh1signalToBkgRatio_mixed", "mh1signalToBkgRatio_mixed", Nbin, centralityRange);
    mh1signalCounts_mixed =
        new TH1F("mh1signalCounts_mixed", "mh1signalCounts_mixed", Nbin, centralityRange);
    mh1Chi2OverNDF_mixed =
        new TH1F("mh1Chi2OverNDF_mixed", "mh1Chi2OverNDF_mixed", Nbin, centralityRange);
    mh1signalmean_mixed =
        new TH1F("mh1signalmean_mixed", "mh1signalmean_mixed", Nbin, centralityRange);
    mh1signalsigma_mixed =
        new TH1F("mh1signalsigma_mixed", "mh1signalsigma_mixed", Nbin, centralityRange);
    mh1masswindowcounts_cb =
        new TH1F("mh1masswindowcounts_cb", "mh1masswindowcounts_cb", Nbin, centralityRange);
    mh1masswindowcounts_smear_mc = new TH1F("mh1masswindowcounts_smear_mc",
                                            "mh1masswindowcounts_smear_mc", Nbin, centralityRange);
    mh1allcounts_cb = new TH1F("mh1allcounts_cb", "mh1allcounts_cb", Nbin, centralityRange);
    mh1allcounts_smear_mc =
        new TH1F("mh1allcounts_smear_mc", "mh1allcounts_smear_mc", Nbin, centralityRange);
    mh1masswindowefficiency_cb =
        new TH1F("mh1masswindowefficiency_cb", "mh1masswindowefficiency_cb", Nbin, centralityRange);
    mh1masswindowefficiency_smear_mc =
        new TH1F("mh1masswindowefficiency_smear_mc", "mh1masswindowefficiency_smear_mc", Nbin,
                 centralityRange);
  }

  for (int nbin = 0; nbin < Nbin; ++nbin) {
    if (constants::use_smear_mc_template && projection_type == 0) {
      TString template_name =
          Form("%s_%.1f_%.1f", constants::smear_mc_template_pt_histogram_name.Data(),
               pTLims[nbin][0], pTLims[nbin][1]);
      if (constants::Fit_function_index == 0) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol1/ptbin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 1) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol2/ptbin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 2) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol3/ptbin/%s", template_name.Data()));
      }
      // f_smear_mc_template_pt = f_smear_mc_template;  // CalculateSignalExtractionResults uses
      // f_smear_mc_template_pt for projection_type==0
    }

    if (constants::use_smear_mc_template && projection_type == 1) {
      TString template_name =
          Form("%s_%.1f_%.1f", constants::smear_mc_template_centrality_histogram_name.Data(),
               centralityLims[nbin][0], centralityLims[nbin][1]);
      if (constants::Fit_function_index == 0) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol1/centralitybin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 1) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol2/centralitybin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 2) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol3/centralitybin/%s", template_name.Data()));
      }
      // f_smear_mc_template_centrality = f_smear_mc_template;  // CalculateSignalExtractionResults
      // uses f_smear_mc_template_centrality for projection_type==1
    }
    TCanvas *c =
        new TCanvas(Form("cMixedEventMass%d", nbin), "Mixed event mass projections", 800, 1200);
    TPad *pad1 = new TPad("pad1", "", 0, 0.4, 1, 1);
    TPad *pad2 = new TPad("pad2", "", 0, 0., 1, 0.4);
    // c->SetRightMargin(0.12);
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

    double y_max_SEPM =
        std::max(mh1SEPM_mixed[nbin]->GetBinContent(mh1SEPM_mixed[nbin]->FindBin(2.1)),
                 std::max(mh1SEPM_mixed[nbin]->GetBinContent(mh1SEPM_mixed[nbin]->FindBin(3.1)),
                          mh1SEPM_mixed[nbin]->GetBinContent(mh1SEPM_mixed[nbin]->FindBin(3.6))));
    double y_min_SEPM =
        std::min(mh1SEPM_mixed[nbin]->GetBinContent(mh1SEPM_mixed[nbin]->FindBin(2.1)),
                 std::min(mh1SEPM_mixed[nbin]->GetBinContent(mh1SEPM_mixed[nbin]->FindBin(3.1)),
                          mh1SEPM_mixed[nbin]->GetBinContent(mh1SEPM_mixed[nbin]->FindBin(3.6))));
    double y_max_SEPPMM = std::max(
        mh1SEPPMM_mixed[nbin]->GetBinContent(mh1SEPPMM_mixed[nbin]->FindBin(2.1)),
        std::max(mh1SEPPMM_mixed[nbin]->GetBinContent(mh1SEPPMM_mixed[nbin]->FindBin(3.1)),
                 mh1SEPPMM_mixed[nbin]->GetBinContent(mh1SEPPMM_mixed[nbin]->FindBin(3.6))));
    double y_min_SEPPMM = std::min(
        mh1SEPPMM_mixed[nbin]->GetBinContent(mh1SEPPMM_mixed[nbin]->FindBin(2.1)),
        std::min(mh1SEPPMM_mixed[nbin]->GetBinContent(mh1SEPPMM_mixed[nbin]->FindBin(3.1)),
                 mh1SEPPMM_mixed[nbin]->GetBinContent(mh1SEPPMM_mixed[nbin]->FindBin(3.6))));
    double y_max_SEPM_Minus_PPMM = std::max(
        mh1SEPM_Minus_PPMM_mixed[nbin]->GetBinContent(mh1SEPM_Minus_PPMM_mixed[nbin]->FindBin(2.1)),
        std::max(mh1SEPM_Minus_PPMM_mixed[nbin]->GetBinContent(
                     mh1SEPM_Minus_PPMM_mixed[nbin]->FindBin(3.1)),
                 mh1SEPM_Minus_PPMM_mixed[nbin]->GetBinContent(
                     mh1SEPM_Minus_PPMM_mixed[nbin]->FindBin(3.6))));

    SetAxisRange(mh1SEPM_mixed[nbin], mass_min, mass_max, 0.2 * y_min_SEPM, 1.6 * y_max_SEPM);
    SetAxisRange(mh1SEPPMM_mixed[nbin], mass_min, mass_max, 0.2 * y_min_SEPPMM, 1.6 * y_max_SEPPMM);
    SetAxisRange(mh1SEPM_Minus_PPMM_mixed[nbin], mass_min, mass_max, -0.4 * y_max_SEPM_Minus_PPMM,
                 1.6 * y_max_SEPM_Minus_PPMM);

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

    double amp0, mean0, sigma0, alpha0, n0, c0_0, c1_0, c2_0, c3_0;
    if (!constants::use_smear_mc_template) {
      amp0 = mh1_Signal_Minus_Bkg_mixed[nbin]->GetMaximum();
      mean0 = mean_initial_value;
      sigma0 = sigma_initial_value;
      alpha0 = 1.5;
      n0 = 3.0;
      c0_0 = 0.0;
      c1_0 = 0.0;
      c2_0 = 0.0;
      c3_0 = 0.0;
    } else {
      amp0 = mh1_Signal_Minus_Bkg_mixed[nbin]->GetMaximum() / f_smear_mc_template->GetMaximum();
      c0_0 = 0.0;
      c1_0 = 0.0;
      c2_0 = 0.0;
      c3_0 = 0.0;
    }

    TFitResultPtr r;

    const double fit_min = fit_range_min;
    const double fit_max = fit_range_max;
    const Double_t mass_window_min = mass_ex_min;
    const Double_t mass_window_max = mass_ex_max;

    // --- build composite: CB(left) + pol2 ---
    // TF1* fTot = FuncLib::CBLeftPlusPol2_Jpsi("fCBL2", fit_min, fit_max,amp0, mean0, sigma0,
    // alpha0, n0,c0_0, c1_0, c2_0);
    TF1 *fTot = nullptr;
    if (!constants::use_smear_mc_template) {
      if (constants::Fit_function_index == 0) {
        fTot = FuncLib::CBLeftPlusPol1_Jpsi("fCBL1", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0);
      } else if (constants::Fit_function_index == 1) {
        fTot = FuncLib::CBLeftPlusPol2_Jpsi("fCBL2", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0, c2_0);
      } else if (constants::Fit_function_index == 2) {
        fTot = FuncLib::CBLeftPlusPol3_Jpsi("fCBL3", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0, c2_0, c3_0);
      }

      fTot->SetParLimits(1, 2.8, 3.2);                   // Mean > 0, keep reasonable
      fTot->SetParLimits(2, 0.005, (fit_max - fit_min)); // Sigma > 0, keep reasonable
      fTot->SetParLimits(4, 1.01, 1000.0);               // n > 1 for stability

    } else {
      if (constants::Fit_function_index == 0) {
        fTot = FuncLib::SmearMCTemplate_plus_pol1("fSMPL1", f_smear_mc_template, fit_min, fit_max,
                                                  amp0, c0_0, c1_0);
      } else if (constants::Fit_function_index == 1) {
        fTot = FuncLib::SmearMCTemplate_plus_pol2("fSMPL2", f_smear_mc_template, fit_min, fit_max,
                                                  amp0, c0_0, c1_0, c2_0);
      } else if (constants::Fit_function_index == 2) {
        fTot = FuncLib::SmearMCTemplate_plus_pol3("fSMPL3", f_smear_mc_template, fit_min, fit_max,
                                                  amp0, c0_0, c1_0, c2_0, c3_0);
      }
    }

    fTot->SetNpx(1000);

    double chi2_ndf = 999;
    int retry = 0;
    if (!constants::use_smear_mc_template) {
      fTot->SetParLimits(1, 3.0, 3.2);                    // Mean > 0, keep reasonable
      fTot->SetParLimits(2, 0.0005, (fit_max - fit_min)); // Sigma > 0, keep reasonable
      fTot->SetParLimits(4, 1.01, 1000);                  // n > 1 for stability
      while (chi2_ndf > 1.8) {
        r = mh1_Signal_Minus_Bkg_mixed[nbin]->Fit(fTot, "RS");
        chi2_ndf = r->Chi2() / r->Ndf();

        if ((amp0 = fTot->GetParameter(0))) {
          retry++;
          if (retry % 2 == 0) {
            amp0 = amp0 * 1.5;
            mean0 = mean0 + 0.01;
          } else {
            amp0 = amp0 * 0.5;
            mean0 = mean0 - 0.01;
          }
        } else {
          amp0 = fTot->GetParameter(0);
          mean0 = fTot->GetParameter(1);
          sigma0 = fTot->GetParameter(2);
          alpha0 = fTot->GetParameter(3);
          n0 = fTot->GetParameter(4);
          c0_0 = fTot->GetParameter(5);
          c1_0 = fTot->GetParameter(6);
        }
        if (retry > 10) {
          break;
        }
      }
    } else {
      while (chi2_ndf > 1.8) {
        r = mh1_Signal_Minus_Bkg_mixed[nbin]->Fit(fTot, "RS");
        chi2_ndf = r->Chi2() / r->Ndf();
        if ((amp0 = fTot->GetParameter(0))) {
          retry++;
          if (retry % 2 == 0) {
            amp0 = amp0 * 1.2;
          } else {
            amp0 = amp0 * 0.8;
          }
        } else {
          amp0 = fTot->GetParameter(0);
          c0_0 = fTot->GetParameter(1);
          c1_0 = fTot->GetParameter(2);
        }
        if (retry > 10) {
          break;
        }
      }
    }

    Int_t bin1 = mh1_Signal_Minus_Bkg_mixed[nbin]->FindBin(mass_window_min);
    Int_t bin2 = mh1_Signal_Minus_Bkg_mixed[nbin]->FindBin(mass_window_max);

    Double_t counts = mh1_Signal_Minus_Bkg_mixed[nbin]->Integral(bin1, bin2);
    std::cout << "Counts in " << mass_window_min << "–" << mass_window_max
              << " GeV/c^2 = " << counts << std::endl;

    double A = 0.0, Mean = 0.0, Mean_err = 0.0, Sigma = 0.0, Sigma_err = 0.0, Alpha = 0.0, n = 0.0,
           c0 = 0.0, c1 = 0.0, c2 = 0.0, c3 = 0.0;
    TF1 *fSig = nullptr;
    TF1 *fBkg = nullptr;
    if (!constants::use_smear_mc_template) {
      A = fTot->GetParameter(0);
      Mean = fTot->GetParameter(1);
      Mean_err = fTot->GetParError(1);
      Sigma = fTot->GetParameter(2);
      Sigma_err = fTot->GetParError(2);
      Alpha = fTot->GetParameter(3);
      n = fTot->GetParameter(4);
      if (constants::Fit_function_index == 0) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
      } else if (constants::Fit_function_index == 1) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
        c2 = fTot->GetParameter(7);
      } else if (constants::Fit_function_index == 2) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
        c2 = fTot->GetParameter(7);
        c3 = fTot->GetParameter(8);
      }
      fSig = FuncLib::CrystalBallLeft_Jpsi("fSig", fit_min, fit_max, A, Mean, Sigma, Alpha, n);
      fSig->SetNpx(1000);
    } else {
      A = fTot->GetParameter(0);
      if (constants::Fit_function_index == 0) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
      } else if (constants::Fit_function_index == 1) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
        c2 = fTot->GetParameter(3);
      } else if (constants::Fit_function_index == 2) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
        c2 = fTot->GetParameter(3);
        c3 = fTot->GetParameter(4);
      }
      fSig = FuncLib::SmearMCTemplate("fSig", f_smear_mc_template, fit_min, fit_max, A);
      fSig->SetNpx(1000);
    }

    f_signal_shape_mixed[nbin] = fSig;

    // --- 4) Build background-only (pol1, pol2, pol3)
    if (constants::Fit_function_index == 0) {
      fBkg = new TF1("fBkg", "pol1", fit_min, fit_max);
      fBkg->SetParameters(c0, c1);
      fBkg->SetNpx(1000);
    } else if (constants::Fit_function_index == 1) {
      fBkg = new TF1("fBkg", "pol2", fit_min, fit_max);
      fBkg->SetParameters(c0, c1, c2);
      fBkg->SetNpx(1000);
    } else if (constants::Fit_function_index == 2) {
      fBkg = new TF1("fBkg", "pol3", fit_min, fit_max);
      fBkg->SetParameters(c0, c1, c2, c3);
      fBkg->SetNpx(1000);
    }

    // --- 5) Styling
    fTot->SetLineColor(kBlack);
    fTot->SetLineWidth(2);

    fSig->SetLineColor(kRed + 1);
    fSig->SetLineStyle(2); // dashed
    fSig->SetLineWidth(3);

    fBkg->SetLineColor(kBlue + 1);
    fBkg->SetLineStyle(3); // dotted
    fBkg->SetLineWidth(3);
    mh1_Signal_Minus_Bkg_mixed[nbin]->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);
    mh1_Signal_Minus_Bkg_mixed[nbin]->Draw("E"); // histogram with error bars

    fTot->Draw("SAME");
    fBkg->Draw("SAME");
    fSig->Draw("SAME");

    double mass_window_min_real = mh1_Signal_Minus_Bkg_mixed[nbin]->GetXaxis()->GetBinLowEdge(bin1);
    double mass_window_max_real = mh1_Signal_Minus_Bkg_mixed[nbin]->GetXaxis()->GetBinUpEdge(bin2);
    // --- 6) Draw Lines
    TLine *line1 = new TLine(mass_window_min_real, mh1_Signal_Minus_Bkg_mixed[nbin]->GetMinimum(),
                             mass_window_min_real, mh1_Signal_Minus_Bkg_mixed[nbin]->GetMaximum());
    line1->SetLineColor(6);
    line1->SetLineStyle(7);
    line1->SetLineWidth(2);
    line1->Draw("SAME");

    TLine *line2 = new TLine(mass_window_max_real, mh1_Signal_Minus_Bkg_mixed[nbin]->GetMinimum(),
                             mass_window_max_real, mh1_Signal_Minus_Bkg_mixed[nbin]->GetMaximum());
    line2->SetLineColor(6);
    line2->SetLineStyle(7);
    line2->SetLineWidth(2);
    line2->Draw("SAME");

    TLine *line3 = new TLine(fit_range_min, 0, fit_range_max, 0);
    line3->SetLineColor(6);
    line3->SetLineStyle(7);
    line3->SetLineWidth(2);
    line3->Draw("SAME");

    // --- 7) Legend
    auto leg = new TLegend(0.17, 0.59, 0.65, 0.79);
    SetLegend(leg, 22, 0.035, 0, 0, 0.05);
    leg->AddEntry(mh1_Signal_Minus_Bkg_mixed[nbin], "SEUS-MEUS", "p");

    if (!constants::use_smear_mc_template) {
      if (constants::Fit_function_index == 0) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol1", "l");
      } else if (constants::Fit_function_index == 1) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol2", "l");
      } else if (constants::Fit_function_index == 2) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol3", "l");
      }
      leg->AddEntry(fSig, "Signal: CB(left)", "l");
    } else {
      if (constants::Fit_function_index == 0) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol1", "l");
      } else if (constants::Fit_function_index == 1) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol2", "l");
      } else if (constants::Fit_function_index == 2) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol3", "l");
      }
      leg->AddEntry(fSig, "Signal: SmearMC template", "l");
    }

    if (constants::Fit_function_index == 0) {
      leg->AddEntry(fBkg, "Background: pol1", "l");
    } else if (constants::Fit_function_index == 1) {
      leg->AddEntry(fBkg, "Background: pol2", "l");
    } else if (constants::Fit_function_index == 2) {
      leg->AddEntry(fBkg, "Background: pol3", "l");
    }
    leg->Draw();

    double fit_all_counts = -999.0;
    double fit_all_error = -999.0;

    double fit_bg_counts = -999.0;
    double fit_bg_error = -999.0;

    double fit_sg_counts = -999.0;
    double fit_sg_error = -999.0;

    double fit_sg_all_counts = -999.0;
    double fit_sg_all_error = -999.0;

    double signalCounts = -999.0;
    double signalCounts_err = -999.0;

    double significance = -999.0;
    double significance_err = -999.0;

    double signalToBkgRatio = -999.0;
    double signalToBkgRatio_err = -999.0;

    CalculateSignalExtractionResults(
        mh1SEPM_mixed[nbin], mh1_Signal_Minus_Bkg_mixed[nbin], mh1_bkg_shape_mixed[nbin], r,
        mass_window_min, mass_window_max, constants::scale_method,
        // icentrality,
        mixed_event_scale, mixed_event_scale_err, fit_all_counts, fit_all_error, fit_bg_counts,
        fit_bg_error, fit_sg_counts, fit_sg_error, fit_sg_all_counts, fit_sg_all_error,
        signalCounts, signalCounts_err, significance, significance_err, signalToBkgRatio,
        signalToBkgRatio_err);

    std::cout << "signalCounts=" << signalCounts << std::endl;
    DrawLatex(Form("N_{J/#psi}: %.3f #pm %.3f", signalCounts, signalCounts_err), 0.17, 0.9, 22,
              0.035, 1);
    DrawLatex(Form("S/B: %.3f #pm %.3f", signalToBkgRatio, signalToBkgRatio_err), 0.17, 0.85, 22,
              0.035, 1);
    DrawLatex(Form("S/#sqrt{S+B}: %.3f", significance), 0.17, 0.80, 22, 0.035, 1);
    DrawLatex(Form("#chi^{2}/ndf: %.3f", r->Chi2() / r->Ndf()), 0.70, 0.9, 22, 0.035, 1);
    if (!constants::use_smear_mc_template) {
      DrawLatex(Form("#mu: %.3f #pm %.3f", Mean, Mean_err), 0.70, 0.85, 22, 0.035, 1);
      DrawLatex(Form("#sigma: %.3f #pm %.3f", Sigma, Sigma_err), 0.70, 0.80, 22, 0.035, 1);
    } else {
      DrawLatex(Form("Amp: %.3f #pm %.3f", fTot->GetParameter(0), fTot->GetParError(0)), 0.70,
                0.825, 22, 0.035, 1);
    }
    DrawLatex(Form("Fit all: %.3f #pm %.3f", fit_all_counts, fit_all_error), 0.70, 0.75, 22, 0.035,
              1);
    DrawLatex(Form("Fit bg: %.3f #pm %.3f", fit_bg_counts, fit_bg_error), 0.70, 0.70, 22, 0.035, 1);
    DrawLatex(Form("Fit all - Fit bg: %.3f #pm %.3f", fit_all_counts - fit_bg_counts, fit_sg_error),
              0.70, 0.65, 22, 0.035, 1);
    DrawLatex(Form("Fit sg: %.3f #pm %.3f", fit_sg_counts, fit_sg_error), 0.70, 0.60, 22, 0.035, 1);

    auto sanitize = [](double value, const char *name, int nbin) {
      if (std::isnan(value) || std::isinf(value)) {
        std::cerr << Form(
            "[SignalExtraction] WARNING: %s is NaN/Inf for pT bin %d, forcing to 0.\n", name, nbin);
        return 0.0;
      }
      return value;
    };

    double significance_safe = sanitize(significance, "significance", nbin);
    double significance_err_safe = sanitize(significance_err, "significance_err", nbin);
    double ratio_safe = sanitize(signalToBkgRatio, "signalToBkgRatio", nbin);
    double ratio_err_safe = sanitize(signalToBkgRatio_err, "signalToBkgRatio_err", nbin);
    double counts_safe = sanitize(signalCounts, "signalCounts", nbin);
    double counts_err_safe = sanitize(signalCounts_err, "signalCounts_err", nbin);

    double Mean_safe = sanitize(Mean, "Mean", nbin);
    double Mean_err_safe = sanitize(Mean_err, "Mean_err", nbin);
    double Sigma_safe = sanitize(Sigma, "Sigma", nbin);
    double Sigma_err_safe = sanitize(Sigma_err, "Sigma_err", nbin);

    mh1significance_mixed->SetBinContent(nbin + 1, significance_safe);
    mh1significance_mixed->SetBinError(nbin + 1, significance_err_safe);
    mh1signalToBkgRatio_mixed->SetBinContent(nbin + 1, ratio_safe);
    mh1signalToBkgRatio_mixed->SetBinError(nbin + 1, ratio_err_safe);
    mh1signalCounts_mixed->SetBinContent(nbin + 1, counts_safe);
    mh1signalCounts_mixed->SetBinError(nbin + 1, counts_err_safe);

    mh1Chi2OverNDF_mixed->SetBinContent(nbin + 1, r->Chi2() / r->Ndf());

    mh1signalmean_mixed->SetBinContent(nbin + 1, Mean_safe);
    mh1signalmean_mixed->SetBinError(nbin + 1, Mean_err_safe);
    mh1signalsigma_mixed->SetBinContent(nbin + 1, Sigma_safe);
    mh1signalsigma_mixed->SetBinError(nbin + 1, Sigma_err_safe);

    if (constants::use_smear_mc_template) {
      mh1masswindowcounts_smear_mc->SetBinContent(nbin + 1, fit_sg_counts);
      mh1masswindowcounts_smear_mc->SetBinError(nbin + 1, fit_sg_error);
      mh1allcounts_smear_mc->SetBinContent(nbin + 1, fit_sg_all_counts);
      mh1allcounts_smear_mc->SetBinError(nbin + 1, fit_sg_all_error);
    } else {
      mh1masswindowcounts_cb->SetBinContent(nbin + 1, fit_sg_counts);
      mh1masswindowcounts_cb->SetBinError(nbin + 1, fit_sg_error);
      mh1allcounts_cb->SetBinContent(nbin + 1, fit_sg_all_counts);
      mh1allcounts_cb->SetBinError(nbin + 1, fit_sg_all_error);
    }

    // name and save
    if (constants::save_signal_extraction_fit_results_mixed) {
      TString hname =
          Form("SignalExtraction_%s_%.1f_%.1f", projection_type == 0 ? "pT" : "centrality",
               projection_type == 0 ? pTLims[nbin][0] : centralityLims[nbin][0],
               projection_type == 0 ? pTLims[nbin][1] : centralityLims[nbin][1]);
      c->SaveAs(Form("%s/%s.pdf", OutputDir.Data(), hname.Data()));
      c->SaveAs(Form("%s/%s.png", OutputDir.Data(), hname.Data()));
    }

    mean_initial_value = Mean;
    sigma_initial_value = Sigma;
    delete c;
  }

  if (constants::use_smear_mc_template) {
    mh1masswindowefficiency_smear_mc->Divide(mh1masswindowcounts_smear_mc, mh1allcounts_smear_mc, 1,
                                             1, "B");
  } else {
    mh1masswindowefficiency_cb->Divide(mh1masswindowcounts_cb, mh1allcounts_cb, 1, 1, "B");
  }
}

void SignalExtraction::CalculateSignalExtractionResults(
    TH1F *mh1Unlike,         // UL same-event
    TH1F *mh1SignalMinusBkg, // UL − scaled background
    TH1F *mh1BkgShape,       // background shape (LS / mixed-event, already scaled)
    TFitResultPtr r, double signal_mass_window_min, double signal_mass_window_max,
    int used_scale_method,        // 0: same-event, 1,2,3,4: mixed-event
    double mixed_event_scale,     // scale used to make UL−BKG (for scale-uncertainty propagation)
    double mixed_event_scale_err, // absolute uncertainty on that scale
    double &fit_all_counts, double &fit_all_error, double &fit_bg_counts, double &fit_bg_error,
    double &fit_sg_counts, double &fit_sg_error, double &fit_sg_all_counts,
    double &fit_sg_all_error,
    double &signalCounts,     // S
    double &signalCounts_err, // δS
    double &significance,     // S/√(S+B)
    double &significance_err, // δ(significance)
    double &signalToBkgRatio,
    double &signalToBkgRatio_err, int polynomialOrder) // S/B

{
  const int backgroundOrder = polynomialOrder < 0
      ? static_cast<int>(constants::Fit_function_index) + 1 : polynomialOrder;
  if (backgroundOrder < 0 || backgroundOrder > 5)
    throw std::invalid_argument("Residual background model must be 0 (exp), 1-4 (polynomial) or 5 (pol1/exp)");
  fit_all_counts = fit_all_error = 0.0;
  fit_bg_counts = fit_bg_error = 0.0;
  fit_sg_counts = fit_sg_error = 0.0;
  fit_sg_all_counts = fit_sg_all_error = 0.0;
  signalCounts = signalCounts_err = 0.0;
  significance = significance_err = 0.0;
  signalToBkgRatio = signalToBkgRatio_err = 0.0;

  if (!mh1Unlike || !mh1SignalMinusBkg || !mh1BkgShape || !r.Get()) {
    throw std::invalid_argument(
        "Signal extraction needs three histograms and a stored fit result.");
  }
  if (signal_mass_window_max <= signal_mass_window_min) {
    throw std::invalid_argument("Signal mass window must have positive width.");
  }
  if (used_scale_method < 0 || used_scale_method > 4) {
    throw std::invalid_argument("Unknown signal-extraction scale method.");
  }
  TF1 *fTot = nullptr;
  if (!constants::use_smear_mc_template) {
    if ((backgroundOrder - 1) == 0) {
      fTot = mh1SignalMinusBkg->GetFunction("fCBL1");
    } else if ((backgroundOrder - 1) == 1) {
      fTot = mh1SignalMinusBkg->GetFunction("fCBL2");
    } else if ((backgroundOrder - 1) == 2) {
      fTot = mh1SignalMinusBkg->GetFunction("fCBL3");
    }
  } else {
    if ((backgroundOrder - 1) == 0) {
      fTot = mh1SignalMinusBkg->GetFunction("fSMPL1");
    } else if ((backgroundOrder - 1) == 1) {
      fTot = mh1SignalMinusBkg->GetFunction("fSMPL2");
    } else if ((backgroundOrder - 1) == 2) {
      fTot = mh1SignalMinusBkg->GetFunction("fSMPL3");
    }
  }
  if (!fTot) {
    if (auto flist = mh1SignalMinusBkg->GetListOfFunctions()) {
      for (int i = 0; i < flist->GetSize(); ++i) {
        if ((fTot = dynamic_cast<TF1 *>(flist->At(i))))
          break;
      }
    }
  }
  if (!fTot) {
    std::cerr << "[CalculateSignalExtractionResults] No attached TF1 found on histogram.\n";
    return;
  }
  const int background_parameters = ResidualParameterCount(backgroundOrder);
  const int signal_parameters = fTot->GetNpar() - background_parameters;
  if (signal_parameters != 1 && signal_parameters != 5) {
    throw std::invalid_argument("Expected a CB or MC-template signal plus the selected residual background.");
  }
  const double fit_lo = fTot->GetXmin();
  const double fit_hi = fTot->GetXmax();

  const double mass_window_lo = 1.5;
  const double mass_window_hi = 4.5;

  TF1 *fSg = nullptr;
  TF1 *fBkg = nullptr;
  TMatrixDSym covTotal = r->GetCovarianceMatrix();
  TMatrixDSym covBG;
  TMatrixDSym covSG;
  if (signal_parameters == 5) {
    fSg = FuncLib::CrystalBallLeft_Jpsi(
        "fSignal_only", mass_window_lo, mass_window_hi, fTot->GetParameter(0),
        fTot->GetParameter(1), fTot->GetParameter(2), fTot->GetParameter(3), fTot->GetParameter(4));
  } else {
    fSg = FuncLib::SmearMCTemplate("fSignal_only", f_smear_mc_template, mass_window_lo,
                                   mass_window_hi, fTot->GetParameter(0));
    if (!fSg)
      return;
  }
  fSg->SetNpx(1000);
  fBkg = new TF1("fBkg", CBResidualFormula(backgroundOrder).Data(),
                 fit_lo, fit_hi);
  fBkg->SetParameters(fTot->GetParameters() + signal_parameters);
  fBkg->SetNpx(1000);
  covSG.ResizeTo(signal_parameters, signal_parameters);
  covBG.ResizeTo(background_parameters, background_parameters);
  covTotal.GetSub(0, signal_parameters - 1, 0, signal_parameters - 1, covSG);
  covTotal.GetSub(signal_parameters, fTot->GetNpar() - 1, signal_parameters, fTot->GetNpar() - 1,
                  covBG);

  TAxis *ax = mh1SignalMinusBkg->GetXaxis();
  const int bin1 = ax->FindFixBin(signal_mass_window_min);
  const int bin2 = ax->FindFixBin(
      std::nextafter(signal_mass_window_max, -std::numeric_limits<double>::infinity()));

  double Njpsi_unlike = -9999.0;
  double Njpsi_like = -9999.0;
  double Njpsi_unlike_like = -9999.0;

  double Njpsi_unlike_err = -999.0;
  double Njpsi_like_err = -999.0;
  double Njpsi_unlike_like_err = -999.0;
  double Njpsi_unlike_like_scale_err = -999.0;

  Njpsi_unlike = mh1Unlike->IntegralAndError(bin1, bin2, Njpsi_unlike_err);
  Njpsi_like = mh1BkgShape->IntegralAndError(bin1, bin2, Njpsi_like_err);
  Njpsi_unlike_like = mh1SignalMinusBkg->IntegralAndError(bin1, bin2, Njpsi_unlike_like_err);
  Njpsi_unlike_like_scale_err = Njpsi_unlike_like_err;
  if (used_scale_method != 0 && mixed_event_scale_err != 0.0) {
    if (mixed_event_scale == 0.0) {
      throw std::domain_error("A zero scale cannot have a relative scale uncertainty.");
    }
    Njpsi_unlike_like_scale_err =
        std::hypot(Njpsi_unlike_like_err, Njpsi_like * mixed_event_scale_err / mixed_event_scale);
  }

  const auto saved_flags = std::cout.flags();
  const auto saved_precision = std::cout.precision();
  std::cout.setf(std::ios::fixed);
  std::cout.precision(3);

  std::cout << "UL same-event (Njpsi_unlike): " << Njpsi_unlike << "  +-  " << Njpsi_unlike_err
            << '\n';

  std::cout << "Background (Njpsi_like): " << Njpsi_like << "  +-  " << Njpsi_like_err << '\n';

  std::cout << "UL - BKG (Njpsi_unlike_like): " << Njpsi_unlike_like << "  +-  "
            << Njpsi_unlike_like_err << '\n';

  std::cout << "UL - BKG (Njpsi_unlike_like_scale_err): " << Njpsi_unlike_like << "  +-  "
            << Njpsi_unlike_like_scale_err << '\n';

  double mass_window_min_real = mh1SignalMinusBkg->GetXaxis()->GetBinLowEdge(bin1);
  double mass_window_max_real = mh1SignalMinusBkg->GetXaxis()->GetBinUpEdge(bin2);

  const double xmid = 0.5 * (mass_window_min_real + mass_window_max_real);
  const double bw =
      mh1SignalMinusBkg->GetXaxis()->GetBinWidth(mh1SignalMinusBkg->GetXaxis()->FindBin(xmid));

  const double epsrel = 1e-6;
  const double epserr = 0.1;

  const double Nbkg = fBkg->Integral(mass_window_min_real, mass_window_max_real, epsrel) / bw;
  double Nbkg_error_pre = fBkg->IntegralError(mass_window_min_real, mass_window_max_real, nullptr,
                                              covBG.GetMatrixArray(), epserr);
  const double Nbkg_error = Nbkg_error_pre / bw;

  const double NSg = fSg->Integral(mass_window_min_real, mass_window_max_real, epsrel) / bw;
  double NSg_error_pre = fSg->IntegralError(mass_window_min_real, mass_window_max_real, nullptr,
                                            covSG.GetMatrixArray(), epserr);
  const double NSg_error = NSg_error_pre / bw;

  const double Nsg_all = fSg->Integral(mass_window_lo, mass_window_hi, epsrel) / bw;
  double Nsg_all_error_pre =
      fSg->IntegralError(mass_window_lo, mass_window_hi, nullptr, covSG.GetMatrixArray(), epserr);
  const double Nsg_all_error = Nsg_all_error_pre / bw;

  const double NAll = fTot->Integral(mass_window_min_real, mass_window_max_real, epsrel) / bw;
  double NAll_error_pre = fTot->IntegralError(mass_window_min_real, mass_window_max_real, nullptr,
                                              covTotal.GetMatrixArray(), epserr);
  const double NAll_error = NAll_error_pre / bw;

  const double S = Njpsi_unlike_like - Nbkg;
  signalCounts = S;

  if (used_scale_method == 0) {
    signalCounts_err = sqrt(pow(Njpsi_unlike_like_err, 2) + pow(Nbkg_error, 2));
  } else if (used_scale_method == 1 || used_scale_method == 2 || used_scale_method == 3 ||
             used_scale_method == 4) {
    signalCounts_err = sqrt(pow(Njpsi_unlike_like_scale_err, 2) + pow(Nbkg_error, 2));
  }

  fit_bg_counts = Nbkg;
  fit_bg_error = Nbkg_error;
  fit_sg_counts = NSg;
  fit_sg_error = NSg_error;
  fit_sg_all_counts = Nsg_all;
  fit_sg_all_error = Nsg_all_error;
  fit_all_counts = NAll;
  fit_all_error = NAll_error;
  double denom = 0.0;
  const double total_bkg = Nbkg + Njpsi_like;
  const double total_bkg_err = sqrt(pow(Nbkg_error, 2) + pow(Njpsi_like_err, 2));
  double err_sig = 0.0;
  double err_b = 0.0;

  if (used_scale_method == 0) {
    denom = S + 2 * total_bkg;
    err_sig =
        (2 * total_bkg + S / 2.) * (2 * total_bkg + S / 2.) * signalCounts_err * signalCounts_err;
    err_b = (S * S) * (total_bkg_err * total_bkg_err);
  }

  if (used_scale_method == 1 || used_scale_method == 2 || used_scale_method == 3 ||
      used_scale_method == 4) {
    denom = S + total_bkg;
    err_sig = (total_bkg + S / 2.) * (total_bkg + S / 2.) * signalCounts_err * signalCounts_err;
    err_b = (S * S) / 4. * (total_bkg_err * total_bkg_err);
  }

  significance = (denom > 0.0) ? S / std::sqrt(denom) : 0.0;
  significance_err = denom > 0.0 ? std::sqrt((err_sig + err_b) / std::pow(denom, 3)) : 0.0;
  signalToBkgRatio = (total_bkg > 0.0) ? S / total_bkg : 0.0;
  signalToBkgRatio_err = total_bkg > 0.0 ? std::hypot(signalCounts_err / total_bkg,
                                                      S * total_bkg_err / (total_bkg * total_bkg))
                                         : 0.0;
  delete fSg;
  delete fBkg;
  std::cout.flags(saved_flags);
  std::cout.precision(saved_precision);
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
  int Nbin = 0;
  if (projection_type == 0) {
    Nbin = NpTbin;
    for (int nbin = 0; nbin < Nbin; ++nbin) {
      mh1SEPM[nbin] = (TH1F *)mh1SEPM_pT[nbin]->Clone(Form("mh1SEPM_%d", nbin));
      mh1SEPP[nbin] = (TH1F *)mh1SEPP_pT[nbin]->Clone(Form("mh1SEPP_%d", nbin));
      mh1SEMM[nbin] = (TH1F *)mh1SEMM_pT[nbin]->Clone(Form("mh1SEMM_%d", nbin));
      mh1SEPPMM[nbin] = (TH1F *)mh1SEPPMM_pT[nbin]->Clone(Form("mh1SEPPMM_%d", nbin));
      mh1SEPM_Minus_PPMM[nbin] =
          (TH1F *)mh1SEPM_Minus_PPMM_pT[nbin]->Clone(Form("mh1SEPM_Minus_PPMM_%d", nbin));
    }
    mh1significance = new TH1F("mh1significance", "mh1significance", Nbin, pTRange);
    mh1signalToBkgRatio = new TH1F("mh1signalToBkgRatio", "mh1signalToBkgRatio", Nbin, pTRange);
    mh1signalCounts = new TH1F("mh1signalCounts", "mh1signalCounts", Nbin, pTRange);
    mh1Chi2OverNDF = new TH1F("mh1Chi2OverNDF", "mh1Chi2OverNDF", Nbin, pTRange);
  } else if (projection_type == 1) {
    Nbin = Ncentralitybin;
    for (int nbin = 0; nbin < Nbin; ++nbin) {
      mh1SEPM[nbin] = (TH1F *)mh1SEPM_centrality[nbin]->Clone(Form("mh1SEPM_%d", nbin));
      mh1SEPP[nbin] = (TH1F *)mh1SEPP_centrality[nbin]->Clone(Form("mh1SEPP_%d", nbin));
      mh1SEMM[nbin] = (TH1F *)mh1SEMM_centrality[nbin]->Clone(Form("mh1SEMM_%d", nbin));
      mh1SEPPMM[nbin] = (TH1F *)mh1SEPPMM_centrality[nbin]->Clone(Form("mh1SEPPMM_%d", nbin));
      mh1SEPM_Minus_PPMM[nbin] =
          (TH1F *)mh1SEPM_Minus_PPMM_centrality[nbin]->Clone(Form("mh1SEPM_Minus_PPMM_%d", nbin));
    }
    mh1significance = new TH1F("mh1significance", "mh1significance", Nbin, centralityRange);
    mh1signalToBkgRatio =
        new TH1F("mh1signalToBkgRatio", "mh1signalToBkgRatio", Nbin, centralityRange);
    mh1signalCounts = new TH1F("mh1signalCounts", "mh1signalCounts", Nbin, centralityRange);
    mh1Chi2OverNDF = new TH1F("mh1Chi2OverNDF", "mh1Chi2OverNDF", Nbin, centralityRange);
  }

  for (int nbin = 0; nbin < Nbin; ++nbin) {
    if (constants::use_smear_mc_template && projection_type == 0) {
      TString template_name =
          Form("%s_%.1f_%.1f", constants::smear_mc_template_pt_histogram_name.Data(),
               pTLims[nbin][0], pTLims[nbin][1]);
      if (constants::Fit_function_index == 0) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol1/ptbin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 1) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol2/ptbin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 2) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol3/ptbin/%s", template_name.Data()));
      }
      // f_smear_mc_template_pt = f_smear_mc_template;  // CalculateSignalExtractionResults uses
      // f_smear_mc_template_pt for projection_type==0
    }

    if (constants::use_smear_mc_template && projection_type == 1) {
      TString template_name =
          Form("%s_%.1f_%.1f", constants::smear_mc_template_centrality_histogram_name.Data(),
               centralityLims[nbin][0], centralityLims[nbin][1]);
      if (constants::Fit_function_index == 0) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol1/centralitybin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 1) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol2/centralitybin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 2) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol3/centralitybin/%s", template_name.Data()));
      }
      // f_smear_mc_template_centrality = f_smear_mc_template;  // CalculateSignalExtractionResults
      // uses f_smear_mc_template_centrality for projection_type==1
    }
    TCanvas *c = new TCanvas(Form("cSEMass%d", nbin), "SE mass projections", 800, 1200);

    double rebin_factor = 0.04 / mh1SEPM[nbin]->GetBinWidth(1); // 0.4 is the mass width in MeV/c^2

    // if(projection_type==0){//Mass_pt mass width is 10MeV/c^2,Mass_centrality mass width is
    // 40MeV/c^2
    mh1SEPM[nbin]->Rebin(rebin_factor);
    mh1SEPPMM[nbin]->Rebin(rebin_factor);
    mh1SEPM_Minus_PPMM[nbin]->Rebin(rebin_factor);
    //}
    // c->SetRightMargin(0.12);
    c->Divide(1, 2);

    // marker styles (pick any styles you like: 1 = dot, 2 = cross, 3 = star, etc.)
    SetHistogram(mh1SEPM[nbin], 20, 1, 1.4, 1, 1, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_count_title(), "");
    SetHistogram(mh1SEPPMM[nbin], 20, 3, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
                 Histogram_count_title(), "");
    SetHistogram(mh1SEPM_Minus_PPMM[nbin], 20, 2, 1.4, 1, 2, 2.0, 505, 505,
                 Histogram_invmass_title(), Histogram_count_title(), "");

    // x-axis range on invariant mass
    // 判断x等于2.1，3.1，3.6所在bin的值的大小关系，找出最大的和最小的值
    double y_max_SEPM =
        std::max(mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(2.1)),
                 std::max(mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(3.1)),
                          mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(3.6))));
    double y_min_SEPM =
        std::min(mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(2.1)),
                 std::min(mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(3.1)),
                          mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(3.6))));
    double y_max_SEPPMM =
        std::max(mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(2.1)),
                 std::max(mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(3.1)),
                          mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(3.6))));
    double y_min_SEPPMM =
        std::min(mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(2.1)),
                 std::min(mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(3.1)),
                          mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(3.6))));
    double y_max_SEPM_Minus_PPMM = std::max(
        mh1SEPM_Minus_PPMM[nbin]->GetBinContent(mh1SEPM_Minus_PPMM[nbin]->FindBin(2.1)),
        std::max(mh1SEPM_Minus_PPMM[nbin]->GetBinContent(mh1SEPM_Minus_PPMM[nbin]->FindBin(3.1)),
                 mh1SEPM_Minus_PPMM[nbin]->GetBinContent(mh1SEPM_Minus_PPMM[nbin]->FindBin(3.6))));
    // double y_min_SEPM_Minus_PPMM =
    // std::min(mh1SEPM_Minus_PPMM[nbin]->GetBinContent(mh1SEPM_Minus_PPMM[nbin]->FindBin(2.1)),
    // std::min( mh1SEPM_Minus_PPMM[nbin]->GetBinContent( mh1SEPM_Minus_PPMM[nbin]->FindBin(3.1) ),
    // mh1SEPM_Minus_PPMM[nbin]->GetBinContent( mh1SEPM_Minus_PPMM[nbin]->FindBin(3.6) ) ) );

    SetAxisRange(mh1SEPM[nbin], mass_min, mass_max, 0.2 * y_min_SEPM, 1.6 * y_max_SEPM);
    SetAxisRange(mh1SEPPMM[nbin], mass_min, mass_max, 0.2 * y_min_SEPPMM, 1.6 * y_max_SEPPMM);
    SetAxisRange(mh1SEPM_Minus_PPMM[nbin], mass_min, mass_max, -0.4 * y_max_SEPM_Minus_PPMM,
                 1.6 * y_max_SEPM_Minus_PPMM);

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

    // --- initial guesses (tune if needed) ---
    // const double amp0   = mh1SEPM_Minus_PPMM[nbin]->GetMaximum(); // scale of peak
    // const double mean0  = mean_initial_value;           // J/psi mass [GeV/c^2]
    // const double sigma0 = sigma_initial_value;            // ~30 MeV (detector-dependent)
    // const double alpha0 = 1.5;             // left tail turn-on
    // const double n0     = 3.0;             // tail power
    // const double c0_0 = 0.0, c1_0 = 0.0, c2_0 = 0.0, c3_0 = 0.0;
    double amp0 = 0.0, mean0 = 0.0, sigma0 = 0.0, alpha0 = 0.0, n0 = 0.0, c0_0 = 0.0, c1_0 = 0.0,
           c2_0 = 0.0, c3_0 = 0.0;
    if (!constants::use_smear_mc_template) {
      amp0 = mh1SEPM_Minus_PPMM[nbin]->GetMaximum();
      mean0 = mean_initial_value;
      sigma0 = sigma_initial_value;
      alpha0 = 1.5;
      n0 = 3.0;
      c0_0 = 0.0;
      c1_0 = 0.0;
      c2_0 = 0.0;
      c3_0 = 0.0;
    } else {
      amp0 = 1.0;
      c0_0 = 0.0;
      c1_0 = 0.0;
      c2_0 = 0.0;
      c3_0 = 0.0;
    }

    TFitResultPtr r;

    const double fit_min = fit_range_min;
    const double fit_max = fit_range_max;

    const Double_t mass_window_min = mass_ex_min;
    const Double_t mass_window_max = mass_ex_max;

    // --- build composite: CB(left) + pol2 ---
    // TF1* fTot = FuncLib::CBLeftPlusPol2_Jpsi("fCBL2", fit_min, fit_max,amp0, mean0, sigma0,
    // alpha0, n0,c0_0, c1_0, c2_0);
    TF1 *fTot = nullptr;
    if (!constants::use_smear_mc_template) {
      if (constants::Fit_function_index == 0) {
        fTot = FuncLib::CBLeftPlusPol1_Jpsi("fCBL1", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0);
      } else if (constants::Fit_function_index == 1) {
        fTot = FuncLib::CBLeftPlusPol2_Jpsi("fCBL2", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0, c2_0);
      } else if (constants::Fit_function_index == 2) {
        fTot = FuncLib::CBLeftPlusPol3_Jpsi("fCBL3", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0, c2_0, c3_0);
      }
      fTot->SetParLimits(2, 1e-6, (fit_max - fit_min) / 2.0); // Sigma > 0, keep reasonable
      // fTot->SetParLimits(4, 1.01, 200.0);        // n > 1 for stability
    } else {
      if (constants::Fit_function_index == 0) {
        fTot = FuncLib::SmearMCTemplate_plus_pol1("fSMPL1", f_smear_mc_template, fit_min, fit_max,
                                                  amp0, c0_0, c1_0);
      } else if (constants::Fit_function_index == 1) {
        fTot = FuncLib::SmearMCTemplate_plus_pol2("fSMPL2", f_smear_mc_template, fit_min, fit_max,
                                                  amp0, c0_0, c1_0, c2_0);
      } else if (constants::Fit_function_index == 2) {
        fTot = FuncLib::SmearMCTemplate_plus_pol3("fSMPL3", f_smear_mc_template, fit_min, fit_max,
                                                  amp0, c0_0, c1_0, c2_0, c3_0);
      }
    }

    // optional cosmetics / constraints
    fTot->SetNpx(1000);

    // mh1SEPM_Minus_PPMM[nbin]->Fit(fTot, "R0");

    r = mh1SEPM_Minus_PPMM[nbin]->Fit(fTot, "RS");

    Int_t bin1 = mh1SEPM_Minus_PPMM[nbin]->FindBin(mass_window_min);
    Int_t bin2 = mh1SEPM_Minus_PPMM[nbin]->FindBin(mass_window_max);

    Double_t counts = mh1SEPM_Minus_PPMM[nbin]->Integral(bin1, bin2);
    std::cout << "Counts in " << mass_window_min << "–" << mass_window_max
              << " GeV/c^2 = " << counts << std::endl;

    // --- 2) Extract fitted parameters
    // const double A     = fTot->GetParameter(0);
    // const double Mean  = fTot->GetParameter(1);
    // const double Mean_err = fTot->GetParError(1);
    // const double Sigma = fTot->GetParameter(2);
    // const double Sigma_err = fTot->GetParError(2);
    // const double Alpha = fTot->GetParameter(3);
    // const double n     = fTot->GetParameter(4);
    // double c0 = 0.0, c1 = 0.0, c2 = 0.0, c3 = 0.0;
    double A = 0.0, Mean = 0.0, Mean_err = 0.0, Sigma = 0.0, Sigma_err = 0.0, Alpha = 0.0, n = 0.0,
           c0 = 0.0, c1 = 0.0, c2 = 0.0, c3 = 0.0;
    TF1 *fSig = nullptr;
    TF1 *fBkg = nullptr;
    if (!constants::use_smear_mc_template) {
      A = fTot->GetParameter(0);
      Mean = fTot->GetParameter(1);
      Mean_err = fTot->GetParError(1);
      Sigma = fTot->GetParameter(2);
      Sigma_err = fTot->GetParError(2);
      Alpha = fTot->GetParameter(3);
      n = fTot->GetParameter(4);
      if (constants::Fit_function_index == 0) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
      } else if (constants::Fit_function_index == 1) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
        c2 = fTot->GetParameter(7);
      } else if (constants::Fit_function_index == 2) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
        c2 = fTot->GetParameter(7);
        c3 = fTot->GetParameter(8);
      }
      fSig = FuncLib::CrystalBallLeft_Jpsi("fSig", fit_min, fit_max, A, Mean, Sigma, Alpha, n);
    } else {
      A = fTot->GetParameter(0);
      if (constants::Fit_function_index == 0) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
      } else if (constants::Fit_function_index == 1) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
        c2 = fTot->GetParameter(3);
      } else if (constants::Fit_function_index == 2) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
        c2 = fTot->GetParameter(3);
        c3 = fTot->GetParameter(4);
      }
      fSig = FuncLib::SmearMCTemplate("fSig", f_smear_mc_template, fit_min, fit_max, A);
    }
    fSig->SetNpx(1000);

    f_signal_shape[nbin] = fSig;

    if (constants::Fit_function_index == 0) {
      fBkg = new TF1("fBkg", "pol1", fit_min, fit_max);
      fBkg->SetParameters(c0, c1);
      fBkg->SetNpx(1000);
    } else if (constants::Fit_function_index == 1) {
      fBkg = new TF1("fBkg", "pol2", fit_min, fit_max);
      fBkg->SetParameters(c0, c1, c2);
      fBkg->SetNpx(1000);
    } else if (constants::Fit_function_index == 2) {
      fBkg = new TF1("fBkg", "pol3", fit_min, fit_max);
      fBkg->SetParameters(c0, c1, c2, c3);
      fBkg->SetNpx(1000);
    }

    // --- 5) Styling
    fTot->SetLineColor(kBlack);
    fTot->SetLineWidth(2);

    fSig->SetLineColor(kRed + 1);
    fSig->SetLineStyle(2); // dashed
    fSig->SetLineWidth(3);

    fBkg->SetLineColor(kBlue + 1);
    fBkg->SetLineStyle(3); // dotted
    fBkg->SetLineWidth(3);

    // --- 6) Draw
    //  TCanvas* c = new TCanvas("c_jpsi", "J/psi Signal Extraction", 800, 600);
    gStyle->SetOptStat(0);

    mh1SEPM_Minus_PPMM[nbin]->SetMarkerStyle(20);
    mh1SEPM_Minus_PPMM[nbin]->SetMarkerSize(0.9);
    mh1SEPM_Minus_PPMM[nbin]->SetLineColor(kBlack);
    mh1SEPM_Minus_PPMM[nbin]->Draw("E"); // histogram with error bars
    mh1SEPM_Minus_PPMM[nbin]->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);

    fTot->Draw("SAME");
    fBkg->Draw("SAME");
    fSig->Draw("SAME");

    // --- 7) Legend
    auto leg = new TLegend(0.17, 0.67, 0.65, 0.77);
    SetLegend(leg, 22, 0.030, 0, 0, 0.12);

    if (!constants::use_smear_mc_template) {
      if (constants::Fit_function_index == 0) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol1", "l");
      } else if (constants::Fit_function_index == 1) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol2", "l");
      } else if (constants::Fit_function_index == 2) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol3", "l");
      }
      leg->AddEntry(fSig, "Signal: CB(left)", "l");
    } else {
      if (constants::Fit_function_index == 0) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol1", "l");
      } else if (constants::Fit_function_index == 1) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol2", "l");
      } else if (constants::Fit_function_index == 2) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol3", "l");
      }
      leg->AddEntry(fSig, "Signal: SmearMC template", "l");
    }

    if (constants::Fit_function_index == 0) {
      leg->AddEntry(fBkg, "Background: pol1", "l");
    } else if (constants::Fit_function_index == 1) {
      leg->AddEntry(fBkg, "Background: pol2", "l");
    } else if (constants::Fit_function_index == 2) {
      leg->AddEntry(fBkg, "Background: pol3", "l");
    }
    leg->Draw("same");

    double fit_all_counts = -999.0;
    double fit_all_error = -999.0;

    double fit_bg_counts = -999.0;
    double fit_bg_error = -999.0;

    double fit_sg_counts = -999.0;
    double fit_sg_error = -999.0;

    double fit_sg_all_counts = -999.0;
    double fit_sg_all_error = -999.0;

    double signalCounts = -999.0;
    double signalCounts_err = -999.0;

    double significance = -999.0;
    double significance_err = -999.0;

    double signalToBkgRatio = -999.0;
    double signalToBkgRatio_err = -999.0;

    CalculateSignalExtractionResults(mh1SEPM[nbin], mh1SEPM_Minus_PPMM[nbin], mh1SEPPMM[nbin], r,
                                     mass_window_min, mass_window_max, 0,
                                     // nbin,
                                     1.0, 0.0, fit_all_counts, fit_all_error, fit_bg_counts,
                                     fit_bg_error, fit_sg_counts, fit_sg_error, fit_sg_all_counts,
                                     fit_sg_all_error, signalCounts, signalCounts_err, significance,
                                     significance_err, signalToBkgRatio, signalToBkgRatio_err);

    std::cout << "signalCounts=" << signalCounts << std::endl;
    DrawLatex(Form("N_{J/#psi}: %.3f #pm %.3f", signalCounts, signalCounts_err), 0.17, 0.9, 22,
              0.035, 1);
    DrawLatex(Form("S/B: %.3f #pm %.3f", signalToBkgRatio, signalToBkgRatio_err), 0.17, 0.85, 22,
              0.035, 1);
    DrawLatex(Form("S/#sqrt{S+2B}: %.3f", significance), 0.17, 0.80, 22, 0.035, 1);
    DrawLatex(Form("#chi^{2}/ndf: %.3f", r->Chi2() / r->Ndf()), 0.70, 0.9, 22, 0.035, 1);
    if (!constants::use_smear_mc_template) {
      DrawLatex(Form("#mu: %.3f #pm %.3f", Mean, Mean_err), 0.70, 0.85, 22, 0.035, 1);
      DrawLatex(Form("#sigma: %.3f #pm %.3f", Sigma, Sigma_err), 0.70, 0.80, 22, 0.035, 1);
    } else {
      DrawLatex(Form("Amplitude: %.3f #pm %.3f", fTot->GetParameter(0), fTot->GetParError(0)), 0.70,
                0.825, 22, 0.035, 1);
    }
    DrawLatex(Form("Fit all: %.3f #pm %.3f", fit_all_counts, fit_all_error), 0.70, 0.75, 22, 0.035,
              1);
    DrawLatex(Form("Fit bg: %.3f #pm %.3f", fit_bg_counts, fit_bg_error), 0.70, 0.70, 22, 0.035, 1);
    DrawLatex(Form("Fit all - Fit bg: %.3f #pm %.3f", fit_all_counts - fit_bg_counts, fit_sg_error),
              0.70, 0.65, 22, 0.035, 1);
    DrawLatex(Form("Fit sg: %.3f #pm %.3f", fit_sg_counts, fit_sg_error), 0.70, 0.60, 22, 0.035, 1);

    mh1significance->SetBinContent(nbin + 1, significance);
    mh1significance->SetBinError(nbin + 1, significance_err);
    mh1signalToBkgRatio->SetBinContent(nbin + 1, signalToBkgRatio);
    mh1signalToBkgRatio->SetBinError(nbin + 1, signalToBkgRatio_err);
    mh1signalCounts->SetBinContent(nbin + 1, signalCounts);
    mh1signalCounts->SetBinError(nbin + 1, signalCounts_err);

    mh1Chi2OverNDF->SetBinContent(nbin + 1, r->Chi2() / r->Ndf());

    mean_initial_value = Mean;
    sigma_initial_value = Sigma;

    // name and save
    if (constants::save_signal_extraction_fit_results_same) {
      TString hname = Form("invMass_%s_%.1f_%.1f", projection_type == 0 ? "pT" : "centrality",
                           projection_type == 0 ? pTLims[nbin][0] : centralityLims[nbin][0],
                           projection_type == 0 ? pTLims[nbin][1] : centralityLims[nbin][1]);
      c->SaveAs(Form("%s/%s.pdf", OutputDir.Data(), hname.Data()));
      c->SaveAs(Form("%s/%s.png", OutputDir.Data(), hname.Data()));
    }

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
  int Nbin = 0;
  std::vector<bool> validTRBin(projection_type == 0 ? constants::NpTbin : constants::Ncentralitybin,
                               true);
  if (projection_type == 0) {
    Nbin = NpTbin;
    for (int nbin = 0; nbin < Nbin; ++nbin) {
      mh1SEPM[nbin] = (TH1F *)mh1SEPM_pT[nbin]->Clone(Form("mh1SEPM_TR_%d", nbin));
      mh1TRPM[nbin] = (TH1F *)mh1TRPM_pT[nbin]->Clone(Form("mh1TRPM_%d", nbin));

      mh1SEPPMM[nbin] = (TH1F *)mh1SEPPMM_pT[nbin]->Clone(Form("mh1SEPPMM_%d", nbin));
      if (mTRPMAlreadyNormalizedToLikeSign) {
        TH1F *mappedSE =
            RemapMassToReference(mh1SEPM[nbin], mh1TRPM[nbin], Form("mh1SEPM_TR_mapped_%d", nbin));
        TH1F *mappedLS = RemapMassToReference(mh1SEPPMM[nbin], mh1TRPM[nbin],
                                              Form("mh1SEPPMM_TR_mapped_%d", nbin));
        delete mh1SEPM[nbin];
        delete mh1SEPPMM[nbin];
        mh1SEPM[nbin] = mappedSE;
        mh1SEPPMM[nbin] = mappedLS;
      }

      if (!mTRPMAlreadyNormalizedToLikeSign) {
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
      //     double shiftTR = ShiftHistogramPositive(mh1SEPM_Minus_TR[nbin], 10.0);
      mh1MEPM_mixed[nbin] = (TH1F *)mh1MEPM_pT[nbin]->Clone(Form("mh1MEPM_%d", nbin));
      mh1MEPPMM_mixed[nbin] = (TH1F *)mh1MEPPMM_pT[nbin]->Clone(Form("mh1MEPPMM_mixed_%d", nbin));
      if (mTRPMAlreadyNormalizedToLikeSign) {
        TH1F *mappedME = RemapMassToReference(mh1MEPM_mixed[nbin], mh1TRPM[nbin],
                                              Form("mh1MEPM_TR_mapped_%d", nbin));
        delete mh1MEPM_mixed[nbin];
        mh1MEPM_mixed[nbin] = mappedME;
      }
    }
    mh1significance_TR = new TH1F("mh1significance_TR", "mh1significance_TR", Nbin, pTRange);
    mh1signalToBkgRatio_TR =
        new TH1F("mh1signalToBkgRatio_TR", "mh1signalToBkgRatio_TR", Nbin, pTRange);
    mh1signalCounts_TR = new TH1F("mh1signalCounts_TR", "mh1signalCounts_TR", Nbin, pTRange);
    mh1Chi2OverNDF_TR = new TH1F("mh1Chi2OverNDF_TR", "mh1Chi2OverNDF_TR", Nbin, pTRange);
  } else if (projection_type == 1) {
    Nbin = Ncentralitybin;
    for (int nbin = 0; nbin < Nbin; ++nbin) {
      mh1SEPM[nbin] = (TH1F *)mh1SEPM_centrality[nbin]->Clone(Form("mh1SEPM_TR_%d", nbin));
      mh1TRPM[nbin] = (TH1F *)mh1TRPM_centrality[nbin]->Clone(Form("mh1TRPM_%d", nbin));

      mh1SEPPMM[nbin] = (TH1F *)mh1SEPPMM_centrality[nbin]->Clone(Form("mh1SEPPMM_%d", nbin));
      if (mTRPMAlreadyNormalizedToLikeSign) {
        TH1F *mappedSE =
            RemapMassToReference(mh1SEPM[nbin], mh1TRPM[nbin], Form("mh1SEPM_TR_mapped_%d", nbin));
        TH1F *mappedLS = RemapMassToReference(mh1SEPPMM[nbin], mh1TRPM[nbin],
                                              Form("mh1SEPPMM_TR_mapped_%d", nbin));
        delete mh1SEPM[nbin];
        delete mh1SEPPMM[nbin];
        mh1SEPM[nbin] = mappedSE;
        mh1SEPPMM[nbin] = mappedLS;
      }

      if (!mTRPMAlreadyNormalizedToLikeSign) {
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
      //   double shiftTR = ShiftHistogramPositive(mh1SEPM_Minus_TR[nbin], 10.0);
      mh1MEPM_mixed[nbin] = (TH1F *)mh1MEPM_centrality[nbin]->Clone(Form("mh1MEPM_%d", nbin));
      mh1MEPPMM_mixed[nbin] =
          (TH1F *)mh1MEPPMM_centrality[nbin]->Clone(Form("mh1MEPPMM_mixed_%d", nbin));
      if (mTRPMAlreadyNormalizedToLikeSign) {
        TH1F *mappedME = RemapMassToReference(mh1MEPM_mixed[nbin], mh1TRPM[nbin],
                                              Form("mh1MEPM_TR_mapped_%d", nbin));
        delete mh1MEPM_mixed[nbin];
        mh1MEPM_mixed[nbin] = mappedME;
      }
    }
    mh1significance_TR =
        new TH1F("mh1significance_TR", "mh1significance_TR", Nbin, centralityRange);
    mh1signalToBkgRatio_TR =
        new TH1F("mh1signalToBkgRatio_TR", "mh1signalToBkgRatio_TR", Nbin, centralityRange);
    mh1signalCounts_TR =
        new TH1F("mh1signalCounts_TR", "mh1signalCounts_TR", Nbin, centralityRange);
    mh1Chi2OverNDF_TR = new TH1F("mh1Chi2OverNDF_TR", "mh1Chi2OverNDF_TR", Nbin, centralityRange);
  }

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
    if (constants::use_smear_mc_template && projection_type == 0) {
      TString template_name =
          Form("%s_%.1f_%.1f", constants::smear_mc_template_pt_histogram_name.Data(),
               pTLims[nbin][0], pTLims[nbin][1]);
      if (constants::Fit_function_index == 0) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol1/ptbin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 1) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol2/ptbin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 2) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol3/ptbin/%s", template_name.Data()));
      }
      // f_smear_mc_template_pt = f_smear_mc_template;  // CalculateSignalExtractionResults uses
      // f_smear_mc_template_pt for projection_type==0
    }

    if (constants::use_smear_mc_template && projection_type == 1) {
      TString template_name =
          Form("%s_%.1f_%.1f", constants::smear_mc_template_centrality_histogram_name.Data(),
               centralityLims[nbin][0], centralityLims[nbin][1]);
      if (constants::Fit_function_index == 0) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol1/centralitybin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 1) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol2/centralitybin/%s", template_name.Data()));
      } else if (constants::Fit_function_index == 2) {
        f_smear_mc_template =
            (TF1 *)file_smear_mc_template->Get(Form("pol3/centralitybin/%s", template_name.Data()));
      }
      // f_smear_mc_template_centrality = f_smear_mc_template;  // CalculateSignalExtractionResults
      // uses f_smear_mc_template_centrality for projection_type==1
    }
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
    // c->SetRightMargin(0.12);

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
    // 判断x等于2.1，3.1，3.6所在bin的值的大小关系，找出最大的和最小的值
    double y_max_SEPM =
        std::max(mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(2.1)),
                 std::max(mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(3.1)),
                          mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(3.6))));
    double y_min_SEPM =
        std::min(mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(2.1)),
                 std::min(mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(3.1)),
                          mh1SEPM[nbin]->GetBinContent(mh1SEPM[nbin]->FindBin(3.6))));
    double y_max_SEPPMM =
        std::max(mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(2.1)),
                 std::max(mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(3.1)),
                          mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(3.6))));
    double y_min_SEPPMM =
        std::min(mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(2.1)),
                 std::min(mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(3.1)),
                          mh1SEPPMM[nbin]->GetBinContent(mh1SEPPMM[nbin]->FindBin(3.6))));
    double y_max_SEPM_Minus_TR = std::max(
        mh1SEPM_Minus_TR[nbin]->GetBinContent(mh1SEPM_Minus_TR[nbin]->FindBin(2.1)),
        std::max(mh1SEPM_Minus_TR[nbin]->GetBinContent(mh1SEPM_Minus_TR[nbin]->FindBin(3.1)),
                 mh1SEPM_Minus_TR[nbin]->GetBinContent(mh1SEPM_Minus_TR[nbin]->FindBin(3.6))));
    // double y_min_SEPM_Minus_TR =
    // std::min(mh1SEPM_Minus_TR[nbin]->GetBinContent(mh1SEPM_Minus_TR[nbin]->FindBin(2.1)),
    // std::min( mh1SEPM_Minus_TR[nbin]->GetBinContent( mh1SEPM_Minus_TR[nbin]->FindBin(3.1) ),
    // mh1SEPM_Minus_TR[nbin]->GetBinContent( mh1SEPM_Minus_TR[nbin]->FindBin(3.6) ) ) );

    SetAxisRange(mh1SEPM[nbin], mass_min, mass_max, 0.2 * y_min_SEPM, 1.6 * y_max_SEPM);
    SetAxisRange(mh1SEPPMM[nbin], mass_min, mass_max, 0.2 * y_min_SEPPMM, 1.6 * y_max_SEPPMM);
    SetAxisRange(mh1SEPM_Minus_TR[nbin], mass_min, mass_max, -0.4 * y_max_SEPM_Minus_TR,
                 1.6 * y_max_SEPM_Minus_TR);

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

    // --- initial guesses (tune if needed) ---
    // const double amp0   = mh1SEPM_Minus_TR[nbin]->GetMaximum(); // scale of peak
    // const double mean0  = mean_initial_value;           // J/psi mass [GeV/c^2]
    // const double sigma0 = sigma_initial_value;            // ~30 MeV (detector-dependent)
    // const double alpha0 = 1.5;             // left tail turn-on
    // const double n0     = 3.0;             // tail power
    // const double c0_0 = 0.0, c1_0 = 0.0, c2_0 = 0.0, c3_0 = 0.0;
    double amp0 = 0.0, mean0 = 0.0, sigma0 = 0.0, alpha0 = 0.0, n0 = 0.0, c0_0 = 0.0, c1_0 = 0.0,
           c2_0 = 0.0, c3_0 = 0.0;
    if (!constants::use_smear_mc_template) {
      amp0 = mh1SEPM_Minus_TR[nbin]->GetMaximum();
      mean0 = mean_initial_value;
      sigma0 = sigma_initial_value;
      alpha0 = 1.5;
      n0 = 3.0;
      c0_0 = 0.0;
      c1_0 = 0.0;
      c2_0 = 0.0;
      c3_0 = 0.0;
    } else {
      amp0 = 1.0;
      c0_0 = 0.0;
      c1_0 = 0.0;
      c2_0 = 0.0;
      c3_0 = 0.0;
    }

    TFitResultPtr r;

    const double fit_min = fit_range_min;
    const double fit_max = fit_range_max;

    const Double_t mass_window_min = mass_ex_min;
    const Double_t mass_window_max = mass_ex_max;

    // --- build composite: CB(left) + pol2 ---
    // TF1* fTot = FuncLib::CBLeftPlusPol2_Jpsi("fCBL2", fit_min, fit_max,amp0, mean0, sigma0,
    // alpha0, n0,c0_0, c1_0, c2_0);
    TF1 *fTot = nullptr;
    if (!constants::use_smear_mc_template) {
      if (constants::Fit_function_index == 0) {
        fTot = FuncLib::CBLeftPlusPol1_Jpsi("fCBL1", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0);
      } else if (constants::Fit_function_index == 1) {
        fTot = FuncLib::CBLeftPlusPol2_Jpsi("fCBL2", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0, c2_0);
      } else if (constants::Fit_function_index == 2) {
        fTot = FuncLib::CBLeftPlusPol3_Jpsi("fCBL3", fit_min, fit_max, amp0, mean0, sigma0, alpha0,
                                            n0, c0_0, c1_0, c2_0, c3_0);
      }
      fTot->SetParLimits(2, 1e-6, (fit_max - fit_min) / 2.0); // Sigma > 0, keep reasonable
      // fTot->SetParLimits(4, 1.01, 200.0);        // n > 1 for stability
    } else {
      if (constants::Fit_function_index == 0) {
        fTot = FuncLib::SmearMCTemplate_plus_pol1("fSMPL1", f_smear_mc_template, fit_min, fit_max,
                                                  amp0, c0_0, c1_0);
      } else if (constants::Fit_function_index == 1) {
        fTot = FuncLib::SmearMCTemplate_plus_pol2("fSMPL2", f_smear_mc_template, fit_min, fit_max,
                                                  amp0, c0_0, c1_0, c2_0);
      } else if (constants::Fit_function_index == 2) {
        fTot = FuncLib::SmearMCTemplate_plus_pol3("fSMPL3", f_smear_mc_template, fit_min, fit_max,
                                                  amp0, c0_0, c1_0, c2_0, c3_0);
      }
    }

    // optional cosmetics / constraints
    fTot->SetNpx(1000);

    // mh1SEPM_Minus_TR[nbin]->Fit(fTot, "R0");

    r = mh1SEPM_Minus_TR[nbin]->Fit(fTot, "RS");

    Int_t bin1 = mh1SEPM_Minus_TR[nbin]->FindBin(mass_window_min);
    Int_t bin2 = mh1SEPM_Minus_TR[nbin]->FindBin(mass_window_max);

    Double_t counts = mh1SEPM_Minus_TR[nbin]->Integral(bin1, bin2);
    std::cout << "Counts in " << mass_window_min << "–" << mass_window_max
              << " GeV/c^2 = " << counts << std::endl;

    // --- 2) Extract fitted parameters
    // const double A     = fTot->GetParameter(0);
    // const double Mean  = fTot->GetParameter(1);
    // const double Mean_err = fTot->GetParError(1);
    // const double Sigma = fTot->GetParameter(2);
    // const double Sigma_err = fTot->GetParError(2);
    // const double Alpha = fTot->GetParameter(3);
    // const double n     = fTot->GetParameter(4);
    // double c0 = 0.0, c1 = 0.0, c2 = 0.0, c3 = 0.0;
    double A = 0.0, Mean = 0.0, Mean_err = 0.0, Sigma = 0.0, Sigma_err = 0.0, Alpha = 0.0, n = 0.0,
           c0 = 0.0, c1 = 0.0, c2 = 0.0, c3 = 0.0;
    TF1 *fSig = nullptr;
    TF1 *fBkg = nullptr;
    if (!constants::use_smear_mc_template) {
      A = fTot->GetParameter(0);
      Mean = fTot->GetParameter(1);
      Mean_err = fTot->GetParError(1);
      Sigma = fTot->GetParameter(2);
      Sigma_err = fTot->GetParError(2);
      Alpha = fTot->GetParameter(3);
      n = fTot->GetParameter(4);
      if (constants::Fit_function_index == 0) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
      } else if (constants::Fit_function_index == 1) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
        c2 = fTot->GetParameter(7);
      } else if (constants::Fit_function_index == 2) {
        c0 = fTot->GetParameter(5);
        c1 = fTot->GetParameter(6);
        c2 = fTot->GetParameter(7);
        c3 = fTot->GetParameter(8);
      }
      fSig = FuncLib::CrystalBallLeft_Jpsi("fSig", fit_min, fit_max, A, Mean, Sigma, Alpha, n);
    } else {
      A = fTot->GetParameter(0);
      if (constants::Fit_function_index == 0) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
      } else if (constants::Fit_function_index == 1) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
        c2 = fTot->GetParameter(3);
      } else if (constants::Fit_function_index == 2) {
        c0 = fTot->GetParameter(1);
        c1 = fTot->GetParameter(2);
        c2 = fTot->GetParameter(3);
        c3 = fTot->GetParameter(4);
      }
      fSig = FuncLib::SmearMCTemplate("fSig", f_smear_mc_template, fit_min, fit_max, A);
    }
    fSig->SetNpx(1000);

    f_signal_shape_TR[nbin] = fSig;

    if (constants::Fit_function_index == 0) {
      fBkg = new TF1("fBkg", "pol1", fit_min, fit_max);
      fBkg->SetParameters(c0, c1);
      fBkg->SetNpx(1000);
    } else if (constants::Fit_function_index == 1) {
      fBkg = new TF1("fBkg", "pol2", fit_min, fit_max);
      fBkg->SetParameters(c0, c1, c2);
      fBkg->SetNpx(1000);
    } else if (constants::Fit_function_index == 2) {
      fBkg = new TF1("fBkg", "pol3", fit_min, fit_max);
      fBkg->SetParameters(c0, c1, c2, c3);
      fBkg->SetNpx(1000);
    }

    // --- 5) Styling
    fTot->SetLineColor(kBlack);
    fTot->SetLineWidth(2);

    fSig->SetLineColor(kRed + 1);
    fSig->SetLineStyle(2); // dashed
    fSig->SetLineWidth(3);

    fBkg->SetLineColor(kBlue + 1);
    fBkg->SetLineStyle(3); // dotted
    fBkg->SetLineWidth(3);

    // --- 6) Draw
    //  TCanvas* c = new TCanvas("c_jpsi", "J/psi Signal Extraction", 800, 600);
    gStyle->SetOptStat(0);

    mh1SEPM_Minus_TR[nbin]->SetMarkerStyle(20);
    mh1SEPM_Minus_TR[nbin]->SetMarkerSize(0.9);
    mh1SEPM_Minus_TR[nbin]->SetLineColor(kBlack);
    mh1SEPM_Minus_TR[nbin]->Draw("E"); // histogram with error bars
    mh1SEPM_Minus_TR[nbin]->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);

    fTot->Draw("SAME");
    fBkg->Draw("SAME");
    fSig->Draw("SAME");

    // --- 7) Legend
    auto leg = new TLegend(0.17, 0.67, 0.65, 0.77);
    SetLegend(leg, 22, 0.030, 0, 0, 0.12);

    if (!constants::use_smear_mc_template) {
      if (constants::Fit_function_index == 0) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol1", "l");
      } else if (constants::Fit_function_index == 1) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol2", "l");
      } else if (constants::Fit_function_index == 2) {
        leg->AddEntry(fTot, "Total fit: CB(left)+pol3", "l");
      }
      leg->AddEntry(fSig, "Signal: CB(left)", "l");
    } else {
      if (constants::Fit_function_index == 0) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol1", "l");
      } else if (constants::Fit_function_index == 1) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol2", "l");
      } else if (constants::Fit_function_index == 2) {
        leg->AddEntry(fTot, "Total fit: SmearMC template + pol3", "l");
      }
      leg->AddEntry(fSig, "Signal: SmearMC template", "l");
    }

    if (constants::Fit_function_index == 0) {
      leg->AddEntry(fBkg, "Background: pol1", "l");
    } else if (constants::Fit_function_index == 1) {
      leg->AddEntry(fBkg, "Background: pol2", "l");
    } else if (constants::Fit_function_index == 2) {
      leg->AddEntry(fBkg, "Background: pol3", "l");
    }
    leg->Draw("same");

    double fit_all_counts = -999.0;
    double fit_all_error = -999.0;

    double fit_bg_counts = -999.0;
    double fit_bg_error = -999.0;

    double fit_sg_counts = -999.0;
    double fit_sg_error = -999.0;

    double fit_sg_all_counts = -999.0;
    double fit_sg_all_error = -999.0;

    double signalCounts = -999.0;
    double signalCounts_err = -999.0;

    double significance = -999.0;
    double significance_err = -999.0;

    double signalToBkgRatio = -999.0;
    double signalToBkgRatio_err = -999.0;

    CalculateSignalExtractionResults(mh1SEPM[nbin], mh1SEPM_Minus_TR[nbin], mh1TRPM[nbin], r,
                                     mass_window_min, mass_window_max, 0,
                                     // nbin,
                                     1.0, 0.0, fit_all_counts, fit_all_error, fit_bg_counts,
                                     fit_bg_error, fit_sg_counts, fit_sg_error, fit_sg_all_counts,
                                     fit_sg_all_error, signalCounts, signalCounts_err, significance,
                                     significance_err, signalToBkgRatio, signalToBkgRatio_err);

    std::cout << "signalCounts=" << signalCounts << std::endl;
    DrawLatex(Form("N_{J/#psi}: %.3f #pm %.3f", signalCounts, signalCounts_err), 0.17, 0.9, 22,
              0.035, 1);
    DrawLatex(Form("S/B: %.3f #pm %.3f", signalToBkgRatio, signalToBkgRatio_err), 0.17, 0.85, 22,
              0.035, 1);
    DrawLatex(Form("S/#sqrt{S+2B}: %.3f", significance), 0.17, 0.80, 22, 0.035, 1);
    DrawLatex(Form("#chi^{2}/ndf: %.3f", r->Chi2() / r->Ndf()), 0.70, 0.9, 22, 0.035, 1);
    if (!constants::use_smear_mc_template) {
      DrawLatex(Form("#mu: %.3f #pm %.3f", Mean, Mean_err), 0.70, 0.85, 22, 0.035, 1);
      DrawLatex(Form("#sigma: %.3f #pm %.3f", Sigma, Sigma_err), 0.70, 0.80, 22, 0.035, 1);
    } else {
      DrawLatex(Form("Amplitude: %.3f #pm %.3f", fTot->GetParameter(0), fTot->GetParError(0)), 0.70,
                0.825, 22, 0.035, 1);
    }
    DrawLatex(Form("Fit all: %.3f #pm %.3f", fit_all_counts, fit_all_error), 0.70, 0.75, 22, 0.035,
              1);
    DrawLatex(Form("Fit bg: %.3f #pm %.3f", fit_bg_counts, fit_bg_error), 0.70, 0.70, 22, 0.035, 1);
    DrawLatex(Form("Fit all - Fit bg: %.3f #pm %.3f", fit_all_counts - fit_bg_counts, fit_sg_error),
              0.70, 0.65, 22, 0.035, 1);
    DrawLatex(Form("Fit sg: %.3f #pm %.3f", fit_sg_counts, fit_sg_error), 0.70, 0.60, 22, 0.035, 1);

    mh1significance_TR->SetBinContent(nbin + 1, significance);
    mh1significance_TR->SetBinError(nbin + 1, significance_err);
    mh1signalToBkgRatio_TR->SetBinContent(nbin + 1, signalToBkgRatio);
    mh1signalToBkgRatio_TR->SetBinError(nbin + 1, signalToBkgRatio_err);
    mh1signalCounts_TR->SetBinContent(nbin + 1, signalCounts);
    mh1signalCounts_TR->SetBinError(nbin + 1, signalCounts_err);

    mh1Chi2OverNDF_TR->SetBinContent(nbin + 1, r->Chi2() / r->Ndf());

    mean_initial_value = Mean;
    sigma_initial_value = Sigma;

    // name and save
    if (constants::save_signal_extraction_fit_results_same) {
      TString hname = Form("invMassTR_%s_%.1f_%.1f", projection_type == 0 ? "pT" : "centrality",
                           projection_type == 0 ? pTLims[nbin][0] : centralityLims[nbin][0],
                           projection_type == 0 ? pTLims[nbin][1] : centralityLims[nbin][1]);
      c->SaveAs(Form("%s/%s.pdf", OutputDir.Data(), hname.Data()));
      c->SaveAs(Form("%s/%s.png", OutputDir.Data(), hname.Data()));
    }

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

void SignalExtraction::SELShistogramRFactorCorrection()
{
  if (!mh6SEPM || mh6SEPM->GetNdimensions() < 3)
    throw std::runtime_error("R-factor input must have mass, pT and centrality axes");
  for (THnBase *input : {mh6SEPP, mh6SEMM, mh6MEPM, mh6MEPP, mh6MEMM})
    if (!input || !histogram::SameBinning(*mh6SEPM, *input))
      throw std::runtime_error("All six R-factor inputs must have identical axes and bin edges");
  Int_t Ndim = mh6SEPM->GetNdimensions();
  std::vector<Int_t> coordinate(Ndim, 1);

  mCorrectedLikeSign.reset(static_cast<THnBase *>(mh6SEPP->Clone("mh6SEPPMM")));
  mh6SEPPMM = mCorrectedLikeSign.get();
  mh6SEPPMM->Add(mh6SEMM);

  mMixedLikeSign.reset(static_cast<THnBase *>(mh6MEPP->Clone("mh6MEPPMM")));
  mh6MEPPMM = mMixedLikeSign.get();
  mh6MEPPMM->Add(mh6MEMM);

  Long64_t empty_ME_bins = 0;
  std::function<void(Int_t)> correctBin;
  correctBin = [&](Int_t axis) {
    if (axis == Ndim) {
      Double_t MEPPMM = mh6MEPPMM->GetBinContent(coordinate.data());
      Double_t MEPPMM_err = mh6MEPPMM->GetBinError(coordinate.data());
      Double_t MEPM = mh6MEPM->GetBinContent(coordinate.data());
      Double_t MEPM_err = mh6MEPM->GetBinError(coordinate.data());
      Double_t SEPPMM = mh6SEPPMM->GetBinContent(coordinate.data());
      Double_t SEPPMM_err = mh6SEPPMM->GetBinError(coordinate.data());

      if (MEPPMM == 0.0) {
        empty_ME_bins++;
        return;
      }

      Double_t R_factor = MEPM / MEPPMM;
      Double_t R_factor_err = std::sqrt(std::pow(MEPM_err / MEPPMM, 2) +
                                        std::pow(MEPM * MEPPMM_err / (MEPPMM * MEPPMM), 2));

      mh6SEPPMM->SetBinContent(coordinate.data(), SEPPMM * R_factor);
      mh6SEPPMM->SetBinError(coordinate.data(), std::sqrt(std::pow(SEPPMM_err * R_factor, 2) +
                                                          std::pow(SEPPMM * R_factor_err, 2)));
      return;
    }

    Int_t Nbins = mh6SEPM->GetAxis(axis)->GetNbins();
    Int_t bin_min = axis >= 3 ? 0 : 1;
    Int_t bin_max = axis >= 3 ? Nbins + 1 : Nbins;
    for (Int_t ibin = bin_min; ibin <= bin_max; ++ibin) {
      coordinate[axis] = ibin;
      correctBin(axis + 1);
    }
  };

  correctBin(0);
  if (empty_ME_bins > 0) {
    std::cout << "Kept R=1 for " << empty_ME_bins
              << " bins with empty mixed-event like-sign content." << std::endl;
  }

  auto resetRange = [](THnBase *h) {
    for (Int_t iaxis = 0; iaxis < h->GetNdimensions(); ++iaxis) {
      h->GetAxis(iaxis)->SetRange(0, 0);
    }
  };

  resetRange(mh6SEPM);
  resetRange(mh6SEPPMM);

  for (Int_t ipt = 0; ipt < N_inclusive_pt; ++ipt) {
    for (Int_t icent = 0; icent < N_inclusive_centrality; ++icent) {
      Double_t pt_min = pt_edges[icent].begin()[ipt];
      Double_t pt_max = pt_edges[icent].begin()[ipt + 1];
      Double_t centrality_min = centrality_ranges[icent][0];
      Double_t centrality_max = centrality_ranges[icent][1];

      Int_t pt_bin_min = mh6SEPM->GetAxis(1)->FindBin(pt_min + 1e-6);
      Int_t pt_bin_max = mh6SEPM->GetAxis(1)->FindBin(pt_max - 1e-6);
      Int_t centrality_bin_min = mh6SEPM->GetAxis(2)->FindBin(centrality_min + 1e-6);
      Int_t centrality_bin_max = mh6SEPM->GetAxis(2)->FindBin(centrality_max - 1e-6);

      mh6SEPM->GetAxis(1)->SetRange(pt_bin_min, pt_bin_max);
      mh6SEPM->GetAxis(2)->SetRange(centrality_bin_min, centrality_bin_max);
      mh6SEPPMM->GetAxis(1)->SetRange(pt_bin_min, pt_bin_max);
      mh6SEPPMM->GetAxis(2)->SetRange(centrality_bin_min, centrality_bin_max);

      TString histogram_name =
          Form("pT_%.1f_%.1f_cent_%.1f_%.1f", pt_min, pt_max, centrality_min, centrality_max);

      TH1D *mh1SEPM_double = (TH1D *)mh6SEPM->Projection(0, "E");
      TH1D *mh1SEPPMM_double = (TH1D *)mh6SEPPMM->Projection(0, "E");
      mRFactorUnlikeProjections[ipt][icent].reset(
          ConvertToTH1F(mh1SEPM_double, Form("mh1SEPM_mixcat_%s", histogram_name.Data())));
      mRFactorLikeSignProjections[ipt][icent].reset(
          ConvertToTH1F(mh1SEPPMM_double, Form("mh1SEPPMM_mixcat_%s", histogram_name.Data())));
      mh1SEPM_Compare[ipt][icent] = mRFactorUnlikeProjections[ipt][icent].get();
      mh1SEPPMM_Compare[ipt][icent] = mRFactorLikeSignProjections[ipt][icent].get();

      delete mh1SEPM_double;
      delete mh1SEPPMM_double;

      mRFactorSignalProjections[ipt][icent].reset(static_cast<TH1F *>(mh1SEPM_Compare[ipt][icent]->Clone(
          Form("mh1SEPM_Minus_PPMM_mixcat_%s", histogram_name.Data()))));
      mh1SEPM_Minus_PPMM_Compare[ipt][icent] = mRFactorSignalProjections[ipt][icent].get();
      mh1SEPM_Minus_PPMM_Compare[ipt][icent]->SetDirectory(nullptr);

      mh1SEPM_Minus_PPMM_Compare[ipt][icent]->Add(mh1SEPPMM_Compare[ipt][icent], -1.0);
    }
  }

  resetRange(mh6SEPM);
  resetRange(mh6SEPPMM);
}

bool SignalExtraction::PrepareCategoryCorrectedLikeSign()
{
  if (mCategoryCorrectedLikeSignReady) {
    return true;
  }

  if (mHasPairInputPaths) {
    if (!InputData || InputData->IsZombie())
      throw std::runtime_error("Open the data file before selecting pair inputs");
    const HistogramInputPath *paths[] = {&mPairInputPaths.sePM, &mPairInputPaths.sePP,
        &mPairInputPaths.seMM, &mPairInputPaths.mePM, &mPairInputPaths.mePP, &mPairInputPaths.meMM};
    std::array<THnBase *, 6> sources{};
    std::array<std::unique_ptr<THnBase>, 6> converted;
    for (int i = 0; i < 6; ++i) {
      TObject *object = DataInputObject(*paths[i]);
      sources[i] = dynamic_cast<THnBase *>(object);
      // SEPM is projected directly. The five background inputs enter cell-wise arithmetic.
      auto *sparse = dynamic_cast<THnSparse *>(object);
      if (i > 0 && sparse && UseDenseRFactorInput(*sparse)) {
        converted[i].reset(THn::CreateHn(sparse->GetName(), sparse->GetTitle(), sparse));
        if (!converted[i]) throw std::runtime_error("Cannot copy sparse R-factor input " + std::string(sparse->GetName()));
        sources[i] = converted[i].get();
      }
      if (!sources[i])
        throw std::runtime_error("Missing configured THn pair input: " + std::string(paths[i]->FullName().Data()));
      if (sources[i]->GetNdimensions() < 3 || !histogram::SameBinning(*sources[0], *sources[i]))
        throw std::runtime_error("Configured SE/ME inputs need identical mass, pT, centrality and category axes");
    }
    mConvertedPairInputs = std::move(converted);
    mh6SEPM = sources[0]; mh6SEPP = sources[1]; mh6SEMM = sources[2];
    mh6MEPM = sources[3]; mh6MEPP = sources[4]; mh6MEMM = sources[5];
    mh6TRPM = nullptr;
    mActivePairInputPaths = mPairInputPaths;
    std::cout << "Applying R factor in " << mh6SEPM->GetNdimensions() << "D input cells" << std::endl;
    SELShistogramRFactorCorrection();
    mCategoryCorrectedLikeSignReady = true;
    return true;
  }

  auto *hash_list = dynamic_cast<THashList *>(DataInputContainer("analysis-same-event-pairing/output"));
  auto *list_SEPM = hash_list ? dynamic_cast<TList *>(hash_list->FindObject(
                                    "PairsBarrelSEPM_ElectronTrackSelection_Final"))
                              : nullptr;
  if (!list_SEPM) {
    std::cerr << "Missing same-event unlike-sign input list." << std::endl;
    return false;
  }

  const TString histogram_name = constants::mix_categories_histogram_name;
  if (!list_SEPM->FindObject(histogram_name)) {
    std::cerr << "Cannot find " << histogram_name << " in the SEPM list." << std::endl;
    return false;
  }

  auto getHistogram = [&](const TString &list_name) {
    TList *list = (TList *)hash_list->FindObject(list_name);
    return list ? dynamic_cast<THnBase *>(list->FindObject(histogram_name)) : nullptr;
  };

  mh6SEPM = getHistogram("PairsBarrelSEPM_ElectronTrackSelection_Final");
  mh6SEPP = getHistogram("PairsBarrelSEPP_ElectronTrackSelection_Final");
  mh6SEMM = getHistogram("PairsBarrelSEMM_ElectronTrackSelection_Final");
  mh6MEPM = getHistogram("PairsBarrelMEPM_ElectronTrackSelection_Final");
  mh6MEPP = getHistogram("PairsBarrelMEPP_ElectronTrackSelection_Final");
  mh6MEMM = getHistogram("PairsBarrelMEMM_ElectronTrackSelection_Final");
  mh6TRPM = constants::enable_track_rotation
                 ? getHistogram("PairsBarrelTRPM_ElectronTrackSelection_Final")
                 : nullptr;
  HistogramInputPath *active[] = {&mActivePairInputPaths.sePM, &mActivePairInputPaths.sePP,
      &mActivePairInputPaths.seMM, &mActivePairInputPaths.mePM, &mActivePairInputPaths.mePP, &mActivePairInputPaths.meMM};
  const char *channels[] = {"SEPM", "SEPP", "SEMM", "MEPM", "MEPP", "MEMM"};
  for (int i = 0; i < 6; ++i)
    *active[i] = {"analysis-same-event-pairing/output", TString("PairsBarrel") + channels[i] +
        "_ElectronTrackSelection_Final", histogram_name};

  for (THnBase *histogram : {mh6SEPM, mh6SEPP, mh6SEMM, mh6MEPM, mh6MEPP, mh6MEMM}) {
    if (!histogram || !histogram::SameBinning(*mh6SEPM, *histogram)) {
      std::cerr << "Category SE/ME inputs are missing or have different binning." << std::endl;
      return false;
    }
  }

  std::cout << "Applying R factor category by category using " << histogram_name << std::endl;
  SELShistogramRFactorCorrection();

  mCategoryCorrectedLikeSignReady = true;
  return true;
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
    likeSignBackground = histogram::ProjectMass(*mh6SEPPMM, ptLow, ptHigh, centLow, centHigh,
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
  TNamed("SignalModel", constants::use_raw_mc_template ? "fixed_original_MC" : "CrystalBall").Write();
  TNamed("DataFile", InputData->GetName()).Write();
  TNamed("InputHistogram", mh6SEPM->GetName()).Write();
  if (constants::use_raw_mc_template) TNamed("MCFile", RawMCTemplateFile().Data()).Write();
  TParameter<int>("PolynomialOrder", settings.polynomialOrder).Write();
  TNamed("ResidualBackgroundModel", ResidualBackgroundName(settings.polynomialOrder).Data()).Write();
  TParameter<double>("MassBinWidth", settings.massBinWidth).Write();
  TParameter<double>("RequestedFitLow", settings.fitLow).Write();
  TParameter<double>("RequestedFitHigh", settings.fitHigh).Write();
  TParameter<double>("RequestedCountLow", settings.countLow).Write();
  TParameter<double>("RequestedCountHigh", settings.countHigh).Write();
  TNamed("RFactorInputMode", "native_THn_cells").Write();
  TNamed("RFactorDefinition", "MEPM/(MEPP+MEMM) times (SEPP+SEMM) in each existing input cell; empty denominator keeps R=1").Write();
  TParameter<int>("RFactorDimensions", mh6SEPM->GetNdimensions()).Write();
  const HistogramInputPath *paths[] = {&mActivePairInputPaths.sePM, &mActivePairInputPaths.sePP,
      &mActivePairInputPaths.seMM, &mActivePairInputPaths.mePM, &mActivePairInputPaths.mePP, &mActivePairInputPaths.meMM};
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

SignalExtraction::FitResult SignalExtraction::FitCrystalBallSpectrum(
    TH1F *mh1Unlike, TH1F *mh1Bkg, const TString &histogram_name, const TString &range_title,
    const TString &background_title, const TString &output_dir, const TString &output_prefix,
    bool used_scale_method, const FitOptions &settings, TObjArray *spectra, int bin)
{
  const double fit_range_min = settings.fitLow, fit_range_max = settings.fitHigh;
  const double mass_ex_min = settings.countLow, mass_ex_max = settings.countHigh;
  const int order = settings.polynomialOrder;
  if (order < 0 || order > 5 || !std::isfinite(fit_range_min) || !std::isfinite(fit_range_max) ||
      !std::isfinite(mass_ex_min) || !std::isfinite(mass_ex_max) ||
      !(fit_range_max > fit_range_min) || !(mass_ex_max > mass_ex_min) ||
      mass_ex_min < fit_range_min || mass_ex_max > fit_range_max)
    throw std::invalid_argument("Invalid Crystal Ball fit configuration");

  TH1F *mh1Signal = (TH1F *)mh1Unlike->Clone(Form("mh1Signal_%s", histogram_name.Data()));
  mh1Signal->SetDirectory(nullptr);
  mh1Signal->Add(mh1Bkg, -1.0);

  histogram::RebinMass(*mh1Unlike, settings.massBinWidth);
  histogram::RebinMass(*mh1Bkg, settings.massBinWidth);
  histogram::RebinMass(*mh1Signal, settings.massBinWidth);

  SetHistogram(mh1Unlike, 20, 1, 1.4, 1, 1, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_count_title(), "");
  SetHistogram(mh1Bkg, 20, 3, 1.4, 1, 3, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_count_title(), "");
  SetHistogram(mh1Signal, 20, 2, 1.4, 1, 2, 2.0, 505, 505, Histogram_invmass_title(),
               Histogram_count_title(), "");

  Double_t y_max_unlike = std::max({mh1Unlike->GetBinContent(mh1Unlike->FindBin(2.1)),
                                    mh1Unlike->GetBinContent(mh1Unlike->FindBin(3.1)),
                                    mh1Unlike->GetBinContent(mh1Unlike->FindBin(3.6))});
  Double_t y_min_unlike = std::min({mh1Unlike->GetBinContent(mh1Unlike->FindBin(2.1)),
                                    mh1Unlike->GetBinContent(mh1Unlike->FindBin(3.1)),
                                    mh1Unlike->GetBinContent(mh1Unlike->FindBin(3.6))});
  Double_t y_max_bkg = std::max({mh1Bkg->GetBinContent(mh1Bkg->FindBin(2.1)),
                                 mh1Bkg->GetBinContent(mh1Bkg->FindBin(3.1)),
                                 mh1Bkg->GetBinContent(mh1Bkg->FindBin(3.6))});
  Double_t y_min_bkg = std::min({mh1Bkg->GetBinContent(mh1Bkg->FindBin(2.1)),
                                 mh1Bkg->GetBinContent(mh1Bkg->FindBin(3.1)),
                                 mh1Bkg->GetBinContent(mh1Bkg->FindBin(3.6))});
  Double_t y_max_signal = std::max({mh1Signal->GetBinContent(mh1Signal->FindBin(2.1)),
                                    mh1Signal->GetBinContent(mh1Signal->FindBin(3.1)),
                                    mh1Signal->GetBinContent(mh1Signal->FindBin(3.6))});

  SetAxisRange(mh1Unlike, mass_min, mass_max, 0.2 * y_min_unlike, 1.6 * y_max_unlike);
  SetAxisRange(mh1Bkg, mass_min, mass_max, 0.2 * y_min_bkg, 1.6 * y_max_bkg);
  SetAxisRange(mh1Signal, mass_min, mass_max, -0.4 * y_max_signal, 1.6 * y_max_signal);

  SetAxisSize(mh1Unlike, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
  SetAxisSize(mh1Bkg, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);
  SetAxisSize(mh1Signal, 0.06, 0.06, 1.1, 1.2, 0.05, 0.055, 0.01, 0.01);

  TCanvas *c = new TCanvas(Form("c_%s_%s", output_prefix.Data(), histogram_name.Data()),
                           "R-factor background comparison", 1000, 1200);
  c->Divide(1, 2);

  c->cd(1);
  SetgPad(0.14, 0.01, 0.06, 0.0);
  mh1Unlike->Draw();
  mh1Unlike->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);
  mh1Bkg->Draw("same");

  TLegend *leg1 = new TLegend(0.60, 0.54, 0.85, 0.72);
  SetLegend(leg1, 22, 0.038, 0, 0, 0.18);
  leg1->AddEntry(mh1Unlike, "UnLikeSign", "l");
  leg1->AddEntry(mh1Bkg, background_title, "l");
  leg1->Draw("same");

  DrawLatex(MainLatex(), 0.17, 0.84, 22, 0.057, 1);
  DrawLatex(SubLatex1(), 0.17, 0.76, 22, 0.047, 1);
  DrawLatex(range_title, 0.17, 0.68, 22, 0.040, 1);

  c->cd(2);
  SetgPad(0.14, 0.01, 0.0, 0.14);

  Double_t amp0 = mh1Signal->GetMaximum();
  Double_t mean0 = mean_initial_value;
  Double_t sigma0 = sigma_initial_value;
  Double_t alpha0 = 1.5;
  Double_t n0 = 3.0;
  Double_t c0_0 = 0.0;
  Double_t c1_0 = 0.0;
  Double_t c2_0 = 0.0;
  Double_t c3_0 = 0.0;

  TF1 *fTot = nullptr;
  if (order == 0) {
    auto cbPlusExponential = [](double *x, double *p) {
      return p[0] * FuncLib::_cb_core_left(x[0], p[1], p[2], p[3], p[4]) + ResidualExponential(x[0], p + 5);
    };
    fTot = new TF1(Form("fTot_%s_%s", output_prefix.Data(), histogram_name.Data()),
                   cbPlusExponential, fit_range_min, fit_range_max, 7);
    fTot->SetParNames("Amp", "Mean", "Sigma", "Alpha", "n", "residual_log_norm", "residual_slope");
    // Use the sidebands to seed the residual level independently of the J/psi peak.
    double sum = 0.0, sumWeight = 0.0;
    for (int ibin = 1; ibin <= mh1Signal->GetNbinsX(); ++ibin) {
      const double x = mh1Signal->GetBinCenter(ibin), err = mh1Signal->GetBinError(ibin);
      if (x < fit_range_min || x > fit_range_max || (x >= mass_ex_min && x <= mass_ex_max) || err <= 0.)
        continue;
      const double w = 1.0 / (err * err);
      sum += w * mh1Signal->GetBinContent(ibin);
      sumWeight += w;
    }
    const double norm = sumWeight > 0.0 ? std::max(1.0, sum / sumWeight) : 1.0;
    fTot->SetParameters(amp0, mean0, sigma0, alpha0, n0, std::log(norm), 0.);
  } else if (order == 1) {
    fTot = FuncLib::CBLeftPlusPol1_Jpsi(
        Form("fTot_%s_%s", output_prefix.Data(), histogram_name.Data()), fit_range_min,
        fit_range_max, amp0, mean0, sigma0, alpha0, n0, c0_0, c1_0);
  } else if (order == 2) {
    fTot = FuncLib::CBLeftPlusPol2_Jpsi(
        Form("fTot_%s_%s", output_prefix.Data(), histogram_name.Data()), fit_range_min,
        fit_range_max, amp0, mean0, sigma0, alpha0, n0, c0_0, c1_0, c2_0);
  } else if (order == 3) {
    fTot = FuncLib::CBLeftPlusPol3_Jpsi(
        Form("fTot_%s_%s", output_prefix.Data(), histogram_name.Data()), fit_range_min,
        fit_range_max, amp0, mean0, sigma0, alpha0, n0, c0_0, c1_0, c2_0, c3_0);
  } else if (order == 4) {
    auto cbPlusQuartic = [](double *x, double *p) {
      return p[0] * FuncLib::_cb_core_left(x[0], p[1], p[2], p[3], p[4]) + CenteredPolynomial(x[0], p + 5, 4);
    };
    fTot = new TF1(Form("fTot_%s_%s", output_prefix.Data(), histogram_name.Data()),
                   cbPlusQuartic, fit_range_min, fit_range_max, 10);
    fTot->SetParNames("Amp", "Mean", "Sigma", "Alpha", "n", "b0", "b1", "b2", "b3", "b4");
    // Seed the signal from this spectrum's peak and mass bin width.
    int peak = mh1Signal->FindFixBin(mass_ex_min);
    const int last = mh1Signal->FindFixBin(std::nextafter(mass_ex_max, mass_ex_min));
    for (int bin = peak + 1; bin <= last; ++bin)
      if (mh1Signal->GetBinContent(bin) > mh1Signal->GetBinContent(peak)) peak = bin;
    fTot->SetParameters(mh1Signal->GetBinContent(peak), mh1Signal->GetBinCenter(peak),
                        mh1Signal->GetBinWidth(peak), alpha0, n0, 0., 0., 0., 0., 0.);
  } else if (order == 5) {
    auto cbPlusPol1OverExp = [](double *x, double *p) {
      return p[0] * FuncLib::_cb_core_left(x[0], p[1], p[2], p[3], p[4]) +
             ResidualPol1OverExp(x[0], p + 5);
    };
    fTot = new TF1(Form("fTot_%s_%s", output_prefix.Data(), histogram_name.Data()),
                   cbPlusPol1OverExp, fit_range_min, fit_range_max, 8);
    fTot->SetParNames("Amp", "Mean", "Sigma", "Alpha", "n", "b0", "b1", "k");
    const auto seed = Pol1OverExpFitSeed(*mh1Signal, fit_range_min, fit_range_max, 0., [&](double x) {
      return FuncLib::_cb_core_left(x, mean0, sigma0, alpha0, n0);
    });
    fTot->SetParameters(seed[0], mean0, sigma0, alpha0, n0, seed[1], seed[2], seed[3]);
  }

  fTot->SetParLimits(2, 1e-6, (fit_range_max - fit_range_min) / 2.0);
  fTot->SetNpx(1000);
  TFitResultPtr r = mh1Signal->Fit(fTot, "RS");

  Double_t A = fTot->GetParameter(0);
  Double_t Mean = fTot->GetParameter(1);
  Double_t Mean_err = fTot->GetParError(1);
  Double_t Sigma = fTot->GetParameter(2);
  Double_t Sigma_err = fTot->GetParError(2);
  Double_t Alpha = fTot->GetParameter(3);
  Double_t n = fTot->GetParameter(4);

  TF1 *fSig =
      FuncLib::CrystalBallLeft_Jpsi(Form("fSig_%s_%s", output_prefix.Data(), histogram_name.Data()),
                                    fit_range_min, fit_range_max, A, Mean, Sigma, Alpha, n);
  const TString bkgName = Form("fBkg_%s_%s", output_prefix.Data(), histogram_name.Data());
  TF1 *fBkg = new TF1(bkgName, CBResidualFormula(order).Data(),
                      fit_range_min, fit_range_max);
  fBkg->SetParameters(fTot->GetParameters() + 5);
  if (order == 0 || order == 5) {
    for (int i = 0; i < fBkg->GetNpar(); ++i) {
      fBkg->SetParName(i, fTot->GetParName(5 + i));
      fBkg->SetParError(i, fTot->GetParError(5 + i));
    }
  }

  fTot->SetLineColor(kBlack);
  fTot->SetLineWidth(2);

  fSig->SetLineColor(kRed + 1);
  fSig->SetLineStyle(2);
  fSig->SetLineWidth(3);

  fBkg->SetLineColor(kBlue + 1);
  fBkg->SetLineStyle(3);
  fBkg->SetLineWidth(3);

  mh1Signal->SetMarkerStyle(20);
  mh1Signal->SetMarkerSize(0.9);
  mh1Signal->SetLineColor(kBlack);
  // Set the final display range after fitting; keep the fit initialization unchanged.
  Double_t signal_plot_min = 0.0, signal_plot_max = 0.0;
  Int_t first_signal_bin = std::max(1, mh1Signal->FindBin(fit_range_min));
  Int_t last_signal_bin = std::min(mh1Signal->GetNbinsX(), mh1Signal->FindBin(fit_range_max));
  for (Int_t ibin = first_signal_bin; ibin <= last_signal_bin; ++ibin) {
    Double_t value = mh1Signal->GetBinContent(ibin);
    Double_t error = mh1Signal->GetBinError(ibin);
    signal_plot_min = std::min(signal_plot_min, value - error);
    signal_plot_max = std::max(signal_plot_max, value);
  }
  mh1Signal->SetMinimum(1.2 * signal_plot_min);
  mh1Signal->SetMaximum(1.2 * signal_plot_max);
  mh1Signal->GetXaxis()->SetRangeUser(fit_range_min, fit_range_max);
  mh1Signal->Draw("E");
  fTot->Draw("SAME");
  fBkg->Draw("SAME");
  fSig->Draw("SAME");

  TLegend *leg2 = new TLegend(0.17, 0.67, 0.65, 0.77);
  SetLegend(leg2, 22, 0.030, 0, 0, 0.12);
  const TString model = ResidualBackgroundName(order);
  leg2->AddEntry(fTot, "Total fit: CB(left)+" + model, "l");
  leg2->AddEntry(fSig, "Signal: CB(left)", "l");
  leg2->AddEntry(fBkg, "Background: " + model, "l");
  leg2->Draw("same");

  Double_t fit_all_counts = -999.0;
  Double_t fit_all_error = -999.0;
  Double_t fit_bg_counts = -999.0;
  Double_t fit_bg_error = -999.0;
  Double_t fit_sg_counts = -999.0;
  Double_t fit_sg_error = -999.0;
  Double_t fit_sg_all_counts = -999.0;
  Double_t fit_sg_all_error = -999.0;
  Double_t signalCounts = -999.0;
  Double_t signalCounts_err = -999.0;
  Double_t significance = -999.0;
  Double_t significance_err = -999.0;
  Double_t signalToBkgRatio = -999.0;
  Double_t signalToBkgRatio_err = -999.0;

  CalculateSignalExtractionResults(mh1Unlike, mh1Signal, mh1Bkg, r, mass_ex_min, mass_ex_max,
                                   used_scale_method,
                                   1.0, 0.0, fit_all_counts, fit_all_error, fit_bg_counts,
                                   fit_bg_error, fit_sg_counts, fit_sg_error, fit_sg_all_counts,
                                   fit_sg_all_error, signalCounts, signalCounts_err, significance,
                                   significance_err, signalToBkgRatio, signalToBkgRatio_err, order);

  DrawLatex(Form("N_{J/#psi}: %.3f #pm %.3f", signalCounts, signalCounts_err), 0.17, 0.90, 22,
            0.035, 1);
  DrawLatex(Form("S/B: %.3f #pm %.3f", signalToBkgRatio, signalToBkgRatio_err), 0.17, 0.85, 22,
            0.035, 1);
  DrawLatex(Form(used_scale_method == 0 ? "S/#sqrt{S+2B}: %.3f" : "S/#sqrt{S+B}: %.3f",
                 significance), 0.17, 0.80, 22, 0.035, 1);
  DrawLatex(Form("#chi^{2}/ndf: %.3f", r->Chi2() / r->Ndf()), 0.65, 0.90, 22, 0.030, 1);
  DrawLatex(Form("#mu: %.3f #pm %.3f", Mean, Mean_err), 0.65, 0.85, 22, 0.030, 1);
  DrawLatex(Form("#sigma: %.3f #pm %.3f", Sigma, Sigma_err), 0.65, 0.80, 22, 0.030, 1);
  DrawLatex(Form("Fit all: %.1f #pm %.1f", fit_all_counts, fit_all_error), 0.65, 0.75, 22, 0.030,
            1);
  DrawLatex(Form("Fit bg: %.1f #pm %.1f", fit_bg_counts, fit_bg_error), 0.65, 0.70, 22, 0.030, 1);
  DrawLatex(Form("Fit all - Fit bg: %.1f #pm %.1f", fit_all_counts - fit_bg_counts, fit_sg_error),
            0.65, 0.65, 22, 0.030, 1);
  DrawLatex(Form("Fit sg: %.1f #pm %.1f", fit_sg_counts, fit_sg_error), 0.65, 0.60, 22, 0.030, 1);

  FitResult result;
  result.status = r->Status();
  result.covarianceStatus = r->CovMatrixStatus();
  result.valid = r->IsValid() && r->Status() == 0 && r->CovMatrixStatus() >= 2 && r->Ndf() > 0;
  result.chi2 = r->Chi2(); result.ndf = r->Ndf();
  result.low = mh1Signal->GetXaxis()->GetBinLowEdge(mh1Signal->FindBin(mass_ex_min));
  result.high = mh1Signal->GetXaxis()->GetBinUpEdge(mh1Signal->FindBin(mass_ex_max));
  result.massPeak = Mean; result.massPeakError = Mean_err;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  result.value = {signalCounts, signalToBkgRatio, significance, result.chi2 / result.ndf,
                     nan, nan, A, fit_sg_counts, fit_bg_counts};
  result.error = {signalCounts_err, signalToBkgRatio_err, significance_err, 0.,
                     nan, nan, fTot->GetParError(0), fit_sg_error, fit_bg_error};
  result.WriteHistograms(spectra, bin);

  mh1Unlike->Write("unlike"); mh1Bkg->Write("combinatorial_background");
  mh1Signal->Write("subtracted"); r->Write("fit_result");
  r->GetCovarianceMatrix().Write("covariance");
  fTot->Write("fTotal"); fSig->Write("fSignal"); fBkg->Write("fBackground");
  TParameter<int>("fit_status", result.status).Write();
  TParameter<int>("covariance_status", result.covarianceStatus).Write();
  TParameter<int>("valid_fit", result.valid).Write();
  TParameter<double>("mass_window_low", result.low).Write();
  TParameter<double>("mass_window_high", result.high).Write();
  TParameter<double>("massPeak", Mean).Write();
  TParameter<double>("massPeak_error", Mean_err).Write();
  TParameter<double>("CB_sigma", Sigma).Write();
  TParameter<double>("CB_sigma_error", Sigma_err).Write();
  c->Write("fit_canvas");
  if (settings.savePlots) {
    c->SaveAs(Form("%s/%s_%s.pdf", output_dir.Data(), output_prefix.Data(), histogram_name.Data()));
    c->SaveAs(Form("%s/%s_%s.png", output_dir.Data(), output_prefix.Data(), histogram_name.Data()));
  }

  if (r->Status() == 0) {
    mean_initial_value = Mean;
    sigma_initial_value = Sigma;
  }

  delete c;
  delete mh1Signal;
  return result;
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
      TH1F *mh1Unlike = (TH1F *)mh1SEPM_Compare[ipt][icent]->Clone(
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
  }

  if (!centralityBins.empty()) {
    const TString path = Form("centrality/pt_%g_%g", ptMin, ptMax);
    spectra.push_back({path, false, centralityBins, ptMin, ptMax, {}});
  }
  return spectra;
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

void SignalExtraction::FitLikeSignSpectra(std::vector<FitSpectrum> &series, const TString &plotDirectory)
{
  FitLikeSignSpectra(series, plotDirectory, constants::yield_rapidity_min, constants::yield_rapidity_max);
}

void SignalExtraction::FitLikeSignSpectra(std::vector<FitSpectrum> &series, const TString &plotDirectory,
                                         double rapidityLow, double rapidityHigh)
{
  if (series.empty()) return;
  TDirectory::TContext context;
  if (!Output || Output->IsZombie() || !Output->IsOpen() || !Output->IsWritable())
    throw std::runtime_error("Signal extraction output file is not writable");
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
      const double pl = item.versusPt ? item.edges[i - 1] : item.fixedLow;
      const double ph = item.versusPt ? item.edges[i] : item.fixedHigh;
      const double cl = item.versusPt ? item.fixedLow : item.edges[i - 1];
      const double ch = item.versusPt ? item.fixedHigh : item.edges[i];
      histogram::AlignedBins(*mh6SEPM->GetAxis(1), pl, ph);
      histogram::AlignedBins(*mh6SEPM->GetAxis(2), cl, ch);
      if (constants::use_raw_mc_template)
        ProjectRawMCTemplate(pl, ph, cl, ch, item.versusPt, rapidityLow, rapidityHigh);
    }
  }
  Output->cd();
  auto *root = Output->GetDirectory("LS_RFactor");
  if (!root) root = Output->mkdir("LS_RFactor");
  // Clear the selected axes so old centrality selections/fit bins cannot survive a rerun.
  root->cd();
  if (std::any_of(series.begin(), series.end(), [](const FitSpectrum &s) { return s.versusPt; }))
    root->Delete("pT;*");
  if (std::any_of(series.begin(), series.end(), [](const FitSpectrum &s) { return !s.versusPt; }))
    root->Delete("centrality;*");
  const char *model = constants::use_raw_mc_template ? "fixed_original_MC" : "CrystalBall";
  TNamed("SignalModel", model).Write("SignalModel", TObject::kOverwrite);
  TNamed("DataFile", InputData->GetName()).Write("DataFile", TObject::kOverwrite);
  TNamed("InputHistogram", mh6SEPM->GetName()).Write("InputHistogram", TObject::kOverwrite);
  TParameter<int>("PolynomialOrder", settings.polynomialOrder).Write("PolynomialOrder", TObject::kOverwrite);
  TNamed("ResidualBackgroundModel", ResidualBackgroundName(settings.polynomialOrder).Data())
      .Write("ResidualBackgroundModel", TObject::kOverwrite);
  TNamed("CountsDefinition", "Window sum(SEPM-LS^R) minus fitted residual background; bin errors are statistical; no efficiency/event/bin-width correction").Write("CountsDefinition", TObject::kOverwrite);
  const TString plots = plotDirectory.IsNull() ? constants::output_picture_path + "/fit_results_compare_LS"
                                              : plotDirectory;
  const char *diagnostics[] = {"fitStatus", "covarianceStatus", "validFit", "massWindowLow",
                               "massWindowHigh", "massPeak"};
  std::vector<const char *> names(std::begin(kFitMetricNames), std::end(kFitMetricNames));
  names.insert(names.end(), std::begin(diagnostics), std::end(diagnostics));
  const char *plotTitles[] = {"N_{J/#psi} (raw counts)", "S/B", "S/#sqrt{S+2B}", "#chi^{2}/ndf"};
  for (auto &item : series) {
    item.fits.clear();
    auto *directory = root->mkdir(item.path, "", kTRUE);
    if (!directory) throw std::runtime_error("Cannot create R-factor output series");
    directory->cd();
    TNamed("SignalModel", model).Write();
    TNamed("DataFile", InputData->GetName()).Write();
    TNamed("InputHistogram", mh6SEPM->GetName()).Write();
    if (constants::use_raw_mc_template) {
      TNamed("MCFile", RawMCTemplateFile().Data()).Write();
      TNamed("RawCountErrorModel", RawCountErrorModelFor(settings.polynomialOrder)).Write();
    }
    TParameter<int>("PolynomialOrder", settings.polynomialOrder).Write();
    TNamed("ResidualBackgroundModel", ResidualBackgroundName(settings.polynomialOrder).Data()).Write();
    TParameter<double>(item.versusPt ? "centralityLow" : "ptLow", item.fixedLow).Write();
    TParameter<double>(item.versusPt ? "centralityHigh" : "ptHigh", item.fixedHigh).Write();
    TParameter<double>("RequestedFitLow", fit_range_min).Write();
    TParameter<double>("RequestedFitHigh", fit_range_max).Write();
    TParameter<double>("RequestedCountLow", mass_ex_min).Write();
    TParameter<double>("RequestedCountHigh", mass_ex_max).Write();
    TObjArray histograms;
    histograms.SetOwner(kTRUE);
    for (size_t metric = 0; metric < names.size(); ++metric) {
      auto *histogram = new TH1D(names[metric], "", item.edges.size() - 1, item.edges.data());
      histogram->SetDirectory(nullptr);
      histogram->Sumw2();
      histogram->GetXaxis()->SetTitle(item.versusPt ? "p_{T} (GeV/c)" : "Centrality (%)");
      histogram->GetYaxis()->SetTitle(metric < 4 ? plotTitles[metric] : names[metric]);
      histograms.Add(histogram);
    }
    for (size_t i = 1; i < item.edges.size(); ++i) {
      const double pl = item.versusPt ? item.edges[i - 1] : item.fixedLow;
      const double ph = item.versusPt ? item.edges[i] : item.fixedHigh;
      const double cl = item.versusPt ? item.fixedLow : item.edges[i - 1];
      const double ch = item.versusPt ? item.fixedHigh : item.edges[i];
      auto *bin = directory->mkdir(Form("fits/bin_%02zu", i), "", kTRUE);
      bin->cd();
      const FitResult result = PlotRFactorResult(pl, ph, cl, ch, item.versusPt,
                                                 plots + "/" + item.path + "/fits",
                                                 &settings, &histograms, i, {rapidityLow, rapidityHigh});
      item.fits.push_back(result);
      const double values[] = {double(result.status), double(result.covarianceStatus), double(result.valid),
                               result.low, result.high, result.massPeak};
      for (int metric = 0; metric < 6; ++metric)
        static_cast<TH1 *>(histograms.FindObject(diagnostics[metric]))->SetBinContent(i, values[metric]);
      static_cast<TH1 *>(histograms.FindObject("massPeak"))->SetBinError(i, result.massPeakError);
    }
    directory->cd();
    for (auto *histogram : histograms) histogram->Write();
    for (int metric : {0, 1, 2, 3}) {
      auto &h = *static_cast<TH1D *>(histograms.At(metric));
      TCanvas canvas(TString("canvas_") + h.GetName(), "R-factor LS", 900, 700);
      SetgPad(.15, .04, .08, .14);
      h.SetStats(false); h.SetMarkerStyle(20);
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
      DrawLatex(Form("%s + %s", constants::use_raw_mc_template ? "Original MC" : "CB",
                     ResidualBackgroundName(settings.polynomialOrder).Data()), .18, .79, 22, .035, 1);
      canvas.SaveAs(plots + "/" + item.path + "/" + h.GetName() + ".png");
      canvas.SaveAs(plots + "/" + item.path + "/" + h.GetName() + ".pdf");
      canvas.Write(TString("canvas_") + h.GetName());
    }
  }
  Output->Flush();
  if (Output->TestBit(TFile::kWriteError))
    throw std::runtime_error("Failed to write R-factor fit histograms");
  std::cout << "[R-factor LS] Saved spectra in " << Output->GetName() << ":LS_RFactor" << std::endl;
}

void SignalExtraction::PlotCategoryScaledMixedEvent(bool useRFactorCorrectedLikeSign)
{
  if (!PrepareCategoryCorrectedLikeSign()) {
    return;
  }

  THnBase *like_sign = mh6SEPPMM;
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

      TH1F *mh1Unlike =
          (TH1F *)mh1SEPM_Compare[ipt][icent]->Clone(Form("mh1Unlike_ME_%s", tag.Data()));
      TH1F *mh1LikeSign = nullptr;
      if (useRFactorCorrectedLikeSign) {
        mh1LikeSign =
            (TH1F *)mh1SEPPMM_Compare[ipt][icent]->Clone(Form("mh1LikeSign_ME_%s", tag.Data()));
      } else {
        like_sign->GetAxis(1)->SetRange(like_sign->GetAxis(1)->FindBin(pt_min + 1e-6),
                                        like_sign->GetAxis(1)->FindBin(pt_max - 1e-6));
        like_sign->GetAxis(2)->SetRange(like_sign->GetAxis(2)->FindBin(cent_min + 1e-6),
                                        like_sign->GetAxis(2)->FindBin(cent_max - 1e-6));
        TH1D *mass = like_sign->Projection(0, "E");
        mh1LikeSign = ConvertToTH1F(mass, Form("mh1LikeSign_ME_%s", tag.Data()));
        delete mass;
      }
      mh1Unlike->SetDirectory(nullptr);
      mh1LikeSign->SetDirectory(nullptr);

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

SignalExtraction::FitResult SignalExtraction::FitRawMCTemplate(
    TH1F &unlike, TH1F &background, TH1 &mc, int order, double scaleRelativeError,
    bool meCentrality, const TString &tag, const TString &selection, const TString &backgroundTitle,
    const TString &plotDirectory, bool versusPt, const FitOptions *options, TObjArray *spectra, int bin)
{
  const FitOptions settings = options ? *options : FitOptions{};
  if (order < 0 || order > 5)
    throw std::invalid_argument("Raw-MC residual model must be 0 (exponential), 1-4 (polynomial), or 5 (pol1/exp)");
  if (!std::isfinite(settings.fitLow) || !std::isfinite(settings.fitHigh) ||
      !std::isfinite(settings.countLow) || !std::isfinite(settings.countHigh) ||
      !(settings.fitHigh > settings.fitLow) || !(settings.countHigh > settings.countLow) ||
      settings.countLow < settings.fitLow || settings.countHigh > settings.fitHigh)
    throw std::invalid_argument(
        "Raw-MC fit requires finite increasing fit/counting ranges with the counting window inside the fit range");

  FitResult result;
  RawMCMinimizerSettings minimizerSettings;

  // Real data and reconstructed MC have already been projected for this selection.
  TH1F subtracted(unlike);
  subtracted.SetName("subtracted");
  subtracted.SetDirectory(nullptr);
  subtracted.Add(&background, -1.);
  const RawMCShape shape(mc);
  const double width = unlike.GetBinWidth(1);
  const double fitLow = settings.fitLow;
  const double fitHigh = settings.fitHigh;
  const int first = subtracted.FindFixBin(settings.countLow);
  const int last = subtracted.FindFixBin(settings.countHigh);
  result.low = subtracted.GetBinLowEdge(first);
  result.high = subtracted.GetBinLowEdge(last + 1);

  // Integrate the MC and average the residual function within each data mass bin.
  constexpr int signalParameters = 3;
  const int backgroundParameters = ResidualParameterCount(order);
  const int npar = signalParameters + backgroundParameters;
  double fitPivot = kPolynomialOrigin;
  TF1 total(
      "rawMC_model_" + tag,
      [&shape, &fitPivot, width, order](double *x, double *p) {
        const double low = x[0] - width / 2.;
        const double high = x[0] + width / 2.;
        return shape.integral(low, high, p) +
               RawMCResidualIntegral(low, high, p + signalParameters, order, fitPivot) / width;
      },
      fitLow, fitHigh, npar);

  // Determine the starting background from sidebands, then fit the full mass range.
  TGraphErrors sidebands;
  double sidebandSum = 0., sidebandWeight = 0.;
  for (int b = 1; b <= subtracted.GetNbinsX(); ++b) {
    const double x = subtracted.GetBinCenter(b);
    const double error = subtracted.GetBinError(b);
    if (x < fitLow || x > fitHigh || (x >= 2.5 && x <= 3.2) || error <= 0.)
      continue;
    const int n = sidebands.GetN();
    sidebands.SetPoint(n, x, subtracted.GetBinContent(b));
    sidebands.SetPointError(n, 0., error);
    sidebandSum += subtracted.GetBinContent(b) / (error * error);
    sidebandWeight += 1. / (error * error);
  }
  TF1 sideband(
      "rawMC_sideband_" + tag,
      [order](double *x, double *p) {
        if (order == 5) return ResidualPol1OverExp(x[0], p);
        return order == 0 ? ResidualExponential(x[0], p) : CenteredPolynomial(x[0], p, order);
      }, fitLow, fitHigh, backgroundParameters);
  const double unitTemplate[] = {1., 0., 0.};
  std::array<double, 4> ratioSeed{};
  if (order == 5) {
    ratioSeed = Pol1OverExpFitSeed(subtracted, fitLow, fitHigh, width, [&](double x) {
      return shape.integral(x - width / 2., x + width / 2., unitTemplate);
    });
    sideband.SetParameters(ratioSeed.data() + 1);
  } else if (order == 0) {
    const double height = sidebandWeight > 0. ? sidebandSum / sidebandWeight : 1.;
    sideband.SetParameters(std::log(std::max(1., height)), 0.);
  } else if (sidebands.GetN() > backgroundParameters)
    sidebands.Fit(&sideband, "QNR");
  // Keep the established amplitude seed. The subsequent data fit fixes sigma and delta to zero.
  const double startShape[] = {1., .03, .01};
  const double signalGuess = std::max(
      1., subtracted.Integral(first, last) -
              RawMCResidualIntegral(result.low, result.high, sideband.GetParameters(), order) /
                  width);
  const double norm = order == 5 ? ratioSeed[0] :
      signalGuess / std::max(1., shape.integral(result.low, result.high, startShape));
  if (order == 5) {
    // A steep exponential constrains the numerator near one end of the fit range.
    // Fit within one decay length of that end so Minuit can resolve the curvature.
    const double k = ratioSeed[3];
    if (k > 0.) fitPivot = std::min(kPolynomialOrigin, fitLow + 1. / k);
    if (k < 0.) fitPivot = std::max(kPolynomialOrigin, fitHigh + 1. / k);
    const double d = fitPivot - kPolynomialOrigin, scale = std::exp(-k * d);
    ratioSeed[1] = (ratioSeed[1] + d * ratioSeed[2]) * scale;
    ratioSeed[2] *= scale;
    sideband.SetParameters(ratioSeed.data() + 1);
  }
  total.SetParName(0, "A");
  total.SetParName(1, "sigma_smear");
  total.SetParName(2, "delta_m");
  total.SetParLimits(0, 0., kMaxTemplateAmplitude);
  total.SetParameter(0, norm);
  total.SetParError(0, std::max(.01, .05 * norm));
  total.FixParameter(1, 0.);
  total.FixParameter(2, 0.);
  const char *ratioNames[] = {"residual_intercept", "residual_linear", "residual_decay"};
  for (int i = 0; i < backgroundParameters; ++i) {
    const char *name = order == 5 ? ratioNames[i] : order == 0 ? (i == 0 ? "residual_log_norm" : "residual_slope")
                                                               : Form("b%d", i);
    total.SetParName(signalParameters + i, name);
    total.SetParameter(signalParameters + i, sideband.GetParameter(i));
    double step = order == 0 ? .1 : std::max(1., sideband.GetParError(i));
    if (order == 5) step = i == 2 ? .1 : std::max(1.e-6, .05 * std::abs(ratioSeed[i + 1]));
    total.SetParError(signalParameters + i, step);
  }
  TFitResultPtr best = subtracted.Fit(&total, "SQNR");
  if (!best.Get() || !std::isfinite(best->Chi2()))
    throw std::runtime_error("No finite raw-MC fit result for " + std::string(tag.Data()));
  if (fitPivot != kPolynomialOrigin) {
    if (best->CovMatrixStatus() <= 0)
      throw std::runtime_error("Missing pol1/exp covariance for " + std::string(tag.Data()));
    TParameter<double>("ResidualFitPivot", fitPivot).Write();
    best = TFitResultPtr(new TFitResult(ResidualFitAtReference(*best, total, fitPivot)));
    fitPivot = kPolynomialOrigin;
    total.SetParameters(best->GetParams());
    for (int i = 0; i < npar; ++i) total.SetParError(i, best->ParError(i));
  }
  result.status = best->Status();
  result.covarianceStatus = best->CovMatrixStatus();
  result.chi2 = best->Chi2();
  result.ndf = best->Ndf();
  result.valid =
      result.status == 0 && best->IsValid() && result.covarianceStatus >= 2 && result.ndf > 0;
  const double *p = total.GetParameters();
  const TMatrixDSym covariance = best->GetCovarianceMatrix();
  for (int i = 0; i < signalParameters; ++i) {
    result.templateParameters[i] = p[i];
    result.templateErrors[i] = best->ParError(i);
  }
  result.massPeak = mc.GetBinCenter(mc.GetMaximumBin()) - p[2];

  // Propagate the fitted parameter covariance with the exact window-integral gradients.
  const double fitSignal = shape.integral(result.low, result.high, p);
  const double residual =
      RawMCResidualIntegral(result.low, result.high, p + signalParameters, order) / width;
  TVectorD gradient(npar);
  const bool nonlinear = order == 0 || order == 5;
  if (nonlinear) {
    const auto derivatives = NonlinearResidualGradient(result.low, result.high, p + signalParameters, order);
    for (int i = 0; i < backgroundParameters; ++i)
      gradient[signalParameters + i] = derivatives[i] / width;
  } else {
    for (int i = 0; i <= order; ++i)
      gradient[signalParameters + i] = RawMCPolynomialWeight(result.low, result.high, i, width);
  }
  const auto windowStats = nonlinear
      ? RawMCNonlinearWindowStatistics(subtracted, shape, order, p, covariance, gradient, fitLow, fitHigh, first, last)
      : RawMCWindowStatistics(subtracted, shape, order, fitLow, fitHigh, first, last);
  const double residualError = std::sqrt(std::max(0., covariance.Similarity(gradient)));
  gradient[0] = shape.integral(result.low, result.high, unitTemplate);
  const double signalError = gradient[0] * std::sqrt(std::max(0., covariance(0, 0)));
  const double totalError = std::sqrt(std::max(0., covariance.Similarity(gradient)));

  // Count the data in the mass window and subtract the fitted residual background.
  double dataError = 0., bgError = 0.;
  const double dataMinusBg = subtracted.IntegralAndError(first, last, dataError);
  const double mixed = background.IntegralAndError(first, last, bgError);
  const double commonScaleError = mixed * scaleRelativeError;
  const double S = dataMinusBg - residual, B = mixed + residual;
  if (!std::isfinite(windowStats.signalVariance))
    result.valid = false;
  const double Serror = std::sqrt(windowStats.signalVariance + commonScaleError * commonScaleError);
  const double Berror = std::sqrt(bgError * bgError + commonScaleError * commonScaleError +
                                  residualError * residualError);
  // Preserve each existing real-data path's significance convention.
  const double k = meCentrality ? 1. : 2.;
  const double denominator = S + k * B;
  result.value = {S,
                  B > 0. ? S / B : 0.,
                  denominator > 0. ? S / std::sqrt(denominator) : 0.,
                  result.ndf > 0. ? result.chi2 / result.ndf : 0.,
                  p[2],
                  p[1],
                  p[0],
                  fitSignal,
                  residual};
  result.error = {Serror,
                  B > 0. ? std::hypot(Serror / B, S * Berror / (B * B)) : 0.,
                  denominator > 0. ? std::hypot((S / 2. + k * B) * Serror, k * S * Berror / 2.) /
                                         std::pow(denominator, 1.5)
                                   : 0.,
                  0.,
                  best->ParError(2),
                  best->ParError(1),
                  best->ParError(0),
                  signalError,
                  residualError};

  // Export raw counts, S/B, significance and fit diagnostics for this selection.
  result.WriteHistograms(spectra, bin);

  TF1 signal(
      "fSignal",
      [&shape, width](double *x, double *par) {
        return shape.integral(x[0] - width / 2., x[0] + width / 2., par);
      },
      fitLow, fitHigh, signalParameters);
  TF1 residualFunction(
      "fBackground",
      [width, order](double *x, double *par) {
        return RawMCResidualIntegral(x[0] - width / 2., x[0] + width / 2., par, order) / width;
      },
      fitLow, fitHigh, backgroundParameters);
  total.SetName("fTotal");
  signal.SetParameters(p);
  residualFunction.SetParameters(p + signalParameters);
  for (int i = 0; i < signalParameters; ++i)
    signal.SetParError(i, best->ParError(i));
  for (int i = 0; i < backgroundParameters; ++i) {
    if (nonlinear) residualFunction.SetParName(i, total.GetParName(i + signalParameters));
    residualFunction.SetParError(i, best->ParError(i + signalParameters));
  }
  // Persist callable TF1 objects as finely sampled curves for independent ROOT reads.
  const int savedNpx = std::max(10000, static_cast<int>(std::ceil(10000. * (fitHigh - fitLow))));
  for (TF1 *f : {&signal, &residualFunction, &total})
    f->SetNpx(savedNpx);
  total.SetLineColor(kBlack);
  total.SetLineWidth(2);
  signal.SetLineColor(kRed + 1);
  signal.SetLineStyle(2);
  signal.SetLineWidth(3);
  residualFunction.SetLineColor(kBlue + 1);
  residualFunction.SetLineStyle(3);
  residualFunction.SetLineWidth(3);

  unlike.Write("unlike");
  background.Write("combinatorial_background");
  subtracted.Write();
  mc.Write("raw_mc");
  best->Write("fit_result");
  covariance.Write("covariance");
  signal.Write();
  TNamed("Stage", order == 5 ? "Fixed raw MC shape: free normalization and pol1/exp; sigma=delta=0"
                  : order == 0 ? "Fixed raw MC shape: free normalization and exponential; sigma=delta=0"
                           : "Fixed raw MC shape: free normalization and polynomial; sigma=delta=0").Write();
  TParameter<int>("SignalParameterCount", 1).Write();
  TParameter<double>("massPeak", result.massPeak).Write();
  TParameter<double>("massPeak_error", result.massPeakError).Write();
  TNamed("MassPeakDefinition",
         "Centre of maximum raw MC bin; fixed shape, no fitted peak error; MC statistics excluded")
      .Write();
  TParameter<double>("TemplateSigma", p[1]).Write();
  TParameter<double>("TemplateShift", p[2]).Write();
  residualFunction.Write();
  total.Write();
  TParameter<double>("chi2", result.chi2).Write();
  TParameter<double>("ndf", result.ndf).Write();
  TParameter<int>("fit_status", result.status).Write();
  TParameter<int>("covariance_status", result.covarianceStatus).Write();
  TParameter<int>("valid_fit", result.valid).Write();
  TParameter<int>("at_parameter_boundary", result.atBoundary).Write();
  TParameter<double>("mass_window_low", result.low).Write();
  TParameter<double>("mass_window_high", result.high).Write();
  TParameter<double>("scale_relative_error", scaleRelativeError).Write();
  TNamed("RawCountErrorModel", RawCountErrorModelFor(order)).Write();
  TParameter<double>("window_count_variance", dataError * dataError).Write();
  TParameter<double>("residual_fit_variance", windowStats.residualVariance).Write();
  TParameter<double>("window_residual_covariance", windowStats.windowResidualCovariance).Write();
  TParameter<int>("rawCountAmplitudeAtBound", windowStats.amplitudeAtBound).Write();
  TNamed("BinEvaluation", order == 5 ? "Exact signal integral and pol1/exp average over each data mass bin"
                        : order == 0 ? "Exact signal integral and exponential average over each data mass bin"
                                    : "Exact signal integral and polynomial average over each data mass bin")
      .Write();
  TParameter<double>("fit_total_counts", fitSignal + residual).Write();
  TParameter<double>("fit_total_counts_error", totalError).Write();
  TNamed("significance_definition", meCentrality ? "S/sqrt(S+B)" : "S/sqrt(S+2B)").Write();
  // Show the predicted count for each data bin as a histogram step.
  TH1F signalPrediction(subtracted);
  TH1F totalPrediction(subtracted);
  signalPrediction.SetName("signal_bin_expectation");
  totalPrediction.SetName("total_bin_expectation");
  for (auto *h : {&signalPrediction, &totalPrediction}) {
    h->SetDirectory(nullptr);
    h->Reset("ICES");
  }
  for (int b = 1; b <= subtracted.GetNbinsX(); ++b) {
    const double x = subtracted.GetBinCenter(b);
    signalPrediction.SetBinContent(b, signal.Eval(x));
    totalPrediction.SetBinContent(b, total.Eval(x));
  }
  for (auto *h : {&signalPrediction, &totalPrediction}) {
    h->Write();
    const TF1 &line = h == &signalPrediction ? signal : total;
    h->SetLineColor(line.GetLineColor());
    h->SetLineStyle(line.GetLineStyle());
    h->SetLineWidth(line.GetLineWidth());
    h->SetStats(false);
    h->GetXaxis()->SetRangeUser(fitLow, fitHigh);
  }
  TNamed(
      "PlotRepresentation",
      "HIST steps of signal_bin_expectation and total_bin_expectation on the data mass axis; fit unchanged")
      .Write();

  // Upper pad: unlike-sign mass spectrum and the combinatorial background.
  TCanvas canvas("c_rawMC_" + tag, "Original MC signal fit", versusPt ? 1000 : 800, 1200);
  canvas.Divide(1, 2);
  SetHistogram(&unlike, 20, 1, 1.4, 1, 1, 2., 505, 505, Histogram_invmass_title(),
               Histogram_count_title(), "");
  SetHistogram(&background, 20, 3, 1.4, 1, 3, 2., 505, 505, Histogram_invmass_title(),
               Histogram_count_title(), "");
  SetHistogram(&subtracted, 20, 2, 1.4, 1, 1, 2., 505, 505, Histogram_invmass_title(),
               Histogram_count_title(), "");
  for (TH1F *h : {&unlike, &background, &subtracted}) {
    h->SetStats(false);
    SetAxisSize(h, .06, .06, 1.1, 1.2, .05, .055, .01, .01);
    h->GetXaxis()->SetRangeUser(fitLow, fitHigh);
  }
  canvas.cd(1);
  SetgPad(.14, .01, .06, 0.);
  unlike.SetMinimum(0.);
  unlike.SetMaximum(1.6 * unlike.GetMaximum());
  unlike.Draw("E");
  background.Draw("E SAME");
  TLegend upper(.60, .72, .93, .88);
  SetLegend(&upper, 22, .038, 0, 0, .18);
  upper.AddEntry(&unlike, "UnLikeSign", "l");
  upper.AddEntry(&background, backgroundTitle, "l");
  upper.Draw();
  DrawLatex(MainLatex(), .17, .84, 22, .057, 1);
  DrawLatex(SubLatex1(), .17, .76, 22, .047, 1);
  DrawLatex(selection, .17, .68, 22, .040, 1);

  // Lower pad: background-subtracted data, fitted signal and residual background.
  canvas.cd(2);
  SetgPad(.14, .01, 0., .14);
  double minimum = 0., maximum = 0.;
  for (int b = subtracted.FindFixBin(fitLow); b <= subtracted.FindFixBin(fitHigh); ++b) {
    minimum = std::min(minimum, subtracted.GetBinContent(b) - subtracted.GetBinError(b));
    maximum = std::max(maximum, subtracted.GetBinContent(b) + subtracted.GetBinError(b));
  }
  // Include extrema between data-bin centres in the plot frame.
  for (int sample = 0; sample <= 10000; ++sample) {
    const double x = fitLow + (fitHigh - fitLow) * sample / 10000.;
    minimum = std::min({minimum, total.Eval(x), signal.Eval(x)});
    maximum = std::max({maximum, total.Eval(x), signal.Eval(x)});
  }
  subtracted.SetMinimum(1.2 * minimum);
  subtracted.SetMaximum(std::max(1., 1.8 * maximum));
  subtracted.GetYaxis()->SetNoExponent(true);
  subtracted.SetMarkerSize(.9);
  subtracted.Draw("E");
  totalPrediction.Draw("HIST SAME");
  residualFunction.Draw("SAME");
  signalPrediction.Draw("HIST SAME");
  subtracted.Draw("E SAME");
  TLegend lower(.17, .60, .63, .72);
  SetLegend(&lower, 22, .030, 0, 0, .12);
  lower.AddEntry(&totalPrediction, Form("Total fit: raw MC + %s", ResidualBackgroundName(order).Data()), "l");
  lower.AddEntry(&signalPrediction, "MC (no smearing)", "l");
  lower.AddEntry(&residualFunction, Form("Background: %s", ResidualBackgroundName(order).Data()), "l");
  lower.Draw();
  DrawLatex(Form("N_{J/#psi}: %.1f #pm %.1f", S, Serror), .17, .90, 22, .035, 1);
  DrawLatex(Form("S/B: %.3f #pm %.3f", result.value[1], result.error[1]), .17, .85, 22, .035, 1);
  DrawLatex(Form("S/#sqrt{S+%sB}: %.2f", meCentrality ? "" : "2", result.value[2]), .17, .80, 22,
            .035, 1);
  DrawLatex(Form("#chi^{2}/ndf: %.3f", result.value[3]), .70, .90, 22, .030, 1);
  DrawLatex(Form("#delta m: %.1f #pm %.1f MeV/c^{2}", 1000. * p[2], 1000. * best->ParError(2)), .70,
            .85, 22, .027, 1);
  DrawLatex(
      Form("#sigma_{smear}: %.1f #pm %.1f MeV/c^{2}", 1000. * p[1], 1000. * best->ParError(1)), .70,
      .80, 22, .027, 1);
  DrawLatex(Form("Fit all: %.1f #pm %.1f", fitSignal + residual, totalError), .70, .75, 22, .025,
            1);
  DrawLatex(Form("Fit bg: %.1f #pm %.1f", residual, residualError), .70, .70, 22, .025, 1);
  DrawLatex(Form("Fit all - Fit bg: %.1f #pm %.1f", fitSignal, signalError), .70, .65, 22, .023, 1);
  DrawLatex(Form("Fit sg: %.1f #pm %.1f", fitSignal, signalError), .70, .60, 22, .025, 1);
  DrawLatex(Form("m_{peak}: %.1f MeV/c^{2}", 1000. * result.massPeak), .17, .75, 22, .030, 1);
  if (settings.savePlots) {
    canvas.SaveAs(plotDirectory + "/" + tag + ".pdf");
    canvas.SaveAs(plotDirectory + "/" + tag + ".png");
  }
  canvas.Write("fit_canvas");
  return result;
}
