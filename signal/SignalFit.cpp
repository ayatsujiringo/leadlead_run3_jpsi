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
#include <Math/MinimizerOptions.h>
#include <TDecompSVD.h>
#include <TMath.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>
#include <functional>

using namespace constants;

namespace
{
// Original-MC density and exact integrals. The Gaussian integral is used for
// the normalization seed; the fit fixes the extra sigma and mass shift to zero.
constexpr double kPolynomialOrigin = 3.1;
constexpr char kResidualExponentialFormula[] = "exp([0]+[1]*(x-3.1))";
constexpr char kResidualPol1OverExpFormula[] = "([0]+[1]*(x-3.1))*exp(-[2]*(x-3.1))";
constexpr double kMaxTemplateAmplitude = 1.e6;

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

} // namespace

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

namespace
{
// All stages of one fit use exactly the same mass bins, template and background model.
struct RawMCFit {
  TH1F &unlike;
  TH1F &background;
  TH1F &subtracted;
  TH1 &mc;
  const RawMCShape &shape;
  int order;
  double scaleRelativeError;
  bool meCentrality;
  const TString &tag;
  const SignalExtraction::FitOptions &settings;

  static constexpr int signalParameters = 3;
  static constexpr double unitTemplate[] = {1., 0., 0.};
  const int backgroundParameters = ResidualParameterCount(order);
  const int npar = signalParameters + backgroundParameters;
  const bool nonlinear = order == 0 || order == 5;
  const double width = unlike.GetBinWidth(1);
  const double fitLow = settings.fitLow, fitHigh = settings.fitHigh;
  const int first = subtracted.FindFixBin(settings.countLow);
  const int last = subtracted.FindFixBin(settings.countHigh);
  double fitPivot = kPolynomialOrigin;
  SignalExtraction::FitResult result{};
  WindowFitStatistics windowStats{};
  double dataError = 0., totalError = 0.;

  double Signal(double x, const double *p) const;
  double Background(double x, const double *p) const;
  double Model(double x, const double *p) const;
  void Initialize(TF1 &total);
  TFitResultPtr Fit(TF1 &total);
  void Count(const TF1 &total, const TFitResultPtr &best, const TMatrixDSym &covariance);
  void Write(TF1 &total, TF1 &signal, TF1 &residualFunction,
             const TFitResultPtr &best, const TMatrixDSym &covariance) const;
  void Draw(SignalHistogramManager &graphics, TF1 &total, TF1 &signal, TF1 &residualFunction,
            const TString &selection, const TString &backgroundTitle, const TString &plotDirectory,
            bool versusPt) const;
};

// Integrate the MC and average the residual function within each data mass bin.
double RawMCFit::Signal(double x, const double *p) const
{
  return shape.integral(x - width / 2., x + width / 2., p);
}

double RawMCFit::Background(double x, const double *p) const
{
  return RawMCResidualIntegral(x - width / 2., x + width / 2., p, order, fitPivot) / width;
}

double RawMCFit::Model(double x, const double *p) const
{
  return Signal(x, p) + Background(x, p + signalParameters);
}

void RawMCFit::Initialize(TF1 &total)
{
  result.low = subtracted.GetBinLowEdge(first);
  result.high = subtracted.GetBinLowEdge(last + 1);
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
      [this](double *x, double *p) {
        if (order == 5) return ResidualPol1OverExp(x[0], p);
        return order == 0 ? ResidualExponential(x[0], p) : CenteredPolynomial(x[0], p, order);
      }, fitLow, fitHigh, backgroundParameters);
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
}

TFitResultPtr RawMCFit::Fit(TF1 &total)
{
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
  return best;
}

void RawMCFit::Count(const TF1 &total, const TFitResultPtr &best, const TMatrixDSym &covariance)
{
  result.status = best->Status();
  result.covarianceStatus = best->CovMatrixStatus();
  result.chi2 = best->Chi2();
  result.ndf = best->Ndf();
  result.valid =
      result.status == 0 && best->IsValid() && result.covarianceStatus >= 2 && result.ndf > 0;
  const double *p = total.GetParameters();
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
  if (nonlinear) {
    const auto derivatives = NonlinearResidualGradient(result.low, result.high, p + signalParameters, order);
    for (int i = 0; i < backgroundParameters; ++i)
      gradient[signalParameters + i] = derivatives[i] / width;
  } else {
    for (int i = 0; i <= order; ++i)
      gradient[signalParameters + i] = RawMCPolynomialWeight(result.low, result.high, i, width);
  }
  windowStats = nonlinear
      ? RawMCNonlinearWindowStatistics(subtracted, shape, order, p, covariance, gradient, fitLow, fitHigh, first, last)
      : RawMCWindowStatistics(subtracted, shape, order, fitLow, fitHigh, first, last);
  const double residualError = std::sqrt(std::max(0., covariance.Similarity(gradient)));
  gradient[0] = shape.integral(result.low, result.high, unitTemplate);
  const double signalError = gradient[0] * std::sqrt(std::max(0., covariance(0, 0)));
  totalError = std::sqrt(std::max(0., covariance.Similarity(gradient)));

  // Count the data in the mass window and subtract the fitted residual background.
  double bgError = 0.;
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
}

void RawMCFit::Write(TF1 &total, TF1 &signal, TF1 &residualFunction,
                     const TFitResultPtr &best, const TMatrixDSym &covariance) const
{
  const double *p = total.GetParameters();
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
  TNamed("RawCountErrorModel", SignalExtraction::RawCountErrorModelFor(order)).Write();
  TParameter<double>("window_count_variance", dataError * dataError).Write();
  TParameter<double>("residual_fit_variance", windowStats.residualVariance).Write();
  TParameter<double>("window_residual_covariance", windowStats.windowResidualCovariance).Write();
  TParameter<int>("rawCountAmplitudeAtBound", windowStats.amplitudeAtBound).Write();
  TNamed("BinEvaluation", order == 5 ? "Exact signal integral and pol1/exp average over each data mass bin"
                        : order == 0 ? "Exact signal integral and exponential average over each data mass bin"
                                    : "Exact signal integral and polynomial average over each data mass bin")
      .Write();
  TParameter<double>("fit_total_counts", result.value[7] + result.value[8]).Write();
  TParameter<double>("fit_total_counts_error", totalError).Write();
  TNamed("significance_definition", meCentrality ? "S/sqrt(S+B)" : "S/sqrt(S+2B)").Write();
}

void RawMCFit::Draw(SignalHistogramManager &graphics, TF1 &total, TF1 &signal,
                    TF1 &residualFunction, const TString &selection, const TString &backgroundTitle,
                    const TString &plotDirectory, bool versusPt) const
{
  const double fitSignal = result.value[7], signalError = result.error[7];
  const double residual = result.value[8], residualError = result.error[8];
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
  graphics.SetHistogram(&unlike, 20, 1, 1.4, 1, 1, 2., 505, 505, Histogram_invmass_title(),
               Histogram_count_title(), "");
  graphics.SetHistogram(&background, 20, 3, 1.4, 1, 3, 2., 505, 505, Histogram_invmass_title(),
               Histogram_count_title(), "");
  graphics.SetHistogram(&subtracted, 20, 2, 1.4, 1, 1, 2., 505, 505, Histogram_invmass_title(),
               Histogram_count_title(), "");
  for (TH1F *h : {&unlike, &background, &subtracted}) {
    h->SetStats(false);
    graphics.SetAxisSize(h, .06, .06, 1.1, 1.2, .05, .055, .01, .01);
    h->GetXaxis()->SetRangeUser(fitLow, fitHigh);
  }
  canvas.cd(1);
  graphics.SetgPad(.14, .01, .06, 0.);
  unlike.SetMinimum(0.);
  unlike.SetMaximum(1.6 * unlike.GetMaximum());
  unlike.Draw("E");
  background.Draw("E SAME");
  TLegend upper(.60, .72, .93, .88);
  graphics.SetLegend(&upper, 22, .038, 0, 0, .18);
  upper.AddEntry(&unlike, "UnLikeSign", "l");
  upper.AddEntry(&background, backgroundTitle, "l");
  upper.Draw();
  graphics.DrawLatex(MainLatex(), .17, .84, 22, .057, 1);
  graphics.DrawLatex(SubLatex1(), .17, .76, 22, .047, 1);
  graphics.DrawLatex(selection, .17, .68, 22, .040, 1);

  // Lower pad: background-subtracted data, fitted signal and residual background.
  canvas.cd(2);
  graphics.SetgPad(.14, .01, 0., .14);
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
  graphics.SetLegend(&lower, 22, .030, 0, 0, .12);
  lower.AddEntry(&totalPrediction, Form("Total fit: raw MC + %s", SignalExtraction::ResidualBackgroundName(order).Data()), "l");
  lower.AddEntry(&signalPrediction, "MC (no smearing)", "l");
  lower.AddEntry(&residualFunction, Form("Background: %s", SignalExtraction::ResidualBackgroundName(order).Data()), "l");
  lower.Draw();
  graphics.DrawLatex(Form("N_{J/#psi}: %.1f #pm %.1f", result.value[0], result.error[0]), .17, .90, 22, .035, 1);
  graphics.DrawLatex(Form("S/B: %.3f #pm %.3f", result.value[1], result.error[1]), .17, .85, 22, .035, 1);
  graphics.DrawLatex(Form("S/#sqrt{S+%sB}: %.2f", meCentrality ? "" : "2", result.value[2]), .17, .80, 22,
            .035, 1);
  graphics.DrawLatex(Form("#chi^{2}/ndf: %.3f", result.value[3]), .70, .90, 22, .030, 1);
  graphics.DrawLatex(Form("#delta m: %.1f #pm %.1f MeV/c^{2}", 1000. * result.templateParameters[2], 1000. * result.templateErrors[2]), .70,
            .85, 22, .027, 1);
  graphics.DrawLatex(
      Form("#sigma_{smear}: %.1f #pm %.1f MeV/c^{2}", 1000. * result.templateParameters[1], 1000. * result.templateErrors[1]), .70,
      .80, 22, .027, 1);
  graphics.DrawLatex(Form("Fit all: %.1f #pm %.1f", fitSignal + residual, totalError), .70, .75, 22, .025,
            1);
  graphics.DrawLatex(Form("Fit bg: %.1f #pm %.1f", residual, residualError), .70, .70, 22, .025, 1);
  graphics.DrawLatex(Form("Fit all - Fit bg: %.1f #pm %.1f", fitSignal, signalError), .70, .65, 22, .023, 1);
  graphics.DrawLatex(Form("Fit sg: %.1f #pm %.1f", fitSignal, signalError), .70, .60, 22, .025, 1);
  graphics.DrawLatex(Form("m_{peak}: %.1f MeV/c^{2}", 1000. * result.massPeak), .17, .75, 22, .030, 1);
  if (settings.savePlots) {
    canvas.SaveAs(plotDirectory + "/" + tag + ".pdf");
    canvas.SaveAs(plotDirectory + "/" + tag + ".png");
  }
  canvas.Write("fit_canvas");
}
} // namespace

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

  RawMCMinimizerSettings minimizerSettings;
  TH1F subtracted(unlike);
  subtracted.SetName("subtracted");
  subtracted.SetDirectory(nullptr);
  subtracted.Add(&background, -1.);
  const RawMCShape shape(mc);
  RawMCFit fit{unlike, background, subtracted, mc, shape, order, scaleRelativeError,
               meCentrality, tag, settings};
  TF1 total("rawMC_model_" + tag, [&fit](double *x, double *p) { return fit.Model(x[0], p); },
            fit.fitLow, fit.fitHigh, fit.npar);
  fit.Initialize(total);
  const auto best = fit.Fit(total);
  const TMatrixDSym covariance = best->GetCovarianceMatrix();
  fit.Count(total, best, covariance);
  fit.result.WriteHistograms(spectra, bin);

  TF1 signal("fSignal", [&fit](double *x, double *p) { return fit.Signal(x[0], p); },
             fit.fitLow, fit.fitHigh, fit.signalParameters);
  TF1 residualFunction("fBackground", [&fit](double *x, double *p) { return fit.Background(x[0], p); },
                       fit.fitLow, fit.fitHigh, fit.backgroundParameters);
  fit.Write(total, signal, residualFunction, best, covariance);
  fit.Draw(*this, total, signal, residualFunction, selection, backgroundTitle, plotDirectory, versusPt);
  return fit.result;
}

// Crystal Ball and smeared-template fit support.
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
  if (backgroundOrder >= 1 && backgroundOrder <= 3) {
    const char *prefix = constants::use_smear_mc_template ? "fSMPL" : "fCBL";
    fTot = mh1SignalMinusBkg->GetFunction(Form("%s%d", prefix, backgroundOrder));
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
  } else {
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
  } else {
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
