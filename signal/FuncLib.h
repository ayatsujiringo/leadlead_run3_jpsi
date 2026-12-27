#ifndef FUNC_LIB_H
#define FUNC_LIB_H

#include <TF1.h>
#include <cmath>
#include <string>
#include <iostream>

namespace FuncLib
{

inline TF1 *Gauss(const std::string &name, double xmin, double xmax, double amplitude = 1.0,
                  double mean = 0.0, double sigma = 1.0)
{
  TF1 *f = new TF1(name.c_str(), "gaus", xmin, xmax);
  f->SetParName(0, "Amp");
  f->SetParName(1, "Mean");
  f->SetParName(2, "Sigma");
  f->SetParameters(amplitude, mean, sigma);
  f->SetParLimits(2, 1e-9, (xmax - xmin) * 10.0); // sigma > 0
  return f;
}

inline TF1 *Pol1(const std::string &name, double xmin, double xmax, double c0 = 0.0,
                 double c1 = 0.0)
{
  TF1 *f = new TF1(name.c_str(), "pol1", xmin, xmax);
  f->SetParName(0, "c0");
  f->SetParName(1, "c1");
  f->SetParameters(c0, c1);
  return f;
}

inline TF1 *Pol2(const std::string &name, double xmin, double xmax, double c0 = 0.0,
                 double c1 = 0.0, double c2 = 0.0)
{
  TF1 *f = new TF1(name.c_str(), "pol2", xmin, xmax);
  f->SetParName(0, "c0");
  f->SetParName(1, "c1");
  f->SetParName(2, "c2");
  f->SetParameters(c0, c1, c2);
  return f;
}

inline TF1 *Pol3(const std::string &name, double xmin, double xmax, double c0 = 0.0,
                 double c1 = 0.0, double c2 = 0.0, double c3 = 0.0)
{
  TF1 *f = new TF1(name.c_str(), "pol3", xmin, xmax);
  f->SetParName(0, "c0");
  f->SetParName(1, "c1");
  f->SetParName(2, "c2");
  f->SetParName(3, "c3");
  f->SetParameters(c0, c1, c2, c3);
  return f;
}

// -------------------------------
// Common composites
// -------------------------------

// Core left-tail CB (unit shape; no amplitude)
// Tail is enforced on the LEFT: for t = (x-mean)/sigma <= -|alpha|
inline double _cb_core_left(double x, double mean, double sigma, double alpha, double n)
{
  const double a = std::fabs(alpha);
  const double t = (x - mean) / sigma;
  if (t > -a)
    return std::exp(-0.5 * t * t);
  const double na = n / a;
  const double B = na - a;
  // Combine the tail powers before evaluating them: separately they can
  // overflow/underflow even when the Crystal Ball value is finite.
  if (na > 0.0 && B - t > 0.0) {
    return std::exp(n * std::log(na / (B - t)) - 0.5 * a * a);
  }
  const double C = std::pow(na, n) * std::exp(-0.5 * a * a);
  return C * std::pow(B - t, -n);
}

inline TF1 *SmearMCTemplate(const std::string &name, TF1 *f_smear_mc_template, double xmin,
                            double xmax, double amp = 1.0)
{
  if (!f_smear_mc_template) {
    std::cerr << "[SmearMCTemplate] ERROR: f_smear_mc_template is null!" << std::endl;
    return nullptr;
  }
  auto fcn = [f_smear_mc_template](double *x, double *p) -> double {
    const double sig = f_smear_mc_template->Eval(x[0]);
    return p[0] * sig;
  };
  TF1 *f = new TF1(name.c_str(), fcn, xmin, xmax, 1);
  f->SetParName(0, "Amp");
  f->SetParameters(amp);
  return f;
}

inline TF1 *SmearMCTemplate_plus_pol1(const std::string &name, TF1 *f_smear_mc_template,
                                      double xmin, double xmax, double amp = 1.0, double c0 = 0.0,
                                      double c1 = 0.0)
{
  if (!f_smear_mc_template) {
    std::cerr << "[SmearMCTemplate_plus_pol1] ERROR: f_smear_mc_template is null!" << std::endl;
    return nullptr;
  }
  auto fcn = [f_smear_mc_template](double *x, double *p) -> double {
    const double sig = f_smear_mc_template->Eval(x[0]);
    const double bkg = p[1] + p[2] * x[0];
    return p[0] * sig + bkg;
  };
  TF1 *f = new TF1(name.c_str(), fcn, xmin, xmax, 3);
  f->SetParName(0, "Amp");
  f->SetParName(1, "c0");
  f->SetParName(2, "c1");
  f->SetParameters(amp, c0, c1);
  return f;
}

inline TF1 *SmearMCTemplate_plus_pol2(const std::string &name, TF1 *f_smear_mc_template,
                                      double xmin, double xmax, double amp = 1.0, double c0 = 0.0,
                                      double c1 = 0.0, double c2 = 0.0)
{
  if (!f_smear_mc_template) {
    std::cerr << "[SmearMCTemplate_plus_pol2] ERROR: f_smear_mc_template is null!" << std::endl;
    return nullptr;
  }
  auto fcn = [f_smear_mc_template](double *x, double *p) -> double {
    const double sig = f_smear_mc_template->Eval(x[0]);
    const double bkg = p[1] + p[2] * x[0] + p[3] * x[0] * x[0];
    return p[0] * sig + bkg;
  };
  TF1 *f = new TF1(name.c_str(), fcn, xmin, xmax, 4);
  f->SetParName(0, "Amp");
  f->SetParName(1, "c0");
  f->SetParName(2, "c1");
  f->SetParName(3, "c2");
  f->SetParameters(amp, c0, c1, c2);
  return f;
}

inline TF1 *SmearMCTemplate_plus_pol3(const std::string &name, TF1 *f_smear_mc_template,
                                      double xmin, double xmax, double amp = 1.0, double c0 = 0.0,
                                      double c1 = 0.0, double c2 = 0.0, double c3 = 0.0)
{
  if (!f_smear_mc_template) {
    std::cerr << "[SmearMCTemplate_plus_pol3] ERROR: f_smear_mc_template is null!" << std::endl;
    return nullptr;
  }
  auto fcn = [f_smear_mc_template](double *x, double *p) -> double {
    const double sig = f_smear_mc_template->Eval(x[0]);
    const double bkg = p[1] + p[2] * x[0] + p[3] * x[0] * x[0] + p[4] * x[0] * x[0] * x[0];
    return p[0] * sig + bkg;
  };
  TF1 *f = new TF1(name.c_str(), fcn, xmin, xmax, 5);
  f->SetParName(0, "Amp");
  f->SetParName(1, "c0");
  f->SetParName(2, "c1");
  f->SetParName(3, "c2");
  f->SetParName(4, "c3");
  f->SetParameters(amp, c0, c1, c2, c3);
  return f;
}

// Single left-tail CB signal (no background)
// Params: [0]=Amp, [1]=Mean, [2]=Sigma, [3]=Alpha(|..|), [4]=n  (left-tail only)
inline TF1 *CrystalBallLeft_Jpsi(const std::string &name, double xmin, double xmax,
                                 double amp = 1.0, double mean = 3.096, double sigma = 0.03,
                                 double alpha = 1.5, double n = 3.0)
{
  auto fcn = [](double *x, double *p) -> double {
    const double sig = _cb_core_left(x[0], p[1], p[2], p[3], p[4]);
    return p[0] * sig;
  };
  TF1 *f = new TF1(name.c_str(), fcn, xmin, xmax, 5);
  f->SetParName(0, "Amp");
  f->SetParName(1, "Mean");
  f->SetParName(2, "Sigma");
  f->SetParName(3, "Alpha");
  f->SetParName(4, "n");
  f->SetParameters(amp, mean, sigma, alpha, n);
  f->SetParLimits(2, 1e-9, (xmax - xmin)); // Sigma>0
  // f->SetParLimits(4, 1.01, 200.0);            // n>1
  return f;
}

// CB (left-tail) + pol1 background
// Params: [0]=Amp,[1]=Mean,[2]=Sigma,[3]=Alpha,[4]=n,[5]=c0,[6]=c1
inline TF1 *CBLeftPlusPol1_Jpsi(const std::string &name, double xmin, double xmax, double amp = 1.0,
                                double mean = 3.096, double sigma = 0.03, double alpha = 1.5,
                                double n = 3.0, double c0 = 0.0, double c1 = 0.0)
{
  auto fcn = [](double *x, double *p) -> double {
    const double sig = _cb_core_left(x[0], p[1], p[2], p[3], p[4]);
    const double bkg = p[5] + p[6] * x[0];
    return p[0] * sig + bkg;
  };
  TF1 *f = new TF1(name.c_str(), fcn, xmin, xmax, 7);
  f->SetParName(0, "Amp");
  f->SetParName(1, "Mean");
  f->SetParName(2, "Sigma");
  f->SetParName(3, "Alpha");
  f->SetParName(4, "n");
  f->SetParName(5, "c0");
  f->SetParName(6, "c1");
  f->SetParameters(amp, mean, sigma, alpha, n, c0, c1);
  f->SetParLimits(2, 1e-9, (xmax - xmin));
  // f->SetParLimits(4, 1.01, 200.0);
  return f;
}

// CB (left-tail) + pol2 background
// Params: [0]=Amp,[1]=Mean,[2]=Sigma,[3]=Alpha,[4]=n,[5]=c0,[6]=c1,[7]=c2
inline TF1 *CBLeftPlusPol2_Jpsi(const std::string &name, double xmin, double xmax, double amp = 1.0,
                                double mean = 3.096, double sigma = 0.03, double alpha = 1.5,
                                double n = 3.0, double c0 = 0.0, double c1 = 0.0, double c2 = 0.0)
{
  auto fcn = [](double *x, double *p) -> double {
    const double sig = _cb_core_left(x[0], p[1], p[2], p[3], p[4]);
    const double xx = x[0];
    const double bkg = p[5] + p[6] * xx + p[7] * xx * xx;
    return p[0] * sig + bkg;
  };
  TF1 *f = new TF1(name.c_str(), fcn, xmin, xmax, 8);
  f->SetParName(0, "Amp");
  f->SetParName(1, "Mean");
  f->SetParName(2, "Sigma");
  f->SetParName(3, "Alpha");
  f->SetParName(4, "n");
  f->SetParName(5, "c0");
  f->SetParName(6, "c1");
  f->SetParName(7, "c2");
  f->SetParameters(amp, mean, sigma, alpha, n, c0, c1, c2);
  f->SetParLimits(2, 1e-9, (xmax - xmin));
  // f->SetParLimits(4, 1.01, 200.0);
  return f;
}

// CB (left-tail) + pol3 background
// Params: [0]=Amp,[1]=Mean,[2]=Sigma,[3]=Alpha,[4]=n,[5]=c0,[6]=c1,[7]=c2,[8]=c3
inline TF1 *CBLeftPlusPol3_Jpsi(const std::string &name, double xmin, double xmax, double amp = 1.0,
                                double mean = 3.096, double sigma = 0.03, double alpha = 1.5,
                                double n = 3.0, double c0 = 0.0, double c1 = 0.0, double c2 = 0.0,
                                double c3 = 0.0)
{
  auto fcn = [](double *x, double *p) -> double {
    const double sig = _cb_core_left(x[0], p[1], p[2], p[3], p[4]);
    const double xx = x[0];
    const double bkg = p[5] + p[6] * xx + p[7] * xx * xx + p[8] * xx * xx * xx;
    return p[0] * sig + bkg;
  };
  TF1 *f = new TF1(name.c_str(), fcn, xmin, xmax, 9);
  f->SetParName(0, "Amp");
  f->SetParName(1, "Mean");
  f->SetParName(2, "Sigma");
  f->SetParName(3, "Alpha");
  f->SetParName(4, "n");
  f->SetParName(5, "c0");
  f->SetParName(6, "c1");
  f->SetParName(7, "c2");
  f->SetParName(8, "c3");
  f->SetParameters(amp, mean, sigma, alpha, n, c0, c1, c2, c3);
  f->SetParLimits(2, 1e-9, (xmax - xmin));
  // f->SetParLimits(4, 1.01, 200.0);
  return f;
}

} // namespace FuncLib

#endif // FUNC_LIB_H
