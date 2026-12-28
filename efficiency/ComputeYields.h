#pragma once

#include <TH1.h>
#include <TString.h>
#include <cmath>

namespace yields
{
struct Measurement {
  double value, error = 0.;
};

struct YieldValue {
  double value, stat, br;
  double TotalError() const
  {
    return std::hypot(stat, br);
  }
};

// A width of one returns the integral dN/dy. Supply the actual pT width for a density.
Measurement CountEvents(TH1 &events, double centLow, double centHigh);
YieldValue PerEventYield(Measurement corrected, Measurement events, double ptWidth = 1.);
void Run(bool matched, const TString &step, const TString &outputDirectory);
} // namespace yields
