#pragma once

#include "../signal/SignalExtraction.h"
#include <TH1D.h>
#include <array>
#include <cmath>
#include <filesystem>
#include <vector>

namespace systematics
{
using Binning = std::vector<SignalExtraction::FitSpectrum>;

struct SignalStudy {
  TString name, group;
};
inline const std::array<SignalStudy, 3> signalStudies{
    {{"masswindow", "mass_window"}, {"fitrange", "fit_range"}, {"residualbkg", "residual_bkg"}}};

// The macro supplies the same tags to the scans, the combination and the QA plots.
struct TrackStudy {
  TString name, nominal;
  std::vector<TString> variations;
};
using TrackStudies = std::array<TrackStudy, 4>;

struct Variation {
  double shiftPct, noisePct, pull;
};

struct TrackRMS {
  double observedPct, statisticalPct, correctedPct;
  std::vector<Variation> variations;
  double Fraction(bool applyBarlow) const { return (applyBarlow ? correctedPct : observedPct) / 100.; }
};

// The scan also reports the signal band as a pT density in signalextraction.root.
struct SignalDensity {
  double value = 0., stat = 0.;
  std::array<double, 3> errors{};
  double AbsoluteRMS() const
  {
    return std::hypot(errors[0], errors[1], errors[2]);
  }
};

struct Bin {
  double ptLow, ptHigh;
  double yield, stat, br; // Absolute in the reported units, including dN/dy for centrality.
  std::array<double, 3> signalSources{}; // Relative fractions.
  SignalDensity density{};
  std::array<TrackRMS, 4> tracks{};
  double signal = 0., tracking = 0., total = 0.;
};

struct Spectrum {
  SignalExtraction::FitSpectrum selection;
  std::vector<Bin> bins;
  bool IsCentrality() const
  {
    return !selection.integrationEdges.empty();
  }
};

using Results = std::vector<Spectrum>;

TrackRMS CalculateBarlow(const TH1D &nominal, const std::vector<TH1D *> &variations, int bin);
void CheckScan(const std::filesystem::path &path, const TString &group, const Binning &binning);
void WriteCurrentQA(const Results &results, const std::filesystem::path &directory, const TrackStudies &cuts);
void CombineSystematics(bool matched, const std::filesystem::path &output, const TrackStudies &cuts,
                        bool applyBarlow = true);
} // namespace systematics
