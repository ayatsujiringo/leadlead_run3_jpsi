#pragma once

#include "../signal/SignalExtraction.h"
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

struct TrackStudy {
  TString name, data, mc, nominal;
  std::vector<TString> variations;
};

// The order of these studies is also the column order of the final CSV.
inline std::array<TrackStudy, 4> TrackStudies()
{
  using namespace constants;
  return {
      {{"DCA",
        input_dca,
        input_dca_mc,
        "Electron_DCAxy03_DCAz03",
        {"Electron_DCAxy02_DCAz03", "Electron_DCAxy04_DCAz03", "Electron_DCAxy03_DCAz02",
         "Electron_DCAxy03_DCAz04"}},
       {"TPCkaisquare",
        input_tpc_chi2,
        input_tpc_chi2_mc,
        pair_cut,
        {"Electron_TPCchi2Max3", "Electron_TPCchi2Max5"}},
       {"TPCncls",
        input_tpc_ncls,
        input_tpc_ncls_mc,
        pair_cut,
        {"Electron_TPCncls70", "Electron_TPCncls80", "Electron_TPCncls100", "Electron_TPCncls110"}},
       {"PID",
        input_pid,
        input_pid_mc,
        pair_cut,
        {"Electron_PID_ElMinNeg2p5", "Electron_PID_ElMinNeg1p5", "Electron_PID_PiMin3p5_2p5",
         "Electron_PID_PiMin4p5_3p5", "Electron_PID_PrMin3p0", "Electron_PID_PrMin4p0"}}}};
}

struct Variation {
  double shiftPct, noisePct, pull;
};

struct TrackRMS {
  double observedPct, statisticalPct, correctedPct;
  std::vector<Variation> variations;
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

void CheckScan(const std::filesystem::path &path, const TString &group, const Binning &binning);
void WriteCurrentQA(const Results &results, const std::filesystem::path &directory);
void CombineSystematics(bool matched, const std::filesystem::path &output);
} // namespace systematics
