#pragma once

#include "../signal/SignalExtraction.h"
#include <TH1.h>
#include <TString.h>
#include <cmath>
#include <filesystem>
#include <limits>
#include <vector>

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

Measurement CountEvents(TH1 &events, double centLow, double centHigh);
// A width of one returns the integral dN/dy. Supply the actual pT width for a density.
YieldValue PerEventYield(Measurement corrected, Measurement events, double ptWidth = 1.);

using FitSpectrum = SignalExtraction::FitSpectrum;
constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

struct Selection {
  double ptLow, ptHigh, centLow, centHigh;
};

struct Bin {
  Selection selection{};
  double massLow = NaN, massHigh = NaN;
  int status = -1, covarianceStatus = -1;
  bool validFit = false, validYield = false;
  SignalExtraction::EfficiencyResult mc;
  std::vector<SignalExtraction::EfficiencyResult> ptEfficiencies;
  Measurement raw{NaN, NaN}, corrected{NaN, NaN}, events{0.};
  YieldValue yield{NaN, NaN, NaN};
};

struct Series {
  TString name, sourceFile, sourceHistogram;
  bool versusPt = true;
  std::vector<double> edges;
  std::vector<Bin> bins;
  std::vector<double> integrationEdges;
};

struct Spectra {
  std::vector<Series> series;
  TString inputHistogram, mcUUID;
};

// Collect new results separately until the signal file has been closed and checked.
struct YieldOutput {
  std::filesystem::path target, staging;
  TString rawFile, signalFile, directory;

  explicit YieldOutput(const TString &folder);
  ~YieldOutput();
  void Publish(std::vector<FitSpectrum> &spectra, bool reuseFits) const;
};

bool ReadFitWindows(const TString &filename, std::vector<FitSpectrum> &spectra);
Spectra CalculateEfficiency(SignalExtraction &Jpsi, const std::vector<FitSpectrum> &spectra,
                            const SignalExtraction::HistogramInputPath &generated,
                            const TString &rawFile);
void WriteEfficiency(const TString &directory, const Spectra &spectra);
void CalculateYields(Spectra &result, TH1 &events);
void WriteYields(const TString &directory, const Spectra &spectra, TH1 &events,
                 const std::filesystem::path &target);
} // namespace yields
