#pragma once

#include "../signal/SignalExtraction.h"
#include "../common/constants.h"
#include <TH1D.h>
#include <filesystem>
#include <memory>
#include <vector>

class SystematicUncertainty : public SignalExtraction
{
public:
  // Each spectrum has a fixed centrality interval and explicit pT edges.
  SystematicUncertainty(const TString &output, const TString &generatedHistogram, std::vector<FitSpectrum> binning);
  using YieldSpectra = std::vector<std::unique_ptr<TH1D>>;

  void setInputData(const TString &fileName) override;
  void loadfile(const TString &dataFile, const TString &mcFile);

  void LoadNominal(const TString &tag, const TString &mcList = "");
  void SaveScan(const std::filesystem::path &target);

  // Index 0 is the nominal selection. The bin errors contain statistical uncertainties.
  virtual YieldSpectra CalculateYield(std::size_t variation = 0) = 0;

protected:
  void LoadSelection(const TString &tag, const TString &mcList);
  // The scan includes the nominal selection at index zero.
  void RunScan(const TString &sourceName, std::size_t selectionCount);
  YieldSpectra CalculateFitYield(FitOptions options, const TString &sourceName, std::size_t variation,
                                const TString &cutTag = "");

  const std::vector<FitSpectrum> spectra;
  TString nominalTag;
  std::vector<YieldSpectra> scanYields;

private:
  std::unique_ptr<TH1D> CalculateSpectrum(TDirectory &series, const FitSpectrum &spectrum,
                                          const FitOptions &options);
  void WriteYieldRMS(const TString &sourceName, const std::vector<YieldSpectra> &yields);

  const HistogramInputPath generatedPairs;
  TString completedGroup;
  std::unique_ptr<TH1> eventCentrality;
};

class mass_window : public SystematicUncertainty
{
public:
  using SystematicUncertainty::SystematicUncertainty;

  YieldSpectra CalculateYield(std::size_t window = 0) override;
  // Writes the absolute and relative RMS of the corrected yields in each analysis bin.
  void CalculateMasswindowUncertainty();
};

class fit_range : public SystematicUncertainty
{
public:
  using SystematicUncertainty::SystematicUncertainty;
  YieldSpectra CalculateYield(std::size_t variation = 0) override;
  void CalculateFitrangeUncertainty();
};

class residual_bkg : public SystematicUncertainty
{
public:
  using SystematicUncertainty::SystematicUncertainty;
  YieldSpectra CalculateYield(std::size_t variation = 0) override;
  void CalculateResidualbkgUncertainty();
};

// Each tracking or PID study uses one pair of files and its own nominal selection.
class track_sys : public SystematicUncertainty
{
public:
  using SystematicUncertainty::SystematicUncertainty;
  YieldSpectra CalculateYield(std::size_t variation = 0) override;
  void LoadVariations(const std::vector<TString> &variations);
  void CalculateTrackUncertainty(const TString &name);
  void BarlowTest();

private:
  TString cutName;
  std::vector<TString> tags;
};
