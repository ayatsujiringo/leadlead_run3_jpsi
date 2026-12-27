/*
 *
 * Main contributors:

 * - Xiaozhi Bai (xiaozhi.bai@cern.ch)
 *
 * Date:Thu Sep 11 08:24:21 CEST 2025

 */

#ifndef SIGNAL_EXTRACTION_H
#define SIGNAL_EXTRACTION_H

#include "HistogramManager.h"
#include "../common/constants.h"

#include <TList.h>
#include <THashList.h>
#include "TFitResult.h"
#include "TMatrixDSym.h"
#include <TH2F.h>
#include <TH1F.h>
#include <Fit/FitResult.h>
#include <array>
#include <map>
#include <memory>

class TGraphErrors;
class TObjArray;

class SignalExtraction : public SignalHistogramManager
{
public:
  // Per-fit selections; omitted options use constants.h.
  struct FitOptions {
    double fitLow = constants::fit_range_min;
    double fitHigh = constants::fit_range_max;
    double countLow = constants::mass_ex_min;
    double countHigh = constants::mass_ex_max;
    bool savePlots = true;
    int polynomialOrder = constants::fit_residual_poly; // Residual model ID from constants.h.
    double massBinWidth = constants::rfactor_mass_bin_width;
  };

  struct HistogramInputPath {
    TString output = constants::pair_output;
    TString list;
    TString histogram;

    TString FullName() const
    {
      return output + (list.IsNull() ? "" : "/" + list) + "/" + histogram;
    }
  };
  struct PairInputPaths {
    HistogramInputPath sePM, sePP, seMM, mePM, mePP, meMM;
  };

  struct EfficiencyResult {
    double generated = 0., generatedError = 0.;
    double reconstructed = 0., reconstructedError = 0.;
    double efficiency = 0., efficiencyError = 0.;
  };

  struct FitResult {
    int status = -1, covarianceStatus = -1, atBoundary = 0;
    bool valid = false;
    double chi2 = 0., ndf = 0., low = 0., high = 0.;
    double massPeak = 0., massPeakError = 0.;
    // counts, S/B, significance, chi2/ndf, mass shift, added sigma, MC scale,
    // fitted signal and residual background in the counting window.
    std::array<double, 9> value{}, error{};
    // Keep A, sigma=0, delta=0 slots for compatibility with persisted fit results.
    std::array<double, 3> templateParameters{}, templateErrors{};

    void WriteHistograms(TObjArray *spectra, int bin) const;
  };

  struct FitSpectrum {
    TString path;
    bool versusPt;
    std::vector<double> edges;
    double fixedLow, fixedHigh;
    std::vector<FitResult> fits;
  };

  static std::vector<FitSpectrum> FitBinning(bool matched = false, bool systematics = false);
  std::unique_ptr<TH1> ReadEventHistogram();
  static constexpr const char *rawCountErrorModel = "fixed_template_window_polynomial_covariance_v1";
  static const char *RawCountErrorModelFor(int model)
  {
    if (model == 5) return "fixed_template_window_pol1_over_exp_local_covariance_v1";
    return model == 0 ? "fixed_template_window_exponential_local_covariance_v1" : rawCountErrorModel;
  }
  static TString ResidualBackgroundName(int model)
  {
    if (model == 5) return "pol1_over_exp";
    return model == 0 ? TString("exponential") : TString::Format("pol%d", model);
  }

  // The two data spectra share the final mass bins. The projected MC keeps its native bins.
  // Fills the selected pT/centrality bin of the supplied named spectra and writes fitSummary and the fit canvas.
  // Omit spectra when fitting a single bin without aggregate output histograms.
  FitResult FitRawMCTemplate(
      TH1F &unlike, TH1F &background, TH1 &mc, int order,
      double scaleRelativeError, bool meCentrality, const TString &tag,
      const TString &selection, const TString &backgroundTitle,
      const TString &plotDirectory, bool versusPt = true, const FitOptions *options = nullptr,
      TObjArray *spectra = nullptr, int bin = 0);

  // Constructor
  SignalExtraction(const TString &fileName);
  ~SignalExtraction() override;
  void setInputData(const TString &fileName) override;

  void SetInputMC(TString);
  // Explicit paths override the default pair lists and histogram.
  void SetPairInputPaths(const PairInputPaths &paths);
  void ResetPairInputPaths();
  void SetMCInputPath(const TString &output, const TString &list, const TString &histogram);
  void ResetMCInputPath();
  // Raw reconstructed MC is read once; projections are detached and caller-owned.
  TString RawMCTemplateFile() const;
  TString RawMCFileUUID() const;
  TString LikeSignHistogramName();
  std::unique_ptr<TH1F> ProjectRawMCTemplate(double ptLow, double ptHigh,
                                            double centLow, double centHigh, bool versusPt = true);
  std::unique_ptr<TH1F> ProjectRawMCTemplate(double ptLow, double ptHigh, double centLow,
                                            double centHigh, bool versusPt, double rapidityLow,
                                            double rapidityHigh);
  // One common LS^R extraction for signal plots, yields and systematic variations.
  // The caller selects a writable ROOT directory; spectra/results are saved there.
  FitResult ExtractLikeSignSignal(
      double ptLow, double ptHigh, double centLow, double centHigh, bool versusPt,
      const TString &plotDirectory, const FitOptions *options = nullptr);
  // Use the actual mass window returned by the fit and the same reconstructed MC selection.
  EfficiencyResult CalculateEfficiency(
      double ptLow, double ptHigh, double centLow, double centHigh, double massLow, double massHigh,
      const HistogramInputPath &generatedPath, double rapidityLow = constants::yield_rapidity_min,
      double rapidityHigh = constants::yield_rapidity_max);

  double mean_initial_value = 3.045; // J/psi mass [GeV/c^2]
  double sigma_initial_value = 0.05; // GeV/c^2

  void PlotinvMassSE();
  void AllpTinvmass();
  void AllpTinvmass_SE();
  void ProjectTo1DpTbin();
  void ProjectTo1Dcentralitybin();
  void ProcessMixedEvent();
  void SaveResults();
  void PlotinvMassTR(); // xyhu_add

  // categoryScales: one global value, or one value per category. The last
  // category axis varies fastest (2025: 5 TPC-multiplicity x 2 Vtx-Z bins).
  bool LoadScaledTRPM(const TString &inputFile, const std::vector<double> &categoryScales,
                      const TString &histogramName = constants::mix_categories_histogram_name,
                      const TString &directoryName = "analysis-same-event-pairing",
                      const TString &hashListName = "output",
                      const TString &listName = "PairsBarrelTRPM_ElectronTrackSelection_Final");
  bool LoadTRPMScaledToLikeSign(const TString &inputFile,
                                const TString &histogramName = constants::mix_categories_histogram_name,
                                Double_t normalizationMassMin = constants::mass_min,
                                Double_t normalizationMassMax = constants::mass_max,
                                const TString &directoryName = "analysis-same-event-pairing",
                                const TString &hashListName = "output");

  double smear_func(double *x, double *par, TH1D *histo, double smear_factor);

  // Compute results in a given mass window using an input histogram
  // Outputs: signalCounts_binCounting, significance, signalToBkgRatio
  void CalculateSignalExtractionResults(
      TH1F *mh1Unlike,          // UL same-event
      TH1F *mh1UnlikeMinusLike, // UL − scaled background
      TH1F *mh1Like,            // background shape (LS / mixed-event, already scaled)
      TFitResultPtr r, double signal_mass_window_min, double signal_mass_window_max,
      int used_scale_method,
      // int ipt,
      double mixed_event_scale, // scale used to make UL−BKG (for scale-uncertainty propagation)
      double mixed_event_scale_err, // absolute uncertainty on that scale
      // outputs
      double &fit_all_counts, double &fit_all_error, double &fit_bg_counts, double &fit_bg_error,
      double &fit_sg_counts, double &fit_sg_error, double &fit_sg_all_counts,
      double &fit_sg_all_error,
      double &signalCounts,     // S
      double &signalCounts_err, // δS
      double &significance,     // S/√(S+B)
      double &significance_err, // δ(significance)
      double &signalToBkgRatio,
      double &signalToBkgRatio_err, // S/B
      int polynomialOrder = -1); // omitted: legacy Fit_function_index + 1

  void Calculate_mix_scale_factor(const TH1F *mh1Mass_unlike_se, const TH1F *mh1Mass_like_se,
                                  const TH1F *mh1Mass_unlike_me, const TH1F *mh1Mass_like_me,
                                  Double_t mass_low, Double_t mass_high, Double_t mass_low_ex,
                                  Double_t mass_high_ex, Double_t &scale_factor,
                                  Double_t &scale_factor_err, Int_t scale_method);

  void improved_mixed_event();

  double ShiftHistogramPositive(TH1F *h, double margin);
  void draw2histcompare();
  void PlotTRMultiDimensionalCompare();
  void PlotLikeSignMultiDimensionalCompare();
  void PlotLikeSignRFactorResultsVsPt();
  // Writes LS_RFactor/pT/cent_<low>_<high>/signalCounts and
  // LS_RFactor/centrality/pt_<low>_<high>/signalCounts to the constructor output file.
  void PlotLikeSignRFactorResults(bool versusPt = true, bool versusCentrality = true,
                                  const TString &plotDirectory = "",
                                  std::vector<FitSpectrum> *fittedSpectra = nullptr);
  void FitLikeSignSpectra(std::vector<FitSpectrum> &series, const TString &plotDirectory);
  void FitLikeSignSpectra(std::vector<FitSpectrum> &series, const TString &plotDirectory,
                          double rapidityLow, double rapidityHigh);
  void PlotCategoryScaledMixedEvent(bool useRFactorCorrectedLikeSign = true);
  void SELShistogramRFactorCorrection();

protected:
  TFile &OutputRootFile();
  TObject *DataInputContainer(const TString &output);
  TObject *DataInputObject(const HistogramInputPath &path);
  TObject *MCInputObject(const HistogramInputPath &path);

private:
  HistogramInputPath ReconstructedMCInputPath() const;
  bool PrepareCategoryCorrectedLikeSign();
  void ClearPairInputCache();
  THnBase *TRhistogramRFactorCorrection();
  TH1F *BuildCategoryScaledBackground(THnBase *source, THnBase *normalization_target,
                                      bool use_sidebands, Double_t pt_min, Double_t pt_max,
                                      Double_t centrality_min, Double_t centrality_max,
                                      const TString &histogram_name, const TString &background_name,
                                      TGraphErrors *category_scales = nullptr,
                                      const TString &qaOutputDirectory = "");
  TH1F *BuildCategoryScaledTR(Double_t pt_min, Double_t pt_max, Double_t centrality_min,
                              Double_t centrality_max, const TString &histogram_name,
                              THnBase *histogram_TR = nullptr);
  FitResult PlotRFactorResult(
      double ptLow, double ptHigh, double centLow, double centHigh, bool versusPt,
      const TString &plotDirectory, const FitOptions *options = nullptr,
      TObjArray *spectra = nullptr, int bin = 0,
      std::pair<double, double> rapidity = {constants::yield_rapidity_min, constants::yield_rapidity_max},
      TH1F *unlike = nullptr, TH1F *background = nullptr,
      const TString &backgroundTitle = "LikeSign (R-factor corrected)",
      const TString &prefix = "LS_fit", bool mixedEvent = false);
  FitResult FitCrystalBallSpectrum(
      TH1F *unlike, TH1F *background, const TString &tag, const TString &selection,
      const TString &backgroundTitle, const TString &plotDirectory, const TString &prefix,
      bool mixedEvent, const FitOptions &settings, TObjArray *spectra, int bin);

  TFile *Output = nullptr;
  std::unique_ptr<TFile> mRawMCFile;
  std::map<TString, std::unique_ptr<TCollection>> mDataOutputLists;
  std::map<TString, std::unique_ptr<TCollection>> mMCOutputLists;
  PairInputPaths mPairInputPaths, mActivePairInputPaths;
  HistogramInputPath mMCInputPath;
  bool mHasPairInputPaths = false;
  bool mHasMCInputPath = false;
  std::array<std::unique_ptr<THnBase>, 6> mConvertedPairInputs;
  std::unique_ptr<THnBase> mCorrectedLikeSign, mMixedLikeSign;
  using ComparisonProjections = std::array<std::array<std::unique_ptr<TH1F>,
      constants::N_inclusive_centrality>, constants::N_inclusive_pt>;
  ComparisonProjections mRFactorUnlikeProjections, mRFactorLikeSignProjections, mRFactorSignalProjections;
  bool mTRPMAlreadyNormalizedToLikeSign = false;
  bool mCategoryCorrectedLikeSignReady = false;
  TFile *file_smear_mc_template_pt = nullptr;
  TFile *file_smear_mc_template_centrality = nullptr;
  TFile *file_smear_mc_template = nullptr;

  TF1 *f_smear_mc_template_pt = nullptr;
  TF1 *f_smear_mc_template_centrality = nullptr;
  TF1 *f_smear_mc_template = nullptr;
  TF1 *f_smear_mc_template_for_all_pt = nullptr;

  TH1F *mh1SEPM_AllpT = nullptr;
  TH1F *mh1SEPP_AllpT = nullptr;
  TH1F *mh1SEMM_AllpT = nullptr;
  TH1F *mh1TRPM_AllpT = nullptr; // xyhu_add
  TH1F *mh1SEPPMM_AllpT = nullptr;
  TH1F *mh1SEPM_Minus_PPMM_AllpT = nullptr;

  TH1F *mh1MEPM_AllpT = nullptr;
  TH1F *mh1MEPP_AllpT = nullptr;
  TH1F *mh1MEMM_AllpT = nullptr;
  TH1F *mh1MEPPMM_AllpT = nullptr;

  TH1F *mh1_bkg_shape_AllpT = nullptr;

  TH1F *mh1_Signal_Minus_Bkg_AllpT = nullptr;

  TH1F *mh1_ratio_SEPM_to_SEPPMM = nullptr;
  TH1F *mh1_ratio_MEPM_to_MEPPMM = nullptr;
  TH1F *mh1_ratio_SEPM_to_MEPM = nullptr;
  TH1F *mh1_ratio_SEPPMM_to_MEPPMM = nullptr;

  TH1F *mh1SEPM_Compare[constants::N_inclusive_pt][constants::N_inclusive_centrality] = {};
  TH1F *mh1SEPPMM_Compare[constants::N_inclusive_pt][constants::N_inclusive_centrality] = {};
  TH1F *mh1SEPM_Minus_PPMM_Compare[constants::N_inclusive_pt][constants::N_inclusive_centrality] = {};

  THnBase *mh6SEPPMM = nullptr;
  THnBase *mh6MEPPMM = nullptr;
  THnBase *mh6SEPM_Minus_PPMM = nullptr;
  THnBase *mh6TRPM = nullptr;

#if PROJECTION_TYPE == 0
  // same event
  TH1F *mh1SEPM[constants::NpTbin] = {};
  TH1F *mh1SEPP[constants::NpTbin] = {};
  TH1F *mh1SEMM[constants::NpTbin] = {};
  TH1F *mh1SEPPMM[constants::NpTbin] = {};
  TH1F *mh1SEPM_Minus_PPMM[constants::NpTbin] = {};
  TH1F *mh1SEPM_Minus_TR[constants::NpTbin] = {};
  TH1F *mh1TRPM[constants::NpTbin] = {}; // xyhu_add
  // results
  TH1F *mh1significance = nullptr;
  TH1F *mh1signalToBkgRatio = nullptr;
  TH1F *mh1signalCounts = nullptr;
  TH1F *mh1Chi2OverNDF = nullptr;

  TF1 *f_signal_shape[constants::NpTbin] = {};

  // track rotation results
  TH1F *mh1significance_TR = nullptr;
  TH1F *mh1signalToBkgRatio_TR = nullptr;
  TH1F *mh1signalCounts_TR = nullptr;
  TH1F *mh1Chi2OverNDF_TR = nullptr;
  TF1 *f_signal_shape_TR[constants::NpTbin] = {};

  // mixed event
  TH1F *mh1SEPM_mixed[constants::NpTbin] = {};
  TH1F *mh1SEPP_mixed[constants::NpTbin] = {};
  TH1F *mh1SEMM_mixed[constants::NpTbin] = {};
  TH1F *mh1SEPPMM_mixed[constants::NpTbin] = {};
  TH1F *mh1SEPM_Minus_PPMM_mixed[constants::NpTbin] = {};
  TH1F *mh1MEPM_mixed[constants::NpTbin] = {};
  TH1F *mh1MEPP_mixed[constants::NpTbin] = {};
  TH1F *mh1MEMM_mixed[constants::NpTbin] = {};
  TH1F *mh1MEPPMM_mixed[constants::NpTbin] = {};

  TH1F *mh1_bkg_shape_mixed[constants::NpTbin] = {};
  TH1F *mh1_Signal_Minus_Bkg_mixed[constants::NpTbin] = {};
  // results
  TH1F *mh1significance_mixed = nullptr;
  TH1F *mh1signalToBkgRatio_mixed = nullptr;
  TH1F *mh1signalCounts_mixed = nullptr;
  TH1F *mh1Chi2OverNDF_mixed = nullptr;

  TF1 *f_signal_shape_mixed[constants::NpTbin] = {};

  TH1F *mh1signalmean_mixed = nullptr;
  TH1F *mh1signalsigma_mixed = nullptr;

  // improved mixed event
  std::vector<TH1F *> mh1mixedfactor_mixing_category[constants::NpTbin];
  TH1F *mh1scaled_MEPM[constants::NpTbin] = {};
  TH1F *mh1scaled_MEPPMM[constants::NpTbin] = {};

#elif PROJECTION_TYPE == 1
  // same event
  TH1F *mh1SEPM[constants::Ncentralitybin] = {};
  TH1F *mh1SEPP[constants::Ncentralitybin] = {};
  TH1F *mh1SEMM[constants::Ncentralitybin] = {};
  TH1F *mh1SEPPMM[constants::Ncentralitybin] = {};
  TH1F *mh1SEPM_Minus_PPMM[constants::Ncentralitybin] = {};
  TH1F *mh1SEPM_Minus_TR[constants::Ncentralitybin] = {}; // xyhu_add
  TH1F *mh1TRPM[constants::Ncentralitybin] = {};          // xyhu_add
  // results
  TH1F *mh1significance = nullptr;
  TH1F *mh1signalToBkgRatio = nullptr;
  TH1F *mh1signalCounts = nullptr;
  TH1F *mh1Chi2OverNDF = nullptr;

  TF1 *f_signal_shape[constants::Ncentralitybin] = {};

  // track rotation results
  TH1F *mh1significance_TR = nullptr;
  TH1F *mh1signalToBkgRatio_TR = nullptr;
  TH1F *mh1signalCounts_TR = nullptr;
  TH1F *mh1Chi2OverNDF_TR = nullptr;
  TF1 *f_signal_shape_TR[constants::Ncentralitybin] = {};

  // mixed event
  TH1F *mh1SEPM_mixed[constants::Ncentralitybin] = {};
  TH1F *mh1SEPP_mixed[constants::Ncentralitybin] = {};
  TH1F *mh1SEMM_mixed[constants::Ncentralitybin] = {};
  TH1F *mh1SEPPMM_mixed[constants::Ncentralitybin] = {};
  TH1F *mh1SEPM_Minus_PPMM_mixed[constants::Ncentralitybin] = {};
  TH1F *mh1MEPM_mixed[constants::Ncentralitybin] = {};
  TH1F *mh1MEPP_mixed[constants::Ncentralitybin] = {};
  TH1F *mh1MEMM_mixed[constants::Ncentralitybin] = {};
  TH1F *mh1MEPPMM_mixed[constants::Ncentralitybin] = {};

  TH1F *mh1_bkg_shape_mixed[constants::Ncentralitybin] = {};
  TH1F *mh1_Signal_Minus_Bkg_mixed[constants::Ncentralitybin] = {};
  // results
  TH1F *mh1significance_mixed = nullptr;
  TH1F *mh1signalToBkgRatio_mixed = nullptr;
  TH1F *mh1signalCounts_mixed = nullptr;
  TH1F *mh1Chi2OverNDF_mixed = nullptr;

  TF1 *f_signal_shape_mixed[constants::Ncentralitybin] = {};

  TH1F *mh1signalmean_mixed = nullptr;
  TH1F *mh1signalsigma_mixed = nullptr;

  // improved mixed event
  std::vector<TH1F *> mh1mixedfactor_mixing_category[constants::Ncentralitybin];
  TH1F *mh1scaled_MEPM[constants::Ncentralitybin] = {};
  TH1F *mh1scaled_MEPPMM[constants::Ncentralitybin] = {};
#endif

  // projection to 1D pT
  TH1F *mh1SEPM_pT[constants::NpTbin] = {};
  TH1F *mh1SEPP_pT[constants::NpTbin] = {};
  TH1F *mh1SEMM_pT[constants::NpTbin] = {};
  TH1F *mh1SEPPMM_pT[constants::NpTbin] = {};
  TH1F *mh1SEPM_Minus_PPMM_pT[constants::NpTbin] = {};
  TH1F *mh1MEPM_pT[constants::NpTbin] = {};
  TH1F *mh1MEPP_pT[constants::NpTbin] = {};
  TH1F *mh1MEMM_pT[constants::NpTbin] = {};
  TH1F *mh1MEPPMM_pT[constants::NpTbin] = {};
  TH1F *mh1TRPM_pT[constants::NpTbin] = {}; // xyhu_add

  // projection to 1D centrality
  TH1F *mh1SEPM_centrality[constants::Ncentralitybin] = {};
  TH1F *mh1SEPP_centrality[constants::Ncentralitybin] = {};
  TH1F *mh1SEMM_centrality[constants::Ncentralitybin] = {};
  TH1F *mh1SEPPMM_centrality[constants::Ncentralitybin] = {};
  TH1F *mh1SEPM_Minus_PPMM_centrality[constants::Ncentralitybin] = {};
  TH1F *mh1MEPM_centrality[constants::Ncentralitybin] = {};
  TH1F *mh1MEPP_centrality[constants::Ncentralitybin] = {};
  TH1F *mh1MEMM_centrality[constants::Ncentralitybin] = {};
  TH1F *mh1MEPPMM_centrality[constants::Ncentralitybin] = {};
  TH1F *mh1TRPM_centrality[constants::Ncentralitybin] = {}; // xyhu_add

  TH1F *h1_counts_SE = nullptr;
  TH1F *h1_counts_TR = nullptr;
  // calculate the mass window efficiency
  TH1F *mh1masswindowcounts_cb = nullptr;
  TH1F *mh1masswindowcounts_smear_mc = nullptr;
  TH1F *mh1allcounts_cb = nullptr;
  TH1F *mh1allcounts_smear_mc = nullptr;
  TH1F *mh1masswindowefficiency_cb = nullptr;
  TH1F *mh1masswindowefficiency_smear_mc = nullptr;
};

#endif // SIGNAL_EXTRACTION_H
