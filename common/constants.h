#ifndef CONSTANTS_H
#define CONSTANTS_H

#include <TString.h>
#include <array>
#include <initializer_list>
#include <iterator>
#include <vector>

// Select the array sizes used by the legacy SE/ME and track-rotation methods.
#define PROJECTION_TYPE 1  // 0 = pT, 1 = centrality

namespace constants
{
// Run the ROOT macros from src/.
inline TString input_data_file      = "../Download/2025/LHC25/pass1/newbinnominal.root";
inline TString input_signal_mc_file = "../Download/2025/LHC25/pass1/newbinnominalmc.root";
inline TString output_directory     = "../output";
inline TString output_picture_path  = output_directory + "/yields/current/signal";

// Event, SE/ME pair and MC histograms
inline TString pair_output                   = "analysis-same-event-pairing/output";
inline TString pair_cut                      = "ElectronTrackSelection_Final";
inline TString event_list                    = "Event_AfterSplitVeto";
inline TString event_histogram               = "CentFT0C";
inline TString mix_categories_histogram_name = "MassPtMixCategories_2025";
inline TString signal_mc_list                = "PairsBarrelSEPM_ElectronTrackSelection_Final_eeFromJpsi";
inline TString signal_mc_histogram           = "CutFlowReco_MassPtCent";
inline TString generated_list                = "MCTruthGenPairSel_eeFromJpsi";
inline TString generated_histogram           = "CutFlowGen_PtCent";

// Independent tracking and PID cut samples
inline TString input_dca         = "../Download/sys/dca.root";
inline TString input_dca_mc      = "../Download/sys/dcamc.root";
inline TString input_tpc_chi2    = "../Download/sys/TPCkaisquare.root";
inline TString input_tpc_chi2_mc = "../Download/sys/TPCkaisquaremc.root";
inline TString input_tpc_ncls    = "../Download/sys/TPCncls.root";
inline TString input_tpc_ncls_mc = "../Download/sys/TPCnclsmc.root";
inline TString input_pid         = "../Download/sys/PID.root";
inline TString input_pid_mc      = "../Download/sys/PIDmc.root";
inline TString track_generated_histogram = "PtMC_YMC_CentFT0CMC"; // Only for the current cut scans.

// Read centrality_ranges[icent] together with pt_edges[icent].
// Row 0 gives the inclusive pT spectrum. Single pT bins form the centrality spectrum.
// The remaining pT spectra use their own centrality intervals and bin edges.
inline constexpr Double_t centrality_ranges[][2] = {
    {0., 90.},
    {0., 10.}, {10., 20.}, {20., 30.}, {30., 40.}, {40., 50.},
    {50., 60.}, {60., 70.}, {70., 80.}, {80., 90.},
    {0., 10.}, {30., 50.}};

inline constexpr std::initializer_list<Double_t> pt_edges[] = {
    {0., 1., 2., 3., 4., 5., 6., 7., 8., 10.}, // 0-90%
    {0., 10.}, {0., 10.}, {0., 10.},           // 0-10%, 10-20%, 20-30%
    {0., 10.}, {0., 10.}, {0., 10.},           // 30-40%, 40-50%, 50-60%
    {0., 10.}, {0., 10.}, {0., 10.},           // 60-70%, 70-80%, 80-90%
    {0., 1., 2., 3., 4., 5., 7., 10.},         // 0-10%
    {0., 1.5, 3., 4.5, 7., 10.}};              // 30-50%

static_assert(std::size(centrality_ranges) == std::size(pt_edges));
inline constexpr Double_t matched_pt_min = 0.15; // Replace the zero lower edge in matched.

// Internal pT boundaries for dN/dy vs centrality. Each mode supplies its own
// outer limits. The same subdivision is used in every nominal and varied fit.
inline constexpr double centrality_pt_splits[] = {1., 2., 3., 4., 5., 7.};

// The outer limits are checked separately against each reported bin.
inline TString CentralityPtCorrection()
{
  TString method = "sum(raw_i/efficiency_i) with internal pT edges";
  for (double split : centrality_pt_splits) method += TString::Format(" %.17g", split);
  return method;
}

inline constexpr double collision_energy_TeV = 5.36;
inline constexpr double yield_rapidity_min = -0.8;
inline constexpr double yield_rapidity_max = 0.8;
inline constexpr double jpsi_dielectron_br = 0.05971;
inline constexpr double jpsi_dielectron_br_error = 0.00032; // PDG 2025

// LS with a category-by-category R factor and a fixed reconstructed MC template.
inline constexpr bool use_raw_mc_template = true;
inline constexpr double rfactor_mass_bin_width = 0.04;
inline Int_t fit_residual_poly = 2; // 0 = exponential, 1–4 = polynomial degree, 5 = pol1/exp.

// The first counting window and fit range are the nominal selections.
inline constexpr Double_t mass_window_min_sys[] = {
    2.66 + 1e-6, 2.58 + 1e-6, 2.74 + 1e-6, 2.66 + 1e-6, 2.66 + 1e-6};
inline constexpr Double_t mass_window_max_sys[] = {
    3.22 - 1e-6, 3.22 - 1e-6, 3.22 - 1e-6, 3.14 - 1e-6, 3.3 - 1e-6};
inline constexpr Double_t fit_range_min_sys[] = {2.02, 1.94, 2.10, 2.02, 2.02};
inline constexpr Double_t fit_range_max_sys[] = {3.78, 3.78, 3.78, 3.70, 3.86};
inline constexpr Int_t fit_residual_poly_sys[] = {5, 3}; // pol1/exp, pol3

inline Double_t mass_ex_min = mass_window_min_sys[0];
inline Double_t mass_ex_max = mass_window_max_sys[0];
inline Double_t fit_range_min = fit_range_min_sys[0];
inline Double_t fit_range_max = fit_range_max_sys[0];

// The following fixed-size buffers and bin edges are used only by the legacy SE/ME and TR methods.
inline constexpr int N_inclusive_pt = pt_edges[0].size() - 1;
inline constexpr int N_inclusive_centrality = 1;

inline constexpr int Ncentralitybin = 9;
inline double centralityRange[Ncentralitybin + 1] = {
    0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0};

// Optional SE/ME and track-rotation methods. The production files have no TR channel.
inline constexpr bool enable_track_rotation = false;
inline constexpr bool use_TR_R_factor_correction = false;
inline constexpr bool use_improved_mixed_event_method = false;
inline constexpr bool use_smear_mc_template = false;
static_assert(!(use_raw_mc_template && use_smear_mc_template),
              "Choose one MC template for the fit");
inline constexpr bool save_signal_extraction_fit_results_mixed = true;
inline constexpr bool save_signal_extraction_fit_results_same = true;
inline bool use_all_pT_invmass = false;
inline constexpr Int_t projection_type = PROJECTION_TYPE;
inline constexpr Int_t scale_method = 1;
inline Double_t mass_min = 2.0 + 1e-6;
inline Double_t mass_max = 4.0 - 1e-6;
inline Double_t Fit_function_index = 1; // 0, 1, 2 select Crystal Ball plus pol1, pol2, pol3.
inline TString smear_mc_template_pt_histogram_name = "fSignal_pt";
inline TString smear_mc_template_centrality_histogram_name = "fSignal_centrality";

inline constexpr int NpTbin = 10;
inline constexpr Double_t pTLims[NpTbin][2] = {{0.0, 1.0},  {1.0, 2.0},  {2.0, 3.0}, {3.0, 4.0},
                                               {4.0, 5.0},  {5.0, 6.0},  {6.0, 7.0}, {7.0, 8.0},
                                               {8.0, 10.0}, {10.0, 13.0}};

inline double pTRange[NpTbin + 1] = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 13.0};

inline constexpr Double_t centralityLims[Ncentralitybin][2] = {
    {0.0, 10.0},  {10.0, 20.0}, {20.0, 30.0}, {30.0, 40.0}, {40.0, 50.0},
    {50.0, 60.0}, {60.0, 70.0}, {70.0, 80.0}, {80.0, 90.0}};

inline TString collision_system_PbPb() { return "Pb#font[122]{-}Pb"; }
inline TString collision_energy_1() { return "#sqrt{#it{s}_{NN}} = 5.36 TeV"; }
inline TString rapidity_center_2() { return "#left|y#right| < 0.8"; }

// pT titles
inline const std::array<TString, NpTbin> pT_Title = [] {
  std::array<TString, NpTbin> arr{};
  for (int ipt = 0; ipt < NpTbin; ++ipt) {
    arr[ipt] = Form("%.1f < p_{T} < %.1f GeV/c", pTLims[ipt][0], pTLims[ipt][1]);
  }
  return arr;
}();

// centrality titles
inline const std::array<TString, Ncentralitybin> centrality_Title = [] {
  std::array<TString, Ncentralitybin> arr{};
  for (int icentrality = 0; icentrality < Ncentralitybin; ++icentrality) {
    arr[icentrality] = Form("%.1f%% < Centrality < %.1f%%", centralityLims[icentrality][0],
                            centralityLims[icentrality][1]);
  }
  return arr;
}();

inline TString MainLatex()
{
  return "ALICE Collaboration";
}
inline TString SubLatex1()
{
  return collision_system_PbPb() + " " + collision_energy_1();
}

inline const std::array<TString, NpTbin> SubLatex2 = [] {
  std::array<TString, NpTbin> arr{};
  for (int ipt = 0; ipt < NpTbin; ++ipt) {
    arr[ipt] = pT_Title[ipt] + ", " + rapidity_center_2();
  }
  return arr;
}();

// Parameter of draw Histogram
inline TString Histogram_invmass_title()
{
  return "#it{M}_{e^{+}e^{-}} (GeV/#it{c}^{2})";
}
inline TString Histogram_count_title()
{
  return "Counts";
}
inline TString Histogram_Entries_title()
{
  return "Entries per 40 MeV/#it{c}^{2}";
}

} // namespace constants

#endif // CONSTANTS_H
