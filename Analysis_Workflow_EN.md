# Run 3 Pb–Pb analysis guide for J/ψ → e⁺e⁻ at midrapidity

[中文版](分析流程与代码审查.md) · [Configuration](common/constants.h) · [Nominal yields](runYield.C) · [Systematic uncertainties](runSystematics.C) · [Build and batch targets](Makefile)

This analysis starts from data and Monte Carlo (MC) histograms filled by O2Physics. It measures per-event yields at √sNN = 5.36 TeV and |y| < 0.8. Start with `current`, follow one pT bin into the final table, then look at the centrality integral and its uncertainties.

## 1. First run

Use GNU Make, a C++17 compiler and a ROOT installation that provides both `root` and `root-config`. The regression run used ROOT 6.40.04. All production steps, including the combination of uncertainties, run in C++ without Python or PyROOT. Run the commands from `src/`. Paths starting with `../` are relative to the project root.

The following example puts everything under a separate `../my_analysis/` directory. The second macro runs seven scans and takes longer. Running it again in the same directory replaces the corresponding files.

```bash
cd /ustcfs/HICUser/huxy/leadlead_run3_jpsi/src
root-config --version
make
root -l -b -q 'runYield.C(false,"yield","../my_analysis")'
root -l -b -q 'runSystematics.C(false,"all","../my_analysis")'
head -n 3 ../my_analysis/systematics/current_bins.csv
```

The first macro writes 30 nominal points to `yields/current/yields.csv`. The second writes 18 points with systematic uncertainties to `systematics/current_bins.csv`. Section 2 explains the coverage. Use `true` in both macros to run `matched` in the same output tree and get 12 points with systematic uncertainties.

The commands below use **`../output/` by default and update the corresponding results**. If you only need existing results, read the CSV files directly. The refactoring tests ran in temporary directories. At the time of the check, the centrality results in `output/` still used a single efficiency for the entire pT interval.

| Task | Command | Effect or prerequisite |
|---|---|---|
| Build only | `make` | Builds `.build/SignalExtraction.so` |
| Standard or Run 2 comparison bins | `make current` or `make matched` | Nominal yields, seven scans and combination |
| Both modes | `make run` | Use `make -j4 run` for parallel jobs if memory permits |
| Signal only | `make signal-current` | Fits and raw signal counts |
| Update efficiencies | `make efficiency-current` | Reuses compatible fits or refits as needed. Leaves the yield table unchanged |
| Nominal yields | `make yields-current` | Refits and writes results through `yields.root` and `yields.csv` |
| One or all scans | `make scan-current-PID` or `make scans-current` | Independent fits and corrections, no combination |
| Scans and combination | `make systematics-current` | Requires the matching nominal `yields.root` |
| Combination only | `make combine-current` | Requires `yields.root` and seven complete scan files |
| Clean build products | `make clean` | Removes objects, dependency files and the shared library. Keeps analysis results |

Replace `current` with `matched` for the corresponding targets. For instance, `make combine-current combine-matched` rebuilds both final tables from existing ROOT files. Run dependent partial steps sequentially. The full targets in the [Makefile](Makefile) handle the ordering for you.

### Calling the macros directly

`runYield(matched, step, outputDirectory)` defaults to `false`, `"yield"` and `"../output"`. `runSystematics(matched, study, outputDirectory, applyBarlow)` defaults to `false`, `"all"`, `"../output"` and `true`. The fourth argument affects only DCA, TPC χ², the TPC cluster count and PID. See Section 5.2. The third argument points to the parent of `yields/` and `systematics/`. Use the same path for both macros and rebuild with `make` after changing the source.

Each line below is a separate example. The last line assumes that the other six scans are also available. The `study` argument is case-sensitive and accepts any name in Section 5, `all` or `combine`.

```bash
root -l -b -q 'runYield.C(false,"signal")'
root -l -b -q 'runYield.C(false,"efficiency")'
root -l -b -q 'runYield.C(true,"yield")'
root -l -b -q 'runSystematics.C(true,"PID")'
root -l -b -q 'runSystematics.C(true,"combine")'
```

[CombineSystematics.cpp](systematics/CombineSystematics.cpp) and [SystematicsQA.cpp](systematics/SystematicsQA.cpp) replace `combine.py`, `combineSignalExtraction.C` and `trackRms.C`. Use `make combine-matched` for the old `--only matched` option and the third macro argument for `--output-dir`. The combination reads ROOT directly. Editing an exported CSV has no effect on the result.

## 2. Choosing between current and matched

Both modes use the same Run 3 samples. `current` starts at 0 GeV/c. `matched` moves the first lower pT edge to 0.15 GeV/c for comparison with the overlapping bins of [ALICE Run 2 Figure 3](https://arxiv.org/pdf/2303.13361#page=11). The mode name refers to matching bin edges. Truth matching is a separate MC selection. Both modes compute the four nominal spectra below. The last column lists the mode that provides the seven systematic uncertainties for each spectrum.

| Nominal spectrum | Edges in GeV/c, with a the lower limit of the mode | Points | Final uncertainty table |
|---|---|---:|---|
| 0–90% pT | a, 1, 2, 3, 4, 5, 6, 7, 8, 10 | 9 | `current_bins.csv` |
| dN/dy vs centrality | 0–90% in 10% steps with pT integrated from a to 10 | 9 | `current_bins.csv` |
| 0–10% pT | a, 1, 2, 3, 4, 5, 7, 10 | 7 | `matched_bins.csv` |
| 30–50% pT | a, 1.5, 3, 4.5, 7, 10 | 5 | `matched_bins.csv` |

[SignalExtraction::FitBinning](signal/SignalExtraction.cpp) reads `centrality_ranges`, `pt_edges`, `matched_pt_min` and `centrality_pt_splits` from [constants.h](common/constants.h). `FitBinning(matched)` returns the nominal spectra. `FitBinning(matched, true)` restricts the selection to the scans for that mode. `PROJECTION_TYPE` affects only the older projection methods.

**Existing Run 2 comparisons** are available as [Run3_vs_Run2.pdf](../yield/Run2_comparison_total_systematics/Run3_vs_Run2.pdf) and [PNG](../yield/Run2_comparison_total_systematics/Run3_vs_Run2.png). There is also an [earlier centrality comparison](../yield/LHC25_pass1_nominal/Run2_comparison/dNdy_vs_centrality.pdf). These are historical figures. `make run` leaves them unchanged. Check the version, collision energy, rapidity acceptance and pT coverage before using them. The present spectra stop at 10 GeV/c.

## 3. Inputs and O2 histograms

- The nominal calculation and the three signal studies use `../Download/2025/LHC25/pass1/newbinnominal.root` and `newbinnominalmc.root`.
- Each tracking or particle identification (PID) study reads two files under `../Download/sys/`. The prefixes are `dca`, `TPCkaisquare`, `TPCncls` and `PID`. Append `.root` for data and `mc.root` for MC.
- All paths below start at `analysis-same-event-pairing/output`. The default `<tag>` is `ElectronTrackSelection_Final`. Tracking scans switch tags. SE and ME denote same-event and mixed-event pairs. PM denotes unlike signs, PP and MM like signs.

| Relative path | Axes and purpose |
|---|---|
| `PairsBarrel<channel>_<tag>/MassPtMixCategories_2025` | Mass, pT, centrality, TPC multiplicity, vertex z, Ψ₂. Channels are SEPM, SEPP, SEMM, MEPM, MEPP and MEMM |
| `PairsBarrelSEPM_<tag>_eeFromJpsi/CutFlowReco_MassPtCent` | Mass, pT, centrality, y. The signal template and reconstructed counts |
| `MCTruthGenPairSel_eeFromJpsi/CutFlowGen_PtCent` | pT, centrality, y. Generated denominator for nominal yields, signal scans and matched tracking scans |
| `MCTruthGenPairSel_eeFromJpsi/PtMC_YMC_CentFT0CMC` | pT, y, centrality. Used only by the four current tracking and PID scans. Note the different axis order |
| `Event_AfterSplitVeto/CentFT0C` | Centrality. Supplies the selected event count |

To change binning, update the corresponding rows and internal subdivisions in [constants.h](common/constants.h). [histogram::AlignedBins](common/HistogramUtils.h) requires bounds on existing data and MC bin edges. Rerun the full affected mode after changing input files, binning or fit settings to avoid stale results.

## 4. From the mass spectrum to the yield

Follow the six steps in [runYield.C](runYield.C#L12). The macro configures the inputs, calls `FitLikeSignSpectra`, then computes efficiencies and yields. `signal` runs through step 4. `efficiency` stops at step 5 and skips steps 3 and 4 when saved fits pass validation. `yield` runs all six steps. Each path closes the signal file before calling [YieldOutput::Publish](efficiency/ComputeYields.cpp) to update the results.

### 4.1 Estimate the combinatorial background in each mixing category

1. The [input setup](runYield.C#L29) calls `SetInputMC` and `SetMCInputPath` for the reconstructed MC, then `setInputData` and `SetPairInputPaths` for the six data channels. `LikeSignHistogramName()` triggers loading and background correction. Step 5 passes the generated denominator path to `yields::CalculateEfficiency`.
2. [PrepareCategoryCorrectedLikeSign → SELShistogramRFactorCorrection](signal/SignalExtraction.cpp) checks that all axes agree. Each input cell uses `R = MEPM / (MEPP + MEMM)` and `L = R × (SEPP + SEMM)`. A zero mixed-event denominator leaves R at 1. The log reports the number of such cells. The code propagates statistical errors from R and the like-sign counts.
3. `FitLikeSignSpectra → FitOneSpectrum` iterates over analysis spectra. `PlotRFactorResult` uses [ProjectMass](common/HistogramUtils.h) to project the same-event unlike-sign spectrum U and the corrected background L in the chosen pT and centrality intervals. The sum includes flow bins on the last three category axes. Applying R before projection preserves the individual category weights.

### 4.2 Fit the residual background and count the raw signal S

[PlotRFactorResult](signal/SignalExtraction.cpp#L395) projects the reconstructed MC template for the same interval and calls [FitRawMCTemplate](signal/SignalFit.cpp#L868) to construct D = U − L and the total model. [Initialize](signal/SignalFit.cpp#L520) estimates starting values from the sidebands. The **main mass fit** runs in [RawMCFit::Fit](signal/SignalFit.cpp#L596) at `subtracted.Fit(&total, "SQNR")`. [Count](signal/SignalFit.cpp#L611) evaluates window counts and covariance. `Write` and `Draw` store the results.

- The default model fixes the original MC shape with zero added shift and smearing. The amplitude and residual-background parameters float. The default residual P is a quadratic polynomial around 3.1 GeV/c².
- The fit range is 2.02–3.78, the counting window W is 2.66–3.22 and the mass bin width is 0.04, all in GeV/c². Small offsets in the configuration select the intended edge bins. The efficiency uses the actual counting window.
- `S = Σ_W D − ∫_W P(m) dm / 0.04`. The `raw` column contains this window count. The fitted template amplitude is a separate parameter.
- `Var(S) = Var(Σ_W D) + Var(P_W) − 2 Cov(Σ_W D, P_W)`, where P_W is the residual count in W. `RawMCWindowStatistics` uses the linear response for polynomials and `RawMCNonlinearWindowStatistics` approximates the local response for nonlinear models. The window and the fitted residual share the same data.

### 4.3 Correct each pT bin separately

[Step 5 in the macro](runYield.C#L48) uses `if (step != "signal")` to run the efficiency correction for both `efficiency` and `yield`. The object `generated` holds the MC container, list and histogram names. [yields::CalculateEfficiency](efficiency/ComputeYields.cpp#L179) iterates over the fits in `spectra` and calls [CalculateCorrectedCounts](efficiency/CalculateEfficiency.cpp#L96) for each bin. The argument `output.rawFile` records the source of the raw counts. `WriteEfficiency` saves `efficiency.root`. Step 6 uses the same in-memory `results` to compute the yields.

[CalculateEfficiency](efficiency/CalculateEfficiency.cpp) integrates truth-matched reconstructed pairs in W. `CountGenerated` or the TH3 integral supplies the generated pair count. The efficiency e includes acceptance, reconstruction, selection and losses outside W. Its MC uncertainty uses a weighted binomial model.

```text
eᵢ       = Nrec,i(W) / Ngen,i
C        = Σᵢ Sᵢ / eᵢ
Var(C)   = Σᵢ [(σSᵢ / eᵢ)² + (Sᵢ σeᵢ / eᵢ²)²]
Y        = C / (Nev × Δy × BR)
σstat(Y) = hypot(σC / (Nev × Δy × BR), Y × σNev / Nev)
σBR(Y)   = |Y| × σBR / BR
```

- **pT spectrum.** Each output bin has one fit and one term in the sum. Y is the bin contribution to dN/dy. `YieldPerPt` divides by that bin's ΔpT to obtain d²N/(dy dpT).
- **Centrality spectrum.** `FitPtSlices` fits the seven intervals defined by `[a,1,2,3,4,5,7,10]` in each centrality bin. `CalculateCorrectedCounts` adds the seven Sᵢ/eᵢ values. `CountEvents` and `PerEventYield` apply a single common normalization to this sum. Report dN/dy. A `nan` in the `d2NdydpT` column of a centrality row is expected.
- `ReadEventHistogram` reads the event distribution after the split veto. Δy = 1.6 and the dielectron branching ratio is [BR = 0.05971 ± 0.00032](https://pdg.lbl.gov/2025/listings/rpp2025-list-J-psi-1S.pdf#page=2). The propagation treats raw and MC counting errors in the slices as independent. The common event and BR uncertainties each enter once.
- `WriteEfficiency`, `CalculateYields` and `WriteYields` produce the efficiency, yields, tables and plots. `WriteCovariances` saves `event_covariance_dNdy` and `BR_covariance_dNdy` in each spectrum directory. Each matrix describes its own source only.

**Worked example.** Take `current` at 0–90% and 8–10 GeV/c. For `raw = 6899.1526` and `e = 96739 / 1423698 = 0.0679491`, the corrected count is 101534.13. Normalizing by 9,169,281,224 events, Δy and BR gives dN/dy = 1.1590701 × 10⁻⁴. The bin width is 2, so the final table contains `yield` = 5.7953503 × 10⁻⁵ and `stat` = 5.1347561 × 10⁻⁶.

## 5. Combining seven sources of systematic uncertainty

### 5.1 Run one study from the macro

[runSystematics.C](runSystematics.C) lists all seven studies in execution order. Set `study` to one of the names below to run a single study. All seven use `SignalExtraction::FitBinning(matched, true)` with the same bin edges as the nominal yields in [constants.h](common/constants.h). The variation counts exclude the nominal point.

| Study | Entry point | Variations |
|---|---|---|
| `masswindow` | `CalculateMasswindowUncertainty` | 4. Move one counting edge at a time by ±0.08 and recompute the efficiency |
| `fitrange` | `CalculateFitrangeUncertainty` | 4. Move one fit boundary at a time by ±0.08 |
| `residualbkg` | `CalculateResidualbkgUncertainty` | 2. Model 5 is a linear polynomial times a decaying exponential. Model 3 is a cubic polynomial |
| `DCA` | `CalculateTrackUncertainty` | 4. Starting from `Electron_DCAxy03_DCAz03`, change either xy or z from 03 to 02 or 04 |
| `TPCkaisquare` | `CalculateTrackUncertainty` | 2. TPC χ² upper limits 3 and 5 |
| `TPCncls` | `CalculateTrackUncertainty` | 4. TPC cluster requirements 70, 80, 100 and 110 |
| `PID` | `CalculateTrackUncertainty` | 6. Two electron, two pion and two proton selection changes. See `pid.variations` in the macro for all tags |

The first three studies call `loadfile(input_data_file, input_signal_mc_file)` and `LoadNominal(pair_cut, signal_mc_list)` and share the same input histograms. The counting window uses `mass_window_min_sys` and `mass_window_max_sys`. The fit range uses `fit_range_min_sys` and `fit_range_max_sys`. Index 0 is nominal. The `fit_residual_poly_sys` array contains only alternatives. `FitOptions` supplies the nominal model.

For the last four studies, edit `dca`, `tpcChi2`, `tpcNcls` and `pid` near the top of the macro. Each lists a study name, nominal tag and variation tags in order. For example, `root -l -b -q 'runSystematics.C(false,"PID")'` executes this block.

```cpp
track_sys scan(temp.c_str(), trackGen, bins);
scan.loadfile(input_pid, input_pid_mc);
scan.LoadNominal(pid.nominal);
scan.LoadVariations(pid.variations);
scan.CalculateTrackUncertainty(pid.name);
if (applyBarlow) scan.BarlowTest();
scan.SaveScan(dir / "PID.root");
```

1. `loadfile` opens the data and MC files and reads the event and generated-pair histograms. `LoadNominal` and `LoadVariations` look up and check all six data channels and the reconstructed MC histogram for each tag. See Section 3 for paths. The first variation becomes `variation_01`.
2. In [SystematicUncertainty.cpp](systematics/SystematicUncertainty.cpp), `RunScan → CalculateYield → CalculateFitYield → CalculateSpectrum` repeats the fits, efficiency correction and event normalization for each selection, including all seven pT subfits per centrality interval. `WriteYieldRMS` saves `absoluteRMS`, `relativeRMS` and the `ScanComplete` flag.
3. `BarlowTest()` uses the yields and statistical errors from this scan without refitting. `SaveScan` closes the file and calls `CheckScan` before renaming the temporary file to `systematics/current/PID.root`. A single study ends here.

### 5.2 Optional Barlow pulls and variance subtraction

`CalculateBarlow` in [CombineSystematics.cpp](systematics/CombineSystematics.cpp) operates on a single bin. It uses the study's nominal yield Y₀ and statistical error σ₀ together with each variation Yᵥ and σᵥ. The mean gives every non-nominal variation equal weight.

```text
δᵥ        = (Yᵥ − Y₀) / Y₀
σΔᵥ       = √|σᵥ² − σ₀²|
pullᵥ     = (Yᵥ − Y₀) / σΔᵥ
RMSobs²   = mean(δᵥ²)
RMSstat²  = mean(|σᵥ² − σ₀²| / Y₀²)
RMSexcess = √max(0, RMSobs² − RMSstat²)
signal    = √(mass_window² + fit_range² + residual_bkg²)
tracking  = √(DCA² + TPCkaisquare² + TPCncls² + PID²)
total     = hypot(signal, tracking)
```

The three signal studies always use RMSobs. The other four default to RMSexcess. [Barlow derives the variance difference](https://arxiv.org/pdf/hep-ex/0207026#page=10) for the means of a sample and its subset. Here it approximates correlated fluctuations in refitted, efficiency-corrected yields. This project subtracts the mean statistical variance from the mean squared shift and applies the zero floor once per group. **There is no pull cut.** If σΔᵥ is zero, the pull is `NaN` and the variation still contributes to the RMS.

**Inspect one study.** In `PID.root`, start from `track_sys/PID/`. Use a path such as `pT/cent_0_90` for `<spectrum>`. Both modes save the observed RMS. Enabling the test adds the pull and corrected RMS.

| Path within the group | Quantity |
|---|---|
| `variation_01/<spectrum>/barlow_pull` | Signed, dimensionless pull for the first variation |
| `yield_systematics/<spectrum>/relativeRMS` | Observed relative RMS as a fraction |
| `yield_systematics/<spectrum>/correctedRelativeRMS` | Corrected relative RMS of the group as a fraction |

**Worked example.** In the `current` 0–90% bin at 0–1 GeV/c, TPC χ² limits of 3 and 5 give pulls of +1.337 and −0.207. Each variation has half the weight. The relative RMS falls from 0.7014% to 0.4621%, giving `0.00462077` in the corrected `TPCkaisquare` column.

### 5.3 Compare both choices without refitting

Once `yields.root` and all seven scan files for one mode are present, run the following two commands.

```bash
root -l -b -q 'runSystematics.C(false,"combine","../output",true)'
root -l -b -q 'runSystematics.C(false,"combine","../output",false)'
```

`ReadNominal` reads central values and errors from `yields.root`. `ReadSignal` checks the three signal references and RMS values. `ReadTracking` verifies the tags and binning. With the correction enabled, the combination recomputes it once from the original `yield` histograms and statistical errors. This allows older scan files and avoids double subtraction. With the correction disabled, it uses `relativeRMS` directly. `CombineErrors` treats the seven sources as uncorrelated. `WriteTable` writes `systematics/current_bins.csv` and `systematics/current_bins_uncorrected.csv`, respectively. For `matched`, set the first argument to `true`.

`combine` leaves the scan files unchanged. Its fourth argument selects the correction independently, even for scans run without `BarlowTest()`. Rerun a study with the test enabled to add the new histograms to its ROOT file. Rerunning it with `false` replaces the file and keeps only the original RMS histograms. Use separate output directories to retain both versions of a scan.

**What does [SystematicsQA.cpp](systematics/SystematicsQA.cpp) do?** The combination calls `WriteCurrentQA` only for `current` with the correction enabled. `WriteSignalQA` plots the signal extraction uncertainty band. `WriteTrackingQA` saves each variation's shift, statistical fluctuation and pull, the RMS values of each study, four PDFs and two percentage tables. See Section 6 for filenames. Combining with the correction disabled leaves those diagnostics unchanged.

**Units matter.** `yield`, `stat` and `br` are absolute values. All columns from `mass_window` through `total` are fractions. For 0–90% and 8–10 GeV/c, `total = 0.108187` means 10.82%. Multiply this number by `abs(yield)` for the absolute systematic uncertainty. Report the statistical and BR uncertainties separately.

## 6. Trace an output point back to its fit

Paths below are relative to the output root. Replace `<mode>` with `current` or `matched`.

| File | What to inspect |
|---|---|
| `yields/<mode>/yields.csv` | Select a row by `series`, `cent_low/high` and `pt_low/high`. Check `valid_fit` and `valid_yield`. Follow `raw_file` and `raw_histogram` to the raw counts |
| `yields/<mode>/signal/result.root` | Inspect `LS_RFactor/<series>/signalCounts` and `fits/bin_NN/`. Bin numbering starts at 01. Integrated points have an additional `pt_bins/bin_NN/` level |
| `yields/<mode>/efficiency.root` and `yields.root` | Read `generated`, `reconstructed` and `efficiency`. Centrality directories also contain 2D `ptGenerated`, `ptReconstructed` and `ptEfficiency`. The second file includes corrected counts, yields and covariance matrices |
| `yields/<mode>/pT/cent_0_90/d2NdydpT.pdf` | Inclusive spectrum. Find the individual fit plots under `signal/pT/cent_0_90/fits/`. The pT slices of a centrality point have canvases inside ROOT only |
| `systematics/<mode>/<study>.root` | Look under `mass_window`, `fit_range`, `residual_bkg` or `track_sys/<study>`. Each group contains `nominal` and `variation_NN` |
| Additional diagnostics in `systematics/current/` | `signalextraction.root` and `yield_with_systematics.pdf` show the signal uncertainty alone. `corrected_track_sys.root`, four cut PDFs, `corrected_pt.csv` and `corrected_centrality.csv` report tracking uncertainties in percent |
| `systematics/current_bins.csv` and `systematics/matched_bins.csv` | Final tables with all seven contributions. `axis=pT` gives the double differential yield. `axis=centrality` gives the pT integral |

**Open the first pT slice of the 80–90% bin.** Start ROOT from `src/` and enter the second block at its prompt. On a machine without a display, start with `root -l -b` and use the first three lines of the second block.

```bash
root -l ../my_analysis/yields/current/signal/result.root
```

```cpp
auto d = _file0->GetDirectory("LS_RFactor/centrality/pt_0_10/fits/bin_09/pt_bins/bin_01");
d->ls();
d->Get<TH1>("fitSummary")->Print("all");
d->Get<TCanvas>("fit_canvas")->Draw();
```

**Follow a PID variation.** In `systematics/current/PID.root` inspect `track_sys/PID/variation_01/CutTag` and `track_sys/PID/variation_01/pT/cent_0_10/yield`. The observed RMS is at `track_sys/PID/yield_systematics/pT/cent_0_10/relativeRMS`. The single wide pT bin in the centrality scan stores a **density**. Multiply its central value and statistical error by ΔpT to compare with the final dN/dy. The relative RMS stays the same.

## 7. Changing settings and troubleshooting

- **Change one cut.** Edit the tags near the top of [runSystematics.C](runSystematics.C) and confirm that both data and MC contain the new selections. With all other inputs and settings unchanged, run `make scan-current-PID` followed by `make combine-current`. Repeat for matched when applicable.
- **A saved fit is rejected.** `ReadFitWindows → ReadFitSeries → ReadFitPart / ReadPtCounts` checks paths, edges, windows and subfits. Run the complete mode when replacing an input file in place.
- **The combination fails.** Start with the file and object path after `failed`. Rerun the affected study if a file is missing or incomplete. For `Incompatible pT integration`, check `CentralityPtCorrection` and run `make current` to refresh the set. Updating a CSV alone leaves the ROOT inputs unchanged.
- **Unexpected output.** [RootIO.h](common/RootIO.h) centralizes reads and writes of required objects. The combination checks completion markers, binning, selection tags, nominal values and RMS values. The program stages scans and final tables before replacing the corresponding files. After an interrupted sequence, verify that all files belong to the same configuration.

## 8. Physics checks and scope

### 8.1 Why centrality points use separate pT corrections

The earlier method fitted one mass spectrum over the full interval and divided by the MC ratio `ΣNrec / ΣNgen`. If the efficiency varies with pT and the MC spectrum differs from the data, this ratio weights the efficiencies differently. A full-range fit can also differ from the sum of the individual fits. The current method corrects each slice before adding the results, as in Section 4.3.

In a centrality row, `SetEffectiveEfficiency` reports `efficiency = ΣSᵢ / C`. This quantity is correlated with `raw`. Recompute the result from the seven individual counts and efficiencies with their own uncertainties. In the 0–10% bin, dN/dy is 0.10253479 ± 0.00505098 for `current` and 0.10165447 ± 0.00504132 for `matched`, with statistical errors. Check each by multiplying the seven 0–10% differential points in that mode by their respective ΔpT and summing. The 0–90% inclusive fit has different binning and fit inputs, so exact equality with a weighted sum over centralities is not expected.

**Comparison with historical files on disk.** On 2026-12-28 each centrality bin in `../output/` contained one full-range fit canvas. Both the pre-refactoring snapshot and the new code use seven subfits. The table compares the historical files with the pT-dependent correction using `(new / historical − 1) × 100%`. The nominal yields of all 42 differential pT points across the two modes agree with the historical values.

| Mode | Historical 0–10% dN/dy | After pT-dependent correction | Range of changes across nine centrality points |
|---|---:|---:|---:|
| current | 0.09534013 | 0.10253479 | −3.86% to +7.55% |
| matched | 0.09438615 | 0.10165447 | −0.70% to +7.70% |

### 8.2 Checks before using the results

1. **TPC χ² selection.** In the existing inputs, `Electron_TPCchi2Max5` and the nominal selection have identical data in all six channels, cell by cell. Their reconstructed MC differs. Check upstream preselection and where the cut takes effect. This analysis retains the variation and its weight.
2. **Lowest pT in peripheral events.** In 80–90% centrality the first subfit has a fit probability of about 2.60 × 10⁻⁷ for current and 2.39 × 10⁻⁴ for matched. Inspect the fit and residuals even when `fit_status=0`, covariance status ≥ 2 and ndf > 0. Use `pt_0.15_10` in the Section 6 path for matched.
3. **Diagnostic uncertainties.** The S/B and S/√(S+2B) error bars omit some correlations between signal and background. The signal count uses the covariance treatment in Section 4.2. Check `rawCountAmplitudeAtBound` for a bounded template amplitude. The default fit does not fully populate `at_parameter_boundary`.
4. **Generated-particle definition.** The denominator counts generated dielectron pairs. Before interpreting it as a parent J/ψ spectrum, check the decay setup, radiation, collision association, duplicate reconstruction, pT and y migration, and whether BR enters exactly once. The weighted binomial error assumes a reconstructed subset of the generated sample. Check that assumption with paired MC when migration matters. Check the selection of the alternative TH3 denominator used for current tracking scans.
5. **Uncertainty coverage.** The statistical model omits the full MC template-shape uncertainty and the covariance of signal and event counts. Input spectra, ITS–TPC matching and correlations among sources need separate assessment. Numerical agreement verifies that the refactoring preserves the existing algorithm.

### 8.3 O2Physics and ALICE references

- In the local O2Physics checkout, [tableReader_withAssoc.h](../../Singularity_ubt_o2_sandbox_new/alice/O2Physics/PWGDQ/Tasks/tableReader_withAssoc.h) covers pairing and the split veto, and [HistogramsLibrary.cxx](../../Singularity_ubt_o2_sandbox_new/alice/O2Physics/PWGDQ/Core/HistogramsLibrary.cxx) defines histogram variables. [dqEfficiency_withAssoc.cxx](../../Singularity_ubt_o2_sandbox_new/alice/O2Physics/PWGDQ/Tasks/dqEfficiency_withAssoc.cxx), [MCSignalLibrary.cxx](../../Singularity_ubt_o2_sandbox_new/alice/O2Physics/PWGDQ/Core/MCSignalLibrary.cxx) and [VarManager.h](../../Singularity_ubt_o2_sandbox_new/alice/O2Physics/PWGDQ/Core/VarManager.h) explain `eeFromJpsi`, `CheckSignal` and `FillPairMC`. The local branch contains changes. The exact production configuration and revision for the ten input files remain unconfirmed.
- The six-dimensional data histograms have no rapidity axis. Changing `yield_rapidity_min/max` cannot reselect these data. Use an upstream sample with the corresponding selection. Check that the event histogram still follows the split veto when changing O2 versions.
- See the [ALICE normalization formula](https://arxiv.org/pdf/2303.13361#page=4), [signal extraction](https://arxiv.org/pdf/2303.13361#page=6), [efficiency and systematic uncertainties](https://arxiv.org/pdf/2303.13361#page=9) and [the role of the R factor](https://arxiv.org/pdf/1512.03738#page=2). This project defines its own mass windows, background method, rapidity range and systematic prescription.

## 9. Optional entry points

| File and functions | Purpose and limitations |
|---|---|
| [SignalExtraction.cpp](signal/SignalExtraction.cpp) with `PlotLikeSignMultiDimensionalCompare` and `PlotLikeSignRFactorResultsVsPt` | Call `PlotLikeSignRFactorResults` for a separate like-sign comparison |
| [SignalFit.cpp](signal/SignalFit.cpp) with `FitCrystalBallSpectrum` and `CalculateSignalExtractionResults` | Setting `use_raw_mc_template=false` selects a Crystal Ball fit. Recheck the effect of the display range on the fit boundary, the tail parameters and the window covariance |
| [LegacySignalExtraction.cpp](signal/LegacySignalExtraction.cpp) with `ProjectTo1DpTbin`, `ProjectTo1Dcentralitybin`, `PlotinvMassSE`, `ProcessMixedEvent`, `PlotinvMassTR` and `SaveResults` | Earlier same-event, mixed-event and track-rotation comparisons. Check the older input dimensions, sideband endpoints and common scale uncertainties. `FitComparisonMass` limits mixed-event fits to ten retries after the initial fit so a zero amplitude cannot cause an endless retry loop |
| `PlotCategoryScaledMixedEvent`, `PlotTRMultiDimensionalCompare` and `BuildCategoryScaledBackground` in the same file | Category-dependent scaling. Check scale correlations between mass bins. The six production channels lack rotated tracks, so enabling the TR option alone is insufficient |
| [FuncLib.h](signal/FuncLib.h) and [HistogramManager.cpp](signal/HistogramManager.cpp) | Model functions, legacy projections and graphics. The older `PerformProject2DTo1D` uses `FindBin` for the upper bound. Check inclusion at exact bin edges |

## 10. Regression record

### 10.1 Explicit study blocks and the Barlow switch

The updated code and the [previous snapshot](../backup/before_explicit_systematics_macro_20270102_184422/) ran `make -j5 run` in separate directories on identical inputs. The default enables the correction.

- Across both modes, the original 196,270 keys in 22 ROOT files had identical types and checked values, including 2,940 fits. All 2,298 values in six CSV files matched exactly. All 114 PNGs and 119 PDFs matched pixel by pixel, with PDFs rendered at 90 dpi.
- An independent calculation from nominal and varied yields and statistical uncertainties verified all 480 pulls and 120 corrected RMS values. All 232 variations with absolute pulls at or below 1 contributed. The corrected and uncorrected tables each passed checks for all 30 rows.
- Additional tests covered a zero pull denominator, the zero floor after subtraction, combining older files, disabling the test for PID and changing tags. Removing a PID variation required a new scan. A missing tag left the previous file intact.

### 10.2 Earlier C++ integration and pT-dependent correction

The [complete pre-refactoring source snapshot](../backup/before_cpp_integration_20261228_181307/src/) already includes the pT-dependent correction. Both versions ran `make -j5 run` on the same inputs in separate directories. The comparison normalized only output path prefixes, keeping input paths, uncertainties, binning and object names. Test products were kept outside the project.

| Check | Result |
|---|---|
| 22 ROOT files | 196,270 keys, including 2,940 fit results. All 4,616,043 checked numbers agreed exactly, including histogram cells, errors, axes, fit parameters, covariance entries and matrices. Canvases were checked by key and type |
| 6 CSV files | 108 rows and 2,298 numeric fields. Both nominal tables and both tracking percent tables agreed exactly. The two final tables differed in 62 last-digit values. The largest absolute difference was 2.78 × 10⁻¹⁷ and the largest relative difference was about 4.05 × 10⁻¹⁶. The relative and absolute tolerances were 10⁻¹² and 10⁻¹⁵ |
| Exported plots | Identical pixels for all 114 PNGs and for all 119 PDFs rendered at 90 dpi |
| Independent calculation | Verified 18 nominal centrality points across both modes, 2,079 subfits for 297 integrated current scan points, and all seven contributions and their totals for all 30 final rows using the yields and statistical errors of every variation |
| Partial runs and failures | The Section 1 macros reproduced the batch tables exactly. Fits could be reused in both modes. Combination worked without `yields.csv`. A missing scan, a missing integration marker and inconsistent edges each stopped the combination and preserved the old table |
| Older methods | Both `PROJECTION_TYPE` settings compiled and linked. A synthetic spectrum with zero amplitude and a high χ²/ndf terminated after 11 fits. An end-to-end comparison on real legacy samples requires the corresponding older inputs |

The last-digit differences come from reading nominal values directly from ROOT, the order of floating-point operations and rounding in the C++ and earlier Python implementations. The regression compares scientific values and rendered figures. Internal ROOT UUIDs, export paths and CSV number formatting may differ. Section 8.1 explains the earlier change from full-range to pT-dependent efficiency correction.
