# Inclusive J/ψ → e⁺e⁻ in Run 3 Pb–Pb at 5.36 TeV

## ROOT macros

Run from `src/`. Build the library with GNU Make, a C++17 compiler and ROOT. The systematic combination also uses Python 3 and PyROOT. The macros were tested with ROOT 6.40.04.

```bash
make -j4
root -l -b -q 'runYield.C(false)'
root -l -b -q 'runSystematics.C(false)'
root -l -b -q 'runYield.C(true)'
root -l -b -q 'runSystematics.C(true)'
```

The first argument selects the binning. `false` runs `current` and `true` runs `matched`. Run the yield macro first for each mode. The systematics macro reads its saved nominal yields during the combination.

- [runYield.C](runYield.C) selects the six SE/ME channels and the reconstructed and generated MC histograms. It fits the signal, computes the total A × ε in the fitted counting window, reads the event count and normalizes the yields.
- [runSystematics.C](runSystematics.C) runs the three signal-extraction and four tracking/PID studies and combines the uncertainties. Each study shows its input files, nominal selection and variations.

## Inputs and binning

Edit [common/constants.h](common/constants.h) and run `make` again. The `TString` variables at the top give the input files, histogram names and output location. Relative paths start from `src/`. Both modes use `../Download/2025/LHC25/pass1/newbinnominal.root` and `newbinnominalmc.root`. The four independent cut studies use their own files in `../Download/sys/`. The output directory is `../output`.

[SignalExtraction::FitBinning](signal/SignalExtraction.cpp) reads two arrays. Each `centrality_ranges[icent]` selects one centrality interval. Each adjacent pair of values in `pt_edges[icent]` defines a pT bin in that interval.

| Array rows | Centrality | pT selection | Nominal bins per mode | Mode with total systematics |
|---|---|---|---:|---|
| 0 | 0–90% | Inclusive pT spectrum | 9 | `current` |
| 1–9 | Nine 10% intervals | One integrated pT bin in each interval | 9 | `current` |
| 10 | 0–10% | Differential pT spectrum | 7 | `matched` |
| 11 | 30–50% | Differential pT spectrum | 5 | `matched` |

The 0–10% interval appears twice. Row 1 gives one point in dN/dy versus centrality. Row 10 gives seven pT bins. To change a differential spectrum, edit its centrality pair and the corresponding row of pT edges together. Use edges available in both data and MC. Rows with a single pT bin form the centrality spectrum and must be contiguous with the same pT coverage.

`current` uses the listed edges. In `matched`, `matched_pt_min` replaces a zero first edge with 0.15 GeV/c. The nominal efficiency and the three signal-extraction scans use `CutFlowGen_PtCent` in both modes. For the four independent cut samples the generated histogram is `PtMC_YMC_CentFT0CMC` in `current` and `CutFlowGen_PtCent` in `matched`. The optional rotation methods have their own legacy binning at the end of the header.

## Individual steps

| ROOT call | Action |
|---|---|
| `runYield.C(false, "signal")` | Fit and save the signal only |
| `runYield.C(false, "efficiency")` | Calculate A × ε using saved counting windows, refitting if needed |
| `runSystematics.C(false, "masswindow")` | Run only the mass-window study |
| `runSystematics.C(false, "combine")` | Combine the saved studies and nominal yields |

The other study names are `fitrange`, `residualbkg`, `DCA`, `TPCkaisquare`, `TPCncls` and `PID`. Use `true` for matched bins.

For a parallel run, `make -j4 run` rebuilds and runs both configurations. Use `make -j4 current` or `make -j4 matched` for one mode. `make -j2 yields` and `make -j2 systematics` run the two stages separately. After changing the binning or inputs, rerun both stages. Change `output_directory` to keep a previous production separate.

## Outputs

| Path relative to the output directory | Contents |
|---|---|
| `yields/<mode>/signal/result.root` | Raw signal counts, fitted windows, fit status, mass distributions and covariance matrices under `LS_RFactor/` |
| `yields/<mode>/signal/{pT,centrality}/` | Per-bin fits and summary plots |
| `yields/<mode>/efficiency.root` | Generated and reconstructed counts, total A × ε, bin limits and MC provenance |
| `yields/<mode>/yields.root` and `yields.csv` in the same folder | Per-bin raw and corrected counts, event normalization, yields and errors. ROOT also includes event and branching-ratio covariance matrices |
| `systematics/<mode>/<study>.root` | Nominal and varied fits and yields, absolute and relative RMS |
| `systematics/current/signalextraction.root` and `corrected_track_sys.root` | Combined signal uncertainties and statistically corrected tracking uncertainties for the current projections |
| `systematics/current_bins.csv` and `systematics/matched_bins.csv` | The final 18 and 12 bins with central values, statistical errors, BR errors and seven systematic contributions |

In the final tables, `yield`, `stat` and `br` have the units of the spectrum. The columns from `mass_window` through `total` are **relative fractions**. Multiply `yield` by `total` to obtain the absolute systematic uncertainty. The BR uncertainty is reported separately. The two intermediate `corrected_*.csv` files in `systematics/current/` use percent.

## Analysis definitions

- [Signal extraction](signal/SignalExtraction.cpp) evaluates R = ME(+-) / [ME(++) + ME(--)] in each mixing cell. An empty denominator retains R = 1. The background is R × [SE(++) + SE(--)] summed over the selected cells. The nominal fit uses a fixed reconstructed MC template and a quadratic residual background in 2.02–3.78 GeV/c². The count in 2.66–3.22 GeV/c² is corrected for the fitted residual. Its variance includes the covariance between the window count and the residual estimate. Track rotation is disabled for these inputs.
- [Total efficiency](efficiency/CalculateEfficiency.cpp) divides the truth-matched pairs in the actual fitted counting window by generated dielectron decays. The numerator uses `CutFlowReco_MassPtCent`. The nominal MC has explicit rapidity axes and applies |y| < 0.8 at both generation and reconstruction. Statistical errors use the weighted binomial formula.
- [Yield normalization](efficiency/ComputeYields.cpp) uses `Event_AfterSplitVeto/CentFT0C` from the corresponding data file. The corrected count is divided by the selected event count, Δy = 1.6 and BR = 0.05971. The pT density also divides by the pT bin width. The absolute BR uncertainty is 0.00032.
- [Systematic scans](systematics/SystematicUncertainty.cpp) calculate the RMS of deviations from each study's nominal yield. For the four tracking and PID sources the statistical variance estimate uses |σ²ᵥ − σ²₀|. The corrected RMS is the square root of the nonnegative excess variance. All variations contribute. [The combination](systematics/combine.py) adds the three signal-extraction sources and four tracking/PID sources in quadrature after checking the bin edges and nominal yields.
