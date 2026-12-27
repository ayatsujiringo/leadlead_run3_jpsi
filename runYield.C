// From src/ use root -l -b -q 'runYield.C(false)' after make.
#pragma cling load("./.build/SignalExtraction.so")

#include "common/constants.h"
#include "signal/SignalExtraction.h"
#include "efficiency/ComputeYields.cpp"

TString ReadPairHistograms(SignalExtraction &Jpsi)
{
  using namespace constants;
  Jpsi.setInputData(input_data_file);
  Jpsi.SetPairInputPaths({
      {pair_output, "PairsBarrelSEPM_" + pair_cut, mix_categories_histogram_name},
      {pair_output, "PairsBarrelSEPP_" + pair_cut, mix_categories_histogram_name},
      {pair_output, "PairsBarrelSEMM_" + pair_cut, mix_categories_histogram_name},
      {pair_output, "PairsBarrelMEPM_" + pair_cut, mix_categories_histogram_name},
      {pair_output, "PairsBarrelMEPP_" + pair_cut, mix_categories_histogram_name},
      {pair_output, "PairsBarrelMEMM_" + pair_cut, mix_categories_histogram_name}});
  return Jpsi.LikeSignHistogramName(); // Load all six channels and prepare the R-corrected background.
}

SignalExtraction::HistogramInputPath ReadMCHistograms(SignalExtraction &Jpsi)
{
  using namespace constants;
  Jpsi.SetInputMC(input_signal_mc_file);
  Jpsi.SetMCInputPath(pair_output, signal_mc_list, signal_mc_histogram);
  return {pair_output, generated_list, generated_histogram};
}

// false = current, true = matched. Steps are "yield", "signal" and "efficiency".
void runYield(bool matched = false, TString step = "yield")
{
  using namespace yields;
  try {
    if (step != "yield" && step != "signal" && step != "efficiency")
      throw std::invalid_argument("Choose yield, signal or efficiency");

    const TString mode = matched ? "matched" : "current";
    YieldOutput output(constants::output_directory + "/yields/" + mode);
    auto spectra = SignalExtraction::FitBinning(matched);
    const bool reuseFits = step == "efficiency" && ReadFitWindows(output.rawFile, spectra);

    {
      SignalExtraction Jpsi(reuseFits ? TString("") : output.signalFile);
      const auto generated = ReadMCHistograms(Jpsi);
      TString pairHistogram;

      // 1. Read the six pair histograms, apply R and fit the signal.
      if (!reuseFits) {
        pairHistogram = ReadPairHistograms(Jpsi);
        Jpsi.FitLikeSignSpectra(spectra, output.directory + "/signal");
      }

      // 2. Use the counting window of each fit for the total A x efficiency.
      if (step != "signal") {
        auto results = CalculateEfficiency(Jpsi, spectra, generated, output.rawFile);
        WriteEfficiency(output.directory, results);

        // 3. Normalize by the event count, rapidity interval, BR and pT bin width.
        if (step == "yield") {
          results.inputHistogram = pairHistogram;
          auto events = Jpsi.ReadEventHistogram();
          CalculateYields(results, *events);
          WriteYields(output.directory, results, *events, output.target);
        }
      }
    }
    output.Publish(spectra, reuseFits);
    std::cout << "Saved " << step << " results in " << output.target << std::endl;
  } catch (const std::exception &error) {
    std::cerr << "runYield failed: " << error.what() << std::endl;
    gSystem->Exit(1);
  }
}
