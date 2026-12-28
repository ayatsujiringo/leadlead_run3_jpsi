// From src/ use root -l -b -q 'runYield.C(false)' after make.
#pragma cling load("./.build/SignalExtraction.so")

#include "common/constants.h"
#include "efficiency/ComputeYields.h"
#include <TSystem.h>
#include <iostream>

// false = current, true = matched. Steps are "yield", "signal" and "efficiency".
void runYield(bool matched = false, TString step = "yield",
              TString outputDirectory = constants::output_directory)
{
  try {
    yields::Run(matched, step, outputDirectory);
  } catch (const std::exception &error) {
    std::cerr << "runYield failed: " << error.what() << std::endl;
    gSystem->Exit(1);
  }
}
