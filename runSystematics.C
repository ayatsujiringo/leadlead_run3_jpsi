// From src: root -l -b -q 'runSystematics.C(false, "all")'
#pragma cling load("./.build/SignalExtraction.so")

#include "systematics/Combination.h"
#include "systematics/SystematicUncertainty.h"
#include <TSystem.h>
#include <TUUID.h>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace
{
using namespace systematics;
namespace fs = std::filesystem;

void RunSignalStudy(const TString &name, const char *path, const Binning &bins)
{
  using namespace constants;
  if (name == "masswindow") {
    mass_window window(path, generated_histogram, bins);
    window.loadfile(input_data_file, input_signal_mc_file);
    window.CalculateMasswindowUncertainty();
  } else if (name == "fitrange") {
    fit_range range(path, generated_histogram, bins);
    range.loadfile(input_data_file, input_signal_mc_file);
    range.CalculateFitrangeUncertainty();
  } else {
    residual_bkg background(path, generated_histogram, bins);
    background.loadfile(input_data_file, input_signal_mc_file);
    background.CalculateResidualbkgUncertainty();
  }
}

void RunTrackStudy(const TrackStudy &cut, const char *path, const Binning &bins, bool matched)
{
  const auto &gen = matched ? constants::generated_histogram : constants::track_generated_histogram;
  track_sys scan(path, gen, bins);
  scan.loadfile(cut.data, cut.mc);
  scan.CalculateTrackUncertainty(cut.name, cut.nominal, cut.variations);
}

// Run a study in a separate file. The study closes it before validation.
void RunScans(bool matched, const TString &study, const fs::path &dir)
{
  const auto bins = SignalExtraction::FitBinning(matched, true);
  fs::create_directories(dir);
  const auto temp = dir / (std::string(".scan-") + TUUID().AsString() + ".root");
  auto publish = [&](const TString &name, const TString &group) {
    CheckScan(temp, group, bins);
    const auto target = dir / (std::string(name.Data()) + ".root");
    fs::rename(temp, target);
    std::cout << "Saved " << target << std::endl;
  };

  try {
    for (const auto &signal : signalStudies) {
      if (study != "all" && study != signal.name)
        continue;
      RunSignalStudy(signal.name, temp.c_str(), bins);
      publish(signal.name, signal.group);
      if (study != "all")
        return;
    }
    for (const auto &cut : TrackStudies()) {
      if (study != "all" && study != cut.name)
        continue;
      RunTrackStudy(cut, temp.c_str(), bins, matched);
      publish(cut.name, "track_sys/" + cut.name);
      if (study != "all")
        return;
    }
    if (study != "all")
      throw std::invalid_argument(
          "Choose all, combine, masswindow, fitrange, residualbkg, DCA, TPCkaisquare, TPCncls or PID");
  } catch (...) {
    std::error_code ignored;
    fs::remove(temp, ignored);
    throw;
  }
}
} // namespace

void runSystematics(bool matched = false, TString study = "all",
                    TString outputDirectory = constants::output_directory)
{
  const char *mode = matched ? "matched" : "current";
  const std::filesystem::path output(outputDirectory.Data());
  try {
    if (study != "combine")
      RunScans(matched, study, output / "systematics" / mode);
    if (study == "all" || study == "combine")
      systematics::CombineSystematics(matched, output);
  } catch (const std::exception &error) {
    std::cerr << "Systematics " << mode << "/" << study << " failed: " << error.what() << std::endl;
    gSystem->Exit(1);
  }
}
