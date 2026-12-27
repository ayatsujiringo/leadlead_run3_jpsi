// From src: root -l -b -q 'runSystematics.C(false, "all")'
#pragma cling load("./.build/SignalExtraction.so")

#include "systematics/SystematicUncertainty.h"
#include "systematics/combineSignalExtraction.C"
#include "systematics/trackRms.C"

#include <TSystem.h>
#include <TUUID.h>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {
void CheckScan(const TString &fileName, const TString &group,
               const std::vector<SignalExtraction::FitSpectrum> &spectra)
{
  TFile saved(fileName, "READ");
  auto *complete = saved.Get<TParameter<int>>(group + "/ScanComplete");
  if (!complete || complete->GetVal() != 1)
    throw std::runtime_error("Incomplete scan " + std::string(group.Data()));
  for (const auto &spectrum : spectra) {
    const TString key = group + "/yield_systematics/" + spectrum.path + "/relativeRMS";
    auto *h = saved.Get<TH1D>(key);
    if (!h || h->GetNbinsX() + 1 != static_cast<int>(spectrum.edges.size()))
      throw std::runtime_error("Missing or incomplete RMS spectrum " + std::string(key.Data()));
    for (int bin = 1; bin <= h->GetNbinsX(); ++bin)
      if (!std::isfinite(h->GetBinContent(bin)))
        throw std::runtime_error("Invalid RMS in " + std::string(key.Data()) + " bin " + std::to_string(bin));
  }
}
} // namespace

void runSystematics(bool matched = false, TString study = "all")
{
  namespace fs = std::filesystem;
  const TString mode = matched ? "matched" : "current";
  const TString directory = constants::output_directory + "/systematics/" + mode;
  TString temporary;
  try {
    const auto spectra = SignalExtraction::FitBinning(matched, true); // systematic projections
    const TString trackGen = matched ? constants::generated_histogram : constants::track_generated_histogram;
    const TString nominalTag = constants::pair_cut;
    bool ranStudy = false;

    for (const TString name : {"masswindow", "fitrange", "residualbkg", "DCA", "TPCkaisquare", "TPCncls", "PID"}) {
      if (study != "all" && study != name) continue;
      fs::create_directories(directory.Data());
      temporary = directory + "/." + name + "." + TUUID().AsString() + ".tmp.root";
      TString group = "track_sys/" + name;

      // Each object closes its ROOT file before the checks below.
      if (name == "masswindow") {
        group = "mass_window";
        mass_window window(temporary, constants::generated_histogram, spectra);
        window.loadfile(constants::input_data_file, constants::input_signal_mc_file);
        window.CalculateMasswindowUncertainty();
      } else if (name == "fitrange") {
        group = "fit_range";
        fit_range range(temporary, constants::generated_histogram, spectra);
        range.loadfile(constants::input_data_file, constants::input_signal_mc_file);
        range.CalculateFitrangeUncertainty();
      } else if (name == "residualbkg") {
        group = "residual_bkg";
        residual_bkg background(temporary, constants::generated_histogram, spectra);
        background.loadfile(constants::input_data_file, constants::input_signal_mc_file);
        background.CalculateResidualbkgUncertainty();
      } else if (name == "DCA") {
        track_sys dca(temporary, trackGen, spectra);
        dca.loadfile(constants::input_dca, constants::input_dca_mc);
        dca.CalculateTrackUncertainty(name, "Electron_DCAxy03_DCAz03",
            {"Electron_DCAxy02_DCAz03", "Electron_DCAxy04_DCAz03",
             "Electron_DCAxy03_DCAz02", "Electron_DCAxy03_DCAz04"});
      } else if (name == "TPCkaisquare") {
        track_sys chi2(temporary, trackGen, spectra);
        chi2.loadfile(constants::input_tpc_chi2, constants::input_tpc_chi2_mc);
        chi2.CalculateTrackUncertainty(name, nominalTag, {"Electron_TPCchi2Max3", "Electron_TPCchi2Max5"});
      } else if (name == "TPCncls") {
        track_sys ncls(temporary, trackGen, spectra);
        ncls.loadfile(constants::input_tpc_ncls, constants::input_tpc_ncls_mc);
        ncls.CalculateTrackUncertainty(name, nominalTag,
            {"Electron_TPCncls70", "Electron_TPCncls80", "Electron_TPCncls100", "Electron_TPCncls110"});
      } else if (name == "PID") {
        track_sys pid(temporary, trackGen, spectra);
        pid.loadfile(constants::input_pid, constants::input_pid_mc);
        pid.CalculateTrackUncertainty(name, nominalTag,
            {"Electron_PID_ElMinNeg2p5", "Electron_PID_ElMinNeg1p5", "Electron_PID_PiMin3p5_2p5",
             "Electron_PID_PiMin4p5_3p5", "Electron_PID_PrMin3p0", "Electron_PID_PrMin4p0"});
      }

      CheckScan(temporary, group, spectra);
      const TString output = directory + "/" + name + ".root";
      fs::rename(temporary.Data(), output.Data());
      temporary.Clear();
      std::cout << "Saved " << output << std::endl;
      ranStudy = true;
    }

    if (study == "all" || study == "combine") {
      if (!matched) {
        combineSignalExtraction(directory.Data());
        trackRms(directory.Data());
      }
      // Combine with the saved nominal yields for this mode.
      TString output = constants::output_directory;
      output.ReplaceAll("'", "'\\''");
      const TString command = "python3 systematics/combine.py --only " + mode + " --output-dir '" + output + "'";
      if (gSystem->Exec(command) != 0) throw std::runtime_error("Failed to combine systematic uncertainties");
    } else if (!ranStudy) {
      throw std::invalid_argument("Choose all, combine, masswindow, fitrange, residualbkg, DCA, TPCkaisquare, TPCncls or PID");
    }
  } catch (const std::exception &error) {
    std::error_code ignored;
    if (!temporary.IsNull()) fs::remove(temporary.Data(), ignored);
    std::cerr << "Systematics " << mode << "/" << study << " failed: " << error.what() << std::endl;
    gSystem->Exit(1);
  }
}
