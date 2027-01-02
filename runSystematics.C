// From src/ after make: root -l -b -q 'runSystematics.C(false,"DCA")'
#pragma cling load("./.build/SignalExtraction.so")

#include "common/constants.h"
#include "systematics/Combination.h"
#include "systematics/SystematicUncertainty.h"
#include <TSystem.h>
#include <TUUID.h>
#include <filesystem>
#include <iostream>
#include <stdexcept>

// false = current, true = matched. Select one study, "all" or "combine".
void runSystematics(bool matched = false, TString study = "all",
                    TString outputDirectory = constants::output_directory, bool applyBarlow = true)
{
  using namespace constants;
  using systematics::TrackStudy;
  namespace fs = std::filesystem;

  const char *mode = matched ? "matched" : "current";
  const fs::path output(outputDirectory.Data());
  const auto dir = output / "systematics" / mode;
  const auto temp = dir / (std::string(".scan-") + TUUID().AsString() + ".root");
  const bool all = study == "all";

  // 每组依次写名称、nominal、variation。pair_cut 默认是 ElectronTrackSelection_Final。
  const TrackStudy dca{
      "DCA", "Electron_DCAxy03_DCAz03",
      {"Electron_DCAxy02_DCAz03", "Electron_DCAxy04_DCAz03",
       "Electron_DCAxy03_DCAz02", "Electron_DCAxy03_DCAz04"}};
  const TrackStudy tpcChi2{
      "TPCkaisquare", pair_cut,
      {"Electron_TPCchi2Max3", "Electron_TPCchi2Max5"}};
  const TrackStudy tpcNcls{
      "TPCncls", pair_cut,
      {"Electron_TPCncls70", "Electron_TPCncls80", "Electron_TPCncls100", "Electron_TPCncls110"}};
  const TrackStudy pid{
      "PID", pair_cut,
      {"Electron_PID_ElMinNeg2p5", "Electron_PID_ElMinNeg1p5", "Electron_PID_PiMin3p5_2p5",
       "Electron_PID_PiMin4p5_3p5", "Electron_PID_PrMin3p0", "Electron_PID_PrMin4p0"}};

  try {
    if (!all && study != "combine" && study != "masswindow" && study != "fitrange" &&
        study != "residualbkg" && study != dca.name && study != tpcChi2.name &&
        study != tpcNcls.name && study != pid.name)
      throw std::invalid_argument(
          "Choose all, combine, masswindow, fitrange, residualbkg, DCA, TPCkaisquare, TPCncls or PID");

    // 与 runYield.C 共用 constants.h 分箱，true 让中心度扫描逐区间保存 pT 积分结果。
    const auto bins = SignalExtraction::FitBinning(matched, true);
    if (study != "combine") fs::create_directories(dir);

    // loadfile 读取 Event_AfterSplitVeto/CentFT0C 和 MCTruthGenPairSel_eeFromJpsi 下的生成谱。
    // LoadNominal / LoadVariations 按 tag 读取数据六通道 SEPM/SEPP/SEMM/MEPM/MEPP/MEMM
    // PairsBarrel<通道>_<tag>/MassPtMixCategories_2025 和重建 MC
    // PairsBarrelSEPM_<tag>_eeFromJpsi/CutFlowReco_MassPtCent。
    // 前三组共用 nominal 直方图，只改 constants.h 中的信号提取参数。

    // 1. 计数质量窗 mass_window_min_sys / mass_window_max_sys。
    if (all || study == "masswindow") {
      mass_window window(temp.c_str(), generated_histogram, bins);
      window.loadfile(input_data_file, input_signal_mc_file);
      window.LoadNominal(pair_cut, signal_mc_list);
      window.CalculateMasswindowUncertainty();
      window.SaveScan(dir / "masswindow.root");
    }

    // 2. 拟合范围 fit_range_min_sys / fit_range_max_sys。
    if (all || study == "fitrange") {
      fit_range range(temp.c_str(), generated_histogram, bins);
      range.loadfile(input_data_file, input_signal_mc_file);
      range.LoadNominal(pair_cut, signal_mc_list);
      range.CalculateFitrangeUncertainty();
      range.SaveScan(dir / "fitrange.root");
    }

    // 3. 残余背景模型 fit_residual_poly_sys。
    if (all || study == "residualbkg") {
      residual_bkg background(temp.c_str(), generated_histogram, bins);
      background.loadfile(input_data_file, input_signal_mc_file);
      background.LoadNominal(pair_cut, signal_mc_list);
      background.CalculateResidualbkgUncertainty();
      background.SaveScan(dir / "residualbkg.root");
    }

    // 后四组按各自的 nominal 和 variation 重新计算产额。Barlow 只扣整组统计方差，不筛选。
    const auto &trackGen = matched ? generated_histogram : track_generated_histogram;

    // 4. DCAxy 和 DCAz。
    if (all || study == dca.name) {
      track_sys scan(temp.c_str(), trackGen, bins);
      scan.loadfile(input_dca, input_dca_mc);
      scan.LoadNominal(dca.nominal);
      scan.LoadVariations(dca.variations);
      scan.CalculateTrackUncertainty(dca.name);
      if (applyBarlow) scan.BarlowTest();
      scan.SaveScan(dir / "DCA.root");
    }

    // 5. TPC 每簇 χ² 上限。
    if (all || study == tpcChi2.name) {
      track_sys scan(temp.c_str(), trackGen, bins);
      scan.loadfile(input_tpc_chi2, input_tpc_chi2_mc);
      scan.LoadNominal(tpcChi2.nominal);
      scan.LoadVariations(tpcChi2.variations);
      scan.CalculateTrackUncertainty(tpcChi2.name);
      if (applyBarlow) scan.BarlowTest();
      scan.SaveScan(dir / "TPCkaisquare.root");
    }

    // 6. TPC 簇数。
    if (all || study == tpcNcls.name) {
      track_sys scan(temp.c_str(), trackGen, bins);
      scan.loadfile(input_tpc_ncls, input_tpc_ncls_mc);
      scan.LoadNominal(tpcNcls.nominal);
      scan.LoadVariations(tpcNcls.variations);
      scan.CalculateTrackUncertainty(tpcNcls.name);
      if (applyBarlow) scan.BarlowTest();
      scan.SaveScan(dir / "TPCncls.root");
    }

    // 7. 电子 PID。
    if (all || study == pid.name) {
      track_sys scan(temp.c_str(), trackGen, bins);
      scan.loadfile(input_pid, input_pid_mc);
      scan.LoadNominal(pid.nominal);
      scan.LoadVariations(pid.variations);
      scan.CalculateTrackUncertainty(pid.name);
      if (applyBarlow) scan.BarlowTest();
      scan.SaveScan(dir / "PID.root");
    }

    // 8. 从 yields.root 和七份扫描文件合并。"combine" 可单独执行，不重新拟合。
    if (all || study == "combine")
      systematics::CombineSystematics(matched, output, {dca, tpcChi2, tpcNcls, pid}, applyBarlow);
  } catch (const std::exception &error) {
    std::error_code ignored;
    fs::remove(temp, ignored);
    std::cerr << "Systematics " << mode << "/" << study << " failed: " << error.what() << std::endl;
    gSystem->Exit(1);
  }
}
