// From src/ use root -l -b -q 'runYield.C(false,"yield")' after make.
#pragma cling load("./.build/SignalExtraction.so")

#include "common/constants.h"
#include "signal/SignalExtraction.h"
#include "efficiency/ComputeYields.h"
#include <TSystem.h>
#include <iostream>
#include <stdexcept>

// false = current, true = matched. Steps are "signal", "efficiency" and "yield".
void runYield(bool matched = false, TString step = "yield",
              TString outputDirectory = constants::output_directory)
{
  using namespace constants;
  try {
    if (step != "signal" && step != "efficiency" && step != "yield")
      throw std::invalid_argument("Choose yield, signal or efficiency");

    // 1. 选择分箱。只有单独计算效率时，才尝试复用 signal/result.root 中的拟合。
    const TString mode = matched ? "matched" : "current";
    yields::YieldOutput output(outputDirectory + "/yields/" + mode);
    auto spectra = SignalExtraction::FitBinning(matched);
    const bool reuseFits = step == "efficiency" && yields::ReadFitWindows(output.rawFile, spectra);

    {
      SignalExtraction jpsi(reuseFits ? TString("") : output.signalFile);

      // 2. 重建 MC 模板和效率分子。PairsBarrelSEPM_<cut>_eeFromJpsi/CutFlowReco_MassPtCent
      jpsi.SetInputMC(input_signal_mc_file);
      jpsi.SetMCInputPath(pair_output, signal_mc_list, signal_mc_histogram);

      // 3. 数据的六个通道共用 PairsBarrel<通道>_<cut>/MassPtMixCategories_2025。
      //    SEPM 是异号谱，SEPP/SEMM 是同号谱，MEPM/MEPP/MEMM 用于计算 R。
      TString pairHistogram;
      if (!reuseFits) {
        jpsi.setInputData(input_data_file);
        jpsi.SetPairInputPaths(SignalExtraction::PairInputPaths::ForCut(pair_cut));
        pairHistogram = jpsi.LikeSignHistogramName(); // 加载六张图，逐格修正同号背景。

        // 4. 投影并拟合质量谱。默认拟合见 SignalFit.cpp 的 RawMCFit::Fit()。
        jpsi.FitLikeSignSpectra(spectra, output.directory + "/signal");
      }

      // 5. 生成 MC 分母。MCTruthGenPairSel_eeFromJpsi/CutFlowGen_PtCent
      //    各 pT 子箱在相应计数窗内计算效率，先修正信号再求和。
      yields::Spectra results;
      if (step != "signal") {
        const SignalExtraction::HistogramInputPath generated{pair_output, generated_list,
                                                             generated_histogram};
        results = yields::CalculateEfficiency(jpsi, spectra, generated, output.rawFile);
        yields::WriteEfficiency(output.directory, results);
      }

      // 6. Event_AfterSplitVeto/CentFT0C 给出事件数，归一化后写产额和误差。
      if (step == "yield") {
        results.inputHistogram = pairHistogram;
        auto events = jpsi.ReadEventHistogram();
        yields::CalculateYields(results, *events);
        yields::WriteYields(output.directory, results, *events, output.target);
      }
    } // 先析构 jpsi 关闭 signal/result.root，再校验和发布文件。

    output.Publish(spectra, reuseFits);
    std::cout << "Saved " << step << " results in " << output.target << std::endl;
  } catch (const std::exception &error) {
    std::cerr << "runYield failed: " << error.what() << std::endl;
    gSystem->Exit(1);
  }
}
