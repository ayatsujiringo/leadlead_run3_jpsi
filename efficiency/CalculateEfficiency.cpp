#include "../signal/SignalExtraction.h"
#include "../common/HistogramUtils.h"
#include <TH3.h>
#include <THnBase.h>
#include <cmath>
#include <stdexcept>
#include <string>

SignalExtraction::EfficiencyResult SignalExtraction::CalculateEfficiency(
    double ptLow, double ptHigh, double centLow, double centHigh, double massLow, double massHigh,
    const HistogramInputPath &generatedPath, double rapidityLow, double rapidityHigh)
{
  TDirectory::TContext context;
  EfficiencyResult result;

  // Generated dielectron decays in the selected pT, rapidity and centrality range.
  auto *input = MCInputObject(generatedPath);
  if (auto *generated = dynamic_cast<THnBase *>(input); generated && generated->GetNdimensions() == 3) {
    // CutFlowGen_PtCent is ordered (pT, centrality, y).
    const auto pt = histogram::AlignedBins(*generated->GetAxis(0), ptLow, ptHigh);
    const auto cent = histogram::AlignedBins(*generated->GetAxis(1), centLow, centHigh);
    const auto y = histogram::AlignedBins(*generated->GetAxis(2), rapidityLow, rapidityHigh);
    double variance = 0.;
    for (int p = pt.first; p <= pt.second; ++p) {
      for (int c = cent.first; c <= cent.second; ++c) {
        for (int r = y.first; r <= y.second; ++r) {
          const int indices[] = {p, c, r};
          const auto bin = generated->GetBin(indices, false);
          if (bin < 0) continue;
          result.generated += generated->GetBinContent(bin);
          variance += generated->GetBinError2(bin);
        }
      }
    }
    result.generatedError = std::sqrt(variance);
  } else if (auto *generated = dynamic_cast<TH3 *>(input)) {
    // PtMC_YMC_CentFT0CMC is ordered (pT, y, centrality).
    const auto pt = histogram::AlignedBins(*generated->GetXaxis(), ptLow, ptHigh);
    const auto y = histogram::AlignedBins(*generated->GetYaxis(), rapidityLow, rapidityHigh);
    const auto cent = histogram::AlignedBins(*generated->GetZaxis(), centLow, centHigh);
    result.generated = generated->IntegralAndError(pt.first, pt.second, y.first, y.second,
                                                   cent.first, cent.second, result.generatedError);
  } else {
    throw std::runtime_error("Expected generated THn(pT,centrality,y) or TH3(pT,y,centrality): " +
                             std::string(generatedPath.FullName().Data()));
  }

  // Reconstructed truth-matched pairs within the actual counting window used for raw counts.
  const HistogramInputPath recoPath = ReconstructedMCInputPath();
  auto *reconstructed = dynamic_cast<THnBase *>(MCInputObject(recoPath));
  if (!reconstructed)
    throw std::runtime_error("Missing reconstructed MC histogram: " +
                             std::string(recoPath.FullName().Data()));
  auto mass = histogram::ProjectRecoMass(*reconstructed, ptLow, ptHigh, centLow, centHigh,
                                         "efficiency_mass", rapidityLow, rapidityHigh);
  const auto window = histogram::AlignedBins(*mass->GetXaxis(), massLow, massHigh);
  result.reconstructed = mass->IntegralAndError(window.first, window.second, result.reconstructedError);

  // Weighted binomial variance for the reconstructed subset of generated decays.
  if (result.generated > 0.) {
    const double efficiency = result.reconstructed / result.generated;
    const double variance = (1. - 2. * efficiency) * result.reconstructedError * result.reconstructedError
                          + efficiency * efficiency * result.generatedError * result.generatedError;
    result.efficiency = efficiency;
    result.efficiencyError = std::sqrt(std::abs(variance)) / result.generated;
  }
  return result;
}
