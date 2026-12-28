#include "../signal/SignalExtraction.h"
#include "../common/HistogramUtils.h"
#include <TH3.h>
#include <THnBase.h>
#include <cmath>
#include <stdexcept>
#include <string>

namespace
{
// CutFlowGen_PtCent stores (pT, centrality, y). Read only occupied bins for sparse inputs.
void CountGenerated(THnBase &generated, double ptLow, double ptHigh, double centLow, double centHigh,
                    double rapidityLow, double rapidityHigh, SignalExtraction::EfficiencyResult &result)
{
  const auto pt = histogram::AlignedBins(*generated.GetAxis(0), ptLow, ptHigh);
  const auto cent = histogram::AlignedBins(*generated.GetAxis(1), centLow, centHigh);
  const auto y = histogram::AlignedBins(*generated.GetAxis(2), rapidityLow, rapidityHigh);
  double variance = 0.;
  for (int p = pt.first; p <= pt.second; ++p) {
    for (int c = cent.first; c <= cent.second; ++c) {
      for (int r = y.first; r <= y.second; ++r) {
        const int indices[] = {p, c, r};
        const auto bin = generated.GetBin(indices, false);
        if (bin < 0) continue;
        result.generated += generated.GetBinContent(bin);
        variance += generated.GetBinError2(bin);
      }
    }
  }
  result.generatedError = std::sqrt(variance);
}

void SetEffectiveEfficiency(const SignalExtraction::FitResult &fit, SignalExtraction::CorrectedCounts &result)
{
  auto &total = result.mc;
  // Report e_eff = sum(S_i)/sum(S_i/e_i). It is correlated with the total raw count.
  // Differentiate this ratio with respect to each S_i and e_i for its diagnostic error.
  const double effective = fit.value[0] / result.value;
  total.efficiency = effective;
  for (size_t i = 0; i < fit.ptCounts.size(); ++i) {
    const auto &slice = fit.ptCounts[i];
    const auto &mc = result.ptEfficiencies[i];
    const double e = mc.efficiency;
    const double rawTerm = (1. - effective / e) * slice.error;
    const double mcTerm = effective * slice.raw * mc.efficiencyError / (e * e);
    total.efficiencyError = std::hypot(total.efficiencyError, std::hypot(rawTerm, mcTerm) / result.value);
  }
}
} // namespace

SignalExtraction::EfficiencyResult SignalExtraction::CalculateEfficiency(
    double ptLow, double ptHigh, double centLow, double centHigh, double massLow, double massHigh,
    const HistogramInputPath &generatedPath, double rapidityLow, double rapidityHigh)
{
  TDirectory::TContext context;
  EfficiencyResult result;

  // Generated dielectron decays in the selected pT, rapidity and centrality range.
  auto *input = MCInputObject(generatedPath);
  if (auto *generated = dynamic_cast<THnBase *>(input); generated && generated->GetNdimensions() == 3) {
    CountGenerated(*generated, ptLow, ptHigh, centLow, centHigh, rapidityLow, rapidityHigh, result);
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

SignalExtraction::CorrectedCounts SignalExtraction::CalculateCorrectedCounts(
    const FitResult &fit, double ptLow, double ptHigh, double centLow, double centHigh,
    const HistogramInputPath &generatedPath)
{
  CorrectedCounts result;
  auto correct = [&](const PtCount &slice) {
    const auto mc = CalculateEfficiency(slice.low, slice.high, centLow, centHigh,
                                        fit.low, fit.high, generatedPath);
    const double e = mc.efficiency;
    if (!(e > 0. && e <= 1.) || !std::isfinite(mc.efficiencyError))
      throw std::runtime_error(Form("Invalid efficiency at pT %g-%g, cent %g-%g",
                                    slice.low, slice.high, centLow, centHigh));
    // Propagate independent raw and MC statistics before the common event/BR normalization.
    result.value += slice.raw / e;
    result.error = std::hypot(result.error,
                              std::hypot(slice.error / e, slice.raw * mc.efficiencyError / (e * e)));
    return mc;
  };

  if (fit.ptCounts.empty()) {
    result.mc = correct({ptLow, ptHigh, fit.value[0], fit.error[0]});
    return result;
  }

  auto &total = result.mc;
  result.ptEfficiencies.reserve(fit.ptCounts.size());
  double next = ptLow;
  for (const auto &slice : fit.ptCounts) {
    if (slice.low != next || !(slice.high > next))
      throw std::runtime_error("Non-contiguous pT bins in efficiency correction");
    next = slice.high;
    const auto mc = correct(slice);
    result.ptEfficiencies.push_back(mc);
    total.generated += mc.generated;
    total.generatedError = std::hypot(total.generatedError, mc.generatedError);
    total.reconstructed += mc.reconstructed;
    total.reconstructedError = std::hypot(total.reconstructedError, mc.reconstructedError);
  }
  if (next != ptHigh || !(result.value > 0.) || !std::isfinite(result.value))
    throw std::runtime_error(Form("Incomplete or invalid pT integral at cent %g-%g", centLow, centHigh));

  SetEffectiveEfficiency(fit, result);
  return result;
}
