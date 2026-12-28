#ifndef HISTOGRAM_UTILS_H
#define HISTOGRAM_UTILS_H

#include <TH1D.h>
#include <TH1F.h>
#include <THnBase.h>
#include <TAxis.h>
#include <TString.h>
#include <cmath>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace histogram
{

// Copy a ROOT mass projection including flow bins and stored errors.
inline TH1F *CopyBins(const TH1D &source, const TString &name)
{
  const auto &axis = *source.GetXaxis();
  const auto *edges = axis.GetXbins();
  auto *result = edges->GetSize()
                     ? new TH1F(name, source.GetTitle(), axis.GetNbins(), edges->GetArray())
                     : new TH1F(name, source.GetTitle(), axis.GetNbins(), axis.GetXmin(), axis.GetXmax());
  result->SetDirectory(nullptr);
  result->Sumw2();
  for (int bin = 0; bin <= axis.GetNbins() + 1; ++bin) {
    result->SetBinContent(bin, source.GetBinContent(bin));
    result->SetBinError(bin, source.GetBinError(bin));
  }
  return result;
}

// ROOT projections return TH1D, even when the source stores floats.
inline TH1F *TakeProjection(TH1D *projection)
{
  std::unique_ptr<TH1D> source(projection);
  source->SetDirectory(nullptr);
  auto *result = CopyBins(*source, source->GetName());
  result->GetXaxis()->SetTitle(source->GetXaxis()->GetTitle());
  result->GetYaxis()->SetTitle(source->GetYaxis()->GetTitle());
  double stats[TH1::kNstat] = {};
  source->GetStats(stats);
  result->PutStats(stats);
  result->SetEntries(source->GetEntries());
  return result;
}

inline bool SameBinning(const THnBase &reference, const THnBase &other)
{
  if (reference.GetNdimensions() != other.GetNdimensions())
    return false;
  for (int axis = 0; axis < reference.GetNdimensions(); ++axis) {
    const auto *left = reference.GetAxis(axis);
    const auto *right = other.GetAxis(axis);
    if (left->GetNbins() != right->GetNbins())
      return false;
    for (int bin = 1; bin <= left->GetNbins() + 1; ++bin) {
      if (left->GetBinLowEdge(bin) != right->GetBinLowEdge(bin))
        return false;
    }
  }
  return true;
}

// Select complete input bins; used by both signal extraction and efficiency correction.
inline std::pair<int, int> AlignedBins(TAxis &axis, double low, double high)
{
  const int first = axis.FindFixBin(low + 1.e-7), last = axis.FindFixBin(high - 1.e-7);
  if (first < 1 || last > axis.GetNbins() || first > last ||
      std::abs(axis.GetBinLowEdge(first) - low) > 1.e-6 ||
      std::abs(axis.GetBinUpEdge(last) - high) > 1.e-6)
    throw std::runtime_error("Raw-MC fit selection exceeds input coverage or splits an input bin");
  return {first, last};
}

// Axes are mass, pT, centrality, then optional mixing categories.
// Restore every input-axis range; the returned mass histogram is detached.
inline std::unique_ptr<TH1F> ProjectMass(THnBase &source, double ptLow, double ptHigh,
                                      double centLow, double centHigh, const TString &name,
                                      std::optional<std::pair<int, int>> fourthAxisBins = std::nullopt)
{
  const auto pt = AlignedBins(*source.GetAxis(1), ptLow, ptHigh);
  const auto cent = AlignedBins(*source.GetAxis(2), centLow, centHigh);
  struct SavedRange {
    int first, last;
    bool active;
  };
  std::vector<SavedRange> saved;
  for (int i = 0; i < source.GetNdimensions(); ++i) {
    auto *a = source.GetAxis(i);
    saved.push_back({a->GetFirst(), a->GetLast(), a->TestBit(TAxis::kAxisRange)});
    a->SetRange(i >= 3 ? 0 : 1, a->GetNbins() + (i >= 3 ? 1 : 0));
  }
  source.GetAxis(1)->SetRange(pt.first, pt.second);
  source.GetAxis(2)->SetRange(cent.first, cent.second);
  if (fourthAxisBins)
    source.GetAxis(3)->SetRange(fourthAxisBins->first, fourthAxisBins->second);
  auto result = std::unique_ptr<TH1F>(TakeProjection(source.Projection(0, "E")));
  result->SetName(name);
  for (int i = 0; i < source.GetNdimensions(); ++i) {
    if (!saved[i].active)
      source.GetAxis(i)->SetRange(0, 0);
    else if (saved[i].first == 0 && saved[i].last == 0)
      source.GetAxis(i)->SetRange(-1, 0);
    else
      source.GetAxis(i)->SetRange(saved[i].first, saved[i].last);
  }
  return result;
}

// Truth-matched MC stores (mass, pT, centrality), with reconstructed y in newer files.
inline std::unique_ptr<TH1F> ProjectRecoMass(THnBase &source, double ptLow, double ptHigh,
                                             double centLow, double centHigh, const TString &name,
                                             double rapidityLow, double rapidityHigh)
{
  if (source.GetNdimensions() == 3)
    return ProjectMass(source, ptLow, ptHigh, centLow, centHigh, name);
  if (source.GetNdimensions() != 4)
    throw std::runtime_error("Signal MC requires (mass,pT,centrality) with optional rapidity");
  const auto y = AlignedBins(*source.GetAxis(3), rapidityLow, rapidityHigh);
  return ProjectMass(source, ptLow, ptHigh, centLow, centHigh, name, y);
}

inline void RebinMass(TH1 &h, double massBinWidth = 0.04)
{
  if (!std::isfinite(massBinWidth) || massBinWidth <= 0.)
    throw std::invalid_argument("Mass-bin width must be positive and finite");
  const double ratio = massBinWidth / h.GetBinWidth(1);
  const int factor = std::lround(ratio);
  if (factor < 1 || std::abs(ratio - factor) > 1.e-6 || h.GetNbinsX() % factor)
    throw std::runtime_error("Data cannot be rebinned exactly to the requested mass-bin width");
  for (int b = 1; b <= h.GetNbinsX(); ++b)
    if (std::abs(h.GetBinWidth(b) - h.GetBinWidth(1)) > 1.e-8)
      throw std::runtime_error("Nonuniform data mass bins");
  h.Rebin(factor);
}

} // namespace histogram

#endif // HISTOGRAM_UTILS_H
