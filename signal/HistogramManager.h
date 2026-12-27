/*
 *
 * Main contributors:
 * - Xiaozhi Bai (xiaozhi.bai@cern.ch)
 * Thu Sep 11 08:24:21 CEST 2025
 * Date: Thu Sep 11 08:24:21 CEST 2025
 */

#ifndef SIGNAL_HISTOGRAM_MANAGER_H
#define SIGNAL_HISTOGRAM_MANAGER_H

#include <string>
#include <vector>
#include <stdexcept>
#include <iostream>
#include <map>
#include <memory>

#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "THn.h"
#include "TString.h"
#include "TFile.h"
#include "THashList.h"
#include "TObjString.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "../common/constants.h"
#include <THnBase.h>

class SignalHistogramManager
{

public:
  // Constructor
  SignalHistogramManager(const TString &fileName);

  // Destructor
  virtual ~SignalHistogramManager();

  // File input setters
  virtual void setInputData(const TString &fileName);
  void SetPtRanges(const float pTMin, const float pTMax);
  void SetCentralityRanges(const float centMin, const float centMax);

  void Project2DTo1D(const TString &fileName);

  void SetHistogram(TH1F *mh1, Int_t kMarkerStyle = 20, int kMarkerColor = 1,
                    Double_t kMarkerSize = 1.0, int kLineStyle = 1, int kLineColor = 1,
                    int kLineWith = 1, Double_t XNdivisions = 505, Double_t YNdivisions = 505,
                    TString kXTitle = "X", TString kYTitle = "Y", TString kTitle = " ");
  void DrawLatex(const TString &text, Double_t x, Double_t y, Int_t textFont, Double_t textSize,
                 Int_t colorIndex);
  void SetLegend(TLegend *legend, Double_t kTextFont = 22, Double_t kTextSize = 0.03,
                 Double_t kBorderSize = 0, Double_t kFillStyle = 0, Double_t kMargin = 0.18);
  void SetLine(TLine *line, Double_t kLineColor = 2, Double_t kLineStyle = 1,
               Double_t kLineWith = 1.0);
  void SetPad(TPad *pad, Double_t left, Double_t right, Double_t top, Double_t bottom);
  void SetgPad(Double_t left, Double_t right, Double_t top, Double_t bottom);
  void SetAxisRange(TH1F *mh1, Double_t x_min, Double_t x_max, Double_t ymin, Double_t ymax);
  void SetAxisSize(TH1F *mh1, Double_t Title_SizeX = 0.05, Double_t Title_SizeY = 0.05,
                   Double_t Title_OffsetX = 0.9, Double_t Title_OffsetY = 0.9,
                   Double_t Lable_SizeX = 0.05, Double_t Lable_SizeY = 0.05,
                   Double_t Lable_OffsetX = 0.01, Double_t Lable_OffsetY = 0.01);

  // Extract histograms
  void extractDataHistograms(const TString &hashListName, const TString &cutName,
                             const std::vector<TString> &histogramNames);
  void extractInvMassHistograms(const TString &DirectoryName, const TString &HashListName,
                                const TString &ListName, const TString &HistogramName);
  // Access histograms
  TH2F *getHistogram(const std::string &name) const;

  // Utility: Save histograms to output file
  void saveHistograms() const;

protected:
  TFile *OutputFile = nullptr;
  TFile *InputData = nullptr;

  float mPtMin = 0.0f;         // Minimum value for pT range
  float mPtMax = 0.0f;         // Maximum value for pT range
  float mCentralityMin = 0.0f; // Minimum value for centrality range
  float mCentralityMax = 0.0f; // Maximum value for centrality range

  // same event
  TH2F *mh2SEPM = nullptr;
  TH2F *mh2SEPP = nullptr;
  TH2F *mh2SEMM = nullptr;
  TH2F *mh2TRPM = nullptr;

#if PROJECTION_TYPE == 0
  THnF *mhnSEPM[constants::NpTbin] = {};
  THnF *mhnSEPP[constants::NpTbin] = {};
  THnF *mhnSEMM[constants::NpTbin] = {};
  THnF *mhnTRPM[constants::NpTbin] = {};
#elif PROJECTION_TYPE == 1
  THnF *mhnSEPM[constants::Ncentralitybin] = {};
  THnF *mhnSEPP[constants::Ncentralitybin] = {};
  THnF *mhnSEMM[constants::Ncentralitybin] = {};
  THnF *mhnTRPM[constants::Ncentralitybin] = {};
#endif
  // mixed event
  TH2F *mh2MEPM = nullptr;
  TH2F *mh2MEPP = nullptr;
  TH2F *mh2MEMM = nullptr;

#if PROJECTION_TYPE == 0
  THnF *mhnMEPM[constants::NpTbin] = {};
  THnF *mhnMEPP[constants::NpTbin] = {};
  THnF *mhnMEMM[constants::NpTbin] = {};
#elif PROJECTION_TYPE == 1
  THnF *mhnMEPM[constants::Ncentralitybin] = {};
  THnF *mhnMEPP[constants::Ncentralitybin] = {};
  THnF *mhnMEMM[constants::Ncentralitybin] = {};
#endif
  THnBase *mh6SEPM = nullptr;
  THnBase *mh6SEPP = nullptr;
  THnBase *mh6SEMM = nullptr;

  THnBase *mh6MEPM = nullptr;
  THnBase *mh6MEPP = nullptr;
  THnBase *mh6MEMM = nullptr;

  std::map<std::string, TH2F *> mh2histograms; // Store histograms by name
  std::map<std::string, TH1F *> mh1histograms; // Store histograms by name

  // Helper to safely open a ROOT file
  TFile *openFile(const TString &fileName, const char *mode);
  // Helper to retrieve a list from a ROOT file
  THashList *getHashList(const TString &hashListName);
  // Clone histogram from a TList
  TH2F *cloneHistogram(TList *list, const TString &histName, const TString &cloneName);
  void PerformProject2DTo1D(const TH2F *hist2D, TH1F *&hist1D, const TString &title,
                            const TString &title_X, const TString &title_Y);
};

#endif // SIGNAL_HISTOGRAM_MANAGER_H
