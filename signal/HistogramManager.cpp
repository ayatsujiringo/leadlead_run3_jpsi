#include "HistogramManager.h"
#include "../common/HistogramUtils.h"
SignalHistogramManager::SignalHistogramManager(const TString & /*outputFile*/) {}

// Destructor
SignalHistogramManager::~SignalHistogramManager()
{
  if (OutputFile) {
    OutputFile->Close();
    delete OutputFile;
  }

  if (InputData) {
    InputData->Close();
    delete InputData;
  }
}

TFile *SignalHistogramManager::openFile(const TString &fileName, const char *mode)
{
  TFile *file = TFile::Open(fileName, mode);
  if (!file || file->IsZombie()) {
    std::cerr << "Error: Failed to open file " << fileName << std::endl;
    delete file;
    return nullptr;
  }
  return file;
}

// Set input files
void SignalHistogramManager::setInputData(const TString &fileName)
{
  if (InputData) {
    InputData->Close();
    delete InputData;
    InputData = nullptr;
  }
  InputData = openFile(fileName, "READ");
}

namespace
{
TList *InputList(TFile *file, const TString &directoryName, const TString &hashListName,
                 const TString &listName)
{
  if (!file || file->IsZombie()) {
    std::cerr << "No input ROOT file is open." << std::endl;
    return nullptr;
  }
  auto *lists = dynamic_cast<THashList *>(file->Get(directoryName + "/" + hashListName));
  auto *list = lists ? dynamic_cast<TList *>(lists->FindObject(listName)) : nullptr;
  if (!list) {
    std::cerr << "Missing input list: " << directoryName << "/" << hashListName << "/" << listName
              << std::endl;
  }
  return list;
}

int PairChannel(const TString &directoryName, const TString &listName)
{
  const char *channels[] = {"SEPM", "SEPP", "SEMM", "MEPM", "MEPP", "MEMM", "TRPM"};
  if (directoryName.Contains("same-event")) {
    for (int channel = 0; channel < 7; ++channel) {
      if (listName.Contains(TString("PairsBarrel") + channels[channel]))
        return channel;
    }
  }
  std::cerr << "Unsupported pairing directory/list: " << directoryName << "/" << listName
            << std::endl;
  return -1;
}
} // namespace

void SignalHistogramManager::extractInvMassHistograms(const TString &DirectoryName,
                                                      const TString &HashListName,
                                                      const TString &ListName,
                                                      const TString &HistogramName)
{
  if (!constants::enable_track_rotation && ListName.Contains("PairsBarrelTR"))
    return;

  TList *list = InputList(InputData, DirectoryName, HashListName, ListName);
  if (!list)
    return;
  const int channel = PairChannel(DirectoryName, ListName);
  if (channel < 0)
    return;

  TH2F **mass[] = {&mh2SEPM, &mh2SEPP, &mh2SEMM, &mh2MEPM, &mh2MEPP, &mh2MEMM, &mh2TRPM};
  THnBase **categories[] = {&mh6SEPM, &mh6SEPP, &mh6SEMM, &mh6MEPM, &mh6MEPP, &mh6MEMM};
  TObject *object = list->FindObject(HistogramName);
  *mass[channel] = dynamic_cast<TH2F *>(object);
  THnBase *category = dynamic_cast<THnBase *>(object);
  if (channel < 6)
    *categories[channel] = category;
  if (!*mass[channel] && !category && !constants::use_improved_mixed_event_method) {
    std::cerr << "Missing TH2F/category histogram: " << ListName << "/" << HistogramName
              << std::endl;
  }

  if (!constants::use_improved_mixed_event_method)
    return;
  THnF **slices[] = {mhnSEPM, mhnSEPP, mhnSEMM, mhnMEPM, mhnMEPP, mhnMEMM, mhnTRPM};
  const bool versusPt = constants::projection_type == 0;
  const int count = versusPt ? constants::NpTbin : constants::Ncentralitybin;
  for (int bin = 0; bin < count; ++bin) {
    const auto &range = versusPt ? constants::pTLims[bin] : constants::centralityLims[bin];
    const TString name = Form("%s_%s_from_%f_to_%f", HistogramName.Data(), versusPt ? "pT" : "cent",
                              range[0], range[1]);
    slices[channel][bin] = dynamic_cast<THnF *>(list->FindObject(name));
    if (!slices[channel][bin])
      std::cerr << "Missing THnF: " << ListName << "/" << name << std::endl;
  }
}

// Get a histogram by name
TH2F *SignalHistogramManager::getHistogram(const std::string &name) const
{
  auto it = mh2histograms.find(name);
  if (it != mh2histograms.end()) {
    return it->second;
  }
  std::cerr << "Error: Histogram " << name << " not found." << std::endl;
  return nullptr;
}

// Save histograms to output file
void SignalHistogramManager::saveHistograms() const
{
  if (!OutputFile) {
    std::cerr << "Error: Output file is not set or open." << std::endl;
    return;
  }
  OutputFile->cd();

  for (const auto &pair : mh2histograms) {
    pair.second->Write();
  }

  for (const auto &pair : mh1histograms) {
    pair.second->Write();
  }
}

THashList *SignalHistogramManager::getHashList(const TString &hashListName)
{
  if (!InputData) {
    std::cerr << "Error: Input data file is not set or open." << std::endl;
    return nullptr;
  }

  THashList *hashList = dynamic_cast<THashList *>(InputData->Get(hashListName + "/output"));
  if (!hashList) {
    std::cerr << "Error: HashList " << hashListName << "/output not found in the file."
              << std::endl;
  }
  return hashList;
}

void SignalHistogramManager::SetPtRanges(const float pTMin, const float pTMax)
{
  if (pTMin >= pTMax) {
    std::cerr << "Error: pT range minimum (" << pTMin << ") must be less than the maximum ("
              << pTMax << ")." << std::endl;
    return;
  }
  mPtMin = pTMin;
  mPtMax = pTMax;
  std::cout << "pT range set to: [" << mPtMin << ", " << mPtMax << "]" << std::endl;
}

void SignalHistogramManager::SetCentralityRanges(const float centMin, const float centMax)
{
  if (centMin >= centMax) {
    std::cerr << "Error: Centrality range minimum (" << centMin
              << ") must be less than the maximum (" << centMax << ")." << std::endl;
    return;
  }
  mCentralityMin = centMin;
  mCentralityMax = centMax;
  std::cout << "Centrality range set to: [" << mCentralityMin << ", " << mCentralityMax << "]"
            << std::endl;
}

void SignalHistogramManager::Project2DTo1D(const TString &ProjectionOption)
{
  if (ProjectionOption != "PT") {
    std::cerr << "Error: Unsupported projection option.\n";
    return;
  }

  for (const auto &[key, hist2D] : mh2histograms) {
    if (!hist2D) {
      std::cerr << "Error: Null histogram detected in mh2histograms.\n";
      continue;
    }

    std::cout << "Processing histogram: " << key << std::endl;

    TH1F *projHist = nullptr;
    PerformProject2DTo1D(hist2D, projHist, hist2D->GetXaxis()->GetTitle(), "PT (GeV/c)", "Counts");

    if (!projHist) {
      std::cerr << "Error: Failed to create projection for histogram: " << key << std::endl;
      continue;
    }

    std::cout << "Projection completed for: " << projHist->GetName() << std::endl;

    projHist->SetDirectory(0); // Prevent ROOT from managing deletion

    mh1histograms[key] = projHist;

    std::cout << "Histogram successfully stored: " << key << std::endl;
  }
}

void SignalHistogramManager::PerformProject2DTo1D(const TH2F *hist2D, TH1F *&hist1D,
                                                  const TString &title, const TString &title_X,
                                                  const TString &title_Y)
{
  if (!hist2D) {
    std::cerr << "Error: Input 2D histogram is null." << std::endl;
    return;
  }

  if (mPtMin >= mPtMax) {
    std::cerr << "Error: Invalid pT range. Ensure mPtMin < mPtMax." << std::endl;
    return;
  }

  int binMin = hist2D->GetYaxis()->FindBin(mPtMin);
  int binMax = hist2D->GetYaxis()->FindBin(mPtMax);

  hist1D = histogram::TakeProjection(hist2D->ProjectionX(
      Form("%s_projX_pT_%2.2f-%2.2f", hist2D->GetName(), mPtMin, mPtMax), binMin, binMax));

  hist1D->SetDirectory(0); // Prevent ROOT from managing deletion

  hist1D->SetTitle(title.Data());
  hist1D->GetXaxis()->SetTitle(title_X.Data());
  hist1D->GetYaxis()->SetTitle(title_Y.Data());

  std::cout << "Projection completed: " << hist1D->GetName() << " with pT cuts [" << mPtMin << ", "
            << mPtMax << "]." << std::endl;
}

void SignalHistogramManager::SetHistogram(TH1F *mh1, Int_t kMarkerStyle, int kMarkerColor,
                                          Double_t kMarkerSize, int kLineStyle, int kLineColor,
                                          int kLineWith, Double_t XNdivisions, Double_t YNdivisions,
                                          TString kXTitle, TString kYTitle, TString kTitle)
{
  if (!mh1) {
    std::cerr << "Error: Input histogram is null." << std::endl;
    return;
  }
  mh1->SetMarkerStyle(kMarkerStyle);
  mh1->SetMarkerColor(kMarkerColor);
  mh1->SetMarkerSize(kMarkerSize);
  mh1->SetLineStyle(kLineStyle);
  mh1->SetLineWidth(kLineWith);
  mh1->SetLineColor(kLineColor);
  mh1->GetXaxis()->SetNdivisions(XNdivisions);
  mh1->GetYaxis()->SetNdivisions(YNdivisions);
  mh1->GetXaxis()->SetTitle(kXTitle);
  mh1->GetYaxis()->SetTitle(kYTitle);
  mh1->SetTitle(kTitle);
}

void SignalHistogramManager::DrawLatex(const TString &text, Double_t x, Double_t y, Int_t textFont,
                                       Double_t textSize, Int_t colorIndex)
{
  TLatex *latex = new TLatex(x, y, text);
  latex->SetNDC();
  latex->SetTextFont(textFont);
  latex->SetTextSize(textSize);
  latex->SetTextColor(colorIndex);
  latex->Draw("same");
}

void SignalHistogramManager::SetLegend(TLegend *legend, Double_t kTextFont, Double_t kTextSize,
                                       Double_t kBorderSize, Double_t kFillStyle, Double_t kMargin)
{

  legend->SetTextFont(kTextFont);
  legend->SetTextSize(kTextSize);
  legend->SetBorderSize(kBorderSize);
  legend->SetFillStyle(kFillStyle);
  legend->SetMargin(kMargin);
}

void SignalHistogramManager::SetLine(TLine *line, Double_t kLineColor, Double_t kLineStyle,
                                     Double_t kLineWith)
{
  line->SetLineColor(kLineColor);
  line->SetLineStyle(kLineStyle);
  line->SetLineWidth(kLineWith);
}

void SignalHistogramManager::SetPad(TPad *pad, Double_t left, Double_t right, Double_t top,
                                    Double_t bottom)
{
  pad->SetLeftMargin(left);
  pad->SetRightMargin(right);
  pad->SetTopMargin(top);
  pad->SetBottomMargin(bottom);
}

void SignalHistogramManager::SetgPad(Double_t left, Double_t right, Double_t top, Double_t bottom)
{
  gPad->SetLeftMargin(left);
  gPad->SetRightMargin(right);
  gPad->SetTopMargin(top);
  gPad->SetBottomMargin(bottom);
}

void SignalHistogramManager::SetAxisRange(TH1F *mh1, Double_t x_min, Double_t x_max, Double_t ymin,
                                          Double_t ymax)
{
  mh1->GetXaxis()->SetRangeUser(x_min, x_max);
  mh1->GetYaxis()->SetRangeUser(ymin, ymax);
}

void SignalHistogramManager::SetAxisSize(TH1F *mh1, Double_t Title_SizeX, Double_t Title_SizeY,
                                         Double_t Title_OffsetX, Double_t Title_OffsetY,
                                         Double_t Lable_SizeX, Double_t Lable_SizeY,
                                         Double_t Lable_OffsetX, Double_t Lable_OffsetY)
{
  mh1->GetXaxis()->SetTitleSize(Title_SizeX);
  mh1->GetYaxis()->SetTitleSize(Title_SizeY);
  mh1->GetXaxis()->SetTitleOffset(Title_OffsetX);
  mh1->GetYaxis()->SetTitleOffset(Title_OffsetY);
  mh1->GetXaxis()->SetLabelSize(Lable_SizeX);
  mh1->GetYaxis()->SetLabelSize(Lable_SizeY);
  mh1->GetXaxis()->SetLabelOffset(Lable_OffsetX);
  mh1->GetYaxis()->SetLabelOffset(Lable_OffsetY);
}
