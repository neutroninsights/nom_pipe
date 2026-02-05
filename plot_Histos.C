// ROOT macro file for plotting example B4 histograms
//
// Can be run from ROOT session:
// root[0] .x plotHisto.C

#include "TMath.h"

{
  gROOT->Reset();
  gROOT->SetStyle("Plain");

  // Draw histos filled by Geant4 simulation
  //

  // Open file filled by Geant4 simulation
  TFile File1("mod2cm5_1e5.root");
  TFile File2("mod5cm_1e5.root");
  TFile File3("mod7cm5_1e5.root");
  TFile File4("mod10cm_1e5.root");
  
  // Create a canvas and divide it into 2x2 pads
  TCanvas* c1 = new TCanvas("c1", "", 20, 20, 1000, 500);
  c1->cd(1);

  TH1D* h1 = (TH1D*)File1.Get("nKE_sed");
  h1->SetLineColor(kBlue);
  h1->SetLineWidth(2);
  TH1D* h2 = (TH1D*)File2.Get("nKE_sed");
  h2->SetLineColor(kRed);
  h2->SetLineWidth(2);
  TH1D* h3 = (TH1D*)File3.Get("nKE_sed");
  h3->SetLineColor(kGreen);
  h3->SetLineWidth(2);
  TH1D* h4 = (TH1D*)File4.Get("nKE_sed");
  h4->SetLineColor(kBlack);
  h4->SetLineWidth(2);

  h1->Draw("HIST");
  h2->Draw("SAME HIST");
  h3->Draw("SAME HIST");
  h4->Draw("SAME HIST");

  gPad->SetLogx();
  gPad->SetLogy();

  auto legend = new TLegend(0.1, 0.7, 0.5, 0.9);
  legend->AddEntry(h1, "2.5 cm", "l");
  legend->AddEntry(h2, "5 cm", "l");
  legend->AddEntry(h3, "7.5 cm", "l");
  legend->AddEntry(h4, "10 cm", "l");
  legend->Draw();

}
