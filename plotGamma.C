// ROOT macro file for plotting example B4 histograms
//
// Can be run from ROOT session:
// root[0] .x plotHisto.C

{
  gROOT->Reset();
  gROOT->SetStyle("Plain");

  // Draw histos filled by Geant4 simulation
  //

  // Open file filled by Geant4 simulation
  TFile fdry("05Hg_1e5.root");
  TFile f10("1Hg_1e5.root");
  TFile f20("5Hg_1e5.root");
  TFile f30("10Hg_1e5.root");
  TFile f40("20Hg_1e5.root");
  TFile f50("50Hg_1e5.root");

  // Create a canvas and divide it into 1x2 pads
  TCanvas* c1 = new TCanvas("c1", "", 20, 20, 1000, 500);
  c1->Divide(2,1);

  // Draw Eabs histogram in the pad 1
  c1->cd(1);
  TH1D* hist = (TH1D*)f50.Get("gKE_199Hg"); 
  hist->SetLineColor(kBlue);
  hist->SetLineWidth(2);
  gPad->SetLogy(1);
  hist->Draw("HIST");
  

  // Draw Labs histogram in the pad 2
  c1->cd(2);
  TH1D* histd = (TH1D*)fdry.Get("gKE_det3"); //gKE_det2 gKE_199Hg
  histd->SetLineColor(kBlue);
  histd->SetLineWidth(2);
  TH1D* hist10 = (TH1D*)f10.Get("gKE_det3");
  hist10->SetLineColor(kRed);
  hist10->SetLineWidth(2);
  TH1D* hist20 = (TH1D*)f20.Get("gKE_det3");
  hist20->SetLineColor(kBlack);
  hist20->SetLineWidth(2);
  TH1D* hist30 = (TH1D*)f30.Get("gKE_det3");
  hist30->SetLineColor(kGreen);
  hist30->SetLineWidth(2);
  TH1D* hist40 = (TH1D*)f40.Get("gKE_det3");
  hist40->SetLineColor(kOrange);
  hist40->SetLineWidth(2);
  TH1D* hist50 = (TH1D*)f50.Get("gKE_det3");
  hist50->SetLineColor(kViolet);
  hist50->SetLineWidth(2);
  gPad->SetLogy(1);
  hist50->Draw("HIST");
  //hist40->Draw("SAME HIST");
  //hist30->Draw("SAME HIST");
  //hist20->Draw("SAME HIST");
  //hist10->Draw("SAME HIST");
  histd->Draw("SAME HIST");

  double thickness[6] = { 0.5, 1.0, 5.0, 10.0, 20.0, 50.0 };
  int Hg_energies[] = {368, 1694, 5658, 5967 };
  double h1[4], h2[4], h3[4], h4[4], h5[4], h6[4];

  for (int i=0; i<4; i++) {
	  h1[i] = histd->GetBinContent(Hg_energies[i]);
	  h2[i] = hist10->GetBinContent(Hg_energies[i]);
	  h3[i] = hist20->GetBinContent(Hg_energies[i]);
	  h4[i] = hist30->GetBinContent(Hg_energies[i]);
	  h5[i] = hist40->GetBinContent(Hg_energies[i]);
	  h6[i] = hist50->GetBinContent(Hg_energies[i]);
  }

  double line1[6] = { h1[0], h2[0], h3[0], h4[0], h5[0], h6[0] };
  double line2[6] = { h1[1], h2[1], h3[1], h4[1], h5[1], h6[1] };
  double line3[6] = { h1[2], h2[2], h3[2], h4[2], h5[2], h6[2] };
  double line4[6] = { h1[3], h2[3], h3[3], h4[3], h5[3], h6[3] };


  TCanvas* c2 = new TCanvas("c2", "", 20, 20, 1000, 500);
  c2->Divide(2, 2);

  c2->cd(1);
  auto gr_e1 = new TGraph(6, thickness, line1);
  gr_e1->SetTitle("368 keV gamma intensity; mercury massfraction (%); counts");
  gr_e1->SetMarkerSize(1);
  gr_e1->SetMarkerStyle(20);
  gr_e1->Draw("APL");
  c2->cd(2);
  auto gr_e2 = new TGraph(6, thickness, line2);
  gr_e2->SetTitle("1693 keV gamma intensity; mercury massfraction (%); counts");
  gr_e2->SetMarkerSize(1);
  gr_e2->SetMarkerStyle(20);
  gr_e2->Draw("APL");
  c2->cd(3);
  auto gr_e3 = new TGraph(6, thickness, line3);
  gr_e3->SetTitle("5658 keV gamma intensity; mercury massfraction (%); counts");
  gr_e3->SetMarkerSize(1);
  gr_e3->SetMarkerStyle(20);
  gr_e3->Draw("APL");
  c2->cd(4);
  auto gr_e4 = new TGraph(6, thickness, line4);
  gr_e4->SetTitle("5967 keV gamma intensity; mercury massfraction (%); counts");
  gr_e4->SetMarkerSize(1);
  gr_e4->SetMarkerStyle(20);
  gr_e4->Draw("APL");



}
