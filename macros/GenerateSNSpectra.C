void GenerateSNSpectra(const std::string &fileName){

auto f = TFile::Open(fileName.c_str(),"RECREATE");

TH1D *aNN = new TH1D("aNN","aNN",1000,0,500);
TH1D *aPI = new TH1D("aPI","aPI",1000,0,500);

const double C = 10;//9.08E-55;
const double E0 = 103.2;//MeV
const double B=2.2;

  for(int i=1; i<aNN->GetNbinsX(); i++){
    const double E = aNN->GetBinCenter(i);
    const double P = C*TMath::Power(E/E0,B)*TMath::Exp(-(B+1)*E/E0);
    aNN->SetBinContent(i,P);
    int binAPI = aPI->FindBin(E+140);
    aPI->SetBinContent(binAPI,P);
  }

aNN->GetXaxis()->SetTitle("E(MeV)");
aNN->GetYaxis()->SetTitle("dE/dN x 9.08E55");

aPI->GetXaxis()->SetTitle("E(MeV)");
aPI->GetYaxis()->SetTitle("dE/dN x 9.08E55");

f->cd();
aNN->Write();
aPI->Write();

TCanvas *can = new TCanvas("can","can");
can->Divide(2,1);
can->cd(1);
aNN->Draw();
can->cd(2);
aPI->Draw();

}


