void analyze (const std::string &fileName){

  TRestRun* run = new TRestRun(fileName);

  run->PrintMetadata();

  TRestGeant4Metadata* G4Metadata = static_cast<TRestGeant4Metadata*>(run->GetMetadataClass("TRestGeant4Metadata"));
  const auto sensitiveVolumeName = G4Metadata->GetSensitiveVolume();
  const auto sensitiveVolID = G4Metadata->GetGeant4GeometryInfo().GetIDFromVolume(sensitiveVolumeName);

  TRestGeant4Event* g4Event = static_cast<TRestGeant4Event*>(run->GetInputEvent());

  double EMaxDep =0;
  double EMaxInit=0;

  for(int i=0;i<run->GetEntries();i++){
      run->GetEntry(i);
      const double sensitiveVolumeEnergy = g4Event->GetEnergyInVolume(sensitiveVolumeName.Data());
      const double initialEnergy = g4Event->GetPrimaryEventEnergy();
      
      if(sensitiveVolumeEnergy > EMaxDep)EMaxDep = sensitiveVolumeEnergy;
      if(initialEnergy > EMaxInit)EMaxInit = initialEnergy;
  }


  TH1F *spectra = new TH1F("Spectra","Spectra",1000,0,EMaxDep*1.1 );
  TH1F *xProjection = new TH1F("xProjection","xProjection",2000,-1000,1000 );
  TH1F *yProjection = new TH1F("yProjection","yProjection",2000,-1000,1000 );
  TH1F *zProjection = new TH1F("zProjection","zProjection",2000,0,2000 );
  TH2F *xzProjection = new TH2F("xzProjection","xzProjection",2000,0,2000,2000,-1000,1000 );
  TH2F *yzProjection = new TH2F("yzProjection","yzProjection",2000,0,2000,2000,-1000,1000 );
  TH2F *xyProjection = new TH2F("xyProjection","xyProjection",2000,-1000,1000,2000,-1000,1000 );
  TH2F *dEdZ = new TH2F("dEdZ","dEdZ",2000,0,2000,2000,0,EMaxDep*1.1);
  TH1F *relativeDep = new TH1F("relativeDep","relativeDep",100,0,1.1 );
  TH2F *initvsDepth = new TH2F("initvsDepth","initvsDepth",2000,0,EMaxInit*1.1,2000,0,EMaxDep*1.1);

  const double nan = std::numeric_limits<double>::infinity();
  std::vector <std::map <std::string, std::pair<int,double> > > processMapVector;
  std::map <std::string, std::pair<int,double> > processMaxMap;

  int maxN = 0;
  double maxEn = 0;

    for(int i=0;i<run->GetEntries();i++){
      run->GetEntry(i);
      std::map <std::string, std::pair<int, double> > processMap;

      const double sensitiveVolumeEnergy = g4Event->GetEnergyInVolume(sensitiveVolumeName.Data());
      const double initialEnergy = g4Event->GetPrimaryEventEnergy();

      spectra->Fill(sensitiveVolumeEnergy);
      relativeDep->Fill(sensitiveVolumeEnergy/initialEnergy);
      initvsDepth->Fill(initialEnergy,sensitiveVolumeEnergy);

    const auto nTracks = g4Event->GetNumberOfTracks();
    for (unsigned int trackIndex = 0; trackIndex < nTracks; trackIndex++) {
      const auto trackG4 = g4Event->GetTrackPointer(trackIndex);
      const auto hits = trackG4->GetHits();
      const auto nHits = hits.GetNumberOfHits();
      const std::string process = trackG4->GetCreatorProcess().Data();
      //cout<<particleName<<" "<<nHits<<endl;
      if(nHits<=0)continue;
        for (unsigned int hitIndex = 0; hitIndex < nHits; hitIndex++) {
          //const std::string process= hits.GetProcessName(hitIndex).Data();
          //const std::string process= trackG4->GetProcessName(hitIndex).Data();
          if(process == "Init" || process == "Transportation")continue;

          const auto pos = hits.GetPosition(hitIndex);
          xProjection->Fill(pos.X());
          yProjection->Fill(pos.Y());
          zProjection->Fill(pos.Z());
          xzProjection->Fill(pos.Z(),pos.X());
          yzProjection->Fill(pos.Z(),pos.Y());
          xyProjection->Fill(pos.X(),pos.Y());
          const double energy = hits.GetEnergy(hitIndex);

          if(energy <=0) continue;
            if(process == "hadElastic" || process == "neutronInelastic" || process == "nCapture"){
            auto pM = processMap.find(process);
              if(pM == processMap.end()){
                processMap[process] = std::make_pair(1, energy);
              } else{
                auto p = pM->second; 
                processMap[process] = std::make_pair(p.first+1, p.second+energy);
              }
            }
          }
        }

          if(!processMap.empty()){
            processMapVector.push_back(processMap);
               for(const auto& [process, p ] : processMap){
                 auto pMax = processMaxMap.find(process);
                 if(pMax == processMaxMap.end() ){
                   processMaxMap[process] = p;
                 } else {
                   auto [maxN, maxEn] = pMax->second;
                   auto [n, energy] = p;
                   bool update = false;
                     if (energy > maxEn ){
                       maxEn = energy;
                       update = true;
                     }
                     if(n > maxN){
                       maxN =  n;
                       update = true;
                     }
                   if(update){
                     //cout<<process<<" "<<maxN<<" "<<maxEn<<endl;
                     processMaxMap[process] = std::make_pair(maxN, maxEn);
                   }
                 }
               }
          }
    }

    std::map <std::string, TH1F*> processHisto;
    std::map <std::string, TH1F*> processEnergyHisto;

    for (const auto& processMap : processMapVector){
      for(const auto& [process, p ] : processMap){
        if(processHisto.find(process) == processHisto.end() ){
          auto [maxN, maxEn ] = processMaxMap[process];
          cout<<process<<" "<<maxN << " "<<maxEn <<endl;
          processHisto[process] = new TH1F (process.c_str(), process.c_str(),maxN+2,0,maxN+1);
          std::string enName = process + "En";
          processEnergyHisto[process] = new TH1F (enName.c_str(), enName.c_str(),1000,0,maxEn*1.1);
        }
        auto [n, energy] = p;
        processHisto[process]->Fill(n);
        processEnergyHisto[process]->Fill(energy);
      }
    }

  TCanvas *spcCan = new TCanvas("spcCan","spcCan");
  spcCan->cd();
  spectra->GetXaxis()->SetTitle("Energy (keV)");
  spectra->GetYaxis()->SetTitle("Counts");
  spectra->Draw();
  TCanvas *proj1DCan = new TCanvas("proj1DCan","proj1DCan");
  proj1DCan->Divide(3,1);
  proj1DCan->cd(1);
  xProjection->GetXaxis()->SetTitle("X (mm)");
  xProjection->Draw();
  proj1DCan->cd(2);
  yProjection->GetXaxis()->SetTitle("Y (mm)");
  yProjection->Draw();
  proj1DCan->cd(3);
  zProjection->GetXaxis()->SetTitle("Z (mm)");
  zProjection->Draw();
  TCanvas *proj2DCan = new TCanvas("proj2DCan","proj2DCan");
  proj2DCan->Divide(3,1);
  proj2DCan->cd(1);
  xyProjection->GetXaxis()->SetTitle("X (mm)");
  xyProjection->GetYaxis()->SetTitle("Y (mm)");
  xyProjection->Draw();
  proj2DCan->cd(2);
  xzProjection->GetXaxis()->SetTitle("Z (mm)");
  xzProjection->GetYaxis()->SetTitle("X (mm)");
  xzProjection->Draw();
  proj2DCan->cd(3);
  yzProjection->GetXaxis()->SetTitle("Z (mm)");
  yzProjection->GetYaxis()->SetTitle("Y (mm)");
  yzProjection->Draw();

  const int nHistos = processHisto.size();

  TCanvas *dEdZCan = new TCanvas("dEdZCan","dEdZCan");
  dEdZ->Draw("COLZ");

  TCanvas *EdepCan = new TCanvas("EdepCan","EdepCan");
  EdepCan->Divide(2,1);
  EdepCan->cd(1);
  relativeDep->GetXaxis()->SetTitle("Edep/Einitial");
  relativeDep->Draw();
  EdepCan->cd(2);
  initvsDepth->GetXaxis()->SetTitle("Einitial (MeV)");
  initvsDepth->GetYaxis()->SetTitle("Edep (MeV)");
  initvsDepth->Draw("COLZ");

  TCanvas *processCan = new TCanvas("processCan","processCan");
  processCan->Divide(nHistos,1);

  int c =1;
  for(const auto& [process, histo] : processHisto){
    processCan->cd(c);
    histo->GetXaxis()->SetTitle("Number of processes per event");
    histo->Draw();
    c++;
  }

  TCanvas *processEnCan = new TCanvas("processEnCan","processEnCan");
  processEnCan->Divide(processEnergyHisto.size(),1);

  c=1;
  for(const auto& [process, histo] : processEnergyHisto){
    processEnCan->cd(c);
    histo->GetXaxis()->SetTitle("Energy per process per event (MeV)");
    histo->Draw();
    c++;
  }

}

