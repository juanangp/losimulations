
constexpr double chamberSize =1500;//mm
constexpr double pitch = 20;//mm
constexpr double photoElectronsPerkeV = 0.4;//Average number of photoelectrons per keV
constexpr double lightSigma = 10;//sigma of the light ball in mm
constexpr double timeResolution = 0.04;//us
constexpr double timeOffset = 4;//us
constexpr int nTimeBins = 512;//Number of timeBins in the readout electronics
constexpr int nChannelsPerAxis = chamberSize/pitch;
constexpr int shapingTime = 10;//units are timeBins
constexpr double gain = 10;
constexpr int Nr = 5 * shapingTime;
constexpr double noiseLevel = 2.;//ADCs
constexpr double trackDistance = 30;//mm
constexpr double minTriggerPE = 1.;//Photoelectrons
constexpr double ADCOffset = 250;//ADCs

std::map<std::string, double> particleQuenchingMap = {
   {"GenericIon",0.1},
   {"He3",       0.1},
   {"alpha",     0.1},
   {"deuteron",  0.1},
   {"proton",    0.1},
   {"Pb200",     0.1},
   {"C12",       0.1},
   {"Li7",       0.1},
   {"C13",       0.1},
   {"Pb204",     0.1}};

std::map <int, TVector3> initializeReadout(){

double nan = std::numeric_limits<double>::quiet_NaN();

  std::map <int, TVector3>  readout;

  for(int cx=0;cx<nChannelsPerAxis;cx++){
    for(int cz=0;cz<nChannelsPerAxis;cz++){
      double x = (cx * pitch) - chamberSize/2. + 3.*pitch/4.;
      double z = (cz * pitch) + 3.*pitch/4.;
      int rCh = cx*nChannelsPerAxis + cz;
      //cout<<rCh<<" "<<x<<" "<<z<<endl;
      readout[rCh] = TVector3 (x,nan,z);
    }
  }

  for(int cy=0;cy<nChannelsPerAxis;cy++){
    for(int cz=0;cz<nChannelsPerAxis;cz++){
      double y = (cy * pitch) - chamberSize/2. + pitch/4.;
      double z = cz * pitch + pitch/4.;
      int rCh = cy*nChannelsPerAxis+ cz + nChannelsPerAxis*nChannelsPerAxis;
      //cout<<rCh<<" "<<y<<" "<<z<<endl;
      readout[rCh] = TVector3 (nan,y,z);
    }
  }
  return readout;
}

std::map <int, TVector3>  readoutChannelMap = initializeReadout();

std::vector<double> initShaper(){
  std::vector<double> response(Nr);
    for (int i = 0; i < Nr; i++) {
      const double coeff = ((Double_t)i) / shapingTime;
      response[i] = TMath::Exp(-3. * coeff) * coeff * coeff * coeff * sin(coeff);
    }
  double sum=0;
  for (int n = 0; n < Nr; n++) sum += response[n];
  for (int n = 0; n < Nr; n++) response[n] = response[n] * gain / sum;

  return response;
}

static std::vector<double> responseShaper = initShaper();

const TVector3 GetPosFromReadoutChannel(int readoutChannel){

  double nan = std::numeric_limits<double>::quiet_NaN();

  TVector3 pos (nan,nan,nan);

  auto rc = readoutChannelMap.find(readoutChannel);
  if(rc == readoutChannelMap.end()){
    cout<<"Cannot find readout channel "<<readoutChannel<<endl;
  } else {
    pos = rc->second;
  }

  return pos;
}

int GetReadoutChannel(const TVector3& pos){

  int XZposX = std::round( (pos.X() + chamberSize/2. - 3.*pitch/4.)/pitch);
  int XZposZ = std::round( (pos.Z() - 3.*pitch/4.)/pitch);
  if(XZposX<0)XZposX=0;
  if(XZposX>=nChannelsPerAxis)XZposX= nChannelsPerAxis -1;
  if(XZposZ<0)XZposZ=0;
  if(XZposZ>=nChannelsPerAxis)XZposZ= nChannelsPerAxis -1;
  double x = (XZposX * pitch) - chamberSize/2. + 3.*pitch/4.;
  double z = (XZposZ * pitch) + 3.*pitch/4.;
  double distXZ = sqrt((pos.X() - x) * (pos.X() - x) + (pos.Z() - z) * (pos.Z() - z));

  int readoutChannel = XZposX*nChannelsPerAxis+XZposZ;

  int YZposY = std::round( (pos.Y() + chamberSize/2. - pitch/4.)/pitch);
  int YZposZ = std::round( (pos.Z() - pitch/4.)/pitch);
  if(YZposY<0)YZposY=0;
  if(YZposY>=nChannelsPerAxis)YZposY= nChannelsPerAxis -1;
  if(YZposZ<0)YZposZ=0;
  if(YZposZ>=nChannelsPerAxis)YZposZ= nChannelsPerAxis -1;
  double y = (YZposY * pitch ) + pitch/4. - chamberSize/2.;
  double z2 = YZposZ * pitch + pitch/4.;
  double distYZ = sqrt((pos.Y() - y) * (pos.Y() - y) + (pos.Z() - z2) * (pos.Z() - z2));

  if( distYZ < distXZ) readoutChannel = YZposY*nChannelsPerAxis +YZposZ + nChannelsPerAxis*nChannelsPerAxis;

  if(readoutChannel <0 || readoutChannel > 20000)cout<<"I got readout channel "<<readoutChannel<<" for pos "<<pos.X()<<" "<<pos.Y()<<" "<<pos.Z()<<" "<<distXZ<<" "<<distYZ<<" "<<XZposX<<" "<<XZposZ<<" "<<YZposY<<" "<<YZposZ<<" "<<x<<" "<<y<<" "<<z<<endl;

  return readoutChannel;

}

std::vector<int> GetSignalAfterShaping(const std::vector<int> data){

  const auto nBins = data.size();
  std::vector<int> result(nBins,0);
    for (int m = 0; m < nBins; m++) {
     if(data[m]==0)continue;
      for (int n = 0; m + n < nBins && n < Nr; n++){
        result[m + n] += responseShaper[n] * data[m];
      }
    }
  return result;
}

int FindTracks(TRestHits &hits, TRestTrackEvent &trackEvent){

  Int_t nTracksFound = 0;
  vector<Int_t> Q;  // list of points (hits) that need to be checked
  vector<Int_t> P;  // list of neighbours within a radious fClusterDistance
  bool isProcessed = false;
  Int_t qsize = 0;

  TRestTrack track;
  TRestVolumeHits volHit;

  const double dist2 = trackDistance*trackDistance;

  while (hits.GetNumberOfHits() > 0) {
        Q.push_back(0);

        // for every point in Q
        for (unsigned int q = 0; q < Q.size(); q++) {
            // we look for the neighbours
            for (unsigned int j = 0; j < hits.GetNumberOfHits(); j++) {
                if ((int)j != Q[q]) {
                    if (hits.GetDistance2(Q[q], j) < dist2) P.push_back(j);
                }
            }
            qsize = Q.size();

            // For all the neighbours found P.size()
            // Check if the points have already been processed
            for (unsigned int i = 0; i < P.size(); i++) {
                isProcessed = false;

                for (int j = 0; j < qsize; j++) {
                    // if yes, we do not consider it again
                    if (P[i] == Q[j]) {
                        isProcessed = true;
                        break;
                    }
                }

                // If not, we add the point P[i] to the list of Q
                if (isProcessed == false) {
                    Q.push_back(P[i]);
                }
            }

            P.clear();
        }

        // We order the Q vector
        std::sort(Q.begin(), Q.end());
        // Then we swap to decresing order
        std::reverse(Q.begin(), Q.end());

        // When the list of all points in Q has been processed, we add the clusters
        // to the TrackEvent and reset Q
        for (unsigned int nhit = 0; nhit < Q.size(); nhit++) {
            const Double_t x = hits.GetX(Q[nhit]);
            const Double_t y = hits.GetY(Q[nhit]);
            const Double_t z = hits.GetZ(Q[nhit]);
            const Double_t en = hits.GetEnergy(Q[nhit]);
            const Double_t time = hits.GetTime(Q[nhit]);

            TVector3 pos(x, y, z);
            TVector3 sigma(0., 0., 0.);

            volHit.AddHit(pos, en, time, hits.GetType(Q[nhit]), sigma);

            hits.RemoveHit(Q[nhit]);
        }

        track.SetParentID(0);
        track.SetTrackID(trackEvent.GetNumberOfTracks() + 1);
        track.SetVolumeHits(volHit);
        volHit.RemoveHits();

        trackEvent.AddTrack(&track);

        nTracksFound++;
        Q.clear();
    }

  return nTracksFound;
}

TH1F *timeDiff = new TH1F("timeDiff","timeDiff",1000000,0,10000000);

void Geant4ToSignal(const std::string &inputFile){

  TRestRun inputRun(inputFile);
  inputRun.PrintMetadata();

  TRestGeant4Metadata* G4Metadata = static_cast<TRestGeant4Metadata*>(inputRun.GetMetadataClass("TRestGeant4Metadata"));
  const auto sensitiveVolumeName = G4Metadata->GetSensitiveVolume();
  const auto sensitiveVolID = G4Metadata->GetGeant4GeometryInfo().GetIDFromVolume(sensitiveVolumeName);

  TRestGeant4Event* g4Event = static_cast<TRestGeant4Event*>(inputRun.GetInputEvent());
  
  TF3 gaus3 ("gaus3","xyzgaus",-100,100,-100,100,-100,100);
  const double norm = 1./2./TMath::Pi()/TMath::Power(lightSigma,3);
  gaus3.SetParameters(norm, 0, lightSigma, 0, lightSigma, 0, lightSigma);

  TRestRawSignalEvent rawSignalEvent;
  TRestDetectorHitsEvent hitsEvent;
  TRestTrackEvent trackEvent;

  TRestRun outRun (inputFile);
  outRun.SetRunNumber(inputRun.GetRunNumber());
  std::string runTag = inputRun.GetRunTag().Data();
  outRun.SetRunTag(runTag);
  outRun.SetRunType("TRACK");
  outRun.SetOutputFileName("Run[fRunNumber]_[fRunType]_[fRunTag]_[fRunUser].root");
  outRun.FormOutputFile();
  outRun.AddEventBranch(g4Event);
  outRun.AddEventBranch(&rawSignalEvent);
  outRun.AddEventBranch(&hitsEvent);
  outRun.AddEventBranch(&trackEvent);
  outRun.SetStartTimeStamp(inputRun.GetStartTimestamp());

  const int pulseStart = std::round(timeOffset/timeResolution);
  TVector2 baselineRange (0,pulseStart);
  TVector2 integralRange (pulseStart,nTimeBins-1);

  const int nBinsTime = 10000;
  TH1F diffTime("diffTime","diffTime",nBinsTime,0,nBinsTime/timeResolution);

  const int runEntries = inputRun.GetEntries();
  for(int i=0;i<runEntries;i++){
    inputRun.GetEntry(i);

    double firstHitTime = std::numeric_limits<double>::max();
    std::vector <std::pair<double,double>> timeArray;

    const auto nTracks = g4Event->GetNumberOfTracks();
    if(nTracks<=0)continue;
    for (unsigned int trackIndex = 0; trackIndex < nTracks; trackIndex++) {
      const auto trackG4 = g4Event->GetTrackPointer(trackIndex);
      const std::string particleName = trackG4->GetParticleName().Data();

      double quenching = 1;
      auto qF = particleQuenchingMap.find(particleName);
      if(qF != particleQuenchingMap.end()){
        quenching = qF->second;
      }
      const auto hits = trackG4->GetHits();
      const auto nHits = hits.GetNumberOfHits();
      //cout<<particleName<<" "<<nHits<<endl;
      if(nHits<=0)continue;
        for (unsigned int n = 0; n < nHits; n++) {
          const double energy = hits.GetEnergy(n);
          const double hitTime = hits.GetTime(n);
          if( hits.GetVolumeId(n) != sensitiveVolID)continue;
          if (energy <= 0)continue;
          if(hitTime < firstHitTime)firstHitTime = hitTime;
          timeArray.push_back(std::make_pair(hitTime, energy));
        }
      }

    diffTime.Reset();
    for(const auto& [time, en] : timeArray){
      for(int e=0;e <(int)en;e++ )diffTime.Fill((time - firstHitTime));
      timeDiff->Fill(time);
    }

    int triggerOffset =0;

    for(unsigned int b=1;b<nBinsTime;b++){
      if(diffTime.GetBinContent(b)*photoElectronsPerkeV >= minTriggerPE ){
        triggerOffset = b-1;
        break;
      }
    }

    int totalPhotons =0;
    std::map<int, std::vector<int> > rawSignalMap;
    double totalEDepG4 =0;
    double thresholdIntegral = 0;
    double amplitude = 0;
    double averageTime = 0;

    for (unsigned int trackIndex = 0; trackIndex < nTracks; trackIndex++) {
      const auto trackG4 = g4Event->GetTrackPointer(trackIndex);
      const std::string particleName = trackG4->GetParticleName().Data();

      double quenching = 1;
      auto qF = particleQuenchingMap.find(particleName);
      if(qF != particleQuenchingMap.end()){
        quenching = qF->second;
      }
      const auto hits = trackG4->GetHits();
      const auto nHits = hits.GetNumberOfHits();
        for (unsigned int n = 0; n < nHits; n++) {
          if( hits.GetVolumeId(n) != sensitiveVolID)continue;
          const double energy = hits.GetEnergy(n);
          if (energy <= 0)continue;
          const TVector3& position = hits.GetPosition(n);
          const double hitTime = hits.GetTime(n);
          const int nPhotons = std::round(energy*quenching*photoElectronsPerkeV);
          if(nPhotons<=1)continue;
          int timeBin = std::round((hitTime + timeOffset)/timeResolution - triggerOffset);
             if(timeBin< 0 || timeBin >= nTimeBins){
               //std::cout<<"Warning time bin is "<<timeBin<<" but maximum bin is "<<nTimeBins<<" "<< firstHitTime<<" "<<hitTime <<endl;
               continue;
             }
          totalEDepG4 += energy*quenching;
          totalPhotons += nPhotons;

          TVector3 rdm;
            for(int p=0;p<nPhotons;p++){
              gaus3.GetRandom3(rdm[0], rdm[1], rdm[2]);
              rdm += position;
              if(rdm.X()< -chamberSize/2. || rdm.X()>chamberSize/2.)continue;
              if(rdm.Y()< -chamberSize/2. || rdm.Y()>chamberSize/2.)continue;
              if(rdm.Z()< 0 || rdm.Z()>chamberSize)continue;
              int readoutChannel = GetReadoutChannel(rdm);
              auto rS = rawSignalMap.find(readoutChannel);
              if(rS == rawSignalMap.end())rawSignalMap[readoutChannel] = std::vector<int>(nTimeBins, 0);
              rawSignalMap[readoutChannel][timeBin]++;
            }
          }
        }

        //cout<<" NChannels "<<rawSignalMap.size()<<" "<<totalPhotons<<endl;
        if(totalPhotons<=0)continue;
        rawSignalEvent.Initialize();
        rawSignalEvent.SetID(g4Event->GetID());
        rawSignalEvent.SetSubID(g4Event->GetSubID());
        rawSignalEvent.SetTimeStamp(g4Event->GetTimeStamp());
        rawSignalEvent.SetSubEventTag(g4Event->GetSubEventTag());
        double res = 1./TMath::Sqrt(totalPhotons);
        TRandom3 smear;
        TRandom3 noise;
        const double smearFactor = smear.Gaus(1.0, res);
          for(const auto &[signalID, data] : rawSignalMap){
              for(auto val : data){
                val = std::round(smearFactor*val);
                val += noise.Gaus(0, noiseLevel);
              }
            auto shapedData = GetSignalAfterShaping(data);
            TRestRawSignal rawSignal;
            rawSignal.SetSignalID(signalID);
              for(const auto& val : shapedData){
                int ADC = val+noise.Gaus(0, noiseLevel) + ADCOffset;
                if(ADC<0 || ADC >std::numeric_limits<short>::max()) ADC =std::numeric_limits<short>::max();
                rawSignal.AddPoint((Short_t)ADC);
              }
            rawSignalEvent.AddSignal(rawSignal);
          }

        hitsEvent.Initialize();
        hitsEvent.SetID(g4Event->GetID());
        hitsEvent.SetSubID(g4Event->GetSubID());
        hitsEvent.SetTimeStamp(g4Event->GetTimeStamp());

        rawSignalEvent.SetBaseLineRange(baselineRange);
        rawSignalEvent.SetRange(integralRange);

        TRestHits hitsXZ;
        TRestHits hitsYZ;

        const int nSignals = rawSignalEvent.GetNumberOfSignals();
        if(nSignals<=0)continue;

          for (int s = 0; s < nSignals; s++) {
            TRestRawSignal* sgnl = rawSignalEvent.GetSignal(s);
            sgnl->InitializePointsOverThreshold(TVector2(2., 1.),2);
            double integral = sgnl->GetThresholdIntegral();
            double amp = sgnl->GetMaxValue();
            thresholdIntegral += integral;
            amplitude += amp;
            double time = sgnl->GetMaxPeakBin()*timeResolution;
            averageTime += time*amp;
            int readoutChannel = sgnl->GetSignalID();
            auto pos = GetPosFromReadoutChannel(readoutChannel);
              if(readoutChannel>=nChannelsPerAxis*nChannelsPerAxis){
                hitsEvent.AddHit(pos.X(), pos.Y(), pos.Z(), amp, time, REST_HitType::YZ);
                hitsYZ.AddHit(pos, amp, time, REST_HitType::YZ);
              } else {
                hitsEvent.AddHit(pos.X(), pos.Y(), pos.Z(), amp, time, REST_HitType::XZ);
                hitsXZ.AddHit(pos, amp, time, REST_HitType::XZ);
              }
          }

        if(hitsXZ.GetNumberOfHits() == 0 || hitsYZ.GetNumberOfHits() == 0)continue;
        averageTime /= amplitude;

        outRun.GetAnalysisTree()->SetObservableValue("thresholdIntegral", thresholdIntegral);
        outRun.GetAnalysisTree()->SetObservableValue("totalAmplitude", amplitude);
        outRun.GetAnalysisTree()->SetObservableValue("averageTime", averageTime);
        outRun.GetAnalysisTree()->SetObservableValue("totalEDepG4",totalEDepG4);

        trackEvent.Initialize();
        trackEvent.SetID(g4Event->GetID());
        trackEvent.SetSubID(g4Event->GetSubID());
        trackEvent.SetTimeStamp(g4Event->GetTimeStamp());
        trackEvent.SetEventInfo(&hitsEvent);

        //cout<<"Hits added"<<endl;
        auto nTracksXZ = FindTracks(hitsXZ, trackEvent);
        trackEvent.SetNumberOfXTracks(nTracksXZ);
        int nTracksYZ = FindTracks(hitsYZ, trackEvent);
        trackEvent.SetNumberOfYTracks(nTracksYZ);

        outRun.GetAnalysisTree()->SetEventInfo(&trackEvent);
        outRun.GetEventTree()->Fill();
        outRun.GetAnalysisTree()->Fill();

        if(i%100==0)std::cout<<"Processed "<<i<<" events out of "<< runEntries<<endl;

  }

  outRun.SetEndTimeStamp(inputRun.GetEndTimestamp());
  outRun.UpdateOutputFile();
  G4Metadata->Write(G4Metadata->GetName());
  outRun.CloseFile();
  TCanvas *can = new TCanvas("can","can");
  timeDiff->Draw();
}

TH1F *spectraG4 = nullptr; //new TH1F ("spectraG4","spectraG4",2000,0,250000);
TH1F *spectraADC = nullptr;//new TH1F ("spectraADC","spectraADC",2000,0,250000);
TH2F *G4vsADC = nullptr;//new TH2F ("G4vsADC","G4vsADC",2000,0,250000,2000,0,25000);

void DrawEvent(const std::string &inputFile, bool interactive = true){

  TRestRun inputRun(inputFile);
  inputRun.PrintMetadata();

  TRestGeant4Metadata* G4Metadata = static_cast<TRestGeant4Metadata*>(inputRun.GetMetadataClass("TRestGeant4Metadata"));
  const auto sensitiveVolumeName = G4Metadata->GetSensitiveVolume();
  const auto sensitiveVolID = G4Metadata->GetGeant4GeometryInfo().GetIDFromVolume(sensitiveVolumeName);

  TRestTrackEvent* trackEvent = static_cast<TRestTrackEvent*>(inputRun.GetInputEvent());
  TRestGeant4Event* g4Event = nullptr;
  inputRun.GetEventTree()->SetBranchAddress("TRestGeant4EventBranch",&g4Event);
  TRestRawSignalEvent* rawSignalEvent = nullptr;
  inputRun.GetEventTree()->SetBranchAddress("TRestRawSignalEventBranch",&rawSignalEvent);
  TRestDetectorHitsEvent* hitsEvent = nullptr;
  inputRun.GetEventTree()->SetBranchAddress("TRestDetectorHitsEventBranch",&hitsEvent);

  TH2F *XZGeant4 = new TH2F ("XZGeant4","XZGeant4",nChannelsPerAxis,0,chamberSize,nChannelsPerAxis,-1*chamberSize/2.,chamberSize/2.);
  TH2F *YZGeant4 = new TH2F ("YZGeant4","YZGeant4",nChannelsPerAxis,0,chamberSize,nChannelsPerAxis,-1*chamberSize/2.,chamberSize/2.);
  TH2F *XZHits = new TH2F ("XZHits","XZHits",nChannelsPerAxis,0,chamberSize,nChannelsPerAxis,-1*chamberSize/2.,chamberSize/2.);
  XZHits->GetXaxis()->SetTitle("Z (mm)");
  XZHits->GetYaxis()->SetTitle("X (mm)");
  TH2F *YZHits = new TH2F ("YZHits","YZHits",nChannelsPerAxis,0,chamberSize,nChannelsPerAxis,-1*chamberSize/2.,chamberSize/2.);
  YZHits->GetXaxis()->SetTitle("Z (mm)");
  YZHits->GetYaxis()->SetTitle("Y (mm)");

  TRestAnalysisTree* anaTree = inputRun.GetAnalysisTree();
  const auto maxEnADC =  anaTree->GetMaximum("totalAmplitude");
  const auto maxEnG4 =  anaTree->GetMaximum("totalEDepG4");

  spectraG4 = new TH1F ("spectraG4","spectraG4",2000,0,maxEnG4*1.1);
  spectraADC = new TH1F ("spectraADC","spectraADC",2000,0,maxEnADC*1.1);
  G4vsADC = new TH2F ("G4vsADC","G4vsADC",500,0,maxEnG4*1.1,500,0,maxEnADC*1.1);

  TCanvas *can1 = new TCanvas("can1","can1");
  can1->Divide(2,1);
  TCanvas *can2 = new TCanvas("can2","can2");
  can2->Divide(2,1);
  TCanvas *can3 = new TCanvas("can3","can3");
  can3->Divide(2,1);

    for(int i=0;i<inputRun.GetEntries();i++){
      inputRun.GetEntry(i);

      if(interactive){
        XZGeant4->Reset();
        YZGeant4->Reset();
        XZHits->Reset();
        YZHits->Reset();
      }

      const auto nTracks = g4Event->GetNumberOfTracks();
      double totalEDepQF = 0;
      if(nTracks<=0)continue;
        for (unsigned int trackIndex = 0; trackIndex < nTracks; trackIndex++) {
          const auto trackG4 = g4Event->GetTrackPointer(trackIndex);
          const std::string particleName = trackG4->GetParticleName().Data();

          double quenching = 1;
          auto qF = particleQuenchingMap.find(particleName);
          if(qF != particleQuenchingMap.end()){
            quenching = qF->second;
          }
          const auto hits = trackG4->GetHits();
          const auto nHits = hits.GetNumberOfHits();
          //cout<<particleName<<" "<<nHits<<endl;
          if(nHits<=0)continue;
            for (unsigned int n = 0; n < nHits; n++) {
              const auto energy = hits.GetEnergy(n)*quenching;
              totalEDepQF += energy;
              if(interactive){
              const auto pos = hits.GetPosition(n);
                for(int p=0;p<energy;p++){
                  YZGeant4->Fill(pos.Z(),pos.Y());
                  XZGeant4->Fill(pos.Z(),pos.X());
                }
              }
            }
         }

        int totalEnADC =0;
        for(int n=0;n <hitsEvent->GetNumberOfHits();n++){
          const int nPh = hitsEvent->GetEnergy(n);
          const auto pos = hitsEvent->GetPosition(n);
          const auto type = hitsEvent->GetType(n);
          totalEnADC += nPh;
            if(type == REST_HitType::XZ){
              if(interactive)for(int p=0;p<nPh;p++)XZHits->Fill(pos.Z(),pos.X());
            } else if (type == REST_HitType::YZ){
              if(interactive)for(int p=0;p<nPh;p++)YZHits->Fill(pos.Z(),pos.Y());
            }
        }

       spectraG4->Fill(totalEDepQF);
       spectraADC->Fill(totalEnADC);
       G4vsADC->Fill(totalEDepQF,totalEnADC);

        std::vector<Int_t> sXIDs;
        std::vector<Int_t> sYIDs;
          if(interactive){
            for (int s = 0; s < rawSignalEvent->GetNumberOfSignals(); s++) {
              TRestRawSignal* sgnl = rawSignalEvent->GetSignal(s);
              const int sID = sgnl->GetSignalID();
              if(sID >=nChannelsPerAxis*nChannelsPerAxis)sYIDs.push_back(sID);
              else sXIDs.push_back(sID);
            }
          }

       if(interactive){

         can3->cd(1);
         rawSignalEvent->DrawSignals((TPad*)can3->cd(1),sXIDs);
         can3->cd(2);
         rawSignalEvent->DrawSignals((TPad*)can3->cd(2),sYIDs);
         can3->Update();

          can1->cd(1);
          XZGeant4->Draw("COLZ");
          can1->cd(2);
          YZGeant4->Draw("COLZ");
          can1->Update();

          can2->cd(1);
          XZHits->Draw("COLZ");
          can2->cd(2);
          YZHits->Draw("COLZ");
          can2->Update();
        
          char str[200];
          bool ext = false;
          std::unique_ptr<TTimer> timer (new TTimer("gSystem->ProcessEvents();", 500, kFALSE) );
          do {
            std::cout<<"Type 'n' for next event or 'q' to quit interactive mode "<<std::endl;
            timer->TurnOn();
            timer->Reset();
            scanf("%s",str);
            timer->TurnOff();
            if(strcmp("n",str) == 0)ext=true;
            if(strcmp("q",str) == 0){ext=true;interactive=false;}
          } while (!ext);
        }
    }

  TCanvas *can4 = new TCanvas("can4","can4");
  can4->Divide(1,3);
  can4->cd(1);
  spectraG4->Draw();
  can4->cd(2);
  spectraADC->Draw();
  can4->cd(3);
  G4vsADC->Draw("COLZ");
  can4->Update();

  bool ext=false;
  char str[200];
  std::unique_ptr<TTimer> timer (new TTimer("gSystem->ProcessEvents();", 50, kFALSE) );
    do {
      std::cout<<"Type 'q' to quit "<<std::endl;
      timer->TurnOn();
      timer->Reset();
      scanf("%s",str);
      timer->TurnOff();
      if(strcmp("q",str) == 0){ext=true;}
    } while (!ext);
}

