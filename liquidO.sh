# LiquidScintillator-HC+10%Pb, LiquidScintillator-HC+10%Pb+0.1%B, LiquidScintillator-HC+5%Pb+0.1%B, LiquidScintillator-HC+5%Pb+0.1%Cd
export CHAMBER_MATERIAL="LiquidScintillator-HC+10%Pb"
# mm
export CHAMBER_SIZE=1500
# mm
export COVER_SIZE=0.1
# CosmicNeutrons, CosmicMuons, SolarAxions5MeV, SNAxionsANN, SNAxionsAPI, Gammas
export GENERATOR="Gammas"

export ENERGY="5.5"

export NEVENTS=1000

restG4 IAXO_liquidO.rml

