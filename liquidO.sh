# LiquidScintillator-HC+10%Pb, LiquidScintillator-HC+10%Pb+0.1%B
export CHAMBER_MATERIAL="LiquidScintillator-HC+10%Pb+0.1%B"
# mm
export CHAMBER_SIZE=2000
# mm
export COVER_SIZE=5
# CosmicNeutrons, SolarAxions5MeV, SNAxionsANN, SNAxionsAPI
export GENERATOR="CosmicNeutrons"

export NEVENTS=1000

restG4 liquidO.rml

