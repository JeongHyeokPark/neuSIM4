#include "SteppingAction.hh"

#include "G4Event.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4EventManager.hh"
#include "G4ParticleDefinition.hh"
#include "G4HadronicProcess.hh"
#include "G4DataInterpolation.hh"

#include "G4Exp.hh"

SteppingAction::SteppingAction(G4bool PSDOption)
  : G4UserSteppingAction()
{
  fSwitchPSD = PSDOption;
}

SteppingAction::~SteppingAction()
{
}

void SteppingAction::UserSteppingAction(const G4Step* step)
{
  analysisManager = G4AnalysisManager::Instance();
  eventAction = (EventAction*) G4EventManager::GetEventManager()->GetUserEventAction();

  // Saving Data
  //G4int eventID = G4RunManager::GetRunManager() -> GetCurrentEvent() -> GetEventID();
  //G4int trackID = step -> GetTrack() -> GetTrackID();
  //G4int parentID = step -> GetTrack() -> GetParentID();
  //G4int volumeID = step -> GetTrack() -> GetVolume() -> GetCopyNo();
  G4int pdg = step -> GetTrack() -> GetDefinition() -> GetPDGEncoding();
  G4double totalEdep = step -> GetTotalEnergyDeposit();
  G4double preKE = step -> GetPreStepPoint() -> GetKineticEnergy();

  // Define boolean
  G4bool IsNE213 = step->GetTrack()->GetMaterial()->GetName() == "NE213";
  G4bool IsNeutron = (pdg==2112);


  // -----------------------------------Calculate And Save LightOutput--------------------------------
  G4double lights = 0.;
  if( IsNE213 && !IsNeutron )
  {
    G4double LightOutputInThisStep = CalcSCINFULLightOutput( pdg, preKE ) - CalcSCINFULLightOutput( pdg, preKE-totalEdep );
    lights = LightOutputInThisStep;

    eventAction->AccumulateLights( lights );
  }
  // -----------------------------------Calculate And Save LightOutput--------------------------------


}

G4double SteppingAction::CalcSCINFULLightOutput( G4int pID, G4double Energy )
{

  if( pID == 2112 ) return 0;
  //if( !fSwitchPSD && pID == 11 ) return Energy;
  if( pID == 11 ) return Energy;

  static G4DataInterpolation* ProtonLight = new G4DataInterpolation( ENE, HYDL, 127, 0, 0 );
  static G4DataInterpolation* DeuteronLight = new G4DataInterpolation( ENE, Dlight, 127, 0, 0 );
  static G4DataInterpolation* AlphaLight = new G4DataInterpolation( ENE, ALPL, 127, 0, 0 );
  static G4DataInterpolation* CarbonLight = new G4DataInterpolation( ENE, CARL, 127, 0, 0 );

  G4double LightOutput = 0;
  if(Energy < 0) return LightOutput;

  if(std::abs(pID) == 211) // pions(+ & -)
  {
    //return 0.;
    LightOutput = -4.9008+0.82915*Energy;
  }
  if(pID == 2212) //Proton
  {
    if(Energy > 26) LightOutput = 0.81*Energy - 2.43*(1.0 - G4Exp(-0.29 * Energy)); // SCINFUL-QMD
    else LightOutput = ProtonLight->CubicSplineInterpolation(Energy)*1.25;
  }
  if( pID >= 1000010020 && pID < 1000010030 ) //Deuteron
  {
    if(Energy > 10) LightOutput = 0.74*Energy - 3.45*(1.0 - G4Exp(-0.20 * Energy)); // SCINFUL-QMD
    else LightOutput = DeuteronLight->CubicSplineInterpolation(Energy)*1.25;
  }
  if( pID >= 1000010030 && pID < 1000010040 ) //Triton
  {
    if(Energy > 10) LightOutput = 0.8*(0.74*Energy - 3.45*(1.0 - G4Exp(-0.20 * Energy))); //SCINFUL-QMD
    else LightOutput = 0.8*DeuteronLight->CubicSplineInterpolation(Energy)*1.25;

    LightOutput = DeuteronLight->CubicSplineInterpolation(Energy)*1.25*0.85;
  }
  if( pID >= 1000020030 && pID < 1000020040 ) //3He
  {
    if(Energy > 5) LightOutput = 1.25*(0.51*Energy - 6.42*(1.0 - G4Exp(-0.08 * Energy)));
    else LightOutput = 1.25*AlphaLight->CubicSplineInterpolation(Energy)*1.25;

    return 1.25*AlphaLight->CubicSplineInterpolation(Energy)*1.25;
  }
  if( pID >= 1000020040 && pID < 1000020050 ) //Alpha
  {
    if(Energy > 5) LightOutput = 0.51*Energy - 6.42*(1.0 - G4Exp(-0.08 * Energy));
    else LightOutput = AlphaLight->CubicSplineInterpolation(Energy)*1.25;
  }
  // ION LightOutput
  if(pID >= 1000030500 && pID < 1000036999) // Lithium
  {
    LightOutput = (2.6-0.006*Energy) * CarbonLight->CubicSplineInterpolation(Energy)*1.25;
  }
  if(pID >= 1000040070 && pID < 1000040129) // Beryllium
  {
    LightOutput = 1.33*CarbonLight->CubicSplineInterpolation(Energy)*1.25;
  }
  if(pID >= 1000050070 && pID < 1000050159) // Boron 
  {
    LightOutput = 1.2*CarbonLight->CubicSplineInterpolation(Energy)*1.25;
  }
  if(pID >= 1000060070 && pID < 1000069999) // Carbon
  {
    LightOutput = CarbonLight->CubicSplineInterpolation(Energy)*1.25;
  }


  return LightOutput;
}
