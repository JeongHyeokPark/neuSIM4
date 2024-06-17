#include <G4ParticleDefinition.hh>
#include <G4VProcess.hh>
#include <G4Track.hh>
#include <G4EventManager.hh>

#include "TrackingAction.hh"
#include "SteppingAction.hh"
#include "EventAction.hh"


TrackingAction::TrackingAction()
{
}

void  TrackingAction::PreUserTrackingAction( const G4Track *  track )
{
  SteppingAction* steppingAction = (SteppingAction*) G4EventManager::GetEventManager()->GetUserSteppingAction();
  EventAction* eventAction = (EventAction*) G4EventManager::GetEventManager()->GetUserEventAction();

  if( track->GetParentID() == 0 ) steppingAction->SetVirtexEnergy( track->GetVertexKineticEnergy() );
  if( track->GetParentID() == 0 ) eventAction->SetVirtexEnergy( track->GetVertexKineticEnergy() );

    G4bool fKSCIN = true;

  G4double fSwitchEnergy= 110*MeV;
  G4double KineticEnergy = track->GetKineticEnergy(); // Incident Neutron energy in MeV Unit
  G4double CoeA = 1./(fSwitchEnergy-80.0);
  G4double CoeB = 1. - CoeA*fSwitchEnergy;
  G4double Prob = 0.;
  if( KineticEnergy > fSwitchEnergy ) Prob = 1.;
  else if( KineticEnergy > 80. ) Prob = CoeA*KineticEnergy + CoeB;

  if( G4UniformRand() >= Prob ) fKSCIN=true;
  else fKSCIN=false;

  eventAction->SetKSCINswitch( fKSCIN );

}
