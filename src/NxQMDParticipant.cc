#include "NxQMDParticipant.hh"
#include "G4Pow.hh"
#include "G4SystemOfUnits.hh"

NxQMDParticipant::NxQMDParticipant( const G4ParticleDefinition* pd , G4ThreeVector p , G4ThreeVector r )
: definition ( pd )
, momentum ( p )
, position ( r )
, projectile ( false )
, target ( false )
, hit ( false )
{
  std::setprecision( 12 );
  fDem = definition->GetPDGMass()/CLHEP::GeV;
  iNuc = definition->GetBaryonNumber(); 

  if( pd->GetParticleName() == "proton" ) fDem = 0.9383;
  if( pd->GetParticleName() == "neutron" ) fDem = 0.9383;
}



NxQMDParticipant::~NxQMDParticipant()
{
   ;
}



G4LorentzVector NxQMDParticipant::Get4Momentum()
{
   //G4LorentzVector p4 ( momentum , std::sqrt ( G4Pow::GetInstance()->powN ( definition->GetPDGMass()/GeV , 2 ) + momentum*momentum ) );
   G4LorentzVector p4 ( momentum , std::sqrt ( G4Pow::GetInstance()->powN ( fDem , 2 ) + momentum*momentum ) );
   return p4;
}
