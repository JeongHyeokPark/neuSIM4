#include "NxQMDSystem.hh"
#include <iomanip>

NxQMDSystem::NxQMDSystem()
{
  std::setprecision( 12 );
   participants.clear();
   numberOfCollision = 0;
}



NxQMDSystem::~NxQMDSystem()
{
   this->Clear();
}


// Insert nucleus to current system;
void NxQMDSystem::SetSystem ( NxQMDSystem* nucleus , G4ThreeVector dp , G4ThreeVector dr )
{
   std::vector< NxQMDParticipant* >::iterator it; 
   for ( it = nucleus->participants.begin() ; it != nucleus->participants.end() ; it++ ) 
   {
      G4ThreeVector r = (*it)->GetPosition() + dr;
      (*it)->SetPosition ( r );
      G4ThreeVector p = (*it)->GetMomentum() + dp;
      (*it)->SetMomentum ( p );
      this->SetParticipant( *it );
   }
}

void NxQMDSystem::SubtractSystem ( NxQMDSystem* nucleus )
{
   
   for ( G4int i = 0 ; i < nucleus->GetTotalNumberOfParticipant() ; i++ )
   {
      participants.erase ( std::find ( participants.begin() , participants.end() , nucleus->GetParticipant( i ) ) );
   }
}

void NxQMDSystem::Clear ()
{
   for ( G4int i = 0 ; i < this->GetTotalNumberOfParticipant() ; i++ )
   {
      delete participants[i];
   }
   participants.clear();
}



void NxQMDSystem::ShowParticipants()
{
   //store orginal precision
   std::ios::fmtflags oldform = G4cout.flags();

   G4ThreeVector p_sum( 0.0 );
   std::vector< NxQMDParticipant* >::iterator it; 
   G4cout << "Momentum and Position of each participant " << G4endl; 
   G4int i = 0; 
   for ( it = participants.begin() ; it != participants.end() ; it++ ) 
   { 
      G4cout << i
             << " " 
             << (*it)->GetDefinition()->GetParticleName() 
             << " " 
             << std::setprecision( 8 )
             << (*it)->GetMomentum()
             << " " 
             << (*it)->GetPosition() 
             << G4endl;
      p_sum += (*it)->GetMomentum();
      i++;
   }
   G4cout << "Sum upped Momentum and its mag " << p_sum << " " << p_sum.mag() << G4endl;

   //restore orginal precision
   G4cout.flags( oldform );
}



void NxQMDSystem::InsertParticipant ( NxQMDParticipant* particle , G4int n )
{

   if ( (size_t) n > participants.size()+1 )
      G4cout << "NxQMDSystem::InsertParticipant size error" << G4endl;

   std::vector< NxQMDParticipant* >::iterator it; 
   it = participants.begin();

   for ( G4int i = 0; i < n ; i++ )
      it++;

   participants.insert( it, particle );
}
