#include <numeric>

#include "NxQMDNucleus.hh"
#include "G4Pow.hh"
#include "G4SystemOfUnits.hh"
#include "G4Proton.hh"
#include "G4Neutron.hh"
#include "G4NucleiProperties.hh"
#include "G4HadronicException.hh"

NxQMDNucleus::NxQMDNucleus()
{
  std::setprecision( 12 );
   NxQMDParameters* parameters = NxQMDParameters::GetInstance();
   hbc = parameters->Get_hbc();
   
   jj = 0; // will be calcualted in CalEnergyAndAngularMomentumInCM;
   potentialEnergy = 0.0; // will be set through set method 
   excitationEnergy = 0.0;
}



//NxQMDNucleus::~NxQMDNucleus()
//{
//   ;
//}


G4LorentzVector NxQMDNucleus::Get4Momentum()
{
   G4LorentzVector p( 0 );
   std::vector< NxQMDParticipant* >::iterator it; 
   for ( it = participants.begin() ; it != participants.end() ; it++ ) 
   {
      p += (*it)->Get4Momentum();   
      //G4cout << (*it)->Get4Momentum() << " " << p << G4endl;
   }

   return p;
}



G4int NxQMDNucleus::GetMassNumber()
{

   G4int A = 0; 
   std::vector< NxQMDParticipant* >::iterator it; 
   for ( it = participants.begin() ; it != participants.end() ; it++ ) 
   {
      if ( (*it)->GetDefinition() == G4Proton::Proton() 
        || (*it)->GetDefinition() == G4Neutron::Neutron() ) 
         A++; 
   }

   /*
   if ( A == 0 ) {
      throw G4HadronicException(__FILE__, __LINE__, "NxQMDNucleus has the mass number of 0!");
   }
   */

   return A;
}



G4int NxQMDNucleus::GetAtomicNumber()
{
   G4int Z = 0; 
   std::vector< NxQMDParticipant* >::iterator it; 
   for ( it = participants.begin() ; it != participants.end() ; it++ ) 
   {
      if ( (*it)->GetDefinition() == G4Proton::Proton() ) 
         Z++; 
   }
   return Z;
}



G4double NxQMDNucleus::GetNuclearMass()
{

   G4double mass = G4NucleiProperties::GetNuclearMass( GetMassNumber() , GetAtomicNumber() );
   
   if ( mass == 0.0 )
   {

      G4int Z = GetAtomicNumber();
      G4int A = GetMassNumber();
      G4int N = A - Z;

// Weizsacker-Bethe 

      G4double Av = 16*MeV; 
      G4double As = 17*MeV; 
      G4double Ac = 0.7*MeV; 
      G4double Asym = 23*MeV; 

      G4double BE = Av * A 
                  - As * G4Pow::GetInstance()->A23 ( G4double ( A ) ) 
                  - Ac * Z*Z/G4Pow::GetInstance()->A13 ( G4double ( A ) )
                  - Asym * ( N - Z )* ( N - Z ) / A; 

      mass = Z * G4Proton::Proton()->GetPDGMass() 
           + N * G4Neutron::Neutron()->GetPDGMass()
           - BE;

   }

   return mass;
}



void NxQMDNucleus::CalEnergyAndAngularMomentumInCM()
{

   //G4cout << "CalEnergyAndAngularMomentumInCM " << this->GetAtomicNumber() << " " << GetMassNumber() << G4endl;

   G4double gamma = Get4Momentum().gamma();
   G4ThreeVector beta = Get4Momentum().v()/ Get4Momentum().e();

   G4ThreeVector pcm0( 0.0 ) ;

   G4int n = GetTotalNumberOfParticipant();
   pcm.resize( n );

   for ( G4int i= 0; i < n ; i++ ) 
   {
      G4ThreeVector p_i = GetParticipant( i )->GetMomentum();

      G4double trans = gamma / ( gamma + 1.0 ) * p_i * beta; 
      pcm[i] = p_i - trans*beta;

      pcm0 += pcm[i];
   }

   pcm0 = pcm0 / double ( n );

   //G4cout << "pcm0 " << pcm0 << G4endl;

   for ( G4int i= 0; i < n ; i++ ) 
   {
      pcm[i] += -pcm0;
      //G4cout << "pcm " << i << " " << pcm[i] << G4endl;
   }


   G4double tmass = 0;
   G4ThreeVector rcm0( 0.0 ) ;
   rcm.resize( n );
   es.resize( n );

   for ( G4int i= 0; i < n ; i++ ) 
   {
      G4ThreeVector ri = GetParticipant( i )->GetPosition();
      G4double trans = gamma / ( gamma + 1.0 ) * ri * beta; 
      //G4double trans = gamma * gamma / ( gamma + 1.0 ) * ri * beta; 

      //es[i] = std::sqrt ( G4Pow::GetInstance()->powN ( GetParticipant( i )->GetMass() , 2 ) + pcm[i]*pcm[i] );
      es[i] = std::sqrt ( G4Pow::GetInstance()->powN ( GetParticipant( i )->GetDem() , 2 ) + pcm[i]*pcm[i] );

      rcm[i] = ri + trans*beta;

      rcm0 += rcm[i]*es[i];

      tmass += es[i];
   }

   rcm0 = rcm0/tmass;

   for ( G4int i= 0; i < n ; i++ ) 
   {
      rcm[i] += -rcm0;
      //G4cout << "rcm " << i << " " << rcm[i] << G4endl;
   }

// Angluar momentum

   G4ThreeVector rl ( 0.0 ); 
   for ( G4int i= 0; i < n ; i++ ) 
   {
      rl += rcm[i].cross ( pcm[i] );
   }

   jj = int ( std::sqrt ( rl*rl ) / hbc + 0.5 );


// kinetic energy per nucleon in CM

   G4double totalMass = 0.0;
   for ( G4int i= 0; i < n ; i++ ) 
   {
      // following two lines are equivalent
      //totalMass += GetParticipant( i )->GetDefinition()->GetPDGMass()/GeV;
      //totalMass += GetParticipant( i )->GetMass();
      totalMass += GetParticipant( i )->GetDem();
   }

   //G4double kineticEnergyPerNucleon = ( std::accumulate ( es.begin() , es.end() , 0.0 ) - totalMass )/n;

// Total (not per nucleion ) Binding Energy 
   G4double bindingEnergy =  ( std::accumulate ( es.begin() , es.end() , 0.0 ) -totalMass ) + potentialEnergy;

   //G4cout << "KineticEnergyPerNucleon in GeV " << kineticEnergyPerNucleon << G4endl;
   //G4cout << "Nucleus : A = " << GetMassNumber() << " Z = " << GetAtomicNumber() << G4endl;
   //G4cout << "KineticEnergySum in GeV " << std::accumulate ( es.begin() , es.end() , 0.0 ) - totalMass << G4endl;
   //G4cout << "PotentialEnergy in GeV " << potentialEnergy << G4endl;
   //G4cout << "BindingEnergy in GeV " << bindingEnergy << G4endl;
   //G4cout << "G4BindingEnergy in GeV " << G4NucleiProperties::GetBindingEnergy( GetMassNumber() , GetAtomicNumber() )/GeV << G4endl;

   excitationEnergy = bindingEnergy + G4NucleiProperties::GetBindingEnergy( GetMassNumber() , GetAtomicNumber() )/GeV;
   //G4cout << excitationEnergy << " " << bindingEnergy << " " << G4NucleiProperties::GetBindingEnergy( GetMassNumber() , GetAtomicNumber() )/GeV << G4endl;
   //excitationEnergy = bindingEnergy + BindingEnergy( GetAtomicNumber(), GetMassNumber() - GetAtomicNumber() )/1000.0;
   //G4cout << "excitationEnergy in GeV " << excitationEnergy << G4endl;
   if ( excitationEnergy < 0 ) excitationEnergy = 0.0; 

}

G4double NxQMDNucleus::BindingEnergy( G4int Z, G4int N )
{
  G4double bvol = 15.56;
  G4double bsur = 17.23;
  G4double bsym = 46.57;
  G4double coul = 1.2;

  G4double eliq = 0.0;


  if( N + Z <= 1 ) return eliq;


  G4double MM = N + Z;
  G4double a  = 1.0 * N + Z;
  G4double rc = 1.24 * std::pow( a, 1./3.);


  eliq = ( bvol * a - bsur * std::pow( a, 2./3. ) - bsym / 2. * ( N - Z ) * ( N - Z ) / a - 3./5. * Z * coul * Z * coul / rc );

  if( MM ==  2 && Z ==  1 ) eliq = 1.11 * a;
  if( MM ==  3 && Z ==  1 ) eliq = 2.83 * a;
  if( MM ==  3 && Z ==  2 ) eliq = 2.57 * a;
  if( MM ==  4 && Z ==  1 ) eliq = 1.40 * a;
  if( MM ==  4 && Z ==  2 ) eliq = 7.07 * a;
  if( MM ==  4 && Z ==  3 ) eliq = 1.20 * a;
  if( MM ==  5 && Z ==  2 ) eliq = 5.48 * a;
  if( MM ==  5 && Z ==  3 ) eliq = 5.27 * a;
  if( MM ==  6 && Z ==  4 ) eliq = 4.49 * a;
  if( MM ==  6 && Z ==  2 ) eliq = 4.88 * a;
  if( MM ==  6 && Z ==  3 ) eliq = 5.33 * a;
  if( MM ==  8 && Z ==  4 ) eliq = 7.06 * a;
  if( MM == 11 && Z ==  3 ) eliq = 4.14 * a;
  if( MM == 12 && Z ==  6 ) eliq = 7.68 * a;
  if( MM == 16 && Z ==  8 ) eliq = 7.98 * a;

  return eliq;
}
