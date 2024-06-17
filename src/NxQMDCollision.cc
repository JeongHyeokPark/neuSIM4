#include "NxQMDCollision.hh"
#include "G4Scatterer.hh"
#include "G4ParticleTable.hh"
#include "G4Pow.hh"
#include "G4Exp.hh"
#include "G4Log.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"

NxQMDCollision::NxQMDCollision()
  : fdeltar ( 4.0 )
  , fbcmax0 ( 1.323142 ) // NN maximum impact parameter
  , fbcmax1 ( 2.523 )    // others maximum impact parameter
  , sig0 ( 55 )   // NN cross section
  , sig1 ( 200 )  // others cross section
    , fepse ( 0.0001 )
{
  //These two pointers will be set through SetMeanField method
  theSystem=NULL;
  theMeanField=NULL;

  std::setprecision( 12 );
}


NxQMDCollision::~NxQMDCollision()
{
}


void NxQMDCollision::CalKinematicsOfBinaryCollisions( G4double dt )
{
  deltaT = dt; 

  G4int n = theSystem->GetTotalNumberOfParticipant(); 
  //081118
  //G4int nb = 0;
  for ( G4int i = 0 ; i < n ; i++ )
  {
    theSystem->GetParticipant( i )->UnsetHitMark();
    theSystem->GetParticipant( i )->UnsetHitMark();
  }


  // ------------------------------------------------------------- PIONEM ---------------------------------------------------
  for ( G4int i = 0 ; i < n ; i++ )
  {
    PionEmission( i, dt );
  }  
  // ------------------------------------------------------------- PIONEM ---------------------------------------------------


  n = theSystem->GetTotalNumberOfParticipant(); 

  //081118
  //for ( G4int i = 1 ; i < n ; i++ )
  // ------------------------------------------------------------- RELCOL ---------------------------------------------------
  for ( G4int i = 1 ; i < theSystem->GetTotalNumberOfParticipant() ; i++ )
  {

    //std::cout << "Collision i " << i << std::endl;
    //if ( theSystem->GetParticipant( i )->IsThisHit() ) continue; 

    G4ThreeVector ri =  theSystem->GetParticipant( i )->GetPosition();
    G4LorentzVector p4i =  theSystem->GetParticipant( i )->Get4Momentum();
    G4double rmi =  theSystem->GetParticipant( i )->GetMass();
    const G4ParticleDefinition* pdi =  theSystem->GetParticipant( i )->GetDefinition();
    if(pdi->GetPDGMass() > 1*GeV) rmi =  theSystem->GetParticipant( i )->GetDem();
    if( rmi > 0.2 && rmi < 0.94 ) rmi = rmass;

    //090331 gamma 
    if ( pdi->GetPDGMass() == 0.0 ) continue;

    for ( G4int j = 0 ; j < i ; j++ )
    {

      // Do not allow collision between nucleons in target/projectile til its first collision.
      if ( theSystem->GetParticipant( i )->IsThisProjectile() )
      {
        if ( theSystem->GetParticipant( j )->IsThisProjectile() ) continue;
      }
      else if ( theSystem->GetParticipant( i )->IsThisTarget() )
      {
        if ( theSystem->GetParticipant( j )->IsThisTarget() ) continue;
      }

      // avoid second collisions for the same pairs
      if( theSystem->GetParticipant( i )->GetiNun() == j 
          && theSystem->GetParticipant( j )->GetiNun() == i ) continue;

      G4ThreeVector rj =  theSystem->GetParticipant( j )->GetPosition();
      G4LorentzVector p4j =  theSystem->GetParticipant( j )->Get4Momentum();
      G4double rmj =  theSystem->GetParticipant( j )->GetMass();
      const G4ParticleDefinition* pdj =  theSystem->GetParticipant( j )->GetDefinition();
      if(pdj->GetPDGMass() > 1*GeV) rmj =  theSystem->GetParticipant( j )->GetDem();
      if( rmj > 0.2 && rmj < 0.94 ) rmj = rmass;

      // avoid mesons
      if( rmi < 0.2 || rmj < 0.2 ) continue;
      //090331 gamma 
      if ( pdj->GetPDGMass() == 0.0 ) continue;

      G4double rr2 = theMeanField->GetRR2( i , j );

      //       Here we assume elab (beam momentum less than 5 GeV/n )
      if ( rr2 > fdeltar*fdeltar ) continue;

      //G4double s = (p4i+p4j)*(p4i+p4j);
      //G4double srt = std::sqrt ( s );

      G4double srt = std::sqrt( (p4i+p4j)*(p4i+p4j) );

      G4double cutoff = 0.0;
      G4double fbcmax = 0.0;
      //110617 fix for gcc 4.6 compilation warnings 
      G4double sig = 0.0;

      if ( rmi < 0.94 && rmj < 0.94 ) 
      {
        //          nucleon or pion case
        cutoff = rmi + rmj + 0.02; 
        fbcmax = fbcmax0;

        sig = sig0;
      }
      else
      {
        cutoff = rmi + rmj; 
        fbcmax = fbcmax1;

        sig = sig1;
      }

      //std::cout << "Collision cutoff " << i << " " << j << " " << cutoff << std::endl;
      if ( srt < cutoff ) continue; 

      G4ThreeVector dr = ri - rj;
      G4double rsq = dr*dr;

      G4double pij = p4i*p4j; 
      G4double pidr = p4i.vect()*dr;
      G4double pjdr = p4j.vect()*dr;

      G4double aij = 1.0 - ( rmi*rmj /pij ) * ( rmi*rmj /pij ); 
      G4double bij = pidr / rmi - pjdr*rmi/pij;
      G4double cij = rsq + ( pidr / rmi ) * ( pidr / rmi );
      G4double brel = std::sqrt ( std::abs ( cij - bij*bij/aij ) );

      if ( brel > fbcmax ) continue;

      G4double bji = -pjdr/rmj + pidr * rmj /pij;

      G4double ti = ( pidr/rmi - bij / aij ) * p4i.e() / rmi;
      G4double tj = (-pjdr/rmj - bji / aij ) * p4j.e() / rmj;


      if ( std::abs ( ti + tj ) > deltaT ) continue;

      G4ThreeVector beta = ( p4i + p4j ).boostVector();
      G4double gamma = 1/ std::sqrt(1-beta.mag2());

      G4LorentzVector p = p4i;
      G4LorentzVector p4icm = p.boost( p.findBoostToCM ( p4j ) );
      G4ThreeVector pcm = p4icm.vect();

      G4double prcm = pcm.mag();


      if ( prcm <= 0.00001 ) continue; 

      G4int inuc = theSystem->GetParticipant( i )->GetNuc();
      G4int jnuc = theSystem->GetParticipant( j )->GetNuc();

      G4bool energetically_forbidden = false;


      energetically_forbidden = !( CalFinalStateOfTheBinaryCollisionJQMD ( sig , cutoff , pcm , prcm , srt, beta , gamma , i , j ) ); // JQMD Elastic 


      // CHECK PAULI BLOCK
      G4bool pauli_blocked = false;
      if ( theMeanField->IsPauliBlocked ( i ) == true || theMeanField->IsPauliBlocked ( j ) == true ) pauli_blocked = true;

      if( pauli_blocked ) energetically_forbidden = true;

      if ( energetically_forbidden == true )
      {

        //G4cout << " energetically_forbidden  " << G4endl;
        //          Collsion not allowed then re enter orginal participants 
        //          Now only momentum, becasuse we only consider elastic scattering of nucleons

        theSystem->GetParticipant( i )->SetMomentum( p4i.vect() );
        theSystem->GetParticipant( i )->SetDefinition( pdi );
        //theSystem->GetParticipant( i )->SetPosition( ri );
        theSystem->GetParticipant( i )->SetNuc( inuc );

        theSystem->GetParticipant( j )->SetMomentum( p4j.vect() );
        theSystem->GetParticipant( j )->SetDefinition( pdj );
        //theSystem->GetParticipant( j )->SetPosition( rj );
        theSystem->GetParticipant( j )->SetNuc( jnuc );

        theMeanField->Cal2BodyQuantities( i ); 
        theMeanField->Cal2BodyQuantities( j ); 

      }
      else 
      {
        G4bool absorption = false; 

        // Check Pion Absorption

        if ( n == theSystem->GetTotalNumberOfParticipant()+1 ) absorption = true;
        if ( absorption ) 
        {
          //G4cout << "Absorption happend " << G4endl; 
          i = i-1; 
          n = n-1;
        } 


        //          Collsion allowed (really happened) 

        // Unset Projectile/Target flag

        theSystem->GetParticipant( i )->UnsetInitialMark();
        if ( !absorption ) theSystem->GetParticipant( j )->UnsetInitialMark();

        //theSystem->GetParticipant( i )->SetHitMark();
        //if ( !absorption ) theSystem->GetParticipant( j )->SetHitMark();

        theSystem->GetParticipant( i )->SetiNun( j );
        if( !absorption ) theSystem->GetParticipant( j )->SetiNun( i );

        theSystem->IncrementCollisionCounter();

        p4i = theSystem->GetParticipant( i )->Get4Momentum();
        rmi = theSystem->GetParticipant( i )->GetDem();


      }

    }

  }
  // ------------------------------------------------------------- RELCOL ---------------------------------------------------


}

void NxQMDCollision::PionEmission( G4int i, G4double dt )
{
  if( !theSystem->GetParticipant( i )->GetDefinition()->IsShortLived() ) return;

  //G4cout << "Pion Emission" << G4endl;
  G4double hbc = 0.1973;
  G4double dtmax = 40.0;
  G4double prmin = 0.0001;

  G4double frdp = 0.4;

  const G4ParticleDefinition* pdi = theSystem->GetParticipant( i )->GetDefinition();
  G4LorentzVector p4i = theSystem->GetParticipant( i )->Get4Momentum();
  //G4double rmi = theSystem->GetParticipant( i )->GetMass();
  G4double rmi = theSystem->GetParticipant( i )->GetDem();

  G4int iz1 = theSystem->GetParticipant( i )->GetChargeInUnitOfEplus();
  G4int in1 = theSystem->GetParticipant( i )->GetNuc();
  G4int id1 = -99;
  if( theSystem->GetParticipant( i )->GetDefinition()->GetParticleName().contains("delta") ) id1 = 2; // i-th particle = delta
  if( theSystem->GetParticipant( i )->GetDefinition()->GetParticleName().contains("N(1440)") ) id1 = 3; // i-th particle = N*

  // Keep Variables
  G4int iz1_org = iz1;
  G4int in1_org = in1;
  G4int id1_org = id1;
  G4double rmi_org = rmi;

  G4ThreeVector beta = -p4i.vect() / p4i.e();
  G4double betasq = beta*beta;
  G4double gamma = 1.0 / std::sqrt( 1.0 - betasq );

  G4double dt0 = dt / gamma;

  G4double dem1 = rmi;
  G4double dem2 = 0;
  G4double gam=0, fqrq=0;

  RESMAS(0, id1, 1, rmi, dem1, dem2, gam, fqrq);

  G4double w = std::exp( -dt0 * gam / hbc );

  if( dt <= dtmax && G4UniformRand() < w ) return;

  G4double dnmass = 0;
  G4int inid = 0;
  G4int idid = 0;
  if( id1 == 2 )
  {
    // Delta -> Nucleon + pi

    dnmass = rmass;
    inid = 1;
    idid = 1;
  }
  else if ( id1 == 3 )
  {
    if( ( rmi > rmass+2.0*pmass ) && ( G4UniformRand() < frdp ) )
    {
      // N* -> Delta + pi
      dem1 = rmass + pmass;
      dem2 = pmass;

      RESMAS(1, 2, 1, rmi, dem1, dem2, gam, fqrq);

      dnmass = dem1;
      inid = 0;
      idid = 2;
    }
    else
    {
      // N* -> Nucleon + pi
      dnmass = rmass;
      inid = 1;
      idid = 1;
    }
  }

  G4double epot = theMeanField->GetTotalPotential();

  G4double eini = epot + p4i.e();
  G4double etwo = p4i.e();

  G4double xx = G4UniformRand();

  G4int iz2 = 0;

  // Determine charges
  if( id1_org == 2 )
  {
    if( iz1_org == 2 )
    {
      iz1 = 1;
      iz2 = 1;
    }
    else if( iz1_org == -1 )
    {
      iz1 = 0;
      iz2 = -1;
    }
    else
    {
      if( xx > 0.66666667 )
      {
        iz2 = 2*iz1_org -1;
        iz1 = 1 - iz1_org;
      }
    }
  }
  else if( inid == 1 )
  {
    if( xx > 0.33333 )
    {
      iz2 = 2*iz1_org -1;
      iz1 = 1 - iz1_org;
    }
  }
  else
  {
    if( iz1_org == 1 )
    {
      if( xx < 0.5 )
      {
        iz1 = 2;
        iz2 = -1;
      }
      else if( xx < 0.66666667 )
      {
        iz1 = 0;
        iz2 = 1;
      }
      else
      {
        iz1 = 1;
        iz2 = 0;
      }
    }
    else
    {
      if( xx < 0.5 )
      {
        iz1 = -1;
        iz2 = 1;
      }
      else if( xx < 0.66666667 )
      {
        iz1 = 1;
        iz2 = -1;
      }
      else
      {
        iz1 = 0;
        iz2 = 0;
      }
    }
  }
  // End of determining charges
  // -----------------------------------------------------------------------
  //            the outgoing nucleon momentum : pcm(i) in the Delta cms
  //            and determine the pion position
  // -----------------------------------------------------------------------

  G4double pr = std::max( prmin, 0.25*( rmi*rmi - dnmass*dnmass - pmass*pmass )*( rmi*rmi - dnmass*dnmass - pmass*pmass ) - dnmass*dnmass * pmass*pmass );
  pr = std::sqrt( pr ) / rmi;

  G4double rr = 10.0;

  G4double xxp=0, yyp=0, zzp=0;
  while( rr < 0.001 || rr > 1.0 )
  {
    xxp = 1 - 2*G4UniformRand();
    yyp = 1 - 2*G4UniformRand();
    zzp = 1 - 2*G4UniformRand();
    rr = std::sqrt( xxp*xxp + yyp*yyp + zzp*zzp );
  }

  G4ThreeVector pcm( pr * xxp/rr, pr * yyp/rr, pr * zzp/rr );

  G4ThreeVector piPosition = theSystem->GetParticipant( i )->GetPosition();

  G4ThreeVector newMomentum( 0., 0., 0. );
  G4ThreeVector piMomentum( 0., 0., 0. );

  // Add pion and change i-th particle
  G4ParticleTable* ParticleTable = G4ParticleTable::GetParticleTable();
  const G4ParticleDefinition* piDef = nullptr;
  if( iz2 == -1 ) piDef = ParticleTable->FindParticle("pi-");
  else if( iz2 == 0 ) piDef = ParticleTable->FindParticle("pi0");
  else if( iz2 == 1 ) piDef = ParticleTable->FindParticle("pi+");

  theSystem->SetParticipant ( new NxQMDParticipant ( piDef , piMomentum/GeV , piPosition ) );
  G4int Pion = theSystem->GetTotalNumberOfParticipant() - 1;

  G4int iu1 = theSystem->GetParticipant( i )->GetiNun();

  theSystem->GetParticipant( i )->SetiNun( Pion );
  theSystem->GetParticipant( Pion )->SetiNun( i );

  theSystem->GetParticipant( i )->SetDem( dnmass );
  theSystem->GetParticipant( Pion )->SetDem( pmass );

  if( idid == 1 )
  {
    if( iz1 == 0 )
    {
      const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("neutron");
      theSystem->GetParticipant( i )->SetDefinition( pdi_new );
    }
    else if( iz1 == 1 )
    {
      const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("proton");
      theSystem->GetParticipant( i )->SetDefinition( pdi_new );
    }
    theSystem->GetParticipant( i )->SetNuc( 1 );
  }
  else if( idid == 2 )
  {
    if( iz1 == -1 ) // delta-
    {
      const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("delta-");
      theSystem->GetParticipant( i )->SetDefinition( pdi_new );
    }
    if( iz1 == 0 ) // delta0
    {
      const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("delta0");
      theSystem->GetParticipant( i )->SetDefinition( pdi_new );
    }
    if( iz1 == 1 ) // delta+
    {
      const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("delta+");
      theSystem->GetParticipant( i )->SetDefinition( pdi_new );
    }
    if( iz1 == 2 ) // delta++
    {
      const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("delta++");
      theSystem->GetParticipant( i )->SetDefinition( pdi_new );
    }
    theSystem->GetParticipant( i )->SetNuc( 0 );
  }

  G4bool isOK = false;

  for( G4int itry = 0; itry < 4; itry++ )
  {
    G4double eicm = std::sqrt( dnmass*dnmass + pcm.mag2() );
    G4double ejcm = std::sqrt( pmass*pmass + pcm.mag2() );
    G4double pibeta = pcm*beta;

    G4double trans = gamma * ( gamma*pibeta / ( gamma + 1 ) - eicm );
    newMomentum = beta*trans + pcm;

    trans = gamma * ( -gamma*pibeta / ( gamma + 1 ) - ejcm );
    piMomentum = beta*trans - pcm;

    theSystem->GetParticipant( i )->SetMomentum( newMomentum );
    theSystem->GetParticipant( Pion )->SetMomentum( piMomentum );

    theMeanField->Update();

    theMeanField->Cal2BodyQuantities( i );
    theMeanField->Cal2BodyQuantities( Pion );

    epot = theMeanField->GetTotalPotential();

    G4double ei = theSystem->GetParticipant( i )->Get4Momentum().e();
    G4double ej = theSystem->GetParticipant( Pion )->Get4Momentum().e();

    G4double efin = epot + ei + ej;

    if( std::abs( eini - efin ) > fepse )
    {
      G4double cona =  ( eini - efin + etwo ) / gamma;
      G4double fac2 = 1.0 / ( 4.0 * cona*cona * pr*pr ) *
        ( ( cona*cona - ( dnmass*dnmass + pmass*pmass ) )*( cona*cona - ( dnmass*dnmass + pmass*pmass ) )
          - 4.0 * dnmass*dnmass * pmass*pmass );

      if( fac2 > 0 )
      {
        G4double fact = std::sqrt( fac2 );
        pcm = pcm * fact;
      }
      else 
      {
        isOK = true;
        break; // goto 9000
      }
    }
    else 
    {
      isOK = true;
      break; // goto 9000
    }
  }

  G4bool pauliBlocked = false;
  if( dt < dtmax )
  {
    if( theMeanField->IsPauliBlocked( i ) == true ) pauliBlocked = true;
    //if( theMeanField->IsPauliBlocked( Pion ) == true ) pauliBlocked = true;
  }

  if( !(isOK && !pauliBlocked) ) // if not ok,
    {
      theSystem->GetParticipant( i )->SetDefinition( pdi );
      theSystem->GetParticipant( i )->SetMomentum( p4i.vect() );
      theSystem->GetParticipant( i )->SetDem( rmi_org );
      theSystem->GetParticipant( i )->SetNuc( in1_org );
      theSystem->GetParticipant( i )->SetiNun( iu1 );

      theSystem->DeleteParticipant( Pion );

      theMeanField->Update();

      theMeanField->Cal2BodyQuantities( i );
      //theMeanField->Cal2BodyQuantities( Pion );
    }
  /*
     else
     {
     theSystem->GetParticipant( i )->SetHitMark();
     theSystem->GetParticipant( Pion )->SetHitMark();
     }
   */
  //theSystem->ShowParticipants();

}

void NxQMDCollision::PionAbsorption( G4double dt )
{
  G4int n = theSystem->GetTotalNumberOfParticipant();
  G4int startOfPion = -1;

  for( G4int ii=0; ii<n; ii++ ) 
  {
    if( theSystem->GetParticipant( ii )->GetDefinition()->GetParticleName().contains("pi") ) 
    {
      startOfPion = ii;
      break;
    }
  }
  if( startOfPion == -1 ) return;

  for( G4int i = startOfPion; i < n; i++ )
  {
    G4bool ThisPionAbsorption = false;
    for( G4int j = 0; j < startOfPion-1; j++ )
    {
      if( ThisPionAbsorption ) continue;

      // Add pion absorption from JQMD
      G4bool absorption = false;
      G4bool energyOK = false;
      G4bool pauliOK = false;

      G4double delpi = 4.0;
      G4double pirr = 0.977;
      G4double pir0 = 2.07;
      G4double pir1 = 2.52;
      G4double pir2 = 1.49;

      G4double epot = 0;
      G4double eini = 0;
      G4double efin = 0;
      G4double pps = 0;

      G4ParticleTable* ParticleTable = G4ParticleTable::GetParticleTable();

      // Determine id for each particles
      G4int id1 = -1;
      G4int id2 = -1;
      if( theSystem->GetParticipant( i )->GetDefinition()->GetParticleSubType().contains("nucleon") ) id1 = 1; // i-th particle = nucleon
      if( theSystem->GetParticipant( j )->GetDefinition()->GetParticleSubType().contains("nucleon") ) id2 = 1; // j-th particle = nucleon
      if( theSystem->GetParticipant( i )->GetDefinition()->GetParticleName().contains("delta") ) id1 = 2; // i-th particle = delta
      if( theSystem->GetParticipant( j )->GetDefinition()->GetParticleName().contains("delta") ) id2 = 2; // j-th particle = delta
      if( theSystem->GetParticipant( i )->GetDefinition()->GetParticleName().contains("N(1440)") ) id1 = 3; // i-th particle = N*
      if( theSystem->GetParticipant( j )->GetDefinition()->GetParticleName().contains("N(1440)") ) id2 = 3; // j-th particle = N*
      if( theSystem->GetParticipant( i )->GetDefinition()->GetParticleName().contains("pi") ) id1 = 4; // i-th particle = pion
      if( theSystem->GetParticipant( j )->GetDefinition()->GetParticleName().contains("pi") ) id2 = 4; // j-th particle = pion

      // If there are no pions, continue this function with doing nothing
      if( id1 != 4 && id2 != 4 ) continue;

      G4int Pion = i;
      G4int NoPion = j;
      if( id1 == 4 ) 
      {
        Pion = i;
        NoPion = j;
      }
      else if( id2 == 4 ) 
      {
        Pion = j;
        NoPion = i;
        id2 = id1;
        id1 = 4;
      }

      const G4ParticleDefinition* pdi = theSystem->GetParticipant( Pion )->GetDefinition();
      const G4ParticleDefinition* pdj = theSystem->GetParticipant( NoPion )->GetDefinition();

      G4int iz1 = theSystem->GetParticipant( Pion ) -> GetChargeInUnitOfEplus();
      G4int iz2 = theSystem->GetParticipant( NoPion ) -> GetChargeInUnitOfEplus();

      G4double rr2 = theMeanField->GetRR2( Pion , NoPion );

      G4bool NoResonance = !( id2 == 3 );
      G4bool ProperCharge = !( id2 == 2 && (iz1 + iz2 + 2)/2 != 1 ); 
      G4bool IsEnough = !( rr2 > delpi*delpi );
      if( theSystem->GetParticipant( i )->GetiNun() == j 
          && theSystem->GetParticipant( j )->GetiNun() == i ) continue;

      // Impact Parameter
      G4double rmPion = theSystem->GetParticipant( Pion )->GetMass();
      G4double rmNoPion = theSystem->GetParticipant( NoPion )->GetMass();

      G4ThreeVector rPion = theSystem->GetParticipant( Pion )->GetPosition();
      G4ThreeVector rNoPion = theSystem->GetParticipant( NoPion )->GetPosition();
      G4ThreeVector drPion = rPion - rNoPion;
      G4double rsqPion = drPion*drPion;

      G4LorentzVector p4Pion = theSystem->GetParticipant( Pion )->Get4Momentum();
      G4LorentzVector p4NoPion = theSystem->GetParticipant( NoPion )->Get4Momentum();
      G4double srtPion = std::sqrt( (p4Pion+p4NoPion)*(p4Pion+p4NoPion) );

      G4double pijPion = p4Pion*p4NoPion; 
      G4double pPiondr = p4Pion.vect()*drPion;
      G4double pNoPiondr = p4NoPion.vect()*drPion;

      G4double aijPion = 1.0 - ( rmPion*rmNoPion /pijPion ) * ( rmPion*rmNoPion /pijPion ); 
      G4double bijPion = pPiondr / rmPion - pNoPiondr*rmPion/pijPion;
      G4double cijPion = rsqPion + ( pPiondr / rmPion ) * ( pPiondr / rmPion );
      G4double brelPion = std::sqrt ( std::abs ( cijPion - bijPion*bijPion/aijPion ) );

      // No Resonances
      if( NoResonance && ProperCharge && IsEnough )
      {
        G4int izzz = ( iz2+iz1+2 )/2;

        G4double pind = 0;
        G4double pird = 0;

        if( id2 == 1 )
        {
          pind = pir0*pir0;
          if( izzz != 1 ) pind = pir1*pir1;
          if( izzz == 1 && iz1 != 0 ) pind = pir2*pir2;
          if( izzz == 1 ) pird = pirr*pirr;
        }
        else pird = pirr*pirr;

        G4double pirn = std::sqrt( pind+pird );

        // Is it small enough?
        if( brelPion <= pirn )
        {
          G4double bjiPion = -pNoPiondr/rmNoPion + pPiondr * rmNoPion /pijPion;
          G4double tPion = ( pPiondr/rmPion - bijPion / aijPion ) * p4Pion.e() / rmPion;
          G4double tNoPion = (-pNoPiondr/rmNoPion - bjiPion / aijPion ) * p4NoPion.e() / rmNoPion;

          if( std::abs( tPion+tNoPion ) <= dt )
          {
            G4double xx = G4UniformRand();
            G4double yy = 0;
            G4double zz = 0;

            G4double dem1 = srtPion;
            G4double dem2 = 0;
            G4double gam = 0;
            G4double fqrq = 0;
            if( id2 == 1 )
            {
              RESMAS(0, 2, 1, srtPion, dem1, dem2, gam, fqrq);
              yy = fqrq / ( 4.0 * ( srtPion - dmass )*( srtPion - dmass ) / (gam*gam) + 1.0 );
              yy = ( pind * yy ) / ( pind + pird );
            }
            if( izzz == 1 )
            {
              RESMAS(0, 3, 1, srtPion, dem1, dem2, gam, fqrq);
              zz = fqrq / ( 4.0 * ( srtPion - smass )*( srtPion - smass ) / (gam*gam) + 1.0 );
              zz = ( pird * zz ) / ( pind + pird );
            }

            if( (id2 != 1 || xx <= yy+zz) && (id2 != 2 || xx <= zz) )
            {
              epot = theMeanField->GetTotalPotential();
              eini = epot + p4Pion.e() + p4NoPion.e();

              G4int id2_new = -1;
              if( izzz == 1 && xx <= zz ) id2_new = 3;
              else id2_new = 2;
              G4int iz2_new = iz1+iz2;

              G4LorentzVector p4New = p4Pion+p4NoPion;

              pps = p4New.vect().mag2();

              theSystem->GetParticipant( NoPion )->SetMomentum( p4New.vect() );
              theSystem->GetParticipant( NoPion )->SetDem( srtPion );
              rmNoPion = srtPion;

              if( id2_new == 2 ) // NoPion particle is Delta
              {
                if( iz2_new == -1 ) // delta-
                {
                  const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("delta-");
                  theSystem->GetParticipant( NoPion )->SetDefinition( pdj_new );
                }
                if( iz2_new == 0 ) // delta0
                {
                  const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("delta0");
                  theSystem->GetParticipant( NoPion )->SetDefinition( pdj_new );
                }
                if( iz2_new == 1 ) // delta+
                {
                  const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("delta+");
                  theSystem->GetParticipant( NoPion )->SetDefinition( pdj_new );
                }
                if( iz2_new == 2 ) // delta++
                {
                  const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("delta++");
                  theSystem->GetParticipant( NoPion )->SetDefinition( pdj_new );
                }
              }
              if( id2_new == 3 ) // NoPion particle is Resonance( N(1440) )
              {
                if( iz2_new == 0 ) // N(1440)0
                {
                  const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("N(1440)0");
                  theSystem->GetParticipant( NoPion )->SetDefinition( pdj_new );
                }
                if( iz2_new == 1 ) // N(1440)+
                {
                  const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("N(1440)+");
                  theSystem->GetParticipant( NoPion )->SetDefinition( pdj_new );
                }
              }
              theSystem->GetParticipant( NoPion )->SetNuc( 0 );

              absorption = true;

              // Set Pion has no charges, etc.
              const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("pi0");
              theSystem->GetParticipant( Pion )->SetDefinition( pdi_new );
            }

          }
        }
      }


      if( !absorption ) continue;

      G4double enew = theSystem->GetParticipant( NoPion )->Get4Momentum().e();
      //G4double enew = std::sqrt( pps + rmNoPion*rmNoPion );

      NxQMDParticipant* absorbed = NULL;
      for( G4int itry = 0; itry < 4; itry++)
      {
        theMeanField->Cal2BodyQuantities( NoPion );
        theMeanField->Cal2BodyQuantities( Pion );

        // Erase Pion first and calculate energy conservation
        absorbed = theSystem->EraseParticipant( Pion ); 
        theMeanField->Update();

        epot = theMeanField->GetTotalPotential();
        efin = epot + enew;

        if( std::abs(eini - efin) < fepse )
        {
          energyOK = true;
          break;
        }
        else
        {
          enew = eini - epot;
          srtPion = std::sqrt( enew*enew - pps ); // New mass of absorbed particle

          if( srtPion > rmass+pmass )
          {
            // Total Energy of the particle = srtPion
            // Kinetic energy of the particle = sqrt( srtPion**2 - mass**2 )
            theSystem->GetParticipant( NoPion )->SetDem( srtPion );
            theSystem->InsertParticipant( absorbed , Pion );
            theMeanField->Update();
          }
          else
          {
            // No changes
            // go to 8000
            theSystem->InsertParticipant( absorbed , Pion );
            //theSystem->GetParticipant( Pion )->SetDefinition( pdi );

            theSystem->GetParticipant( NoPion )->SetMomentum( p4NoPion.v() );
            theSystem->GetParticipant( Pion )->SetMomentum( p4Pion.v() );

            //theMeanField->Update();
            theMeanField->Cal2BodyQuantities( NoPion );
            theMeanField->Cal2BodyQuantities( Pion );
            break;
          }

        }
      }

      if( energyOK )
      {
        //if ( theMeanField->IsPauliBlocked ( i ) == false )
        //090126                            i-1 cause jth is erased
        if ( theMeanField->IsPauliBlocked ( Pion-1 ) == false )
        {
          delete absorbed;
          i--;
          n--;

          ThisPionAbsorption = true;
          pauliOK = true;
        }

        if( !pauliOK )
        {
          if( absorption )
          {
            theSystem->GetParticipant( NoPion )->SetDefinition( pdj );
            theSystem->GetParticipant( NoPion )->SetMomentum( p4NoPion.v() );

            theSystem->InsertParticipant( absorbed , Pion );
            theSystem->GetParticipant( Pion )->SetDefinition( pdi );
            theSystem->GetParticipant( Pion )->SetMomentum( p4Pion.v() );

            theMeanField->Update();
          }
        }

      }

    }
  }
}


G4bool NxQMDCollision::CalFinalStateOfTheBinaryCollisionJQMD( G4double sig , G4double cutoff , G4ThreeVector pcm , G4double prcm , G4double srt , G4ThreeVector beta , G4double gamma , G4int i , G4int j )
{
  G4bool result = true;

  G4LorentzVector p4i =  theSystem->GetParticipant( i )->Get4Momentum();
  G4double rmi =  theSystem->GetParticipant( i )->GetMass();
  if( theSystem->GetParticipant( i )->GetDem() > 1. ) rmi = theSystem->GetParticipant( i )->GetDem();
  G4int zi =  theSystem->GetParticipant( i )->GetChargeInUnitOfEplus();

  G4LorentzVector p4j =  theSystem->GetParticipant( j )->Get4Momentum();
  G4double rmj =  theSystem->GetParticipant( j )->GetMass();
  if( theSystem->GetParticipant( j )->GetDem() > 1. ) rmj = theSystem->GetParticipant( j )->GetDem();
  G4int zj =  theSystem->GetParticipant( j )->GetChargeInUnitOfEplus();

  if( rmi > 0.2 && rmi < 0.94 ) rmi = rmass;
  if( rmj > 0.2 && rmj < 0.94 ) rmj = rmass;

  G4double pr = prcm;

  G4double c2 = pcm.z()/pr;

  G4double csrt = srt - cutoff;

  G4double pri = prcm;
  G4double prf = std::sqrt( 0.25 * srt*srt - rmass*rmass );

  G4double asrt = srt - rmi - rmj;
  G4double pra = prcm;

  G4double rmi_org = rmi;
  G4double rmj_org = rmj;

  G4double elastic = 0.0; 

  if ( zi == zj )
  {
    if ( csrt < 0.4286 )
    {
      elastic = 35.0 / ( 1. + csrt * 100.0 )  +  20.0;
    }
    else
    {
      elastic = ( - std::atan( ( csrt - 0.4286 ) * 1.5 - 0.8 )
          *   2. / pi + 1.0 ) * 9.65 + 7.0;
    }         
  }
  else
  {
    if ( csrt < 0.4286 )
    {
      elastic = 28.0 / ( 1. + csrt * 100.0 )  +  27.0;
    }
    else
    {
      elastic = ( - std::atan( ( csrt - 0.4286 ) * 1.5 - 0.8 )
          *   2. / pi + 1.0 ) * 12.34 + 10.0;
    }         
  }

  //   std::cout << "Collision csrt " << i << " " << j << " " << csrt << std::endl;
  //   std::cout << "Collision elstic " << i << " " << j << " " << elastic << std::endl;


  // Choice of channels -> Ratios for channels
  // NN->DD or NN ->NR
  G4double fcdd = 0.0;
  G4double fnnr = 1.5 * ( 1.0 - fcdd );
  G4double fndd = 1.5 * fcdd;

  // ND->DD
  G4int inddd = 1;
  // ND->RD
  G4int indrd = 1;
  // NR->DR
  G4int inrdr = 1;
  // NR->RR
  G4int inrrr = 1;

  G4bool isExcited = false;

  G4int id1 = 1; // i-th particle = nucleon
  G4int id2 = 1; // j-th particle = nucleon
  if( theSystem->GetParticipant( i )->GetDefinition()->GetParticleName().contains("delta") ) id1 = 2; // i-th particle = delta
  if( theSystem->GetParticipant( j )->GetDefinition()->GetParticleName().contains("delta") ) id2 = 2; // j-th particle = delta
  if( theSystem->GetParticipant( i )->GetDefinition()->GetParticleName().contains("N(1440)") ) id1 = 3; // i-th particle = N*
  if( theSystem->GetParticipant( j )->GetDefinition()->GetParticleName().contains("N(1440)") ) id2 = 3; // j-th particle = N*
  if( theSystem->GetParticipant( i )->GetDefinition()->GetParticleName().contains("pi") ) id1 = 4; // i-th particle = pion
  if( theSystem->GetParticipant( j )->GetDefinition()->GetParticleName().contains("pi") ) id2 = 4; // j-th particle = pion


  G4int id1_new = id1;
  G4int id2_new = id2;

  G4int idd1 = 0; // New id of i
  G4int idd2 = 0; // New id of j
  G4int izz1 = -99; // New charge i
  G4int izz2 = -99; // New charge j
  G4double dem1=rmi, dem2=rmj, gam0=0, fqrq=0;

  G4double Rann = G4UniformRand();
  G4double Rann1 = G4UniformRand();
  //std::cout << "Collision sig " << i << " " << j  << " " << sig << std::endl;
  //if( NucNucColl ) std::cout << "beta : " << beta.mag() << std::endl;

  NotNNColl:
  Rann = G4UniformRand();
  Rann1 = G4UniformRand();
  G4int ichannel = 1;
  if ( Rann > elastic / sig ) 
  {
    // The start of inelastic collision
    //std::cout << "Inelastic " << std::endl; 
    //std::cout << "elastic/sig " << elastic/sig << " Rann " << Rann << std::endl; 

    // If not nucleon-nucleon collision,
    // iflag = 0
    if( !NucNucColl ) goto NotNNColl;



    // Inelastic Collisions for nucleon-nucleon collsion
    ichannel = 0;
    result = false;

    if( srt <= 2.0*rmass + pmass ) return false;

    //        [1] Nucleon - Nucleon  Inelastic Collsions
    //                        (1-1) N + N -> N + D
    //                        (1-2) N + N -> N + R
    //                        (1-3) N + N -> D + D
    if( id1 == 1 && id2 == 1 )
    {
      //G4cout << p4i << " " << p4j << G4endl;
      //G4cout << "srt : " << srt << " CAL : " << std::sqrt( (p4i+p4j)*(p4i+p4j) );
      //G4cout << " Total E : " << (p4i+p4j).e() << G4endl;
      G4double signd = 0;
      G4double signr = 0;
      G4double sigdd = 0;

      // ---------------------------------
      // N+N -> N+D
      // ---------------------------------

      G4double z11 = GetSOO(1, srt);
      G4double z10 = GetSOO(2, srt);
      if( zi == zj ) signd = 2.0*z11 + z10;
      else signd = z11 + 0.5*z10;

      //G4cout << "srt : " << srt << " mom : " << pcm.mag() << " beta : " << beta.mag() << " z : " << z10 << " " << z11 << G4endl;
      //G4cout << "Rann : " << Rann << " XSs : " << ( elastic+signd ) / sig << G4endl;
      //G4cout << " XSs : " << ( elastic+signd ) / sig << " " << elastic << " " << signd << " " << sig << G4endl;
      if( Rann < (elastic + signd) / sig )
      {
        ichannel = 2;
        idd1 = 2;
        idd2 = 1;

        izz1 = zi;
        izz2 = zj;

        if( Rann1 > 0.5 )
        {
          izz1 = zj;
          izz2 = zi;
        }

        dem1 = rmass + pmass;
        dem2 = rmass;
        RESMAS(1, idd1, idd2, srt, dem1, dem2, gam0, fqrq);

        if( ( zi + zj != 1 ) && ( Rann < (elastic + 0.5*z11 + z10) / sig ) )
        {
          izz1 = 3*zi - 1;
          izz2 = zj - 2*zi + 1;
        }
        goto resetParticipants;
      }
      // ---------------------------------
      // N+N -> N+R
      // ---------------------------------

      G4double z01 = GetSOO(3, srt);
      signr = fnnr * z01;
      sigdd = fndd * z01;

      //G4cout << "Rann : " << Rann << " XSs : " << ( elastic+signd ) / sig << " " << ( elastic+signd+signr) / sig << G4endl;
      if( Rann < ( elastic+signd+signr ) / sig )
      {
        ichannel = 4;
        isExcited = true;

        idd1 = 3;
        idd2 = 1;

        izz1 = zi;
        izz2 = zj;

        if( Rann1 > 0.5 )
        {
          izz1 = zj;
          izz2 = zi;
        }

        dem1 = rmass + pmass;
        dem2 = rmass;
        RESMAS(1, idd1, idd2, srt, dem1, dem2, gam0, fqrq);
        goto resetParticipants;
      }

      // ---------------------------------
      // N+N -> D+D
      // ---------------------------------
      if( srt <= 2*rmass + 2*pmass ) return false;

      if( Rann < ( elastic+signd+signr+sigdd ) / sig )
      {
        ichannel = 6;
        idd1 = 2;
        idd2 = 2;

        izz1 = zi;
        izz2 = zj;

        dem1 = rmass + pmass;
        dem2 = rmass + pmass;
        RESMAS(1, idd1, idd1, srt, dem1, dem2, gam0, fqrq);

        if( zi+zj == 1)
        {
          if( Rann < ( elastic+signd+signr+ 7./10.*sigdd ) / sig )
          {
            izz1 = 2;
            izz2 = -1;
          }
        }
        else
        {
          if( Rann < ( elastic+signd+signr+ 3./7.*sigdd ) / sig )
          {
            izz1 = ( zi+zj ) / 2 + 1;
            izz2 = ( zi+zj ) / 2 - 1;
          }
        }
        goto resetParticipants;
      }

      return false;

    }

    //        [2] Nucleon - Delta ;  Inelastic Collisions
    //                        (2-1) N + D -> N + N
    //                        (2-2) N + D -> D + D
    //                        (2-3) N + D -> R + D
    if( id1 + id2 == 3 )
    {
      G4double sigdn = 0;
      G4double sigdd = 0;
      G4double sigdr = 0;

      // ---------------------------------
      // N+D -> N+N
      // ---------------------------------
      if( (zi+zj+3.)/3. == 1 )
      {
        G4double signd = 0;
        G4double sigiv = 0;
        G4double z11 = GetSOO(1, srt);
        G4double z10 = GetSOO(2, srt);

        if( zi+zj == 1 )
        {
          signd = 0.5*z11 + 0.25*z10;
          sigiv = 2.0;
        }
        if( zi==zj )
        {
          signd = 1.5*z11;
          sigiv = 4.0;
        }
        if( ( zi != zj ) && ( zi+zj != 1 ) )
        {
          signd = 0.5*z11 + z10;
          sigiv = 4.0;
        }

        G4double pidn = PIDENO(2, rmass+pmass, rmass, srt);
        //G4double pidn = 0;
        sigdn = signd * prf*prf / (pri*pri) / pidn / sigiv;

        if( Rann < ( elastic+sigdn ) / sig ) 
        {
          ichannel = 3;
          idd1 = 1;
          idd2 = 1;

          izz1 = zi;
          izz2 = zj;

          dem1 = rmass;
          dem2 = rmass;

          if( ( zi+zj == 0 ) || ( zi+zj == 2 ) )
          {
            izz1 = (zi+zj) / 2;
            izz2 = (zi+zj) / 2;
          }
          goto resetParticipants;
        }
      }

      if( srt < 2*rmass + 2*pmass ) return false;
      // ---------------------------------
      // N+D -> D+D
      // ---------------------------------

      G4double srtd = srt - ( rmi + rmj - 2*rmass );
      if( inddd != 0 )
      {
        G4double z11 = GetSOO(1, srtd);
        G4double z10 = GetSOO(2, srtd);

        if( ( zi+zj == 3 ) || ( zi+zj == -1 ) ) sigdd = 1.5*z11;
        else sigdd = 2.0*z11 + z10;

        if( Rann < ( elastic+sigdn+sigdd ) / sig ) 
        {
          ichannel = 8;
          idd1 = 2;
          idd2 = 2;

          if( id1 == 1 )
          {
            izz1 = zi;
            izz2 = zj;
          }
          else
          {
            izz1 = zj;
            izz2 = zi;
          }

          dem1 = rmass + pmass;
          dem2 = rmass + pmass;
          RESMAS(1, idd1, idd1, srt, dem1, dem2, gam0, fqrq);

          if( Rann > ( elastic+sigdn+1.5*z11 ) / sig )
          {
            if( zi+zj == 1 )
            {
              izz1 = 3*zi - 1;
              izz2 = zj - 2*zi + 1;
            }
            else if( zi == zj )
            {
              izz1 = ( zi+zj ) / 2 + 1;
              izz2 = ( zi+zj ) / 2 - 1;
            }
            else
            {
              izz1 = ( zi+zj ) / 2;
              izz2 = ( zi+zj ) / 2;
            }
          }

          goto resetParticipants;
        }

      }

      // ---------------------------------
      // N+D -> R+D
      // ---------------------------------

      if( indrd != 0 )
      {
        G4double z01 = GetSOO(3, srtd);
        sigdr = 1.5*z01;


        if( Rann < ( elastic+sigdn+sigdd+sigdr ) / sig )
        {
          ichannel = 12;
          isExcited = true;
          idd1 = 3;
          idd2 = 2;

          if( id1 == 1 )
          {
            izz1 = zi;
            izz2 = zj;
          }
          else
          {
            izz1 = zj;
            izz2 = zi;
          }

          dem1 = rmass + pmass;
          dem2 = rmass + pmass;
          RESMAS(1, idd1, idd2, srt, dem1, dem2, gam0, fqrq);

          goto resetParticipants;
        }
      }

      return false;

    }

    //        [3] Nucleon - Nstar ;  Inelastic Collisions
    //                        (3-1) N + R -> N + N
    //                        (3-2) N + R -> D + R
    //                        (3-3) N + R -> R + R
    if( ( id1+id2 == 4 ) && ( id1 != 2 ) )
    {
      G4double sigrn = 0;
      G4double sigdr = 0;
      G4double sigrr = 0;

      // ---------------------------------
      // N+R -> N+N
      // ---------------------------------
      G4double z01 = GetSOO(3, srt);

      G4double signr = fnnr*z01;
      G4double pidn = PIDENO(3, rmass+pmass, rmass, srt);
      //G4double pidn = 0;

      G4double sigiv = 0;
      if( zi == zj ) sigiv = 2.0;
      else sigiv = 1.0;

      sigrn = signr * prf*prf / (pri*pri) / pidn / sigiv;

      if( Rann < ( elastic+sigrn ) / sig )
      {
        ichannel = 5;
        isExcited = true;

        idd1 = 1;
        idd2 = 1;

        izz1 = zi;
        izz2 = zj;

        dem1 = rmass;
        dem2 = rmass;
        goto resetParticipants;
      }

      if( srt <= 2.0*rmass + 2.0*pmass ) return false;

      // ---------------------------------
      // N+R -> D+R
      // ---------------------------------
      G4double srtd = srt - ( rmi + rmj - 2.0*rmass );
      if( inrdr != 0 )
      {
        G4double z11 = GetSOO(1, srtd);
        G4double z10 = GetSOO(2, srtd);

        sigdr = 2.0*z11 + z10;

        if( Rann < ( elastic+sigrn+sigdr ) / sig )
        {
          ichannel = 10;
          idd1 = 2;
          idd2 = 3;

          if( id1 == 1 )
          {
            izz1 = zi;
            izz2 = zj;
          }
          else
          {
            izz1 = zj;
            izz2 = zi;
          }

          dem1 = rmass + pmass;
          dem2 = rmass + pmass;
          RESMAS(1, idd2, idd1, srt, dem2, dem1, gam0, fqrq);

          if( Rann > ( elastic+sigrn+1.5*z11 ) / sig )
          {
            if( zi+zj == 1 )
            {
              G4int izzd = izz1;
              izz1 = izz2;
              izz2 = izzd;
            }
            else
            {
              izz1 = 3*( zi+zj ) / 2 - 1;
              izz2 = zi + zj - izz1;
            }
          }
          goto resetParticipants;

        }
      }

      // ---------------------------------
      // N+R -> R+R
      // ---------------------------------
      if( inrrr != 0 )
      {
        z01 = GetSOO(3, srtd);

        sigrr = 1.5*z01;

        if( Rann < ( elastic+sigrn+sigdr+sigrr ) / sig )
        {
          ichannel = 14;
          isExcited = true;

          idd1 = 3;
          idd2 = 3;

          if( id1 == 1 )
          {
            izz1 = zi;
            izz2 = zj;
          }
          else
          {
            izz1 = zj;
            izz2 = zi;
          }

          dem1 = rmass + pmass;
          dem2 = rmass + pmass;
          RESMAS(1, idd1, idd2, srt, dem1, dem2, gam0, fqrq);

          goto resetParticipants;
        }
      }

      return false;

    }

    //        [4] Delta - Delta  ;  Inelastic Collisions
    //                        (4-1) D + D -> N + N
    //                        (4-2) D + D -> D + N
    if( ( id1 == 2 ) && ( id2 == 2 ) )
    {
      G4double sigdnn = 0;
      G4double sigdnd = 0;
      // ---------------------------------
      // D+D -> N+N
      // ---------------------------------
      if( ( ( zi+zj+3 )/3 == 1 ) && fndd > 0 )
      {
        G4double z01 = GetSOO(3, srt);
        G4double sigdd = fndd*z01;

        G4double sigiv = 0;
        if( ( zi+zj == 1 ) || ( zi == zj ) ) sigiv = 4.0;
        else sigiv = 8.0;

        sigdnn = sigdd * prf*prf / (pri*pri) / sigiv;

        if( Rann < ( elastic+sigdnn ) / sig )
        {
          ichannel = 7;
          idd1 = 1;
          idd2 = 1;

          dem1 = rmass;
          dem2 = rmass;

          if( zi+zj == 1 )
          {
            izz1 = 1;
            izz2 = 0;
          }
          else
          {
            izz1 = ( zi+zj ) / 2;
            izz2 = ( zi+zj ) / 2;
          }

          goto resetParticipants;
        }
      }

      // ---------------------------------
      // D+D -> D+N
      // ---------------------------------
      if( inddd != 0 )
      {
        if( ( zi+zj >= -1 ) && ( zi+zj <= 3 ) )
        {
          dem1 = rmass;
          if( Rann1 > 0.5 ) dem2 = rmj;
          else dem2 = rmi;

          G4double srtd = srt - ( dem2 - rmass );

          G4double z11 = GetSOO(1, srtd);
          G4double z10 = GetSOO(2, srtd);

          G4double prfd = std::sqrt( std::pow( srt*srt - dem1*dem1 - dem2*dem2 , 2) - 4.0*( dem1*dem2 )*( dem1*dem2 ) ) / ( 2.0*srt );

          G4double signdd = 0;
          G4int icc = 0;
          if( ( ( zi+zj == 3 ) || ( zi+zj == -1 ) ) || ( ( zi+zj == 1 ) &&  ( zi == 1 || zj == 1 ) ) )
          {
            signdd = 3.0*z11;
            icc = 1;
          }
          else if( zi+zj == 1 )
          {
            signdd = z11 + 2.0*z10;
            icc = 2;
          }
          else
          {
            signdd = 2.0*z11 + z10;
            icc = 3;
          }
          G4double pidn = PIDENO(2, rmass+pmass, dem2, srt);
          //G4double pidn = 0;

          G4double sigiv = 0;
          if( zi == zj ) sigiv = 1.0;
          else sigiv = 2.0;

          sigdnd = signdd * prfd*prfd / (pri*pri) / pidn / sigiv;

          if( Rann < ( elastic+sigdnn+sigdnd ) / sig )
          {
            ichannel = 9;
            idd1 = 1;
            idd2 = 2;

            izz1 = zi;
            izz2 = zj;

            if( ( icc == 2 ) || ( ( icc == 3 ) && ( Rann > ( elastic+sigdnn+1.5*z11 ) / sig ) ) )
            {
              if( zi+zj == 1 )
              {
                if( Rann1 > 0.5 )
                {
                  izz1 = 1;
                  izz2 = 0;
                }
                else
                {
                  izz1 = 0;
                  izz2 = 1;
                }
              }
              else if( zi == zj )
              {
                izz1 = ( zi+zj ) / 2 + 1;
                izz2 = ( zi+zj ) / 2 - 1;
              }
              else
              {
                izz1 = ( zi+zj ) / 2;
                izz2 = ( zi+zj ) / 2;
              }
            }

            if( ( izz1 + 2 ) / 2 != 1 )
            {
              G4int izzd = izz1;
              izz1 = izz2;
              izz2 = izzd;
            }
            goto resetParticipants;
          }
        }
      }

      return false;

    }

    //        [5] Delta - Nstar  ;  Inelastic Collisions
    //                        (5-1) D + R -> N + R
    //                        (5-2) R + D -> N + D
    if( ( id1 == 2 && id2 == 3 ) || ( id1 == 3 && id2 == 2 ) )
    {
      G4double sigdnr = 0;
      G4double sigrnd = 0;

      // ---------------------------------
      // D+R -> N+R
      // ---------------------------------
      if( inrdr != 0 )
      {
        if ( ( zi+zj+3 ) / 3 == 1 )
        {
          dem1 = rmass;

          if( id1 == 2 )
          {
            dem2 = rmj;
            izz1 = zi;
            izz2 = zj;
          }
          else
          {
            dem2 = rmi;
            izz1 = zj;
            izz2 = zi;
          }

          G4double srtd = srt - ( dem2 - rmass );

          G4double z11 = GetSOO(1, srtd);
          G4double z10 = GetSOO(2, srtd);

          G4double prfd = std::sqrt( std::pow( srt*srt - dem1*dem1 - dem2*dem2 , 2) - 4.0*( dem1*dem2 )*( dem1*dem2 ) ) / ( 2.0*srt );

          G4double sigrdr = 0;
          if( zi+zj == 1 ) sigrdr = 2.0*z11 + z10;
          else if( zi == zj ) sigrdr = 1.5*z11;
          else sigrdr = 0.5*z11 + z10;

          G4double pidn = PIDENO(2, rmass + pmass, dem2, srt);
          //G4double pidn = 0;
          G4double sigiv = 2.0;

          sigdnr = sigrdr * prfd*prfd / (pri*pri) / pidn / sigiv;

          if( Rann < ( elastic+sigdnr ) / sig )
          {
            ichannel = 11;
            idd1 = 1;
            idd2 = 3;

            if( ( zi+zj == 1 ) && ( Rann > ( elastic+1.5*z11 ) / sig ) )
            {
              G4int izzd = izz1;
              izz1 = izz2;
              izz2 = izzd;
            }

            if( ( zi+zj != 1 ) && ( zi != zj ) )
            {
              izz1 = ( zi+zj ) / 2;
              izz2 = ( zi+zj ) / 2;
            }

            goto resetParticipants;
          }
        }
      }

      // ---------------------------------
      // R+D -> N+D
      // ---------------------------------
      if( indrd != 0 )
      {
        if( id1 == 3 )
        {
          dem1 = rmass;
          dem2 = rmj;

          izz1 = zi;
          izz2 = zj;
        }
        else
        {
          dem1 = rmass;
          dem2 = rmi;

          izz1 = zj;
          izz2 = zi;
        }

        G4double srtd = srt - ( dem2 - rmass );
        G4double z01 = GetSOO(3, srtd);
        G4double prfd = std::sqrt( std::pow( srt*srt - dem1*dem1 - dem2*dem2 , 2) - 4.0*( dem1*dem2 )*( dem1*dem2 ) ) / ( 2.0*srt );

        G4double sigdrd = 1.5*z01;

        G4double pidn = PIDENO(3, rmass + pmass, dem2 ,srt);
        //G4double pidn = 0;

        G4double sigiv = 1.0;

        sigrnd = sigdrd * prfd*prfd / (pri*pri) / pidn / sigiv;

        if( Rann < ( elastic+sigdnr+sigrnd ) / sig )
        {
          ichannel = 13;
          isExcited = true;

          idd1 = 1;
          idd2 = 2;

          goto resetParticipants;
        }
      }

      return false;

    }

    //        [6] Nstar - Nstar  ;  Inelastic Collisions
    //                        (6-1) R + R -> N + R
    if( id1 == 3 && id2 == 3 )
    {
      G4double sigrnr = 0;

      // ---------------------------------
      // R+R -> N+R
      // ---------------------------------
      if( inrrr != 0 )
      {
        dem1 = rmass;
        dem2 = rmj;

        G4double srtd = srt - ( dem2 - rmass );

        G4double z01 = GetSOO(3, srtd);

        G4double prfd = std::sqrt( std::pow( srt*srt - dem1*dem1 - dem2*dem2 , 2) - 4.0*( dem1*dem2 )*( dem1*dem2 ) ) / ( 2.0*srt );

        G4double sigrrr = 1.5*z01;

        G4double pidn = PIDENO(3, rmass + pmass, dem2, srt);;
        //G4double pidn = 0;

        G4double sigiv = 0;
        if( zi == zj ) sigiv = 0.5;
        else sigiv = 1.0;

        sigrnr = sigrrr * prfd*prfd / (pri*pri) / pidn / sigiv;

        if( Rann < ( elastic + sigrnr ) / sig )
        {
          ichannel = 15;
          isExcited = true;

          izz1 = zi;
          izz2 = zj;

          idd1 = 1;
          idd2 = 3;

          goto resetParticipants;
        }
      }

      return false;

    }
    // If there are no condition, just throw ichannel = 0, No interaction;
    return false;

    // The end of inelastic scattering
    // result if false, and there is no return this.
    // To make inelastic reaction
resetParticipants:
    if( Rann1 > 0.5 )
    {
      rmi = dem1;
      rmj = dem2;
      zi = izz1;
      zj = izz2;
      id1_new = idd1;
      id2_new = idd2;
    }
    else
    {
      rmi = dem2;
      rmj = dem1;
      zi = izz2;
      zj = izz1;
      id1_new = idd2;
      id2_new = idd1;
    }

    pr = std::sqrt( ( srt*srt - rmi*rmi - rmj*rmj )*( srt*srt - rmi*rmi - rmj*rmj ) - 4.0*( (rmi*rmj)*(rmi*rmj) ) )/( 2.0*srt );

    // Define the secondaries
    if( ichannel != 1 )
    {
      G4ParticleTable* ParticleTable = G4ParticleTable::GetParticleTable();
      if( id1_new == 1 ) // i-th particle is Nucleon
      {
        if( zi == 0 ) // neutron
        {
          const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("neutron");
          theSystem->GetParticipant( i )->SetDefinition( pdi_new );
        }
        if( zi == 1 ) // proton
        {
          const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("proton");
          theSystem->GetParticipant( i )->SetDefinition( pdi_new );
        }
        theSystem->GetParticipant( i )->SetNuc( 1 );
      }
      if( id1_new == 2 ) // i-th particle is Delta
      {
        if( zi == -1 ) // delta-
        {
          const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("delta-");
          theSystem->GetParticipant( i )->SetDefinition( pdi_new );
        }
        if( zi == 0 ) // delta0
        {
          const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("delta0");
          theSystem->GetParticipant( i )->SetDefinition( pdi_new );
        }
        if( zi == 1 ) // delta+
        {
          const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("delta+");
          theSystem->GetParticipant( i )->SetDefinition( pdi_new );
        }
        if( zi == 2 ) // delta++
        {
          const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("delta++");
          theSystem->GetParticipant( i )->SetDefinition( pdi_new );
        }
        theSystem->GetParticipant( i )->SetNuc( 0 );
      }
      if( id1_new == 3 ) // i-th particle is Resonance( N(1440) )
      {
        //G4cout << "RES1" << G4endl;
        if( zi == 0 ) // N(1440)0
        {
          const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("N(1440)0");
          theSystem->GetParticipant( i )->SetDefinition( pdi_new );
        }
        if( zi == 1 ) // N(1440)+
        {
          const G4ParticleDefinition* pdi_new = ParticleTable->FindParticle("N(1440)+");
          theSystem->GetParticipant( i )->SetDefinition( pdi_new );
        }
        theSystem->GetParticipant( i )->SetNuc( 0 );
      }

      if( id2_new == 1 ) // j-th particle is Nucleon
      {
        if( zj == 0 ) // neutron
        {
          const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("neutron");
          theSystem->GetParticipant( j )->SetDefinition( pdj_new );
        }
        if( zj == 1 ) // proton
        {
          const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("proton");
          theSystem->GetParticipant( j )->SetDefinition( pdj_new );
        }
        theSystem->GetParticipant( j )->SetNuc( 1 );
      }
      if( id2_new == 2 ) // j-th particle is Delta
      {
        if( zj == -1 ) // delta-
        {
          const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("delta-");
          theSystem->GetParticipant( j )->SetDefinition( pdj_new );
        }
        if( zj == 0 ) // delta0
        {
          const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("delta0");
          theSystem->GetParticipant( j )->SetDefinition( pdj_new );
        }
        if( zj == 1 ) // delta+
        {
          const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("delta+");
          theSystem->GetParticipant( j )->SetDefinition( pdj_new );
        }
        if( zj == 2 ) // delta++
        {
          const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("delta++");
          theSystem->GetParticipant( j )->SetDefinition( pdj_new );
        }
        theSystem->GetParticipant( j )->SetNuc( 0 );
      }
      if( id2_new == 3 ) // j-th particle is Resonance( N(1440) )
      {
        //G4cout << "RES2" << G4endl;
        if( zj == 0 ) // N(1440)0
        {
          const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("N(1440)0");
          theSystem->GetParticipant( j )->SetDefinition( pdj_new );
        }
        if( zj == 1 ) // N(1440)+
        {
          const G4ParticleDefinition* pdj_new = ParticleTable->FindParticle("N(1440)+");
          theSystem->GetParticipant( j )->SetDefinition( pdj_new );
        }
        theSystem->GetParticipant( j )->SetNuc( 0 );
      }

      if( id1_new != 1 ) theSystem->GetParticipant( i )->SetDem( rmi );
      if( id2_new != 1 ) theSystem->GetParticipant( j )->SetDem( rmj );
    }
  }


  // if ichannel == 1 means elastic scattering
  G4double as = G4Pow::GetInstance()->powN ( 3.65 * asrt , 6 );
  G4double a = 6.0 * as / (1.0 + as);
  G4double ta = -2.0 * pra*pra;
  G4double x = G4UniformRand(); 
  G4double t1 = G4Log( (1-x) * G4Exp(2.*a*ta) + x )  /  a;
  G4double c1 = 1.0 - t1/ta;
  if( std::abs(c1) > 1.0 ) c1 = 2.0 * x - 1.0;

  G4double plsq = std::pow( srt,4 ) / ( 4.*rmass*rmass ) - srt*srt;
  G4double pl = 0.;
  if( plsq > 0. ) pl = std::sqrt( plsq );

  if( (zi != zj) || (id1_new != id2_new) )
  {
    if( pl <= 0.225 ) c1 = 1. - 2.*x;
    else
    {
      if( pl <= 0.6 ) a = 6.2 * ( pl - 0.225 )/ 0.375;
      else if( pl <= 1.6 ) a = - 1.63 * pl + 7.16;
      else if( pl <= 2.0 ) a = 5.5 * std::pow( pl, 8 ) / ( 7.7 + std::pow( pl, 8 ) );
      else a = 5.34 + 0.67 * ( pl - 2.0 );

      G4double tt1 = G4Log( ( 1.0 - x ) * G4Exp( 2.0 * a * ta ) + x ) / a;
      G4double bprob = 1.0;
      if( pl > 0.8 ) bprob = 0.64 / pl / pl;
      bprob = bprob / ( 1. + bprob );

      if( G4UniformRand() > bprob ) c1 = 1. - tt1 / ta;
      else c1 = -1. + tt1 / ta;

      if( std::abs(c1) > 1. ) c1 = 1. - 2.*x;
    }
  }
  else
  {
    if( pl <= 0. ) c1 = 1. - 2.*x;
    else
    {
      if( pl <= 2.0 ) a = 5.5 * std::pow( pl, 8 ) / ( 7.7 + std::pow( pl, 8 ) );
      else a = 5.34 + 0.67 * ( pl - 2.0 );

      G4double tt1 = G4Log( (1.-x) * G4Exp(2.*a*ta) + x ) / a;
      c1  = 1.0 - tt1 / ta;

      if( std::abs(c1) > 1.0 ) c1 = 2.0 * x - 1.0;
    }
  }

  // if ichannel != 1 means inelastic scattering
  if( ichannel != 1 )
  {
    G4double srtd = srt;
    G4double asrtd = asrt;
    G4double asrtn = asrt;
    G4double prad = pra;

    if( isExcited )
    {
      srtd  = srt  - ( smass - dmass );
      asrtn = asrt - ( smass - dmass );

      if( asrtn > 0 )
      {
        asrtd = asrtn;
        prad = std::sqrt( std::pow( srtd*srtd - rmi_org*rmi_org - rmj_org*rmj_org, 2 ) -4.0*( (rmi_org*rmj_org)*(rmi_org*rmj_org) ) )/( 2.0*srtd );
      }
    }

    if( G4UniformRand() < 0.5 )
    {
      if( asrtn > 0.0 )
      {
        as = G4Pow::GetInstance()->powN ( 3.65 * asrtd , 6 );
        a = as / (1.0 + as) * std::pow( srtd, 4 ) * 0.14;
        ta = -2.0 * prad*prad;
        x = G4UniformRand(); 
        t1 = G4Log( (1-x) * G4Exp( std::max( -50., 2*a*ta ) ) + x )  /  a;
        c1 = 1.0 - t1/ta;
        if( std::abs(c1) > 1.0 ) c1 = 2.0*x - 1.0;
      }
      else c1 = 2.0*G4UniformRand() - 1.0;
    }
    else
    {
      if( srtd < 2.14 ) c1 = 2.0*G4UniformRand() - 1.0;
      else
      {
        G4double b1 = 0, b3 = 0;
        if( srtd > 2.4 )
        {
          b1 = 0.06;
          b3 = 0.4;
        }
        else
        {
          b1 =  29.0286 - 23.749  * srtd + 4.86549 * srtd*srtd;
          b3 = -30.3283 + 25.5257 * srtd - 5.30129 * srtd*srtd;
        }

        G4double pp3 = b1 / ( 3.*b3 );
        G4double qq3 = 0.5 * ( 0.5 - G4UniformRand() ) / b3;
        G4double pq3 = std::sqrt( qq3*qq3 + pp3*pp3*pp3 );
        G4double uu = std::pow( ( -qq3 + pq3 ), 1./3. );
        G4double vv = std::pow( (  qq3 + pq3 ), 1./3. );
        c1 = uu - vv;
        if( std::abs(c1) > 1. ) c1 = c1 / std::abs(c1);
      }
    }


  }


  t1 = 2.0*pi*G4UniformRand(); 

  G4double t2 = 0.0;
  if ( pcm.x() == 0.0 && pcm.y() == 0 )
  {
    t2 = 0.0;
  }
  else 
  {
    t2 = std::atan2( pcm.y() , pcm.x() );
  }

  G4double s1 = std::sqrt ( 1.0 - c1*c1 );
  G4double s2 = std::sqrt ( 1.0 - c2*c2 );

  G4double ct1 = std::cos(t1);      
  G4double st1 = std::sin(t1);      

  G4double ct2 = std::cos(t2);      
  G4double st2 = std::sin(t2);      

  G4double ss = c2*s1*ct1 + s2*c1;

  pcm.setX( pr * ( ss*ct2 - s1*st1*st2) );
  pcm.setY( pr * ( ss*st2 + s1*st1*ct2) );
  pcm.setZ( pr * ( c1*c2  - s1*s2 *ct1) );



  G4double epot = theMeanField->GetTotalPotential();

  G4double eini = epot + p4i.e() + p4j.e();
  G4double etwo = p4i.e() + p4j.e();

  for ( G4int itry = 0 ; itry < 4 ; itry++ )
  {

    G4double eicm = std::sqrt ( rmi*rmi + pcm*pcm );
    G4double pibeta = pcm*beta;

    G4double trans = gamma * ( gamma * pibeta / ( gamma + 1 ) + eicm );

    G4ThreeVector pi_new = beta*trans + pcm;

    G4double ejcm = std::sqrt ( rmj*rmj + pcm*pcm );
    trans = gamma * ( -gamma * pibeta / ( gamma + 1 ) + ejcm );
    //trans = gamma * ( gamma * pibeta / ( gamma + 1 ) + ejcm );

    G4ThreeVector pj_new = beta*trans - pcm;


    theSystem->GetParticipant( i )->SetMomentum( pi_new );
    theSystem->GetParticipant( j )->SetMomentum( pj_new );


    G4double pi_new_e = (theSystem->GetParticipant( i )->Get4Momentum()).e();
    G4double pj_new_e = (theSystem->GetParticipant( j )->Get4Momentum()).e();

    theMeanField->Cal2BodyQuantities( i ); 
    theMeanField->Cal2BodyQuantities( j ); 


    epot = theMeanField->GetTotalPotential();

    G4double efin = epot + pi_new_e + pj_new_e ; 

    if ( std::abs ( eini - efin ) < fepse )
    {
      result = true;
      return result;  // Collison OK 
    }

    G4double cona = ( eini - efin + etwo ) / gamma;
    G4double fac2 = 1.0 / ( 4.0 * cona*cona * pr*pr ) * ( ( cona*cona - ( rmi*rmi + rmj*rmj ) )*( cona*cona - ( rmi*rmi + rmj*rmj ) ) - 4.0 * rmi*rmi * rmj*rmj );

    if ( fac2 > 0 ) 
    {
      G4double fact = std::sqrt ( fac2 ); 
      pcm = fact*pcm;
    }


  }

  // Energetically forbidden collision
  result = false;

  return result;
} 


G4double NxQMDCollision::GetSOO(G4int is, G4double srt)
{
  G4double soo = 0;
  G4double mn = 938.9;
  G4double mpi = 138.0;
  G4double md = 1877.8;
  G4double hbc = 197.33;


  G4double hbc2 = 10. * hbc*hbc;
  G4double ss = ( srt*1000 )*( srt*1000 );
  G4double p2 = ss/4. - mn*mn;
  G4double fterm = pi * hbc2 / 2.0 / p2;

  G4double alfa=0, beta=0, m0=0, gam=0, lm0=0, gam0=0;

  if( is == 1 )
  {
    alfa = 3.0;
    beta = 0.9;
    m0   = 1188.;
    gam  = 99.02;
    lm0  = 1220.;
    gam0 = 120.;
  }
  if( is == 2 )
  {
    alfa = 14.00;
    beta = -0.3;
    m0   = 1245.;
    gam  = 120.0; 
    lm0  = 1220.;
    gam0 = 120.;
  }
  if( is == 3 )
  {
    alfa = 23;
    beta = 1.5;
    m0   = 1472.;
    gam  = 300.0;
    lm0  = 1430.;
    gam0 = 200.;
  }

  G4double s0    = ( mn + m0 )*( mn + m0 );
  G4double p02   = s0 / 4. - mn * mn;
  G4double m02   = m0 * m0;
  G4double gam2  = gam * gam;
  G4double zpl   = 2. / gam0 * ( std::sqrt(ss) - mn - lm0 );
  G4double zpl2  = zpl * zpl;
  G4double zmin  = 2. / gam0 * ( mn + mpi - lm0 );
  G4double zmin2 = zmin * zmin;
  G4double avss  = std::atan(zpl) - std::atan(zmin);

  if( std::abs(avss) < 1e-5 ) return soo;

  G4double mavs  = 1. / avss;
  mavs  = mavs * gam0 / 4.* std::log( ( 1.0 + zpl2 ) / ( 1.0 + zmin2 ) );
  mavs  = mavs + lm0;
  G4double sstar = mavs * mavs;

  G4double pr2 = ( ss - ( mn - mavs )*( mn - mavs ) ) * ( ss - ( mn + mavs )*( mn + mavs ) ) / 4. / ss;

  G4double q2 = ( sstar - ( mn - mpi )*( mn - mpi ) ) * ( sstar - ( mn + mpi )*( mn + mpi ) ) / 4. / sstar;

  G4double q02 = ( m02 - ( mn - mpi )*( mn - mpi ) ) * ( m02 - ( mn + mpi )*( mn + mpi ) ) / 4. / m02;

  if( pr2 <= 0.0 ||  q2  <= 0.0 ||  q02 <= 0.0 ||  p02 <= 0.0 ) return soo;

  G4double pr = std::sqrt(pr2);
  G4double q  = std::sqrt(q2);
  G4double q0 = std::sqrt(q02);
  G4double p0 = std::sqrt(p02);


  soo = fterm * alfa * std::pow( ( pr / p0 ), beta );
  G4double den = ( sstar - m02 )*( sstar - m02 ) + m02 * gam2;
  soo = soo * m02 * gam2 * std::pow( ( q / q0 ), 3. ) / den;

  if( is == 2 )
  {
    alfa = 6.03;
    beta = 1.7;
    m0   = 1203.;
    gam  = 134.3;


    s0   = ( mn + m0 )*( mn + m0 );
    p02  = s0 / 4. - mn * mn;
    gam2 = gam * gam;
    m02  = m0 * m0;
    G4double spin = ( std::sqrt(ss) - mn )*( std::sqrt(ss) - mn );


    pr2  = ( ss - ( md - mpi )*( md - mpi ) ) * ( ss - ( md + mpi )*( md + mpi ) ) / 4. / ss;


    if( pr2 <= 0.0 || p02 <= 0.0 ) return soo;


    G4double sood = fterm * alfa * std::pow( (std::sqrt ( pr2 / p02 )) , beta);
    G4double lden = ( spin - m02 )*( spin - m02 ) + m02 * gam2;
    sood = sood * m02 * gam2 / lden;


    soo  = soo + sood;
  }

  //G4cout << srt << " " << soo << G4endl;

  return soo;
}

void NxQMDCollision::RESMAS(G4int ipw, G4int isd1, G4int isd2, G4double srt, G4double &dem1, G4double &dem2, G4double &gam0, G4double &fqrq)
{
  // to calcurate the mass and width of Delta and N*
  G4double rmss[3] = { 0.938, 1.232, 1.440 };
  G4double gamr[3] = { 0.000, 0.110, 0.200 };
  G4double bet2[3] = { 1.000, 0.090, 0.274 };
  G4double qqr2[3] = { 1.000, 0.051936, 0.158125 };
  G4double isdm[3] = { 0, 1, 1 };

  isd1--; // To match array
  isd2--; // To match arraj

  gam0 = 0;
  fqrq = 0;

  G4double rm2 = rmass*rmass;
  G4double pm2 = pmass*pmass;

  //-----------------------------------------------------------------------
  //     Calculate only the width
  //-----------------------------------------------------------------------
  if( ipw == 0 )
  {
    G4double qq2 = 0.25 * ( ( dem1*dem1 - rm2 + pm2 ) / dem1 )*( ( dem1*dem1 - rm2 + pm2 ) / dem1 ) - pm2; 
    if( qq2 <= 0.0 ) return;

    G4double form = ( 1. + qqr2[isd1] / bet2[isd1] ) / ( 1. + qq2 / bet2[isd1] );
    gam0 = G4Pow::GetInstance()->powN( std::sqrt(qq2 / qqr2[isd1]), 3 ) * rmss[isd1] / dem1 * gamr[isd1] * form*form;

    fqrq = qqr2[isd1] / qq2;

    return;
  }

  //-----------------------------------------------------------------------
  //     Maximum phase space factor
  //-----------------------------------------------------------------------
  G4double dem10 = dem1;
  G4double dem20 = dem2;

  G4double p02 = ( srt - dem10 - dem20 ) * ( srt + dem10 + dem20 ) * ( srt - dem10 + dem20 ) * ( srt + dem10 - dem20 ) ;
  if( p02 <= 0.0 ) p02 = 0.0001;

  //-----------------------------------------------------------------------
  //     Determine the mass
  //-----------------------------------------------------------------------
  G4int idem = 0;
  G4double gmcn = 0; // To make run below 
  G4double bwtop1 = 0.0; // To make run below 
  G4double fmcn1 = 0.0; // To make run below 
  G4double bwtop2 = 0.0; // To make run below 
  G4double fmcn2 = 0.0; // To make run below 
  //while( ( G4UniformRand() > gmcn ) || ( G4UniformRand()*bwtop1 > fmcn1 ) || ( G4UniformRand()*bwtop2 > fmcn2 ) )
retry:
  idem++;
  if( idem > 500 ) return;

  dem1 = dem10 + ( srt - dem10 - dem20 ) * G4UniformRand();
  dem2 = dem20 + ( srt - dem1 - dem20 ) * G4UniformRand() * isdm[isd2];

  G4double pr2 = ( srt - dem1 - dem2 ) * ( srt + dem1 + dem2 ) * ( srt - dem1 + dem2 ) * ( srt + dem1 - dem2 ) ;
  gmcn = pr2 / p02;
  if( G4UniformRand() > gmcn ) goto retry;

  //-----------------------------------------------------------------------
  //     Calculate the width of Delta or N* by Moniz
  //     Check whether this mass satisfies the bright wigner distribution
  //-----------------------------------------------------------------------
  G4double demax1 = srt - dem20;
  G4double qq2 = 0.25 * ( ( dem1*dem1 - rm2 + pm2 ) / dem1 )*( ( dem1*dem1 - rm2 + pm2 ) / dem1 ) - pm2; 
  if( qq2 <= 0.0 ) return;

  G4double form = ( 1. + qqr2[isd1] / bet2[isd1] ) / ( 1. + qq2 / bet2[isd1] );
  G4double gam2 = G4Pow::GetInstance()->powN( G4Pow::GetInstance()->powN( std::sqrt(qq2 / qqr2[isd1]), 3 )  * rmss[isd1] / dem1 * gamr[isd1] * form*form, 2 );

  bwtop1 = 1.0;

  if( demax1 < rmss[isd1] ) bwtop1 = 0.25 * gam2 / ( ( rmss[isd1] - demax1 )*( rmss[isd1] - demax1 ) + 0.25 * gam2 );
  fmcn1 = 0.25 * gam2 / ( ( rmss[isd1] - dem1 )*( rmss[isd1] - dem1 ) + 0.25 * gam2 );

  if( G4UniformRand()*bwtop1 > fmcn1 ) goto retry;

  //-----------------------------------------------------------------------
  //     For second resonances
  //-----------------------------------------------------------------------
  G4double demax2 = srt - dem1;

  qq2 = 0.25 * ( ( dem2*dem2 - rm2 + pm2 ) / dem2 )*( ( dem2*dem2 - rm2 + pm2 ) / dem2 ) - pm2; 
  if( qq2 <= 0.0 ) return;

  form = ( 1. + qqr2[isd2] / bet2[isd2] ) / ( 1. + qq2 / bet2[isd2] );
  gam2 = G4Pow::GetInstance()->powN( G4Pow::GetInstance()->powN( std::sqrt(qq2 / qqr2[isd2]), 3 ) * rmss[isd2] / dem2 * gamr[isd2] * form*form , 2 );

  bwtop2 = 1.0;

  if( demax2 < rmss[isd2] ) bwtop2 = 0.25 * gam2 / ( ( rmss[isd2] - demax2 )*( rmss[isd2] - demax2 ) + 0.25 * gam2 );
  fmcn2 = 0.25 * gam2 / ( ( rmss[isd2] - dem2 )*( rmss[isd2] - dem2 ) + 0.25 * gam2 );

  if( G4UniformRand()*bwtop2 > fmcn2 ) goto retry;
  //G4cout << srt << " " << dem1 << " " << dem2 << G4endl;
  return;
  //if( idem > 500 ) return;
}

G4double NxQMDCollision::PIDENO(G4int isd1, G4double dem1, G4double dem2, G4double srt)
{
  G4double rmss[3] = { 0.938, 1.232, 1.440 };
  G4double gamr[3] = { 0.000, 0.110, 0.200 };
  G4double bet2[3] = { 1.000, 0.090, 0.274 };
  G4double qqr2[3] = { 1.000, 0.051936, 0.158125 };

  isd1--; // To match array;

  G4double rm2 = rmass*rmass;
  G4double pm2 = pmass*pmass;

  G4double dlmsin = dem1;
  G4double dlmsfn = srt - dem2;
  G4double dlmsdf = dlmsfn - dlmsin;

  G4double defi = 0, nsimp = 0;
  if( dlmsfn < 2.0*rmss[isd1] - dem1 ) 
  {
    defi = dlmsdf / 20.0;
    nsimp = 20;
  }
  else
  {
    defi = ( rmss[isd1] - dem1 ) / 5.0;
    nsimp = (G4int) ( dlmsdf / defi );
  }

  G4double seki = 0;
  for(G4int i = 0; i <= nsimp; i++)
  {
    G4double defj = defi;

    if( i == 0 || i == nsimp ) defj = defi / 2.0;

    G4double dlmas = defi * ( (G4double) i ) + dlmsin;

    G4double prmin = 0.0001;
    G4double qq2 = std::max( prmin, 0.25*( ( dlmas*dlmas - rm2 + pm2) / dlmas )*( ( dlmas*dlmas - rm2 + pm2) / dlmas ) - pm2 );

    G4double form = ( 1. + qqr2[isd1] / bet2[isd1] ) / ( 1. + qq2 / bet2[isd1] );

    G4double gam = 0.5 * ( std::pow( std::sqrt( qq2 / qqr2[isd1] ), 3 ) * rmss[isd1] / dlmas * gamr[isd1] * form*form );

    G4double fm = gam / ( ( dlmas - rmss[isd1] )*( dlmas - rmss[isd1] ) + gam*gam ) / pi;

    seki  = seki + fm * defj;
  }

  G4double pideno = seki;
  //G4cout << pideno << G4endl;
  return pideno;
}
