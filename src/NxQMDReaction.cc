#include "NxQMDReaction.hh"
#include "NxQMDNucleus.hh"
#include "NxQMDGroundStateNucleus.hh"
#include "G4Pow.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "G4NistManager.hh"

#include "G4CrossSectionDataSetRegistry.hh"
#include "G4BGGPionElasticXS.hh"
#include "G4BGGPionInelasticXS.hh"

#include "EventAction.hh"
#include "G4EventManager.hh"

NxQMDReaction::NxQMDReaction()
  : G4HadronicInteraction("QMDModel")
  , system ( NULL )
  , deltaT ( 1 ) // in fsec (c=1)
  , maxTime ( 100 ) // will have maxTime-th time step
  , envelopF ( 1.05 ) // 10% for Peripheral reactions
  , gem ( true )
    , frag ( true )
{
  std::setprecision( 12 );

  //090331
  shenXS = new G4IonsShenCrossSection();
  //genspaXS = new G4GeneralSpaceNNCrossSection();
  piNucXS = (G4PiNuclearCrossSection*)G4CrossSectionDataSetRegistry::Instance()->GetCrossSectionDataSet(G4PiNuclearCrossSection::Default_Name());
  meanField = new NxQMDMeanField();
  collision = new NxQMDCollision();

  excitationHandler = new G4ExcitationHandler;
  excitationHandler->SetDeexChannelsType( fCombined );
  //fEvaporation - 8 default channels
  //fCombined    - 8 default + 60 GEM
  //fGEM         - 2 default + 66 GEM
  evaporation = new G4Evaporation;
  excitationHandler->SetEvaporation( evaporation );
  setEvaporationCh();

  coulomb_collision_gamma_proj = 0.0;
  coulomb_collision_rx_proj = 0.0;
  coulomb_collision_rz_proj = 0.0;
  coulomb_collision_px_proj = 0.0;
  coulomb_collision_pz_proj = 0.0;

  coulomb_collision_gamma_targ = 0.0;
  coulomb_collision_rx_targ = 0.0;
  coulomb_collision_rz_targ = 0.0;
  coulomb_collision_px_targ = 0.0;
  coulomb_collision_pz_targ = 0.0;

  //frag = true; // means that ielast = 0

}



NxQMDReaction::~NxQMDReaction()
{
  delete evaporation; 
  delete excitationHandler;
  delete collision;
  delete meanField;
}

G4bool NxQMDReaction::IsApplicable(const G4HadProjectile &, G4Nucleus &target)
{
  G4bool result = false;
  G4int Z = target.GetZ_asInt();
  G4int A = target.GetA_asInt();
  if( (Z == 1 || Z == 6) && (A == 1 || A == 12) ) result = true;
  return result;
}


G4HadFinalState* NxQMDReaction::ApplyYourself( const G4HadProjectile & projectile , G4Nucleus & target )
{
  G4bool useSDM = true;

  EventAction* eventAction = (EventAction*) G4EventManager::GetEventManager()->GetUserEventAction();

  theParticleChange.Clear();

  system = new NxQMDSystem;

  G4int proj_Z = 0;
  G4int proj_A = 0;
  const G4ParticleDefinition* proj_pd = ( const G4ParticleDefinition* ) projectile.GetDefinition();
  if ( proj_pd->GetParticleType() == "nucleus" )
  {
    proj_Z = proj_pd->GetAtomicNumber();
    proj_A = proj_pd->GetAtomicMass();
  }
  else
  {
    proj_Z = (int)( proj_pd->GetPDGCharge()/eplus );
    proj_A = 1;
  }

  //migrate to integer A and Z (GetN_asInt returns number of neutrons in the nucleus since this) 
  G4int targ_Z = target.GetZ_asInt();
  G4int targ_A = target.GetA_asInt();
  const G4ParticleDefinition* targ_pd = G4IonTable::GetIonTable()->GetIon( targ_Z , targ_A , 0.0 );

  const G4DynamicParticle* proj_dp = new G4DynamicParticle ( proj_pd , projectile.Get4Momentum() );

  G4VCrossSectionDataSet* theXS = shenXS;

  G4double xs_0 = theXS->GetIsoCrossSection ( proj_dp , targ_Z , targ_A );

  // When the projectile is pion,
  if ( proj_pd->GetParticleType() == "meson" ) 
  {
    // To calculate total cross section for pions
    const G4Material* Mat = projectile.GetMaterial();
    static G4BGGPionElasticXS* XS1 = new G4BGGPionElasticXS(proj_pd);
    static G4BGGPionInelasticXS* XS2 = new G4BGGPionInelasticXS(proj_pd);
    XS1 -> BuildPhysicsTable(*(proj_pd));
    XS2 -> BuildPhysicsTable(*(proj_pd));
    xs_0 = XS1->GetElementCrossSection( proj_dp, targ_Z, Mat ) + XS2->GetElementCrossSection( proj_dp, targ_Z, Mat );
  }

  //110822 

  G4double bmax_0 = std::sqrt( xs_0 / pi );
  if( targ_A == 1 ) bmax_0 = 2.80;
  else if( targ_A == 12 ) bmax_0 = 4.61;

  // If projectile and target are both nucleon.
  if( proj_A == 1 && targ_A == 1 ) collision->SetNucNucColl( true ); // Iflag = 1
  else collision->SetNucNucColl( false ); // Iflag = 0

  if( proj_A == 1 && targ_A == 1 ) meanField->SetNuc( true ); // Iflag = 1
  else meanField->SetNuc( false ); // Iflag = 0
  //std::cout << "bmax_0 in fm (fermi) " <<  bmax_0/fermi << std::endl;

  G4bool elastic = true;

  std::vector< NxQMDNucleus* > nucleuses; // Secondary nuceluses 

  G4LorentzVector targ4p( G4ThreeVector( 0.0 ) , targ_pd->GetPDGMass()/GeV );
  G4ThreeVector boostLABtoCM = targ4p.findBoostToCM( proj_dp->Get4Momentum()/GeV ); // CM of target and proj; 

  G4double p1 = proj_dp->GetMomentum().mag()/GeV/proj_A; 
  G4double m1 = proj_dp->GetDefinition()->GetPDGMass()/GeV/proj_A;
  G4double e1 = std::sqrt( p1*p1 + m1*m1 ); 
  G4double e2 = targ_pd->GetPDGMass()/GeV/targ_A;
  G4double beta_nn = -p1 / ( e1+e2 );

  G4ThreeVector boostLABtoNN ( 0. , 0. , beta_nn ); // CM of NN; 

  G4double beta_nncm = ( - boostLABtoCM.beta() + boostLABtoNN.beta() ) / ( 1 - boostLABtoCM.beta() * boostLABtoNN.beta() ) ;  

  G4ThreeVector boostNNtoCM( 0. , 0. , beta_nncm ); 
  G4ThreeVector boostCMtoNN( 0. , 0. , -beta_nncm ); 

  G4ThreeVector boostBackToLAB = -boostLABtoNN; 

  delete proj_dp; 

  G4int icounter = 0;
  G4int icounter_max = 1024;
  while( elastic )
  {
    icounter++;
    if ( icounter > icounter_max ) { 
      G4cout << "Loop-counter exceeded the threshold value at " << __LINE__ << "th line of " << __FILE__ << "." << G4endl;
      break;
    }
    G4double bmax = bmax_0;
    G4double b = bmax * std::sqrt(G4UniformRand());

    bmax = 1.2 * ( std::pow(proj_A,(1./3.)) + std::pow(targ_A,(1./3.)) );
    b = bmax * std::sqrt( G4UniformRand() );

    b = bmax_0*G4UniformRand();

    G4double plab = projectile.GetTotalMomentum()/GeV;

    // Contents in qmdint.f
    ElabJQMD = proj_dp->GetKineticEnergy()/GeV;

    plab = std::sqrt( ElabJQMD*(2*0.9383 + ElabJQMD) );
    if( proj_pd->GetParticleType() == "meson" ) plab = std::sqrt( ElabJQMD*(2*0.1380 + ElabJQMD) );
    G4double pp1 = plab;
    G4double pp2 = 0;
    G4double ee1 = std::sqrt( pp1*pp1 + 0.9383*0.9383 );
    if( proj_pd->GetParticleType() == "meson" ) ee1 = std::sqrt( pp1*pp1 + 0.1380*0.1380 );
    G4double ee2 = std::sqrt( pp2*pp2 + 0.9383*0.9383 );

    //G4double betacm = ( pp1*proj_A + pp2*targ_A ) / ( ee1*proj_A + ee2*targ_A );
    //G4double gammcm = ( ee1*proj_A + ee2*targ_A ) / std::sqrt( ( ee1*proj_A + ee2*targ_A )*( ee1*proj_A + ee2*targ_A ) - ( pp1*proj_A + pp2*targ_A )*( pp1*proj_A + pp2*targ_A ) );

    gampr = ee1/0.9383; // prmas = 0.9383
    gamta = ee2/0.9383; // tamas = 0.9383
    if( proj_pd->GetParticleType() == "meson" ) gampr = ee1/0.1380; // prmas = 0.9383

    G4double elab = ( projectile.GetKineticEnergy() + proj_pd->GetPDGMass() + targ_pd->GetPDGMass() )/GeV;

    calcOffSetOfCollision( b , proj_pd , targ_pd , plab , elab , bmax , boostLABtoCM );

    // Projectile
    G4LorentzVector proj4pLAB = projectile.Get4Momentum()/GeV;

    NxQMDGroundStateNucleus* proj(NULL); 
    if ( projectile.GetDefinition()->GetParticleType() == "nucleus" 
        || projectile.GetDefinition()->GetParticleName() == "proton"
        || projectile.GetDefinition()->GetParticleName() == "neutron" )
    {

      proj_Z = proj_pd->GetAtomicNumber();
      proj_A = proj_pd->GetAtomicMass();

      proj = new NxQMDGroundStateNucleus( proj_Z , proj_A );

      meanField->SetSystem ( proj );
      proj->SetTotalPotential( meanField->GetTotalPotential() );
      proj->CalEnergyAndAngularMomentumInCM();

    }

    G4int iz = int ( target.GetZ_asInt() );
    G4int ia = int ( target.GetA_asInt() );

    NxQMDGroundStateNucleus* targ = new NxQMDGroundStateNucleus( iz , ia );

    meanField->SetSystem ( targ );
    targ->SetTotalPotential( meanField->GetTotalPotential() );
    targ->CalEnergyAndAngularMomentumInCM();

    //    Target 
    for ( G4int i = 0 ; i < targ->GetTotalNumberOfParticipant() ; i++ )
    {
      G4ThreeVector p0 = targ->GetParticipant( i )->GetMomentum();
      G4ThreeVector r0 = targ->GetParticipant( i )->GetPosition();

      G4ThreeVector p ( p0.x() + coulomb_collision_px_targ 
          , p0.y() 
          , p0.z() * coulomb_collision_gamma_targ + coulomb_collision_pz_targ ); 

      G4ThreeVector r ( r0.x() + coulomb_collision_rx_targ 
          , r0.y() 
          , r0.z() / coulomb_collision_gamma_targ + coulomb_collision_rz_targ ); 

      system->SetParticipant( new NxQMDParticipant( targ->GetParticipant( i )->GetDefinition() , p , r ) );
      system->GetParticipant( i )->SetTarget();

    }

    //    Projectile
    if ( proj_A != 1 )
    {

      //    projectile is nucleus
      for ( G4int i = 0 ; i < proj->GetTotalNumberOfParticipant() ; i++ )
      {

        G4ThreeVector p0 = proj->GetParticipant( i )->GetMomentum();
        G4ThreeVector r0 = proj->GetParticipant( i )->GetPosition();

        G4ThreeVector p ( p0.x() + coulomb_collision_px_proj 
            , p0.y() 
            , p0.z() * coulomb_collision_gamma_proj + coulomb_collision_pz_proj ); 

        G4ThreeVector r ( r0.x() + coulomb_collision_rx_proj 
            , r0.y() 
            , r0.z() / coulomb_collision_gamma_proj + coulomb_collision_rz_proj ); 


        system->SetParticipant( new NxQMDParticipant( proj->GetParticipant( i )->GetDefinition() , p  , r ) );
        system->GetParticipant ( i + targ->GetTotalNumberOfParticipant() )->SetProjectile();
      }

    }
    else
    {
      //       projectile is particle

      if ( system->GetTotalNumberOfParticipant() == targ->GetTotalNumberOfParticipant() )
      {

        G4int i = targ->GetTotalNumberOfParticipant(); 

        G4ThreeVector p0( 0 ); 
        G4ThreeVector r0( 0 );

        G4ThreeVector p ( p0.x() + coulomb_collision_px_proj 
            , p0.y() 
            , p0.z() * coulomb_collision_gamma_proj + coulomb_collision_pz_proj ); 

        G4ThreeVector r ( r0.x() + coulomb_collision_rx_proj 
            , r0.y() 
            , r0.z() / coulomb_collision_gamma_proj + coulomb_collision_rz_proj ); 

        system->SetParticipant( new NxQMDParticipant( (G4ParticleDefinition*)projectile.GetDefinition() , p , r ) );
        // This is not important becase only 1 projectile particle.
        system->GetParticipant ( i )->SetProjectile();
      }

    }


    delete targ;
    delete proj;

    meanField->SetSystem ( system );
    collision->SetMeanField ( meanField );


    // Time Evolution 
    for ( G4int i = 0 ; i < maxTime ; i++ )
    {
      meanField->DoPropagation( deltaT );

      collision->CalKinematicsOfBinaryCollisions( deltaT ); // pionem is included
      collision->PionAbsorption( deltaT );
    }

    // fpidecay
    for( G4int itry = 0; itry < 2; itry ++ )
    {
      for( G4int i = 0; i < system->GetTotalNumberOfParticipant(); i++)
      {
        collision->PionEmission( i, 1000 );
      }
    }

    nucleuses = meanField->DoClusterJudgment();

    // Elastic Judgment  
    G4int numberOfSecondary = int ( nucleuses.size() ) + system->GetTotalNumberOfParticipant(); 

    G4int sec_a_Z = 0;
    G4int sec_a_A = 0;
    const G4ParticleDefinition* sec_a_pd = NULL;
    G4int sec_b_Z = 0;
    G4int sec_b_A = 0;
    const G4ParticleDefinition* sec_b_pd = NULL;

    if ( numberOfSecondary == 2 )
    {

      G4bool elasticLike_system = false;
      if ( nucleuses.size() == 2 ) 
      {
        sec_a_Z = nucleuses[0]->GetAtomicNumber();
        sec_a_A = nucleuses[0]->GetMassNumber();
        sec_b_Z = nucleuses[1]->GetAtomicNumber();
        sec_b_A = nucleuses[1]->GetMassNumber();

        if ( ( sec_a_Z == proj_Z && sec_a_A == proj_A && sec_b_Z == targ_Z && sec_b_A == targ_A )
            || ( sec_a_Z == targ_Z && sec_a_A == targ_A && sec_b_Z == proj_Z && sec_b_A == proj_A ) )
        {
          elasticLike_system = true;
        } 
      }
      else if ( nucleuses.size() == 1 ) 
      {
        sec_a_Z = nucleuses[0]->GetAtomicNumber();
        sec_a_A = nucleuses[0]->GetMassNumber();
        sec_b_pd = system->GetParticipant( 0 )->GetDefinition();

        if ( ( sec_a_Z == proj_Z && sec_a_A == proj_A && sec_b_pd == targ_pd )
            || ( sec_a_Z == targ_Z && sec_a_A == targ_A && sec_b_pd == proj_pd ) )
        {
          elasticLike_system = true;
        } 
      }  
      else
      {

        sec_a_pd = system->GetParticipant( 0 )->GetDefinition();
        sec_b_pd = system->GetParticipant( 1 )->GetDefinition();

        if ( ( sec_a_pd == proj_pd && sec_b_pd == targ_pd ) 
            || ( sec_a_pd == targ_pd && sec_b_pd == proj_pd ) ) 
        {
          elasticLike_system = true;
        } 

      } 

      if ( elasticLike_system == true )
      {

        G4bool elasticLike_energy = true;
        //    Cal ExcitationEnergy 
        for ( G4int i = 0 ; i < int ( nucleuses.size() ) ; i++ )
        { 
          meanField->SetNucleus( nucleuses[i] );
          if ( nucleuses[i]->GetExcitationEnergy()*GeV > 1.0*MeV ) elasticLike_energy = false;  
        }

        //    Check Collision 
        G4bool withCollision = true;
        if ( system->GetNOCollision() == 0 ) withCollision = false;

        //    Final judegement for Inelasitc or Elastic;
        //
        //       ElasticLike without Collision 
        //if ( elasticLike_energy == true && withCollision == false ) elastic = true;  // ielst = 0
        //       ElasticLike with Collision 
        //if ( elasticLike_energy == true && withCollision == true ) elastic = true;   // ielst = 1 
        //       InelasticLike without Collision 
        //if ( elasticLike_energy == false ) elastic = false;                          // ielst = 2                
        if ( frag == true )
          if ( elasticLike_energy == false ) elastic = false;
        //       InelasticLike with Collision 
        if ( elasticLike_energy == false && withCollision == true ) elastic = false; // ielst = 3

      }

    }
    else
    {
      //       numberOfSecondary != 2 
      elastic = false;
    }

    //071115
    // if elastic is true try again from sampling of impact parameter 

    elastic = false;
    if ( elastic == true )
    {
      // delete this nucleues
      for ( std::vector< NxQMDNucleus* >::iterator it = nucleuses.begin() ; it != nucleuses.end() ; it++ )
      {
        delete *it;
      }
      nucleuses.clear();
    }
  }


  // Statical Decay Phase
  if( useSDM )
  {
    for ( std::vector< NxQMDNucleus* >::iterator it = nucleuses.begin() ; it != nucleuses.end() ; it++ )
    {
      meanField->SetNucleus ( *it );

      G4int jj = (*it)->GetAngularMomentum();
      G4int izN = (*it)->GetAtomicNumber();
      G4int inN = (*it)->GetMassNumber() - (*it)->GetAtomicNumber();
      G4LorentzVector p = (*it)->Get4Momentum();
      G4double ex = (*it)->GetExcitationEnergy()*GeV;

      G4double px = p.x();
      G4double py = p.y();
      G4double theta = 2.*pi*G4UniformRand();
      px = px*std::cos(theta) - py*std::sin(theta);
      py = px*std::sin(theta) + py*std::cos(theta);
      p.setX( px );
      p.setY( py );

      if ( (*it)->GetAtomicNumber() == 0  // neutron cluster
          || (*it)->GetMassNumber() == 0  // pion cluster
          || (*it)->GetAtomicNumber() == (*it)->GetMassNumber() ) // proton cluster
      {
        // push back system 
        for ( G4int i = 0 ; i < (*it)->GetTotalNumberOfParticipant() ; i++ )
        {
          NxQMDParticipant* aP = new NxQMDParticipant( ( (*it)->GetParticipant( i ) )->GetDefinition() , ( (*it)->GetParticipant( i ) )->GetMomentum() , ( (*it)->GetParticipant( i ) )->GetPosition() );  
          system->SetParticipant ( aP );  
        } 
        continue;  
      }


      G4int AddedParticle = theParticleChange.GetNumberOfSecondaries();
      SDM( izN, inN, jj, ex, p, theParticleChange );

      // If there is no addtion in SDM, just add nucleus participants
      if( AddedParticle == G4int(theParticleChange.GetNumberOfSecondaries()) )
      {
        const G4ParticleDefinition* pdIt = G4IonTable::GetIonTable()->GetIon( izN , izN+inN , ex );
        G4DynamicParticle* dp2 = new G4DynamicParticle( pdIt, p.vect()*GeV );
        theParticleChange.AddSecondary( dp2 );
      }
    }
  }
  else
  {
    for ( std::vector< NxQMDNucleus* >::iterator it = nucleuses.begin() ; it != nucleuses.end() ; it++ )
    {
      meanField->SetNucleus ( *it );

      if ( (*it)->GetAtomicNumber() == 0  // neutron cluster
          || (*it)->GetAtomicNumber() == (*it)->GetMassNumber() ) // proton cluster
      {
        // push back system
        for ( G4int i = 0 ; i < (*it)->GetTotalNumberOfParticipant() ; i++ )
        {
          NxQMDParticipant* aP = new NxQMDParticipant( ( (*it)->GetParticipant( i ) )->GetDefinition() , ( (*it)->GetParticipant( i ) )->GetMomentum() , ( (*it)->GetParticipant( i ) )->GetPosition() );
          system->SetParticipant ( aP );
        }
        continue;
      }

      G4double nucleus_e = std::sqrt( G4Pow::GetInstance()->powN ( (*it)->GetNuclearMass()/GeV , 2 ) + G4Pow::GetInstance()->powN ( (*it)->Get4Momentum().vect().mag() , 2 ) );
      G4LorentzVector nucleus_p4CM( (*it)->Get4Momentum().vect() , nucleus_e );
      nucleus_p4CM = CLHEP::boostOf( nucleus_p4CM, -boostBackToLAB );

      G4int ia = (*it)->GetMassNumber();
      G4int iz = (*it)->GetAtomicNumber();

      G4LorentzVector lv( G4ThreeVector( 0.0 ) , (*it)->GetExcitationEnergy()*GeV + G4IonTable::GetIonTable()->GetIonMass( iz , ia ) );

      G4Fragment* aFragment = new G4Fragment( ia , iz , lv );

      G4ReactionProductVector* rv;
      rv = excitationHandler->BreakItUp( *aFragment );
      G4bool notBreak = true;
      for ( G4ReactionProductVector::iterator itt = rv->begin() ; itt != rv->end() ; itt++ )
      {
        notBreak = false;
        // Secondary from this nucleus (*it)
        const G4ParticleDefinition* pd = (*itt)->GetDefinition();

        G4LorentzVector p4 ( (*itt)->GetMomentum()/GeV , (*itt)->GetTotalEnergy()/GeV );  //in nucleus(*it) rest system
        G4LorentzVector p4_CM = CLHEP::boostOf( p4 , -nucleus_p4CM.findBoostToCM() );  // Back to CM
        G4LorentzVector p4_LAB = CLHEP::boostOf( p4_CM , boostBackToLAB ); // Back to LAB

        if ( !( pd->GetAtomicNumber() == 4 && pd->GetAtomicMass() == 8 ) )
        {
          G4DynamicParticle* dp = new G4DynamicParticle( pd , p4_LAB*GeV );
          theParticleChange.AddSecondary( dp );
        }
        else
        {
          //Be8 -> Alpha + Alpha + Q
          G4ThreeVector randomized_direction( G4UniformRand() , G4UniformRand() , G4UniformRand() );
          randomized_direction = randomized_direction.unit();
          G4double q_decay = (*itt)->GetMass() - 2*G4Alpha::Alpha()->GetPDGMass();
          G4double p_decay = std::sqrt ( G4Pow::GetInstance()->powN(G4Alpha::Alpha()->GetPDGMass()+q_decay/2,2) - G4Pow::GetInstance()->powN(G4Alpha::Alpha()->GetPDGMass() , 2 ) );
          G4LorentzVector p4_a1 ( p_decay*randomized_direction , G4Alpha::Alpha()->GetPDGMass()+q_decay/2 );  //in Be8 rest system

          G4LorentzVector p4_a1_Be8 = CLHEP::boostOf ( p4_a1/GeV , -p4.findBoostToCM() );
          G4LorentzVector p4_a1_CM = CLHEP::boostOf ( p4_a1_Be8 , -nucleus_p4CM.findBoostToCM() );
          G4LorentzVector p4_a1_LAB = CLHEP::boostOf ( p4_a1_CM , boostBackToLAB );

          G4LorentzVector p4_a2 ( -p_decay*randomized_direction , G4Alpha::Alpha()->GetPDGMass()+q_decay/2 );  //in Be8 rest system

          G4LorentzVector p4_a2_Be8 = CLHEP::boostOf ( p4_a2/GeV , -p4.findBoostToCM() );
          G4LorentzVector p4_a2_CM = CLHEP::boostOf ( p4_a2_Be8 , -nucleus_p4CM.findBoostToCM() );
          G4LorentzVector p4_a2_LAB = CLHEP::boostOf ( p4_a2_CM , boostBackToLAB );

          G4DynamicParticle* dp1 = new G4DynamicParticle( G4Alpha::Alpha() , p4_a1_LAB*GeV );
          G4DynamicParticle* dp2 = new G4DynamicParticle( G4Alpha::Alpha() , p4_a2_LAB*GeV );
          theParticleChange.AddSecondary( dp1 );
          theParticleChange.AddSecondary( dp2 );
        }
      }
      if ( notBreak == true )
      {
        const G4ParticleDefinition* pd = G4IonTable::GetIonTable()->GetIon( (*it)->GetAtomicNumber() , (*it)->GetMassNumber(), (*it)->GetExcitationEnergy()*GeV );
        G4LorentzVector p4_CM = nucleus_p4CM;
        G4LorentzVector p4_LAB = CLHEP::boostOf( p4_CM , boostBackToLAB ); // Back to LAB
        G4DynamicParticle* dp = new G4DynamicParticle( pd , p4_LAB*GeV );
        theParticleChange.AddSecondary( dp );
      }

      for ( G4ReactionProductVector::iterator itt = rv->begin() ; itt != rv->end() ; itt++ )
      {
        delete *itt;
      }
      delete rv;
      delete aFragment;
    }

  }

  for ( G4int i = 0 ; i < system->GetTotalNumberOfParticipant() ; i++ )
  {
    // Secondary particles 
    const G4ParticleDefinition* pd = system->GetParticipant( i )->GetDefinition();
    G4LorentzVector p4_CM = system->GetParticipant( i )->Get4Momentum();
    G4LorentzVector p4_LAB = CLHEP::boostOf( p4_CM , boostBackToLAB );
    if( proj_Z == 0 ) p4_LAB = system->GetParticipant( i )->Get4Momentum();

    G4DynamicParticle* dp = new G4DynamicParticle( pd , p4_LAB.vect()*GeV );  
    theParticleChange.AddSecondary( dp ); 
  }

  for ( std::vector< NxQMDNucleus* >::iterator it = nucleuses.begin() ; it != nucleuses.end() ; it++ )
  {
    delete *it;  // delete nulceuse 
  }
  nucleuses.clear();

  system->Clear();
  delete system; 

  theParticleChange.SetStatusChange( stopAndKill );
  eventAction->AddQMDReaction();

  return &theParticleChange;

}

void NxQMDReaction::SDM( G4int iz, G4int in, G4int jang, G4double ex, G4LorentzVector p, G4HadFinalState &theParticleChangeInThisFunction )
{

  G4double rpmass = 938.272, rnmass = 939.565;
  G4int ievmax = 6;

  NxQMDNucleus be;

  G4int iz1 = iz;
  G4int in1 = in;
  G4int j1 = jang;
  G4double e1 = ex;

  G4double pm = ( iz1 * rpmass + in1 * rnmass - be.BindingEnergy( iz1, in1 ) + e1 ) / 1000.0;

  // ------------------------------------------
  // Initialize idrnd, idata
  G4int idgrnd[2001] = {0};
  idgrnd[ 6] =  4;
  idgrnd[ 8] =  5;
  idgrnd[ 9] =  6;
  idgrnd[10] =  7;
  idgrnd[11] =  7;
  idgrnd[15] = 12;
  idgrnd[17] = 13;
  idgrnd[31] = 27;
  idgrnd[44] = 39;
  idgrnd[59] = 54;

  idgrnd[1993] = 9;
  idgrnd[1994] = 1993;
  idgrnd[1995] = 1994;

  idgrnd[1996] = 8;
  idgrnd[1997] = 11;
  idgrnd[1998] = 1996;
  idgrnd[1999] = 1998;
  idgrnd[2000] = 22;
  // Initialize idrnd, idata
  // ------------------------------------------

  G4int idata = 0;
  for( G4int i=0; i<41; i++)
  {
    if( iz1 == nzz0[i] && in1 == nnn0[i] )
    {
      idata = i;
      break;
    }
  }

  // ------------------------------------------


  G4int iz2=0, in2=0, j2=0, iz3=0, in3=0, j3=0, ipdec=0;
  G4int M2=0, M3=0;
  G4double em2=0, em3=0;
  G4double tcs=0, e2=0, e3=0;
  G4double tcn=0, tcsf=0, barf=0, saf=0;
  G4int jdec = 1;

  G4LorentzVector p4CM2( 0, 0, 0, 0 );
  G4LorentzVector p4CM3( 0, 0, 0, 0 );
  G4LorentzVector pP = p;
  pP.setE( std::sqrt( pm*pm + p.vect().mag2() ) );

  G4int idecay = 0;
  while( jdec == 1 || jdec == 2 )
  {
    // Fill the second particle's information to the first variables.
    if( idecay > 0 )
    {
      iz1 = iz2;
      in1 = in2;
      e1 = e2;
      j1 = j2;

      pP = p4CM2;
    }

    tcs = 0;
    tcsf = 0;

    idata = 0;
    for( G4int i=0; i<41; i++)
    {
      if( iz1 == nzz0[i] && in1 == nnn0[i] )
      {
        idata = i;
        break;
      }
    }

    jdec = 0;

    G4int m1 = iz1 + in1;
    G4double em1 = ( iz1 * rpmass + in1 * rnmass - be.BindingEnergy( iz1, in1 ) + e1 );
    G4double pwid[7]={0};

    if( e1 > 1.0*MeV ) 
    {
      // sdmwid0
      SDMWID0( iz1, in1, e1, j1, iz2, in2, e2, j2, iz3, in3, e3, j3, tcs, pwid, 0, ipdec ); 
      // sdmfisw
      SDMFISW( iz1, in1, e1, j1, tcn, tcsf, barf, saf );
    }

    // Total decay width and branches
    G4double totwid = tcs + tcsf;
    // CHECK OUT WIDTH

    // isgrnd = 0
    if( totwid > 0.0 ) jdec = 1;
    else jdec = 0;

    // Decay Channel
    //G4int ifiss = 0;
    G4int jfiss = 0;
    if( jdec == 1 || jdec == 2 ) 
    {
      //ifiss = 0;

      if( jdec == 1 )
      {
        G4double xran = G4UniformRand() * totwid;

        if( tcsf >= xran )
        {
          SDMFISS( iz1,in1,e1,j1,iz2,in2,e2,j2,iz3,in3,e3,j3,barf,saf );
          //ifiss = 1;
          jfiss++;
        }
        else
        {
          G4int ipd = 0;
          G4double tcip0 = tcsf;
          G4int ipdmx = 0;
          G4double tcmx = 0;

          for( ipdec=0; ipdec<=ievmax; ipdec++ )
          {
            // Evaporation channels, find decay branch
            tcip0 += pwid[ipdec];
            ipd = ipdec;
            if( tcip0 >= xran ) break;
          }

          if( ipdec == ievmax )
          {
            // Decay branch could not be found.
            // Choice maxmum width mode

            for( ipdec=0; ipdec<=ievmax; ipdec++ )
            {
              if( tcmx < pwid[ipdec] )
              {
                ipdmx = ipdec;
                tcmx = pwid[ipdec];
              }
            }
            ipd = ipdmx;

          }
          // Determine final nuclei
          SDMWID0( iz1, in1, e1, j1, iz2, in2, e2, j2, iz3, in3, e3, j3, tcs, pwid, 1, ipd ); 
        }

        // Mass of produced particle in MeV
        if( iz3 + in3 > 0 )
        {
          M2 = iz2 + in2;
          M3 = iz3 + in3;

          em2 = iz2 * rpmass + in2 * rnmass - be.BindingEnergy( iz2,in2 ) + e2;
          em3 = iz3 * rpmass + in3 * rnmass - be.BindingEnergy( iz3,in3 ) + e3;
        }
        else
        {
          M2 = m1;
          M3 = 0;

          em2 = iz2 * rpmass + in2 * rnmass - be.BindingEnergy( iz2,in2 ) + e2;
          em3 = 0;
        }

      }
      else if( jdec == 2 )
      {
        // ground state decay
        iz2 = nzz0[ idgrnd[idata] ];
        in2 = nnn0[ idgrnd[idata] ];
        M2 = iz2 + in2;
        j2 = 0;
        e2 = 0;

        iz3 = iz1 - iz2;
        in3 = in1 - in2;
        M3 = iz3 + in3;
        j3 = 0;
        e3 = 0;

        em2 = iz2 * rpmass + in2 * rnmass - be.BindingEnergy( iz2,in2 ) + e2;
        em3 = iz3 * rpmass + in3 * rnmass - be.BindingEnergy( iz3,in3 ) + e3;
      }

      // Determine momenta of decay products.
      // Lorentz-transformation into reference frame.
      em1 = em1/1e+3;
      em2 = em2/1e+3;
      em3 = em3/1e+3;

      G4double em1Bef = em1;
      if( idecay > 0 ) em1Bef = std::sqrt( pP.e()*pP.e() - pP.vect().mag2() );

      G4double pr = 0;
      if( em1Bef >= em2 + em3 ) pr = std::sqrt( ( em1Bef*em1Bef - (em2+em3)*(em2+em3) )*( em1Bef*em1Bef - (em2-em3)*(em2-em3) ) ) / ( 2.0*em1Bef );

      G4double cos1 = 1.0 - 2.0*G4UniformRand();
      G4double sin1 = std::sqrt( 1.0 - cos1*cos1 );
      G4double phi1 = 2.0 * pi * G4UniformRand();

      G4double pxr = pr*sin1*std::cos(phi1);
      G4double pyr = pr*sin1*std::sin(phi1);
      G4double pzr = pr*cos1;
      G4ThreeVector ppr( pxr, pyr, pzr );

      G4double pcs = pP.vect()*ppr;

      G4double ecm1 = std::sqrt( em2*em2 + ppr.mag2() );
      G4double trans1 = ( pcs / ( pP.e() + em1Bef ) + ecm1 ) / em1Bef;

      G4double ecm2 = std::sqrt( em3*em3 + ppr.mag2() );
      G4double trans2 = (-pcs / ( pP.e() + em1Bef ) + ecm2 ) / em1Bef;

      idecay++;

      // determine the quantities of two daughters
      const G4ParticleDefinition* pd3 = nullptr;
      if( M3 == 1 )
      {
        if( iz3 == 1 ) pd3 = G4ParticleTable::GetParticleTable()->FindParticle("proton");
        else pd3 = G4ParticleTable::GetParticleTable()->FindParticle("neutron");
      }
      else pd3 = G4IonTable::GetIonTable()->GetIon( iz3 , M3 , 0.0 );

      G4ThreeVector p2 =  ppr + pP.vect()*trans1;
      p4CM2.setVect( p2 );
      p4CM2.setE( std::sqrt( p2.mag2() + em2*em2 ) );

      G4ThreeVector p3 = -ppr + pP.vect()*trans2;
      p4CM3.setVect( p3 );
      p4CM3.setE( std::sqrt( p3.mag2() + em3*em3 ) );

      // Store only for light nucleus
      G4DynamicParticle* dp3 = new G4DynamicParticle( pd3, p4CM3.vect()*GeV );
      theParticleChangeInThisFunction.AddSecondary( dp3 );


      if( e2 <= 1.0*MeV )
      {
        const G4ParticleDefinition* pd2 = nullptr;
        if( M2 == 1 ) 
        {
          if( iz2 == 1 ) pd2 = G4ParticleTable::GetParticleTable()->FindParticle("proton");
          else pd2 = G4ParticleTable::GetParticleTable()->FindParticle("neutron");
        }
        else pd2 = G4IonTable::GetIonTable()->GetIon( iz2 , M2 , e2 );

        G4DynamicParticle* dp2 = new G4DynamicParticle( pd2, p4CM2*GeV );
        theParticleChangeInThisFunction.AddSecondary( dp2 );

        return ;
      }

    }

    if( jdec == 0 )
    {
      m1 = iz1 + in1;

      const G4ParticleDefinition* pd2 = nullptr;
      if( m1 == 1 ) 
      {
        if( iz1 == 1 ) pd2 = G4ParticleTable::GetParticleTable()->FindParticle("proton");
        else pd2 = G4ParticleTable::GetParticleTable()->FindParticle("neutron");
      }
      else pd2 = G4IonTable::GetIonTable()->GetIon( iz1 , m1 , e1 );

      G4DynamicParticle* dp2 = new G4DynamicParticle( pd2, pP.vect()*GeV );
      theParticleChangeInThisFunction.AddSecondary( dp2 );

      return ;
    }

  }

}

void NxQMDReaction::SDMFISS( G4int iz1, G4int in1, G4double e1, G4int j1, G4int &iz2, G4int &in2, G4double &e2, G4int &j2, G4int &iz3, G4int &in3, G4double &e3, G4int &j3, G4double &barf, G4double &saf )
{
  G4double ddct = - 30.0;
  G4double bnorm = 1.2011;
  G4int mcrit = 1000;
  G4double ccoul = 0.001439767;

  // temperature and width of the mass distribution
  G4int m1 = iz1 + in1;
  G4double rm1 = G4double( m1 );
  G4double rz1 = G4double( iz1 );

  G4int M2 = 0;
  G4double rm2 = 0;

  G4double temp = std::sqrt( std::abs( ( e1 - barf ) / saf ) );
  G4double width = ( e1 - barf + 7.0 ) * bnorm;

  if( iz1 < 89 )
  {
    // mass of fission fragment for subactinides
    G4int imsa = 1;

    rm2 = G4UniformRand()*( rm1 - 1.0 );
    G4double rarg = - ( rm2 - rm1/2.0 )*( rm2 - rm1/2.0 ) / (width*width);
    M2 = G4int( rm2 );
    while( ( rarg < ddct ) || ( G4UniformRand() > std::exp(rarg) ) || ( M2 == 0 || M2 == m1 ) )
    {
      imsa++;
      if( imsa < mcrit )
      {
        rm2 = G4UniformRand()*( rm1 - 1.0 );
        rarg = - ( rm2 - rm1/2.0 )*( rm2 - rm1/2.0 ) / (width*width);
        M2 = G4int( rm2 );
      }
      else
      {
        M2 = m1/2;
        break;
      }
    }
  }
  else
  {
    // mass of fission fragment for actinides
    G4double bm1 = 0.4 * rm1;
    G4double bm2 = 0.5 * rm1;
    G4double bm3 = 0.6 * rm1;

    G4double exm = e1 + 6.0;

    G4double alpa = 19.98160;
    G4double beta = 78.61184;
    if( exm <= 25.0 ) 
    {
      alpa = std::exp( 0.5991 * exm - 13.1869 );
      beta = std::exp( 0.7013 * exm - 17.5325 );
    }
    else if( exm <= 40.0 ) 
    {
      alpa = std::exp( 0.2008 * std::pow(exm, 0.8) - 0.8451 );
      beta = std::exp( 2.2672 * std::sqrt(exm)- 11.3431 );
    }
    else if( exm <= 48.0 ) beta = std::exp( 2.2672 * std::sqrt(exm)- 11.3431 );

    G4double rdm1 = alpa + beta * std::exp( -(bm1-bm2)*(bm1-bm2) / (width*width) ) + alpa * std::exp( -(bm1-bm3)*(bm1-bm3) / (width*width) );
    G4double rdm2 = beta + 2.0 * alpa * std::exp( -(bm1-bm2)*(bm1-bm2) / (width*width) );
    G4double rdmax = std::max( rdm1, rdm2 ) * 1.1;

    G4int imsa = 0;

    rm2  = G4UniformRand() * ( rm1 - 1.0 );
    G4double ear1 = 0.0;
    G4double ear2 = 0.0;
    G4double ear3 = 0.0;

    G4double rar1 = - ( rm2 - bm1 )*( rm2 - bm1 ) / ( width*width );
    if( rar1 > ddct ) ear1 = std::exp( rar1 );
    G4double rar2 = - ( rm2 - bm2 )*( rm2 - bm2 ) / ( width*width );
    if( rar2 > ddct ) ear2 = std::exp( rar2 );
    G4double rar3 = - ( rm2 - bm3 )*( rm2 - bm3 ) / ( width*width );
    if( rar3 > ddct ) ear3 = std::exp( rar3 );

    M2 = G4int( rm2 );

    while( ( G4UniformRand()*rdmax > ear1+ear2+ear3 ) || ( M2 == 0 || M2 == m1 ) )
    {
      if( imsa < mcrit )
      {
        rm2  = G4UniformRand() * ( rm1 - 1.0 );
        ear1 = 0.0;
        ear2 = 0.0;
        ear3 = 0.0;

        rar1 = - ( rm2 - bm1 )*( rm2 - bm1 ) / ( width*width );
        if( rar1 > ddct ) ear1 = std::exp( rar1 );
        rar2 = - ( rm2 - bm2 )*( rm2 - bm2 ) / ( width*width );
        if( rar2 > ddct ) ear2 = std::exp( rar2 );
        rar3 = - ( rm2 - bm3 )*( rm2 - bm3 ) / ( width*width );
        if( rar3 > ddct ) ear3 = std::exp( rar3 );
      }
      else
      {
        M2 = m1/2;
        break;
      }
    }
  }

  // deetermine the charge of fission fragment
  G4double rho = 1.1;
  G4double r0 = 1.2;
  G4double bets = -31.4506;
  G4double phi = 44.2355;

  G4double ss = 0.1*ccoul*1e+3 / r0 / bets * std::pow( (rm1/2), 2./3. ) * ( 1.0 - 5./8./rho );
  G4double zbar = -ss*rz1/2 + ( 1. + ss )*G4double( M2 )*rz1/rm1;

  G4double widi = - 16.0 * bets / rm1 / temp * ( 1. + phi / bets * std::pow( ( 2. / rm1 ), (1./3.) ) - 0.055 * ccoul * 1e+3 / r0 / bets * std::pow( rm1, 2./3. ) );

  G4int imsa = 0;
  G4double rz2 = G4UniformRand()*( rz1 - 1.0 );
  G4double rarg = -( rz2 - zbar )*( rz2 - zbar ) * widi;
  iz2 = G4int( rz2 );

  while( ( rarg < ddct ) || ( G4UniformRand() > std::exp(rarg) ) || ( iz2 == 0 || iz2 >= M2 || iz2 == iz1 ) )
  {
    imsa++;
    if( imsa < mcrit )
    {
      rz2 = G4UniformRand()*( rz1 - 1.0 );
      rarg = -( rz2 - zbar )*( rz2 - zbar ) * widi;
      iz2 = G4int( rz2 );
    }
    else
    {
      iz2 = std::min( M2/2 , iz1/2 );
      break;
    }
  }

  // now fission fragments are determined
  G4int M3 = m1 - M2;
  iz2 = iz2-1;
  iz2 = iz2+1;

  if( iz2 < M2 && iz2 <= iz1 ) iz3 = iz1 - iz2;
  while( iz3 >= M3 )
  {
    iz2 = iz2+1;
    if( iz2 < M2 && iz2 <= iz1 ) iz3 = iz1 - iz2;
  }

  in2 = M2 - iz2;
  in3 = M3 - iz3;

  G4double rm = G4double( M2*M3 ) / G4double( m1 );

  // determine the kinetic energy and excitation energy

  G4double rad2 = 1.2 * std::pow( G4double( M2 ), 1./3. );
  G4double rad3 = 1.2 * std::pow( G4double( M3 ), 1./3. );
  G4double RAD = rad2 + rad3;

  G4double amoi2 = 2./5. * M2 * (rad2*rad2);
  G4double amoi3 = 2./5. * M3 * (rad3*rad3);
  G4double amoi23 = rm * RAD*RAD + amoi2 + amoi3;

  G4double xj2 = j1 * amoi2/amoi23;
  G4double xj3 = j1 * amoi3/amoi23;

  j2 = xj2;
  j3 = xj3;

  // rotation energy and relative motion
  G4double er = ( j1 - xj2 - xj3 )*( j1 - xj2 - xj3 ) / 2.0 / ( amoi23 - amoi2 - amoi3 );
  er = er + 0.1071*rz1*rz1 / std::pow( rm1, 1./3. ) + 22.2;

  NxQMDNucleus be;
  G4double qvalf = be.BindingEnergy( iz1, in1 ) - be.BindingEnergy( iz2, in2 ) - be.BindingEnergy( iz3, in3 );
  G4double etf = std::max( 0.0, e1 - qvalf );
  G4double efx = etf - er;

  if( efx < 0.0 )
  {
    er = etf;
    efx = 0.0;
  }

  e2 = efx / rm1*M2;
  e3 = efx / rm1*M3;
}

void NxQMDReaction::SDMFISW( G4int iz1, G4int in1, G4double e1, G4int , G4double &tcn, G4double &tcsf, G4double &barf, G4double &saf )
{
  G4double ddct  = -30.0;
  G4double sanf  =  10.0;
  G4double saa   =  7.9169e-08;
  G4double sbb   = -1.6143e-04;
  G4double scc   =  1.0922;
  G4double rk0   =  13.0;

  tcsf = 0.0;

  G4int m1 = iz1 + in1;
  if( m1 <= 20 ) return;

  G4double san = G4double( m1 )/sanf;
  saf = ( saa * e1*e1 + sbb * e1 + scc ) * san;

  NxQMDNucleus be;
  G4double qvaln = be.BindingEnergy( iz1, in1 ) - be.BindingEnergy( iz1, in1 - 1 );
  //G4double ss = e1 - qvaln;

  // ----------------------------
  // barf = SDMFISB(m1, iz1);
  // START OF SDMFISB

  G4double fba[64] = { 5.69, 5.50, 5.08, 5.07, 5.69, 5.42, 5.26, 5.45, 5.59,
    5.42, 5.48, 5.45, 5.41, 5.29, 5.24, 5.57, 5.45, 5.65,
    5.48, 5.67, 5.79, 5.97, 5.92, 5.91, 5.83, 5.89, 5.65,
    5.63, 5.42, 5.69, 6.10, 6.02, 6.17, 5.96, 6.17, 5.82,
    6.25, 6.22, 6.40, 6.16, 6.17, 5.94, 5.92, 5.71, 5.67,
    6.40, 6.59, 6.34, 6.44, 6.09, 6.26, 5.82, 5.92, 5.37,
    6.56, 6.45, 6.53, 6.41, 6.54, 6.32, 6.32, 6.10, 5.89,
    5.48 };

  G4double fbb[64] = { 7.89, 7.68, 7.30, 7.34, 7.35, 7.14, 7.04, 6.58, 6.79,
    6.68, 6.80, 6.84, 6.86, 6.79, 6.80, 6.26, 6.21, 6.48,
    6.38, 5.75, 5.95, 6.20, 6.23, 6.29, 6.28, 6.40, 6.23,
    6.26, 6.12, 5.21, 5.69, 5.68, 5.93, 5.79, 6.08, 5.79,
    5.34, 5.39, 5.65, 5.48, 5.46, 5.41, 5.52, 5.32, 5.34,
    4.87, 5.15, 4.98, 5.16, 4.89, 5.13, 4.77, 4.94, 4.45,
    4.50, 4.38, 4.54, 4.50, 4.72, 4.57, 4.65, 4.50, 4.36,
    4.02 };

  G4double sdmfisb = 0;
  if( m1 <= 90 ) sdmfisb = 52.0 * std::exp( - ( ( m1 - 90.0 ) / 84.7 )*( ( m1 - 90.0 ) / 84.7 ) );
  else if( m1 <= 200 ) sdmfisb = 52.0 * std::exp( - ( ( m1 - 90.0 ) / 110.0 )*( ( m1 - 90.0 ) / 110.0 ) );
  else if( m1 <= 224 ) sdmfisb = 23.0 * std::exp( - ( ( m1 - 210.0 ) / 13.2 )*( ( m1 - 210.0 ) / 13.2 ) );
  else sdmfisb = 52.0 * std::exp( - ( ( m1 - 90.0 ) / 84.7 )*( ( m1 - 90.0 ) / 84.7 ) );

  G4int ifis = 0;

  if( iz1 == 88 )
  {
    if( m1 <= 228 ) ifis = 1  + m1 - 225;
  }
  else if( iz1 == 89 ) 
  {
    if( m1 >= 226 && m1 <= 228 ) ifis = 5  + m1 - 226;
  }
  else if( iz1 == 90 ) 
  {
    if( m1 >= 227 && m1 <= 234 ) ifis = 8  + m1 - 227;
  }
  else if( iz1 == 91 ) 
  {
    if( m1 >= 230 && m1 <= 233 ) ifis = 16 + m1 - 230;
  }
  else if( iz1 == 92 ) 
  {
    if( m1 >= 231 && m1 <= 240 ) ifis = 20 + m1 - 231;
  }
  else if( iz1 == 93 ) 
  {
    if( m1 >= 233 && m1 <= 239 ) ifis = 30 + m1 - 233;
  }
  else if( iz1 == 94 ) 
  {
    if( m1 >= 237 && m1 <= 245 ) ifis = 37 + m1 - 237;
  }
  else if( iz1 == 95 ) 
  {
    if( m1 >= 239 && m1 <= 247 ) ifis = 46 + m1 - 239;
  }
  else if( iz1 == 96 ) 
  {
    if( m1 >= 241 && m1 <= 250 ) ifis = 55 + m1 - 241;
  }

  if( ifis != 0 ) sdmfisb = std::max( fba[ifis-1], fbb[ifis-1] );

  barf = sdmfisb;
  // END OF SDMFISB
  // ---------------------------

  if( e1 - qvaln > 0.0 && e1 - barf > 0.0 )
  {
    G4double ssn = 2.0 * std::sqrt( san * (e1-qvaln) );
    G4double ssf = 2.0 * std::sqrt( san * (e1-barf ) );

    G4double ssfn = ssf - ssn;
    if( ssfn > -ddct ) ssfn = -ddct;

    G4double ratfn = 0.0;
    if( ssfn >= ddct ) ratfn = rk0 * san * ( ssf - 1.0 ) / ( 4.0*std::pow( G4double( m1 ), 2./3. )*saf*(e1-qvaln) ) * std::exp( ssfn );

    if( ratfn > 0.0 ) tcsf = tcn*ratfn;
  }

}

void NxQMDReaction::SDMWID0( G4int iz1, G4int in1, G4double ex1, G4int j1, G4int &iz2, G4int &in2, G4double &ex2, G4int &j2, G4int &iz3, G4int &in3, G4double &ex3, G4int &j3, G4double &totwid, G4double *pwid, G4int ifdec, G4int &ipdec )
{
  G4int ievmax = 6;
  G4double ccoul = 0.001439767;

  G4double ddct = -30.0;
  G4int mcrit = 1000;
  G4double denpa = 8.0;

  G4double e1 = ex1;
  G4int m1 = iz1+in1;

  if( ifdec == 1 )
  {
    iz3 = izip[ipdec];
    in3 = inip[ipdec];
    ex3 = 0.0;

    iz2 = iz1 - iz3;
    in2 = in1 - in3;

    G4double M2 = iz2 + in2;
    //G4double M3 = iz3 + in3;

    j3 = jip[ipdec];
    j2 = std::max( 0, j1 - j3 );

    // Determine the energy and momentum
    G4double erel = 0;
    if( e1 - qvalp[ipdec] - eclbp[ipdec] < 0.1 || M2 == 1 ) erel = std::max( 0.0, e1 - qvalp[ipdec] );
    else 
    {
      G4double sa = G4double( M2 )/denpa;

      G4double s2 = s[ipdec]*s[ipdec];
      G4double s3 = s[ipdec]*s[ipdec]*s[ipdec];
      G4double s4 = s[ipdec]*s[ipdec]*s[ipdec]*s[ipdec];
      G4double t = ( (s3 - 6.0*s2 + 15.0*s[ipdec] - 15.0) + smi[ipdec]/8.0*(s4 - 12.0*s2 + 15.0*s[ipdec]) ) / sa / ey1[ipdec];

      if( t <= 0.0 ) 
      {
        erel = std::max( 0.0, e1 - qvalp[ipdec] );
        ex2 = std::max( 0.0, e1 - erel - qvalp[ipdec] );
        return;
      }

      G4double ermax = e1 - qvalp[ipdec];
      G4double smax = t / 2.718282;

      G4int itry = 1;
      erel = eclbp[ipdec] + ( ermax - eclbp[ipdec] ) * G4UniformRand();
      G4double erc  = erel - eclbp[ipdec];

      while( itry < mcrit && erc*std::exp(-erc/t) < smax*G4UniformRand() ) 
      {
        itry++;
        erel = eclbp[ipdec] + ( ermax - eclbp[ipdec] ) * G4UniformRand();
        erc  = erel - eclbp[ipdec];
      }

      ex2 = std::max( 0.0, e1 - erel - qvalp[ipdec] );
      return;
    }
  }
  else
  {
    pwid[0] = 0.0;

    totwid = 0.0;

    for( G4int ipid = 1; ipid <= ievmax; ipid++ )
    {
      eclbp[ipid] = 0;
      qvalp[ipid] = 0;
      pwid[ipid] = 0;
    }

    G4double s0 = 2.0 * std::sqrt( G4double( m1 )/denpa * e1 );

    for( G4int ipid = 1; ipid <= ievmax; ipid++ )
    {
      s[ipid] = 0.0;

      // Emission Particle
      iz3 = izip[ipid];
      in3 = inip[ipid];
      G4int M3 = iz3 + in3;

      // Residue Particle
      iz2 = iz1 - iz3;
      in2 = in1 - in3;
      G4int M2 = iz2 + in2;

      if( iz3 > iz2 || M3 > M2 || iz2 >= M2 || iz2 < 0 || in2 < 0 ) continue;

      // Q-value and Coulomb barrier
      NxQMDNucleus be;
      qvalp[ipid] = be.BindingEnergy( iz1, in1 ) - be.BindingEnergy( iz2, in2 ) - be.BindingEnergy( iz3, in3 );

      G4double a23 = std::pow( G4double( M2 ), 1./3. );
      eclbp[ipid] = ccoul * 1e+3 * G4double( iz2 ) * G4double( iz3 ) / (sepc[ipid][0] + sepc[ipid][1]*a23);

      // Level Density
      G4double ss = e1 - eclbp[ipid] - qvalp[ipid];
      if( ss <= 0.0 ) continue;

      G4double sa = G4double( M2 )/denpa;
      s[ipid] = 2.0 * std::sqrt( sa*ss );

      G4double spl = 0;
      if( s[ipid] - s0 < ddct ) spl = 0.0;
      else spl = std::exp( s[ipid] - s0 );

      if( s[ipid] > -ddct ) smi[ipid] = 0.0;
      else smi[ipid] = std::exp( - s[ipid] );

      ey1[ipid] = ( 2.0*s[ipid]*s[ipid] - 6.0*s[ipid] + 6.0 ) + ( s[ipid]*s[ipid] - 6.0 )*smi[ipid];
      pwid[ipid] = G4double( M3 ) * a23*a23 / (sa*sa) * spl * ey1[ipid];
      if( pwid[ipid] < 0.0 ) pwid[ipid] = 0.0;

      totwid += pwid[ipid];
    }
    return;
  }

}


void NxQMDReaction::calcOffSetOfCollision( G4double b , const G4ParticleDefinition* pd_proj , const G4ParticleDefinition* pd_targ , G4double ptot , G4double etot , G4double bmax , G4ThreeVector boostToCM )
{

  G4bool isPion = pd_proj->GetParticleName().contains("pi");

  G4int zp = 1;
  G4int ap = 1;
  if ( pd_proj->GetParticleType() == "nucleus" )
  {
    zp = pd_proj->GetAtomicNumber();
    ap = pd_proj->GetAtomicMass();
  }
  else 
  {
    // proton, neutron, mesons
    //zp = int ( pd_proj->GetPDGCharge()/eplus + 0.5 );  
    zp = int ( pd_proj->GetPDGCharge()/eplus );  
    // ap = 1;
  }

  G4int zt = pd_targ->GetAtomicNumber();
  G4int at = pd_targ->GetAtomicMass();

  //G4double mass_proj = pd_proj->GetPDGMass()/GeV;
  //G4double mass_targ = pd_targ->GetPDGMass()/GeV;
  G4double mass_proj = 0.9383*ap;
  G4double mass_targ = 0.9383*at;
  if( isPion ) mass_proj = 0.138*ap;

  G4double stot = std::sqrt ( etot*etot - ptot*ptot );

  G4double pstt = std::sqrt ( ( stot*stot - ( mass_proj + mass_targ ) * ( mass_proj + mass_targ ) 
        ) * ( stot*stot - ( mass_proj - mass_targ ) * ( mass_proj - mass_targ ) ) ) 
    / ( 2.0 * stot );

  G4double pzcc = pstt;
  G4double eccm = stot - ( mass_proj + mass_targ );



  // Check the ramx0 value
  //G4double rmax0 = 8.0;  // T.K dicide parameter value  // for low energy
  G4double rmax0 = bmax + 4.0;
  G4double zeroz = 0.0;

  G4double radpr = 0;
  G4double radta = 0;
  G4double rminm = 0;
  G4double r00 = 1.124;
  if( ap > 2 ) radpr = r00 * std::pow( G4double( ap ) , 1./3.);
  if( at > 2 ) radta = r00 * std::pow( G4double( at ) , 1./3.);

  if(ElabJQMD >= 9.9999999) rminm = 2.0;
  else if(ElabJQMD >= 0.1999999) rminm = 4.0;
  else rminm = 6.0;

  rmax0 = radpr / gampr + radta / gamta + rminm;

  zeroz = rmax0 * double ( ap ) / double ( at + ap ) + 16.0 - radpr - rmax0;

  // Initial distance rmax0
  if( !isPion )
  {
    if( b == 0 || ElabJQMD > 5.0 || zp*zt == 0 )
    {
      //b=0;
      coulomb_collision_rx_proj = b/2.0;
      coulomb_collision_rx_targ = -b/2.0;

      coulomb_collision_rz_proj = -rmax0 * double ( at ) / double ( ap + at ) - zeroz;
      coulomb_collision_rz_targ = rmax0 * double ( ap ) / double ( ap + at ) - zeroz;

      coulomb_collision_px_proj = 0;
      coulomb_collision_pz_proj = ptot;
      coulomb_collision_gamma_proj = std::sqrt(mass_proj*mass_proj + ptot*ptot) / mass_proj;

      coulomb_collision_gamma_targ = 1;
      coulomb_collision_px_targ = 0;
      coulomb_collision_pz_targ = 0;

      return;
    }

  }

  G4double rmax = std::sqrt( rmax0*rmax0 + b*b );
  //if( zp == 0 ) rmax = rmax0;

  G4double ccoul = 0.001439767;
  G4double pcca = 1.0 - double ( zp * zt ) * ccoul / eccm / rmax - ( b / rmax )*( b / rmax );

  G4double pccf = std::sqrt( pcca );

  //Fix for neutral particles
  G4double aas1 = 0.0;
  G4double bbs = 0.0;

  if ( zp != 0 )
  {
    G4double aas = 2.0 * eccm * b / double ( zp * zt ) / ccoul;
    bbs = 1.0 / std::sqrt ( 1.0 + aas*aas );
    aas1 = ( 1.0 + aas * b / rmax ) * bbs;
  }

  G4double cost = 0.0;
  G4double sint = 0.0;
  G4double thet1 = 0.0;
  G4double thet2 = 0.0;
  if ( 1.0 - aas1*aas1 <= 0 || 1.0 - bbs*bbs <= 0.0 )   
  {
    cost = 1.0;
    sint = 0.0;
  } 
  else 
  {
    G4double aat1 = aas1 / std::sqrt ( 1.0 - aas1*aas1 );
    G4double aat2 = bbs / std::sqrt ( 1.0 - bbs*bbs );

    thet1 = std::atan ( aat1 );
    thet2 = std::atan ( aat2 );

    //    TK enter to else block  
    G4double theta = thet1 - thet2;
    cost = std::cos( theta );
    sint = std::sin( theta );
  }

  G4double rzpr = -rmax * cost * ( mass_targ ) / ( mass_proj + mass_targ );
  G4double rzta =  rmax * cost * ( mass_proj ) / ( mass_proj + mass_targ );

  G4double rxpr = rmax / 2.0 * sint;

  G4double rxta = -rxpr;


  G4double pzpc = pzcc * (  cost * pccf + sint * b / rmax ); 
  G4double pxpr = pzcc * ( -sint * pccf + cost * b / rmax ); 

  G4double pztc = - pzpc;
  G4double pxta = - pxpr;

  G4double epc = std::sqrt ( pzpc*pzpc + pxpr*pxpr + mass_proj*mass_proj );
  G4double etc = std::sqrt ( pztc*pztc + pxta*pxta + mass_targ*mass_targ );

  G4double pzpr = pzpc;
  G4double pzta = pztc;
  G4double epr = epc;
  G4double eta = etc;

  // CM -> NN
  G4double gammacm = boostToCM.gamma();
  //G4double betacm = boostToCM.beta();
  G4double betacm = boostToCM.z();

  pzpr = pzpc + betacm * gammacm * ( gammacm / ( 1. + gammacm ) * pzpc * betacm + epc );
  pzta = pztc + betacm * gammacm * ( gammacm / ( 1. + gammacm ) * pztc * betacm + etc );
  epr = gammacm * ( epc + betacm * pzpc );
  eta = gammacm * ( etc + betacm * pztc );

  //G4double betpr = pzpr / epr;
  //G4double betta = pzta / eta;

  G4double gammpr = epr / ( mass_proj );
  G4double gammta = eta / ( mass_targ );

  pzta = pzta / double ( at );
  pxta = pxta / double ( at );

  pzpr = pzpr / double ( ap );
  pxpr = pxpr / double ( ap );

  //G4double zeroz = 0.0; 

  rzpr = rzpr -zeroz;
  rzta = rzta -zeroz;


  // Set results 
  coulomb_collision_gamma_proj = gammpr;
  coulomb_collision_rx_proj = rxpr;
  coulomb_collision_rz_proj = rzpr;
  coulomb_collision_px_proj = pxpr;
  coulomb_collision_pz_proj = pzpr;

  coulomb_collision_gamma_targ = gammta;
  coulomb_collision_rx_targ = rxta;
  coulomb_collision_rz_targ = rzta;
  coulomb_collision_px_targ = pxta;
  coulomb_collision_pz_targ = pzta;

}

void NxQMDReaction::setEvaporationCh()
{

  if ( gem == true ) 
    evaporation->SetGEMChannel();
  else
    evaporation->SetDefaultChannel();

}

void NxQMDReaction::ModelDescription(std::ostream& outFile) const
{
  outFile << "Lorentz covarianted Quantum Molecular Dynamics model for nucleus (particle) vs nucleus reactions\n";
}
