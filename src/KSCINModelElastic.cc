#include "KSCINModelElastic.hh"

#include "G4SystemOfUnits.hh"
#include "G4EventManager.hh"

#include "KSCINElasticCrossSection.hh"
#include "KSCINFunction.hh"

#include "EventAction.hh"

KSCINModelElastic::KSCINModelElastic()
  :G4HadronicInteraction("KSCINElasticModel")
{
  SetMinEnergy(0.*eV);
  SetMaxEnergy(150.*MeV);

  theResult = new G4HadFinalState();
}

KSCINModelElastic::~KSCINModelElastic()
{
  delete theResult;
}

G4bool KSCINModelElastic::IsApplicable(const G4HadProjectile &, G4Nucleus &)
{
  return true;
}

G4HadFinalState * KSCINModelElastic::ApplyYourself(const G4HadProjectile& aTrack, G4Nucleus& target )
{
  //G4AnalysisManager* analysisManager = G4AnalysisManager::Instance();
  EventAction* eventAction = (EventAction*) G4EventManager::GetEventManager()->GetUserEventAction();

  G4int A = target.GetA_asInt();
  G4int Z = target.GetZ_asInt();

  G4double KinEng_Int = aTrack.GetKineticEnergy();

  if( KinEng_Int < 0.001 ) return theResult;

  KSCINFunction SFunction;

  G4String theChannel = "";
  if(A == 1 || Z == 1) theChannel = "Hydrogen";
  if(A == 12 || Z == 6) theChannel = "Carbon";

  // Hydrogen Elastic
  if( theChannel == "Hydrogen" )
  {
    //G4cout << ReactionName << G4endl;
    // Convert into CM frame
    G4double Vn = 0; // Velocity of neutron
    G4double Vcom = 0; // Velocity of CM
    G4double EnCM = 0; // Energy of neutron in CM
    G4double EpCM = 0; // Energy of Carbon in CM

    Vn = SFunction.VELOCITY(Neutron, KinEng_Int);
    SFunction.CMTRAN(Neutron, Proton, Vn, Vcom, EnCM, EpCM);

    G4double Vnc = SFunction.VELOCITY(Neutron, EnCM);
    G4double Vpc = SFunction.VELOCITY(Proton, EpCM);

    G4double Xp = 0; G4double Yp = 0; G4double Zp = 0;
    G4double PMU[21] = {0};
    if( KinEng_Int < 16.0 )
    {
      // Isotropic
      SFunction.RVECT(Xp, Yp, Zp);
    }
    else
    {
      // Angular distribution : P(E,MU) = AA(E) + B(E) * MU + C(E)* MU**2 )

      G4double AA = SFunction.EXTERP(ENERGY, ALPHA, KinEng_Int, 13, 1);
      G4double B = SFunction.EXTERP(ENERGY, BETA, KinEng_Int, 13, 1);
      G4double C = SFunction.EXTERP(ENERGY, GAMMA, KinEng_Int, 13, 1);
      G4double D = SFunction.EXTERP(ENERGY, DELTA, KinEng_Int, 13, 1);
      G4double E = SFunction.EXTERP(ENERGY, EPSIR, KinEng_Int, 13, 1);

      G4double B2 = B/2.;
      G4double C3 = C/3.;
      G4double D4 = D/4.;
      G4double E5 = E/5.;
      for(G4int i=0; i<21; i++)
      {
        PMU[i] = AA*(XMU[i] + 1) + B2*(XMUSQ[i] - 1) + C3*(XMUCUB[i] + 1) + D4*(XMUTRI[i] - 1) + E5*(XMUFOR[i] + 1);
      }

      G4double RAND = G4UniformRand() * PMU[20];
      G4double Xxmu = SFunction.EXTERP(PMU, XMU, RAND, 21, 1);
      /*
      G4double Xxmu = GetHydCosTheta( KinEng_Int );
      */

      G4double RANN = G4UniformRand() * 6.28318530;
      G4double Sinphi = std::sin(RANN);
      G4double Cosphi = std::cos(RANN);


      G4double SinTheta = std::sqrt(1 - Xxmu*Xxmu);
      Xp = SinTheta*Cosphi;
      Yp = SinTheta*Sinphi;
      Zp = Xxmu;
    }

    G4double Vnx = Xp*Vnc;
    G4double Vny = Yp*Vnc;
    G4double Vnz = Zp*Vnc;

    G4double Vpx = -Xp*Vpc;
    G4double Vpy = -Yp*Vpc;
    G4double Vpz = -Zp*Vpc;

    G4double VnLX = 0; G4double VnLY = 0; G4double VnLZ = 0;
    SFunction.LABTRAN(Vnx, Vny, Vnz, Vcom, VnLX, VnLY, VnLZ);
    G4double VnLab = std::sqrt(VnLX*VnLX + VnLY*VnLY + VnLZ*VnLZ);
    G4double EnLab = SFunction.EFROMV(Neutron, VnLab);

    G4double VpLX = 0; G4double VpLY = 0; G4double VpLZ = 0;
    SFunction.LABTRAN(Vpx, Vpy, Vpz, Vcom, VpLX, VpLY, VpLZ);
    G4double VpLab = std::sqrt(VpLX*VpLX + VpLY*VpLY + VpLZ*VpLZ);
    G4double EpLab = SFunction.EFROMV(Proton, VpLab);


    // Generate a Secondary Proton
    G4DynamicParticle* theSecProton = new G4DynamicParticle;
    G4ParticleDefinition* theSecProtonDefinition = G4Proton::Proton();
    theSecProton->SetDefinition(theSecProtonDefinition);
    theSecProton->SetKineticEnergy(EpLab);
    theSecProton->SetMomentumDirection( G4ThreeVector(VpLX/VpLab, VpLY/VpLab, VpLZ/VpLab) );


    theResult->SetEnergyChange(EnLab);
    theResult->SetMomentumChange( G4ThreeVector(VnLX/VnLab, VnLY/VnLab, VnLZ/VnLab) );
    theResult->AddSecondary(theSecProton);

    eventAction->AddHydrogenReaction();
  }
  // Carbon Elastic
  else if( theChannel == "Carbon" )
  {
    // Convert into CM frame
    G4double Vn = 0; // Velocity of neutron
    G4double Vcom = 0; // Velocity of CM
    G4double EnCM = 0; // Energy of neutron in CM
    G4double EcCM = 0; // Energy of Carbon in CM

    Vn = SFunction.VELOCITY(Neutron, KinEng_Int);
    SFunction.CMTRAN(Neutron, C12, Vn, Vcom, EnCM, EcCM);

    G4double Vnca = SFunction.VELOCITY(Neutron, EnCM);
    G4double Vcca = SFunction.VELOCITY(C12, EcCM);

    G4double Fi[6] = {0};

    Fi[0] = SFunction.EXTERP(PSCATE, PSCATB1, KinEng_Int, 220, 3);
    Fi[1] = SFunction.EXTERP(PSCATE, PSCATB2, KinEng_Int, 220, 3);
    Fi[2] = SFunction.EXTERP(PSCATE, PSCATB3, KinEng_Int, 220, 3);
    Fi[3] = SFunction.EXTERP(PSCATE, PSCATB4, KinEng_Int, 220, 3);
    Fi[4] = SFunction.EXTERP(PSCATE, PSCATB5, KinEng_Int, 220, 3);
    Fi[5] = SFunction.EXTERP(PSCATE, PSCATB6, KinEng_Int, 220, 3);

    G4double FMU = SFunction.CHOOSL(Fi, 6); // FMU = CosTheta

    G4double SinTheta = std::sqrt(1. - FMU*FMU);

    G4double Phi = 6.28318530*G4UniformRand();
    G4double SinPhi = std::sin(Phi);
    G4double CosPhi = std::cos(Phi);

    G4double Xp = SinTheta*CosPhi;
    G4double Yp = SinTheta*SinPhi;
    G4double Zp = FMU;

    G4double Vnx = Xp*Vnca; G4double Vny = Yp*Vnca; G4double Vnz = Zp*Vnca;
    G4double Vcx = -Xp*Vcca; G4double Vcy = -Yp*Vcca; G4double Vcz = -Zp*Vcca;

    G4double VnLX = 0; G4double VnLY = 0; G4double VnLZ = 0;
    SFunction.LABTRAN(Vnx, Vny, Vnz, Vcom, VnLX, VnLY, VnLZ);
    G4double VnLab = std::sqrt(VnLX*VnLX + VnLY*VnLY + VnLZ*VnLZ);
    G4double EnLab = SFunction.EFROMV(Neutron, VnLab);

    G4double VcLX = 0; G4double VcLY = 0; G4double VcLZ = 0;
    SFunction.LABTRAN(Vcx, Vcy, Vcz, Vcom, VcLX, VcLY, VcLZ);
    G4double VcLab = std::sqrt(VcLX*VcLX + VcLY*VcLY + VcLZ*VcLZ);
    G4double EcLab = SFunction.EFROMV(C12, VcLab);

    // Generate a Secondary C12
    G4DynamicParticle* theSecC12 = new G4DynamicParticle;
    G4ParticleDefinition* theSecC12Definition = G4IonTable::GetIonTable()->GetIon(6,12,0.);
    theSecC12->SetDefinition(theSecC12Definition);
    theSecC12->SetKineticEnergy(EcLab);
    theSecC12->SetMomentumDirection( G4ThreeVector(VcLX/VcLab, VcLY/VcLab, VcLZ/VcLab) );

    theResult->SetEnergyChange(EnLab);
    theResult->SetMomentumChange( G4ThreeVector(VnLX/VnLab, VnLY/VnLab, VnLZ/VnLab) );
    theResult->AddSecondary(theSecC12);

    eventAction->AddCarbonElasticReaction();
  }

  theResult->SetStatusChange( suspend );
  return theResult;
}

G4double KSCINModelElastic::GetHydCosTheta( G4double KE )
{
  G4double angcm = -1.; G4int indx = -1;
  for( G4int i=0; i<70; i++ )
  {
    if( hydrene[i] <= KE && KE < hydrene[i+1] )
    {
      indx = i;
      break;
    }
  }

  G4double prob[21] = {0};
  for( G4int i=0; i<21; i++ ) 
  {
    prob[i] = (hydrang[indx+1][i] - hydrang[indx][i]) / (hydrene[indx+1] + hydrene[indx]) * (KE - hydrene[indx]) + hydrang[indx][i];
  }

  G4double accp[21] = {0};
  for( G4int i=1; i<21; i++ )
  {
    G4double aa = (prob[i-1] - prob[i]) / (hmu[i-1] - hmu[i]);
    G4double bb = prob[i] - aa*hmu[i];
    G4double pup = 1./2. * aa * hmu[i]*hmu[i] + bb*hmu[i];
    G4double plw = 1./2. * aa * hmu[i-1]*hmu[i-1] + bb*hmu[i-1];
    accp[i] = accp[i-1] + (pup - plw);
  }

  G4double ran = G4UniformRand();
  G4double xprob = ran*accp[20];

  for( G4int i=0; i<20; i++ )
  {
    if( accp[i] <= xprob && xprob < accp[i+1] ) indx = i;
    else if ( accp[20] <= xprob )
    {
      xprob = accp[20];
      indx = 20;
    }
  }
  angcm = (hmu[indx+1] - hmu[indx]) / (accp[indx+1] - accp[indx])*(xprob-accp[indx]) + hmu[indx];
  return angcm;
}
