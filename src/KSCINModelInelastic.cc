#include "KSCINModelInelastic.hh"
#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"
#include "G4EventManager.hh"

#include "KSCINAngularDistribution.hh"
#include "KSCINDecayTable.hh"
#include "KSCINSelectChannel.hh"

#include "EventAction.hh"


KSCINModelInelastic::KSCINModelInelastic(G4ParticleDefinition*, G4bool PSDOption, const char*)
  :G4HadronicInteraction("KSCINInelasticModel")
{
  SetMinEnergy( 0.0 );
  SetMaxEnergy( 150.*MeV );

  theResult = new G4HadFinalState();
  fSwitchPSD = PSDOption;
}

KSCINModelInelastic::~KSCINModelInelastic()
{
  delete theResult;
}

G4bool KSCINModelInelastic::IsApplicable(const G4HadProjectile &projectile, G4Nucleus &target)
{
  G4bool result = false;
  G4int Z = target.GetZ_asInt();
  G4int A = target.GetA_asInt();
  if( projectile.GetDefinition() == G4Neutron::Neutron() )
  {
    if( (Z == 1 || Z == 6) && (A == 1 || A == 12) ) result = true;
  }
  return result;
  //return true;
}

G4ThreeVector KSCINModelInelastic::GenMomDir(G4ThreeVector MomDirIn, G4double theta, G4double phi)
{
  G4double SinTh = sin(theta);
  G4double CosTh = cos(theta);
  G4double SinPh = sin(phi);
  G4double CosPh = cos(phi);
  G4double CONS = std::sqrt( std::abs((1. - pow(MomDirIn[2],2))) );

  G4ThreeVector MomDirOut;
  MomDirOut[0] = SinTh*CosPh;
  MomDirOut[1] = SinTh*SinPh;
  MomDirOut[2] = CosTh;

  if(CONS > 1e-8)
  {
    // If CONS > 1e-8, not on z-axis, so need to change frames as below:
    MomDirOut[0] = (SinTh*CosPh*MomDirIn[0]*MomDirIn[2]/CONS) +
      (SinTh*SinPh*MomDirIn[1]/CONS) +
      (CosTh*MomDirIn[0]);
    MomDirOut[1] = (SinTh*CosPh*MomDirIn[1]*MomDirIn[2]/CONS) -
      (SinTh*SinPh*MomDirIn[0]/CONS) +
      (CosTh*MomDirIn[1]);
    MomDirOut[2] = -(SinTh*CosPh*CONS) + CosTh*MomDirIn[2];
  }

  G4double Norm = std::sqrt(pow(MomDirOut[0],2)+pow(MomDirOut[1],2)+pow(MomDirOut[2],2));
  //G4double DiffNorm = abs(1.-Norm);

  if(Norm != 1.)
  {
    MomDirOut[0] /= Norm;
    MomDirOut[1] /= Norm;
    MomDirOut[2] /= Norm;
  }

  return MomDirOut;
}

G4String KSCINModelInelastic::GetChannel(G4double Energy)
{
  G4String fChannel = "";
  G4double TotalCrossSection = 0;
  G4double NormXS[10] = {0};

  TotalCrossSection += GetNGAMMAXS(Energy);
  TotalCrossSection += GetN2NXS(Energy);
  TotalCrossSection += GetN3HEXS(Energy);
  TotalCrossSection += GetNALPHAXS(Energy);
  TotalCrossSection += GetNDXS(Energy);
  TotalCrossSection += GetN3AXS(Energy);
  TotalCrossSection += GetNPXS(Energy);
  TotalCrossSection += GetNPNXS(Energy);
  TotalCrossSection += GetNTXS(Energy);


  NormXS[0] = GetNGAMMAXS(Energy)/TotalCrossSection;
  NormXS[1] = NormXS[0] + GetN2NXS(Energy)/TotalCrossSection;
  NormXS[2] = NormXS[1] + GetN3HEXS(Energy)/TotalCrossSection;
  NormXS[3] = NormXS[2] + GetNALPHAXS(Energy)/TotalCrossSection;
  NormXS[4] = NormXS[3] + GetNDXS(Energy)/TotalCrossSection;
  NormXS[5] = NormXS[4] + GetN3AXS(Energy)/TotalCrossSection;
  NormXS[6] = NormXS[5] + GetNPXS(Energy)/TotalCrossSection;
  NormXS[7] = NormXS[6] + GetNPNXS(Energy)/TotalCrossSection;
  NormXS[8] = NormXS[7] + GetNTXS(Energy)/TotalCrossSection;


  G4double Random = G4UniformRand();
  if( Random <= NormXS[0] ) fChannel = "N_C12_NGamma";
  else if( Random <= NormXS[1] ) fChannel = "N_C12_N2N_C11";
  else if( Random <= NormXS[2] ) fChannel = "N_C12_He3_Be10";
  else if( Random <= NormXS[3] ) fChannel = "N_C12_A_Be9";
  else if( Random <= NormXS[4] ) fChannel = "N_C12_D_B11";
  else if( Random <= NormXS[5] ) fChannel = "N_C12_NN3Alpha";
  else if( Random <= NormXS[6] ) fChannel = "N_C12_P_B12";
  else if( Random <= NormXS[7] ) fChannel = "N_C12_NNP_B11";
  else if( Random <= NormXS[8] ) fChannel = "N_C12_T_B10";


  return fChannel;
}

G4HadFinalState * KSCINModelInelastic::ApplyYourself(const G4HadProjectile& theTrack, G4Nucleus& target )
{
  G4int targZ = target.GetZ_asInt();
  G4int targA = target.GetA_asInt();
  if( !(targZ == 6 && targA == 12) ) return theResult;



  EventAction* eventAction = (EventAction*) G4EventManager::GetEventManager()->GetUserEventAction();                                                                                                
  if( fEventBef != eventAction->GetEventID() ) fEneut2 = 0.;

  //G4cout << "INELASTIC" << G4endl;
  G4double Xmu[37] = { 1.0, .99619, .98481, .965926, .939693, 0.90631, .866025, .81915, .76604, .707107, .64279, .57358, 0.5, .42262, .34202, .25882, .17305, .081557, 0.0, -.081557, -.17305, -.25882, -.34202, -.42262, -0.5, -.57358, -.64279, -.707107, -.76604, -.81915, -.866025, -.90631, -.939693, -.965926, -.98481, -.99619, -1.0 };
  // NNP_B11
  G4double Exc11[14] = { 0.0*MeV, 2.125*MeV, 4.445*MeV, 5.02*MeV, 6.743*MeV, 6.792*MeV, 7.286*MeV, 7.978*MeV,  8.56*MeV, 8.92*MeV, 9.2*MeV, 9.88*MeV, 10.33*MeV, 11.25*MeV };
  G4double PthetaNNP[37] = { 0.0, 0.0091, 0.0385, 0.091, 0.1601, 0.2333, 0.3069, 0.3782, 0.4456, 0.5078, 0.5644, 0.6151, 0.660, 0.6994, 0.7335, 0.7629, 0.7879, 0.8091, 0.8269, 0.842, 0.857, 0.8717, 0.8861, 0.9001, 0.9134, 0.9262, 0.9382, 0.9495, 0.9595, 0.9687, 0.9768, 0.9838, 0.9896, 0.9941, 0.9974, 0.9993, 1.0 };
  G4double PthetaPB12[37] = { 0.0, 0.0091, 0.0385, 0.091, 0.1601, 0.2333, 0.3069, 0.3782, 0.4456, 0.5078, 0.5644, 0.6151, 0.660, 0.6994, 0.7335, 0.7629, 0.7879, 0.8091, 0.8269, 0.842, 0.857, 0.8717, 0.8861, 0.9001, 0.9134, 0.9262, 0.9382, 0.9495, 0.9595, 0.9687, 0.9768, 0.9838, 0.9896, 0.9941, 0.9974, 0.9993, 1.0 };
  G4double PthetaN2N[37] = { 0.0, 0.0332, 0.06605, 0.0986, 0.1309, 0.1628, 0.1944, 0.2258, 0.2568, 0.2875, 0.3179, 0.348, 0.3778, 0.4073, 0.4364, 0.4653, 0.4938, 0.5221, 0.550, 0.5776, 0.6049, 0.6319, 0.6586, 0.685, 0.7111, 0.7369, 0.7624, 0.7875, 0.8124, 0.8369, 0.8611, 0.885, 0.9086, 0.9319, 0.9549, 0.9776, 1.0 };
  G4double PthetaDB11[37] = { 0.0, 0.013, 0.0596, 0.1318, 0.2128, 0.2959, 0.3768, 0.4527, 0.522, 0.584, 0.6387, 0.6861, 0.7267, 0.7611, 0.7901, 0.8141, 0.8341, 0.8504, 0.8636, 0.8755, 0.8873, 0.8989, 0.9103, 0.9212, 0.9318, 0.9418, 0.9513, 0.960, 0.9681, 0.9753, 0.9817, 0.9872, 0.9918, 0.9954, 0.9979,0.9995, 1.0 };
  G4double Ex10Be[4] = { 0.0*MeV, 3.368*MeV, 5.959*MeV, 6.263*MeV };

  // He3
  G4double Exc9Be[6] = { 0.0*MeV, 2.9*MeV, 4.7*MeV, 6.8*MeV, 11.5*MeV, 14.0*MeV };
  // N2N & T
  G4double Exc10[9] = { 0.0*MeV, 0.7183*MeV, 1.7402*MeV, 2.154*MeV, 3.587*MeV, 4.774*MeV, 5.11*MeV, 5.17*MeV, 5.92*MeV }; 
  G4double Exc11C[11] = { 0.0*MeV, 2.0*MeV, 4.32*MeV, 4.8*MeV, 6.34*MeV, 6.48*MeV, 6.9*MeV, 7.5*MeV, 8.1*MeV, 8.42*MeV, 8.66*MeV };
  // NGamma
  G4double GA1[10] = { 6.0, 8.56, 9.19, 10.69, 10.96, 11.73, 12.95, 14.6, 20.8, 26.0 };
  G4double GB1[10] = { 0.07784, 0.03034, -0.0396, 0.166, 0.2027, 0.258, 0.1733, 0.21885, 0.39757, 0.55621 };
  G4double GB2[10] = { 0.04819, 0.17527, 0.1836, 0.203, 0.2504, 0.2406, 0.2843, 0.209, 0.20374, 0.24515 };
  G4double GB3[10] = { 0.004335, -0.03078, -0.00117, 0.0587, 0.0376, 0.0448, 0.0489, 0.03678, 0.07678, 0.09518 };
  G4double GB4[10] = { 0.0, 0.01355, 0.0182, 0.0186, 0.0276, 0.0128, 0.0233, -0.001315, 0.01595, 0.01973 };
  // 3alpha
  G4double Q_3alpha[14] = { 7.656*MeV, 9.641*MeV, 8.13*MeV, 8.54*MeV, 10.84*MeV, 10.4*MeV, 11.84*MeV, 12.46*MeV, 14.08*MeV, 16.1*MeV, 0.0*MeV, 16.99*MeV, 19.7*MeV, 0.0*MeV };

  G4double KinEng_Int = theTrack.GetKineticEnergy();
  if( KinEng_Int < 0.001 ) return theResult;

  // Prepare other classes
  KSCINDecayTable Decay;
  KSCINFunction SFunction;
  KSCINSelectChannel Select;
  KSCINAngularDistribution Angle;

  G4String ReactionName = GetChannel(KinEng_Int);

  std::vector< G4DynamicParticle* > totalDP;
  std::vector< G4DynamicParticle* > removeDP;


  if(ReactionName == "N_C12_NGamma")
  {

    G4double Q_value = 4.433*MeV;
    G4double Rmass = 0.922461;

    // Convert into CM frame
    G4double Vn = 0; // Velocity of neutron
    G4double Vcom = 0; // Velocity of CM
    G4double EnCM = 0; // Energy of neutron in CM
    G4double EcCM = 0; // Energy of Carbon in CM

    Vn = SFunction.VELOCITY(Neutron, KinEng_Int);
    SFunction.CMTRAN(Neutron, C12, Vn, Vcom, EnCM, EcCM);

    G4double AvailableEng = EnCM + EcCM - Q_value;

    G4double Ena = Rmass*AvailableEng;
    if( AvailableEng > 10*MeV ) Ena = SFunction.RCKE(Neutron, C12, AvailableEng);
    G4double Eca = AvailableEng - Ena;

    G4double Vnca = SFunction.VELOCITY(Neutron, Ena);
    G4double Vcca = SFunction.VELOCITY(C12, Eca);

    G4double Fi[4] = {0};
    Fi[0] = SFunction.EXTERP(GA1, GB1, KinEng_Int, 10, 1);
    Fi[1] = SFunction.EXTERP(GA1, GB2, KinEng_Int, 10, 1);
    Fi[2] = SFunction.EXTERP(GA1, GB3, KinEng_Int, 10, 1);
    Fi[3] = SFunction.EXTERP(GA1, GB4, KinEng_Int, 10, 1);

    G4double Fmu = SFunction.CHOOSL(Fi, 4);
    G4double SinTheta = std::sqrt(1 - Fmu*Fmu);
    G4double Phi = 6.283185*G4UniformRand();

    G4double Xpn = SinTheta*cos(Phi);
    G4double Ypn = SinTheta*sin(Phi);
    G4double Zpn = Fmu; // Fmu = CosTheta

    G4double Vnx = Xpn*Vnca;
    G4double Vny = Ypn*Vnca;
    G4double Vnz = Zpn*Vnca;

    G4double Vcx = -Xpn*Vcca;
    G4double Vcy = -Ypn*Vcca;
    G4double Vcz = -Zpn*Vcca;

    G4double VnLX = 0; G4double VnLY = 0; G4double VnLZ = 0;
    SFunction.LABTRAN(Vnx, Vny, Vnz, Vcom, VnLX, VnLY, VnLZ);
    G4double VnLab = std::sqrt(VnLX*VnLX + VnLY*VnLY + VnLZ*VnLZ);
    G4double EnLab = SFunction.EFROMV(Neutron, VnLab);

    G4double VcLX = 0; G4double VcLY = 0; G4double VcLZ = 0;
    SFunction.LABTRAN(Vcx, Vcy, Vcz, Vcom, VcLX, VcLY, VcLZ);
    G4double VcLab = std::sqrt(VcLX*VcLX + VcLY*VcLY + VcLZ*VcLZ);
    G4double EcLab = SFunction.EFROMV(C12, VcLab);

    // Gamma Define
    G4double T_Gamma = Q_value;
    G4double theta_Gamma = std::acos(1.-(2.*G4UniformRand()));
    G4double phi_Gamma = 6.283185*G4UniformRand();

    G4ThreeVector MomDir_Gamma;
    G4ThreeVector MomDir_Int = (G4ThreeVector) theTrack.Get4Momentum().vect()/theTrack.Get4Momentum().vect().mag();
    MomDir_Gamma = GenMomDir(MomDir_Int,theta_Gamma,phi_Gamma);

    // Generate a Secondary Gamma (4.439 MeV)
    G4DynamicParticle* theSecGamma = new G4DynamicParticle;
    G4ParticleDefinition* theGammaDefinition = G4Gamma::Gamma();
    theSecGamma->SetDefinition(theGammaDefinition);
    theSecGamma->SetKineticEnergy(T_Gamma);
    theSecGamma->SetMomentumDirection(MomDir_Gamma);

    // Generate a Secondary Neutron
    G4DynamicParticle* theSecNeutron = new G4DynamicParticle;
    G4ParticleDefinition* theSecNeutronDefinition = G4Neutron::Neutron();
    theSecNeutron->SetDefinition(theSecNeutronDefinition);
    theSecNeutron->SetKineticEnergy(EnLab);
    theSecNeutron->SetMomentumDirection( G4ThreeVector(VnLX/VnLab, VnLY/VnLab, VnLZ/VnLab) );

    // Generate a Secondary C12*
    G4DynamicParticle* theSecC12 = new G4DynamicParticle;
    // GetIon() Method works whether particle exists in physicslist or not. 
    // Arguements are GetIon(Charge,Mass,ExcitationEng)
    G4ParticleDefinition* theSecC12Definition = G4IonTable::GetIonTable()->GetIon(6,12,0.);
    theSecC12->SetDefinition(theSecC12Definition);
    theSecC12->SetKineticEnergy(EcLab);
    theSecC12->SetMomentumDirection( G4ThreeVector(VcLX/VcLab, VcLY/VcLab, VcLZ/VcLab) );

    theResult->AddSecondary( theSecGamma );
    theResult->AddSecondary( theSecNeutron );
    theResult->AddSecondary( theSecC12 );

    eventAction->AddCarbonInelasticReaction();

  }
  else if(ReactionName == "N_C12_NNP_B11") // This is subroutine NPX in KSCIN-QMD
  {

    std::vector< G4DynamicParticle* > firstDP;
    std::vector< G4DynamicParticle* > notRemove;


    G4double Qnp = 12.613*MeV; G4double Be11pp = 14.096*MeV; G4double Be10pn = 0.503*MeV;
    G4double Q9Bepn = 6.812*MeV; G4double B11pn = 3.37*MeV; G4double TenBpn = 11.46*MeV; 
    G4double Li7pn = 2.033*MeV; G4double Li8pa = 10.002*MeV; 

    // Set Variables before get into the Reactions
    // Proton, Alpha, Li8 for No Condition
    G4DynamicParticle* theSecProton = new G4DynamicParticle;
    G4ParticleDefinition* theSecProtonDefinition = G4Proton::Proton();
    theSecProton->SetDefinition(theSecProtonDefinition);

    G4DynamicParticle* theSecProton2 = new G4DynamicParticle;
    G4ParticleDefinition* theSecProton2Definition = G4Proton::Proton();
    theSecProton2->SetDefinition(theSecProton2Definition);

    G4DynamicParticle* theSecNeutron = new G4DynamicParticle;
    G4ParticleDefinition* theSecNeutronDefinition = G4Neutron::Neutron();
    theSecNeutron->SetDefinition(theSecNeutronDefinition);

    G4DynamicParticle* theSecNeutron2 = new G4DynamicParticle;
    G4ParticleDefinition* theSecNeutron2Definition = G4Neutron::Neutron();
    theSecNeutron2->SetDefinition(theSecNeutron2Definition);

    G4DynamicParticle* theSecAlpha = new G4DynamicParticle;
    G4ParticleDefinition* theSecAlphaDefinition = G4Alpha::Alpha();
    theSecAlpha->SetDefinition(theSecAlphaDefinition);

    G4DynamicParticle* theSecLi8 = new G4DynamicParticle;
    G4ParticleDefinition* theSecLi8Definition = G4IonTable::GetIonTable()->GetIon(3,8,0.);
    theSecLi8->SetDefinition(theSecLi8Definition);

    // Proton2, 11Be, Neutron1, 10Be, Neutron2, 9Be
    G4DynamicParticle* theSecBe9 = new G4DynamicParticle;
    G4ParticleDefinition* theSecBe9Definition = G4IonTable::GetIonTable()->GetIon(4,9,0.);
    theSecBe9->SetDefinition(theSecBe9Definition);

    G4DynamicParticle* theSecBe10 = new G4DynamicParticle;
    G4ParticleDefinition* theSecBe10Definition = G4IonTable::GetIonTable()->GetIon(4,10,0.);
    theSecBe10->SetDefinition(theSecBe10Definition);

    G4DynamicParticle* theSecBe11 = new G4DynamicParticle;
    G4ParticleDefinition* theSecBe11Definition = G4IonTable::GetIonTable()->GetIon(4,11,0.);
    theSecBe11->SetDefinition(theSecBe11Definition);

    // 12B -> n+11B
    G4DynamicParticle* theSecB11 = new G4DynamicParticle;
    G4ParticleDefinition* theSecB11Definition = G4IonTable::GetIonTable()->GetIon(5,11,0.);
    theSecB11->SetDefinition(theSecB11Definition);

    firstDP.push_back( theSecProton );
    firstDP.push_back( theSecProton2 );
    firstDP.push_back( theSecNeutron );
    firstDP.push_back( theSecNeutron2 );
    firstDP.push_back( theSecAlpha );
    firstDP.push_back( theSecLi8 );
    firstDP.push_back( theSecBe9 );
    firstDP.push_back( theSecBe10 );
    firstDP.push_back( theSecBe11 );
    firstDP.push_back( theSecB11 );

    // To produce gamma ray
    G4double Egamma = 0.0;
    G4double Eleftov = 0.0;

    //G4double Ratio = GetCrossSection(KinEng_Int, theC12NPB12XS)/(GetCrossSection(KinEng_Int, theC12NPB12XS) + GetCrossSection(KinEng_Int, theC12NNPB11XS));
    G4double Ratio = 0;
    G4double Ep[28] = { 13.665, 14.0,   14.5,   15.0, 15.477, 15.966, 16.443, 16.974,17.467,17.901,18.46,  19.034, 19.522, 20.0, 21.0, 22.0,  23.0,  25.0,  27.0,   28.4,   30.0,  34.8,  40.0, 45.0,  55.0,  74.0, 110.0, 150.0 };
    G4double Sigp[28] = { 0.0, 0.00014, 0.0004, 0.001,  0.004, 0.008, 0.011, 0.013, 0.016, 0.019, 0.019,  0.018,  0.015, 0.013, 0.0088, 0.0088,0.01,  0.0121,0.0133, 0.0135, 0.0133,0.012, 0.0108, 0.0098,0.0085,0.0068,0.005, 0.005 };
    G4double Enp[29] = { 17.35, 18.0,  18.7,  19.3,  20.0,  21.0,  22.0, 23.0, 24.5,  26.0,  28.0,  30.0,  33.0,  36.0,  40.0,  42.0, 45.0, 47.0,  50.0,  53.0,  58.0,  65.0,  70.0,  80.0,  85.0, 90.0, 100.0, 110.0, 150.0 };
    G4double Signp[29] = { 0.0, 0.005, 0.009, 0.012, 0.016, 0.02,  0.0235,0.0275, 0.0355, 0.04, 0.0465,0.05,  0.0545,0.0575,0.06,  0.0615,0.0625, 0.0627,0.0625,0.062, 0.062, 0.0635,0.065, 0.074, 0.083, 0.095, 0.117, 0.141, 0.141 };

    Ratio = SFunction.EXTERP(Ep, Sigp, KinEng_Int, 28, 3)/( SFunction.EXTERP(Ep, Sigp, KinEng_Int, 28, 3) + SFunction.EXTERP(Enp, Signp, KinEng_Int, 29, 1) );

    // Convert into CM frame
    G4double Vn = 0; // Velocity of neutron
    G4double Vcom = 0; // Velocity of CM
    G4double EnCM = 0; // Energy of neutron in CM
    G4double EcCM = 0; // Energy of Carbon in CM

    Vn = SFunction.VELOCITY(Neutron, KinEng_Int);
    SFunction.CMTRAN(Neutron, C12, Vn, Vcom, EnCM, EcCM);

    G4double AvailableEng = EnCM + EcCM - Qnp;
    G4double Tapn = AvailableEng - B11pn;

    G4double Excitation = 0; G4double Try = 0;
    G4double Epcom = 0; G4double Eptry = 0; G4double Eprot = 0; G4double Enhanc = 0; G4double Enhanc2 = 0;
    G4double Rani = 0;

    if( KinEng_Int <= 34.0*MeV ) goto CHOOSP;

    Enhanc = Ratio*(KinEng_Int - 34.0*MeV)/(50.0*MeV);
    Excitation = 4.5*MeV;
    Try = AvailableEng - Excitation;
    Rani = G4UniformRand();
    if( Rani <= Enhanc ) goto ReactionNNP;

    if( KinEng_Int <= 39.0*MeV ) goto CHOOSP;
    Excitation = 8.3*MeV;
    Try = AvailableEng - Excitation;
    Enhanc2 = Enhanc + Ratio*(KinEng_Int - 39.0*MeV)/(30.0*MeV);
    if( Rani <= Enhanc2 ) goto ReactionNNP;

    // This is label 8
CHOOSP:
    Epcom = SFunction.RCKE(Proton, B12, Tapn);
    Eprot = SFunction.GetProtonEnergy(Epcom, KinEng_Int);
    Try = Eprot*(SFunction.GetEmass(Proton) + SFunction.GetEmass(B12))/(SFunction.GetEmass(B12));
    Eptry = SFunction.RCKE(Proton, B12, Try);
    Try = Try * Eprot/Eptry;

    Excitation = AvailableEng - Try;
    if( Excitation <= B11pn )
    {
      // Delete all the particle and execute NP reaction
      for ( std::vector< G4DynamicParticle* >::iterator itt = firstDP.begin() ; itt != firstDP.end() ; itt++ ) delete *itt;
      firstDP.clear();

      goto NPREACTION;
    }

    // This is label 12
ReactionNNP:
    G4double QExt = Qnp + Excitation;
    Eprot = SFunction.RCKE(Proton, B12, Try);

    //G4double CosTheta = 1 - 2*G4UniformRand();
    //G4double CosTheta = Angle.GetNPAngle(KinEng_Int);
    G4double RAND = G4UniformRand();
    G4double CosTheta = SFunction.EXTERP(PthetaNNP, Xmu, RAND, 37, 1);
    if( EnCM + EcCM < 51.7 )
    {
      G4double Ciso = 1.0 - 2.0*RAND;
      G4double Slope = (CosTheta - Ciso)/(51.7 - QExt);

      CosTheta = Slope*(EnCM + EcCM - QExt);
      //CosTheta = SFunction.EXTERP(PthetaNNP,Xmu,Rand,37, 1);
    }
    G4double SinTheta = std::sqrt(1 - CosTheta*CosTheta);
    G4double Phi = 2*CLHEP::pi * G4UniformRand();

    G4double Xp = SinTheta * cos(Phi);
    G4double Yp = SinTheta * sin(Phi);
    G4double Zp = CosTheta;

    G4double Vpr = SFunction.VELOCITY(Proton, Eprot);
    G4double Vpx = Xp*Vpr;
    G4double Vpy = Yp*Vpr;
    G4double Vpz = Zp*Vpr;
    G4double VpLX = 0; G4double VpLY = 0; G4double VpLZ = 0;
    SFunction.LABTRAN(Vpx, Vpy, Vpz, Vcom, VpLX, VpLY, VpLZ);

    G4double VpLab = std::sqrt(VpLX*VpLX + VpLY*VpLY + VpLZ*VpLZ);
    G4double EpLab = SFunction.EFROMV(Proton, VpLab);


    // Set Track of the first proton
    theSecProton->SetKineticEnergy(EpLab);
    theSecProton->SetMomentumDirection( G4ThreeVector(VpLX/VpLab, VpLY/VpLab, VpLZ/VpLab) );
    totalDP.push_back(theSecProton);

    G4double AvailableExt = EnCM + EcCM - QExt;
    G4double E12B = SFunction.RCKE(B12, Proton, AvailableExt);
    G4double V12B = SFunction.VELOCITY(B12, E12B);
    G4double Vbcx = -Xp*V12B;
    G4double Vbcy = -Yp*V12B;
    G4double Vbcz = -Zp*V12B;
    G4double VbLX = 0; G4double VbLY = 0; G4double VbLZ = 0;
    SFunction.LABTRAN(Vbcx, Vbcy, Vbcz, Vcom, VbLX, VbLY, VbLZ);

    G4double VbLab = std::sqrt(VbLX*VbLX + VbLY*VbLY + VbLZ*VbLZ);

    // Defining variables for no conditions below
    G4double Excita = 0; G4double Epa = 0; G4double Xpa = 0; G4double Ypa = 0; G4double Zpa = 0;
    G4double Vpa = 0; G4double Vacx = 0; G4double Vacy = 0; G4double Vacz = 0; G4double VaLX = 0; G4double VaLY = 0; G4double VaLZ = 0;
    G4double VaLab = 0; G4double EaLab = 0;
    G4double E8Lic = 0; G4double V8Lic = 0; G4double Vax = 0; G4double Vay = 0; G4double Vaz = 0; G4double V8Li = 0; G4double E8Li = 0;

    // Defining variables for 12B -> p + 11Be
    G4double Ep2com = 0; G4double Ehat = 0; G4double Eprot2 = 0; G4double Try2 = 0; G4double Ep2try = 0; G4double Excitp = 0;
    G4double Epp = 0; G4double Vpp = 0; G4double Vpcx = 0; G4double Vpcy = 0; G4double Vpcz = 0; G4double VppLX = 0; G4double VppLY = 0; G4double VppLZ = 0;
    G4double VppLab = 0; G4double EppLab = 0;
    G4double E11Be = 0; G4double V11Be = 0; G4double Vbex = 0; G4double Vbey = 0; G4double Vbez = 0; G4double V11BeLX = 0; G4double V11BeLY = 0; G4double V11BeLZ = 0;
    G4double E11BeLab = 0; G4double V11BeLab = 0; G4bool IsNeutronEmit = false;
    G4double E10Be = 0; G4double V10Be = 0; G4double V10Bex = 0; G4double V10Bey = 0; G4double V10Bez = 0;
    G4double E10BeLab = 0; G4double V10BeLab = 0;
    G4double E9Be = 0; G4double V9Be = 0; G4double V9Bex = 0; G4double V9Bey = 0; G4double V9Bez = 0;
    G4double V9BeLX = 0; G4double V9BeLY = 0; G4double V9BeLZ = 0;
    G4double E9BeLab = 0; G4double V9BeLab = 0;
    G4double En2c = 0; G4double Vn2 = 0; G4double Vn2x = 0; G4double Vn2y = 0; G4double Vn2z = 0;
    G4double Xn2 = 0; G4double Yn2 = 0; G4double Zn2 = 0; G4double Vn2LX = 0; G4double Vn2LY = 0; G4double Vn2LZ = 0;
    G4double En2Lab = 0; G4double Vn2Lab = 0;

    // Common Variables for neutron emission
    G4double Encom = 0; G4double Enn = 0; G4double Entry = 0; G4double Excitn = 0; G4int Level = 0;
    G4double Vnn = 0; G4double Vncx = 0; G4double Vncy = 0; G4double Vncz = 0; G4double VnnLX = 0; G4double VnnLY = 0; G4double VnnLZ = 0;
    G4double VnnLab = 0; G4double EnnLab = 0;

    G4double RAN = 0;
    G4double Fr = 0;

    // Ex12B[0] = 14.1 MeV;
    if( Excitation > 14.1*MeV ) 
    { 
      Fr = Select.GetProbPP2P(Excitation);
      RAN = G4UniformRand();
      if( RAN <= Fr ) 
      {
        // Label 71
        AvailableEng = Excitation - Be11pp;
        Ep2com = SFunction.RCKE(Proton, Be11, AvailableEng);
        Ehat = KinEng_Int - Qnp;
        Eprot2 = SFunction.GetProtonEnergy(Ep2com, Ehat);
        Try2 = Eprot2*(SFunction.GetEmass(Proton) + SFunction.GetEmass(Be11))/(SFunction.GetEmass(Be11));
        Ep2try = SFunction.RCKE(Proton, Be11, Try2);
        Try2 = Try2 * Eprot2/Ep2try;
        Excitp = AvailableEng - Try2;

        Egamma = 0.0;
        Eleftov = 0.0;
        IsNeutronEmit = true;
        if( Excitp <= 1.6*MeV && Excitp >= 0.3918*MeV ) 
        {
          Excitp = 0.3198*MeV;
          Egamma = 0.3198*MeV;
          IsNeutronEmit = false;
        }
        if( Excitp < 0.3918*MeV ) IsNeutronEmit = false;

        AvailableExt = AvailableEng - Excitp;
        Epp = SFunction.RCKE(Proton, Be11, AvailableExt);
        Vpp = SFunction.VELOCITY(Proton, Epp);
        SFunction.RVECT(Xp, Yp, Zp);
        Vpcx = Xp*Vpp;
        Vpcy = Yp*Vpp;
        Vpcz = Zp*Vpp;
        SFunction.LABTRAN(Vpcx, Vpcy, Vpcz, VbLab, VppLX, VppLY, VppLZ);

        VppLab = std::sqrt(VppLX*VppLX + VppLY*VppLY + VppLZ*VppLZ);
        EppLab = SFunction.EFROMV(Proton, VppLab);

        // Set the second proton here!
        theSecProton2->SetKineticEnergy(EppLab);
        theSecProton2->SetMomentumDirection( G4ThreeVector(VppLX/VppLab, VppLY/VppLab, VppLZ/VppLab) );
        totalDP.push_back(theSecProton2);

        E11Be = AvailableExt - Epp;
        V11Be = SFunction.VELOCITY(Be11, E11Be);
        Vbex = -Xp*V11Be;
        Vbey = -Yp*V11Be;
        Vbez = -Zp*V11Be;
        SFunction.LABTRAN(Vbex, Vbey, Vbez, VbLab, V11BeLX, V11BeLY, V11BeLZ);
        V11BeLab = std::sqrt(V11BeLX*V11BeLX + V11BeLY*V11BeLY + V11BeLZ*V11BeLZ);
        E11BeLab = SFunction.EFROMV(Be11, V11BeLab);

        if( !IsNeutronEmit ) // IsNeutronEmit Statement is equivalent with SPDSQ > 0
        {
          /* End up to 11Be */ 
DONEIN11BE:
          theSecBe11->SetKineticEnergy(E11BeLab);
          theSecBe11->SetMomentumDirection( G4ThreeVector(V11BeLX/V11BeLab, V11BeLY/V11BeLab, V11BeLZ/V11BeLab) );
          totalDP.push_back(theSecBe11);
        }
        else
        {
          // Label 35
          AvailableEng = Excitp - Be10pn;
          Encom = SFunction.RCKE(Neutron, Be10, AvailableEng);
          Ehat = Ehat - Be11pp;

          Enn = SFunction.GetNeutronEnergy(0, Encom, Ehat);
          if( fEneut2 > 0. && Encom-Q9Bepn > 0 ) Enn = SFunction.GetNeutronEnergy(Encom - Q9Bepn, Encom, Ehat);
          if( Enn <= 0 ) goto DONEIN11BE;
          Try = Enn*(SFunction.GetEmass(Neutron) + SFunction.GetEmass(Be10))/(SFunction.GetEmass(Be10));
          Entry = SFunction.RCKE(Neutron, Be10, Try);
          Try = Try * Enn/Entry;
          Excitn = AvailableEng - Try;

          Egamma = 0.0;
          Eleftov = 0.0;
          if( Excitn <= Q9Bepn )
          {
            Level = 0;
            for(G4int i=1; i<4; i++)
            {
              if( Excitn < Ex10Be[i] ) break;
              Level++;
            }
            Excitn = Ex10Be[Level];

            // Set up the gamma decay
            if( Level >= 1 ) Egamma = Ex10Be[1];
            if( Level == 2 && G4UniformRand() >= 0.5 ) Egamma = Excitn;
            Eleftov = Excitn - Egamma;
          }
          AvailableExt = AvailableEng - Excitn;
          Enn = SFunction.RCKE(Neutron, Be10, AvailableExt);
          Vnn = SFunction.VELOCITY(Neutron, Enn);
          SFunction.RVECT(Xp, Yp, Zp);
          Vncx = Xp*Vnn;
          Vncy = Yp*Vnn;
          Vncz = Zp*Vnn;
          SFunction.LABTRAN(Vncx, Vncy, Vncz, V11BeLab, VnnLX, VnnLY, VnnLZ);
          VnnLab = std::sqrt(VnnLX*VnnLX + VnnLY*VnnLY + VnnLZ*VnnLZ);
          EnnLab = SFunction.EFROMV(Neutron, VnnLab);

          // Set the first neutron here! ( 11Be -> "n" + 10Be )
          theSecNeutron->SetKineticEnergy(EnnLab);
          theSecNeutron->SetMomentumDirection( G4ThreeVector(VnnLX/VnnLab, VnnLY/VnnLab, VnnLZ/VnnLab) );
          totalDP.push_back(theSecNeutron);

          E10Be = AvailableExt - Enn;
          V10Be = SFunction.VELOCITY(Be10, E10Be);
          V10Bex = -Xp*V10Be;
          V10Bey = -Yp*V10Be;
          V10Bez = -Zp*V10Be + V11BeLab;
          V10BeLab = std::sqrt(V10Bex*V10Bex + V10Bey*V10Bey + V10Bez*V10Bez);
          E10BeLab = SFunction.EFROMV(Be10, V10BeLab);

          if( Excitn <= Q9Bepn )
          {
            /* End up to Be10 */
            theSecBe10->SetKineticEnergy(E10BeLab);
            theSecBe10->SetMomentumDirection( G4ThreeVector(V10Bex/V10BeLab, V10Bey/V10BeLab, V10Bez/V10BeLab) );
            totalDP.push_back(theSecBe10);
          }
          else
          {
            // One more neutron decay!
            AvailableEng = Excitn - Q9Bepn;
            En2c = SFunction.RCKE(Neutron, Be9, AvailableEng);
            Vn2 = SFunction.VELOCITY(Neutron, En2c);
            SFunction.RVECT(Xn2, Yn2, Zn2);
            Vn2x = Xn2*Vn2;
            Vn2y = Yn2*Vn2;
            Vn2z = Zn2*Vn2;
            SFunction.LABTRAN(Vn2x, Vn2y, Vn2z, V10BeLab, Vn2LX, Vn2LY, Vn2LZ);
            Vn2Lab = std::sqrt(Vn2LX*Vn2LX + Vn2LY*Vn2LY + Vn2LZ*Vn2LZ);
            En2Lab = SFunction.EFROMV(Neutron, Vn2Lab);
            fEneut2 = -En2Lab;

            theSecNeutron2->SetKineticEnergy(En2Lab);
            theSecNeutron2->SetMomentumDirection( G4ThreeVector(Vn2LX/Vn2Lab, Vn2LY/Vn2Lab, Vn2LZ/Vn2Lab) );
            totalDP.push_back(theSecNeutron2);

            E9Be = AvailableEng-En2c;
            V9Be = SFunction.VELOCITY(Be9, E9Be);
            V9Bex = -Xn2*V9Be;
            V9Bey = -Yn2*V9Be;
            V9Bez = -Zn2*V9Be;
            SFunction.LABTRAN(V9Bex, V9Bey, V9Bez, V10BeLab, V9BeLX, V9BeLY, V9BeLZ);
            V9BeLab = std::sqrt(V9BeLX*V9BeLX + V9BeLY*V9BeLY + V9BeLZ*V9BeLZ);
            E9BeLab = SFunction.EFROMV(Be9, V9BeLab);

            theSecBe9->SetKineticEnergy(E9BeLab);
            theSecBe9->SetMomentumDirection( G4ThreeVector(V9BeLX/V9BeLab, V9BeLY/V9BeLab, V9BeLZ/V9BeLab) );
            totalDP.push_back(theSecBe9);
          }
        }
        goto ENDOFNNP;
      } 
      Fr = Fr + Select.GetProbPpalpha(Excitation);
      if( RAN > Fr ) { goto B12N11B; }
      else
      {
        // No condition above
        // Label "around" 50 in NPX.FOR
        AvailableEng = Excitation - Li8pa;
        Excita = Select.Get8LiExFrom12B(Excitation);
        if( Excita <= Li7pn ) Egamma = Excita;

        // Label 50 in NPX.FOR
        AvailableExt = AvailableEng - Excita;
        Epa = SFunction.RCKE(Alpha, Li8, AvailableExt);

        SFunction.RVECT(Xpa, Ypa, Zpa);
        Vpa = SFunction.VELOCITY(Alpha, Epa);
        Vacx = Xpa*Vpa;
        Vacy = Ypa*Vpa;
        Vacz = Zpa*Vpa;
        SFunction.LABTRAN(Vacx, Vacy, Vacz, VbLab, VaLX, VaLY, VaLZ);
        VaLab = std::sqrt(VaLX*VaLX + VaLY*VaLY + VaLZ*VaLZ);
        EaLab = SFunction.EFROMV(Alpha, VaLab);

        E8Lic = AvailableExt - Epa;
        V8Lic = SFunction.VELOCITY(Li8, E8Lic);
        Vax = -Xpa*V8Lic;
        Vay = -Ypa*V8Lic;
        Vaz = -Zpa*V8Lic + VbLab;
        V8Li = std::sqrt(Vax*Vax + Vay*Vay + Vaz*Vaz);
        E8Li = SFunction.EFROMV(Li8, V8Li);

        // This condition contains SPDSQ contidion!!
        if( Excita > Li7pn )
        {
          // This is Label 52
          theSecAlpha->SetKineticEnergy(EaLab);
          theSecAlpha->SetMomentumDirection( G4ThreeVector(VaLX/VaLab, VaLY/VaLab, VaLZ/VaLab) );
          totalDP.push_back(theSecAlpha);
          Decay.Li8Decay(Excita, V8Li, Egamma, totalDP, fEneut2);
        }
        else
        {
          // Done with Li8
          theSecAlpha->SetKineticEnergy(EaLab);
          theSecAlpha->SetMomentumDirection( G4ThreeVector(VaLX/VaLab, VaLY/VaLab, VaLZ/VaLab) );
          totalDP.push_back(theSecAlpha);

          theSecLi8->SetKineticEnergy(E8Li);
          theSecLi8->SetMomentumDirection( G4ThreeVector(Vax/V8Li, Vay/V8Li, Vaz/V8Li) );
          totalDP.push_back(theSecLi8);
        }
      }
    }
    else
    {
B12N11B:
      // Label 72
      // This is 12B -> n + 11B decay
      AvailableEng = Excitation - B11pn;
      Encom = SFunction.RCKE(Neutron, B11, AvailableEng);
      Ehat = KinEng_Int - Qnp;
      Enn = SFunction.GetNeutronEnergy(0, Encom, Ehat);

      if( fEneut2 > 0.0 && Encom-TenBpn > 0 ) Enn = SFunction.GetNeutronEnergy(Encom - TenBpn, Encom, Ehat);

      Try = Enn*(SFunction.GetEmass(Neutron) + SFunction.GetEmass(B11))/(SFunction.GetEmass(B11));
      Entry = SFunction.RCKE(Neutron, B11, Try);
      Try = Try * Enn/Entry;
      Excitn = AvailableEng - Try;

      Egamma = 0.0;
      Eleftov = 0.0;
      Level = 0;
      if( Excitn > TenBpn+0.5*MeV ) { /* Do Nothing : goto 80 */ } 
      else if( Excitn < TenBpn )
      {
        // goto 75 in NPX
        Level = 0;
        for(G4int i=1; i<14; i++)
        {
          if( Excitn < Exc11[i] ) break;
          Level++;
        }
        Excitn = Exc11[Level];
        Egamma = Exc11[Level];

        if( Level  == 7 || Level == 8 ) Egamma = Exc11[1];
        if( Level  == 10 ) Egamma = Exc11[2];
        Eleftov = Exc11[Level] - Egamma;

        AvailableExt = AvailableEng - Excitn;
        Enn = SFunction.RCKE(Neutron, B11, AvailableExt);
      }
      else
      {
        if(AvailableEng >= 11.71) Excitn = TenBpn+0.25*MeV; // Added 11.71 MeV condition because of Error at transforming to velocity
        //Excitn = TenBpn+0.25*MeV; // Added 11.71 MeV condition because of Error at transforming to velocity
        Level = 14;
        AvailableExt = AvailableEng - Excitn;
        Enn = SFunction.RCKE(Neutron, B11, AvailableExt);
      }

      // This is label 80 in NPX.FOR
      SFunction.RVECT(Xp, Yp, Zp);
      Vnn = SFunction.VELOCITY(Neutron, Enn);
      Vncx = Xp*Vnn;
      Vncy = Yp*Vnn;
      Vncz = Zp*Vnn;
      SFunction.LABTRAN(Vncx, Vncy, Vncz, VbLab, VnnLX, VnnLY, VnnLZ);
      VnnLab = std::sqrt(VnnLX*VnnLX + VnnLY*VnnLY + VnnLZ*VnnLZ);
      EnnLab = SFunction.EFROMV(Neutron, VnnLab);

      // Set the first neutron here! ( 12B -> "n" + 11B )
      theSecNeutron->SetKineticEnergy(EnnLab);
      theSecNeutron->SetMomentumDirection( G4ThreeVector(VnnLX/VnnLab, VnnLY/VnnLab, VnnLZ/VnnLab) );
      totalDP.push_back(theSecNeutron);

      AvailableExt = AvailableEng - Excitn;
      G4double E11B = SFunction.RCKE(B11, Neutron, AvailableExt);
      G4double V11B = SFunction.VELOCITY(B11, E11B);
      G4double Vbx = -Xp*V11B;
      G4double Vby = -Yp*V11B;
      G4double Vbz = -Zp*V11B;
      G4double V11LX = 0; G4double V11LY = 0; G4double V11LZ = 0;
      SFunction.LABTRAN(Vbx, Vby, Vbz, VbLab, V11LX, V11LY, V11LZ);
      G4double V11Lab = std::sqrt(V11LX*V11LX + V11LY*V11LY + V11LZ*V11LZ);
      G4double E11Lab = SFunction.EFROMV(B11, V11Lab);

      theSecB11->SetKineticEnergy(E11Lab);
      theSecB11->SetMomentumDirection( G4ThreeVector(V11LX/V11Lab, V11LY/V11Lab, V11LZ/V11Lab) );
      totalDP.push_back(theSecB11);


      // Li7pa = 8.665 MeV;
      if( Excitn <= 8.665*MeV ) goto ENDOFNNP;
      if( Level == 9 ) goto ENDOFNNP;
      G4double RANN = G4UniformRand();
      if( (Level == 10 && RANN < 0.9) ) goto ENDOFNNP;
      if( (Level == 12 && RANN < 0.0001) ) goto ENDOFNNP;

      if( Excitn <= TenBpn || (Level == 14  && RANN < 0.56) ) 
      {
        Egamma = 0.0;
        Eleftov = 0.0;
        // No need to put B11 DP in removeDP, this DP will be removed at the
        // end of this function
        //removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
        totalDP.pop_back();
        Decay.B11to7Lipa( Excitn, V11Lab, Egamma, false, totalDP, removeDP, fEneut2 );/*11B -> a+7Li Decay*/
        // boolean type indicates where this function called from ND : Ture, NPX : false
        //goto ENDOFNNP;
      }
      // 11-B -> n+10-B
      if( Excitn > TenBpn ) 
      {
        Egamma = 0.0;
        Eleftov = 0.0;
        // No need to put B11 DP in removeDP, this DP will be removed at the
        // end of this function
        //removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
        totalDP.pop_back();
        Decay.B11toB10pn( Excitn, Ehat, B11pn, V11Lab, Egamma, Eleftov, totalDP, removeDP, fEneut2 );
        //goto ENDOFNNP;
      }
    }

    fEneut2 = std::abs(fEneut2);

ENDOFNNP:
    if( Egamma > 0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Egamma);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );
    }
    if( !fSwitchPSD && Eleftov > 0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Eleftov);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );
    }


    for ( std::vector< G4DynamicParticle* >::iterator itt = firstDP.begin() ; itt != firstDP.end() ; itt++ )
    {
      for ( std::vector< G4DynamicParticle* >::iterator it = totalDP.begin() ; it != totalDP.end() ; it++ ) if( *itt == *it ) notRemove.push_back(*it);
    }

    for ( std::vector< G4DynamicParticle* >::iterator itt = notRemove.begin() ; itt != notRemove.end() ; itt++ ) firstDP.erase( std::find ( firstDP.begin() , firstDP.end() , *itt ) );
    for ( std::vector< G4DynamicParticle* >::iterator itt = firstDP.begin() ; itt != firstDP.end() ; itt++ ) delete *itt;
    notRemove.clear();
    firstDP.clear();

    G4int totalNumberOfTrack = totalDP.size();
    for(G4int i=0; i<totalNumberOfTrack; i++) 
    { 
      theResult->AddSecondary( totalDP.at(i) );
    }

    eventAction->AddCarbonNNPReaction();
  }
  else if(ReactionName == "N_C12_N2N_C11")
  {
    G4double Q_value = 18.72*MeV;
    G4double TenCpn = 13.124*MeV;
    G4double TenBpp = 8.691*MeV;


    // Convert into CM frame
    G4double Vn = 0; // Velocity of neutron
    G4double Vcom = 0; // Velocity of CM
    G4double EnCM = 0; // Energy of neutron in CM
    G4double EcCM = 0; // Energy of Carbon in CM

    Vn = SFunction.VELOCITY(Neutron, KinEng_Int);
    SFunction.CMTRAN(Neutron, C12, Vn, Vcom, EnCM, EcCM);

    G4double AvailableEng = EnCM + EcCM - Q_value;
    G4double Enc1 = SFunction.GetNeutronEnergy(0, SFunction.RCKE(Neutron, C12, AvailableEng), KinEng_Int);
    G4double Try = 0;
    G4double Entry = 0;
    G4double Excitation = 0;

    Try = Enc1 * ( SFunction.GetEmass(Neutron) + SFunction.GetEmass(C12) )/SFunction.GetEmass(C12);
    Entry = SFunction.RCKE(Neutron, C12, Try);
    Try = Try*Enc1/Entry; // Correction
    Excitation = AvailableEng - Try;

    G4double QvalueExt = Q_value + Excitation;

    //G4double CosTheta = 1 - 2*G4UniformRand();
    G4double CosTheta = SFunction.EXTERP(PthetaN2N, Xmu, G4UniformRand(), 37, 1);
    G4double SinTheta = std::sqrt(1 - CosTheta*CosTheta);
    G4double Phi = 2*CLHEP::pi * G4UniformRand();

    G4double Xp = SinTheta * cos(Phi);
    G4double Yp = SinTheta * sin(Phi);
    G4double Zp = CosTheta;

    // Neutron1 velocirt and energy
    G4double Vnr = SFunction.VELOCITY(Neutron, Enc1);
    G4double Vnx = Xp*Vnr;
    G4double Vny = Yp*Vnr;
    G4double Vnz = Zp*Vnr;
    G4double VnLX = 0; G4double VnLY = 0; G4double VnLZ = 0;
    SFunction.LABTRAN(Vnx, Vny, Vnz, Vcom, VnLX, VnLY, VnLZ);

    G4double Vneut = std::sqrt(VnLX*VnLX + VnLY*VnLY + VnLZ*VnLZ);
    G4double Enl = SFunction.EFROMV(Neutron, Vneut);

    // Carbon12 velocity and energy
    G4double AvailableExt = EnCM + EcCM - QvalueExt;
    G4double E12C = SFunction.RCKE(C12, Neutron, AvailableExt);
    G4double V12C = SFunction.VELOCITY(C12, E12C);

    G4double Vbcx = -Xp*V12C;
    G4double Vbcy = -Yp*V12C;
    G4double Vbcz = -Zp*V12C;
    G4double VcLX = 0; G4double VcLY = 0; G4double VcLZ = 0;
    SFunction.LABTRAN(Vbcx, Vbcy, Vbcz, Vcom, VcLX, VcLY, VcLZ);

    G4double V12CLab = std::sqrt(VcLX*VcLX + VcLY*VcLY + VcLZ*VcLZ);

    // Here we go 12C -> n(2) + 11C
    AvailableEng = Excitation;
    G4double Encom = SFunction.RCKE(Neutron, C11, AvailableEng);
    G4double Enhat = KinEng_Int - Q_value;

    G4double Elow = 0; // To decide neutron energy
    if( Encom - TenCpn > 0 ) Elow = Encom - TenCpn;
    G4double Enn = SFunction.GetNeutronEnergy(Elow, Encom, Enhat);

    Try = Enn * ( SFunction.GetEmass(Neutron) + SFunction.GetEmass(C11) )/SFunction.GetEmass(C11);
    Entry = SFunction.RCKE(Neutron, C11, Try);
    Try = Try*Enn/Entry; // Correction
    G4double Excitn = AvailableEng - Try;

    G4double Egamma = 0;
    G4double Eleftov = 0;
    G4int Ch = 0;
    if( Excitn <= TenBpp )
    {
      Ch = 0;
      for(G4int i=1; i<11; i++)
      {
        if( Excitn < Exc11C[i] ) break;
        Ch++;
      }
      Excitn = Exc11C[Ch];
      Egamma = Excitn;

      AvailableExt = AvailableEng - Excitn;
      Enn = SFunction.RCKE(Neutron, C11, AvailableExt);
    }

    Xp = 0; Yp = 0; Zp = 0;
    SFunction.RVECT(Xp, Yp, Zp);
    G4double Vnn = SFunction.VELOCITY(Neutron, Enn);
    G4double Vncx = Xp*Vnn;
    G4double Vncy = Yp*Vnn;
    G4double Vncz = Zp*Vnn;
    G4double VnnLX = 0; G4double VnnLY = 0; G4double VnnLZ = 0;
    SFunction.LABTRAN(Vncx, Vncy, Vncz, V12CLab, VnnLX, VnnLY, VnnLZ);

    G4double Vneut2 = std::sqrt(VnnLX*VnnLX + VnnLY*VnnLY + VnnLZ*VnnLZ);
    G4double Eneut2 = SFunction.EFROMV(Neutron, Vneut2);
    fEneut2 = Eneut2;

    // Now get the energy of 11C
    AvailableExt = AvailableEng - Excitn;
    G4double E11C = SFunction.RCKE(C11, Neutron, AvailableExt);
    G4double V11C = SFunction.VELOCITY(C11, E11C);
    G4double V11LX = -Xp*V11C;
    G4double V11LY = -Yp*V11C;
    G4double V11LZ = -Zp*V11C + V12CLab;

    G4double V11CLab = std::sqrt(V11LX*V11LX + V11LY*V11LY + V11LZ*V11LZ);
    G4double E11CLab = SFunction.EFROMV(C11, V11CLab);

    // Generate a Secondary Neutron1
    G4DynamicParticle* theSecNeutron1 = new G4DynamicParticle;
    G4ParticleDefinition* theSecNeutron1Definition = G4Neutron::Neutron();
    theSecNeutron1->SetDefinition(theSecNeutron1Definition);
    theSecNeutron1->SetKineticEnergy(Enl);
    theSecNeutron1->SetMomentumDirection( G4ThreeVector(VnLX/Vneut, VnLY/Vneut, VnLZ/Vneut) );

    // Generate a Secondary Neutron2
    G4DynamicParticle* theSecNeutron2 = new G4DynamicParticle;
    G4ParticleDefinition* theSecNeutron2Definition = G4Neutron::Neutron();
    theSecNeutron2->SetDefinition(theSecNeutron2Definition);
    theSecNeutron2->SetKineticEnergy(Eneut2);
    theSecNeutron2->SetMomentumDirection( G4ThreeVector(VnnLX/Vneut2, VnnLY/Vneut2, VnnLZ/Vneut2) );

    // Generate a Secondary C11
    G4DynamicParticle* theSecC11 = new G4DynamicParticle;
    G4ParticleDefinition* theSecC11Definition = G4IonTable::GetIonTable()->GetIon(6,11,0.);
    theSecC11->SetDefinition(theSecC11Definition);
    theSecC11->SetKineticEnergy(E11CLab);
    theSecC11->SetMomentumDirection( G4ThreeVector(V11LX/V11CLab, V11LY/V11CLab, V11LZ/V11CLab) );

    totalDP.push_back( theSecNeutron1 );
    totalDP.push_back( theSecNeutron2 );
    totalDP.push_back( theSecC11 );

    // 11C -> 10B + p
    if( Excitn > TenBpp )
    {
      AvailableEng = Excitn - TenBpp;
      G4double Epcom = SFunction.RCKE(Proton, B10, AvailableEng);
      G4double Eprot = SFunction.GetProtonEnergy(Epcom, KinEng_Int);

      Try = Eprot*(SFunction.GetEmass(Proton) + SFunction.GetEmass(B10))/(SFunction.GetEmass(B10));
      G4double Eptry = SFunction.RCKE(Proton, B10, Try);
      Try = Try * Eprot/Eptry; // Correction
      Excitation = AvailableEng - Try;

      Ch = 0;
      Egamma  = 0.0;
      Eleftov = 0.0;
      for(G4int i=1; i<5; i++)
      {
        if( Excitation < Exc10[i] ) break;
        Ch++;
      }
      Excitation = Exc10[Ch];

      if( Ch > 0 ) Egamma = Exc10[1];
      Eleftov = Exc10[Ch] - Egamma;

      AvailableExt = AvailableEng - Excitation;
      Eprot = SFunction.RCKE(Proton, B10, AvailableExt);
      G4double Vprot = SFunction.VELOCITY(Proton, Eprot);

      SFunction.RVECT(Xp, Yp, Zp);
      G4double Vxp = Xp*Vprot;
      G4double Vyp = Yp*Vprot;
      G4double Vzp = Zp*Vprot;
      G4double VpLX = 0; G4double VpLY = 0; G4double VpLZ = 0;
      SFunction.LABTRAN(Vxp, Vyp, Vzp, V11CLab, VpLX, VpLY, VpLZ);

      G4double VpLab = std::sqrt(VpLX*VpLX + VpLY*VpLY + VpLZ*VpLZ);
      G4double EpLab = SFunction.EFROMV(Proton, VpLab);

      // Velocity or Energy of B10
      G4double E10B = AvailableExt - Eprot;
      G4double V10B = SFunction.VELOCITY(B10, E10B);

      G4double VbLX = -Xp*V10B;
      G4double VbLY = -Yp*V10B;
      G4double VbLZ = -Zp*V10B + V11CLab;

      G4double VbLab = std::sqrt(VbLX*VbLX + VbLY*VbLY + VbLZ*VbLZ);
      G4double EbLab = SFunction.EFROMV(B10, VbLab);

      // Generate a Secondary Proton
      G4DynamicParticle* theSecProton = new G4DynamicParticle;
      G4ParticleDefinition* theSecProtonDefinition = G4Proton::Proton();
      theSecProton->SetDefinition(theSecProtonDefinition);
      theSecProton->SetKineticEnergy(EpLab);
      theSecProton->SetMomentumDirection( G4ThreeVector(VpLX/VpLab, VpLY/VpLab, VpLZ/VpLab) );

      // Generate a Secondary B10
      G4DynamicParticle* theSecB10 = new G4DynamicParticle;
      G4ParticleDefinition* theSecB10Definition = G4IonTable::GetIonTable()->GetIon(5,10,0.);
      theSecB10->SetDefinition(theSecB10Definition);
      theSecB10->SetKineticEnergy(EbLab);
      theSecB10->SetMomentumDirection( G4ThreeVector(VbLX/VbLab, VbLY/VbLab, VbLZ/VbLab) );

      removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
      totalDP.pop_back();
      totalDP.push_back( theSecProton );
      totalDP.push_back( theSecB10 );
    }

    if( Egamma > 0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Egamma);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );
    }
    else if( Eleftov > 0.0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Eleftov);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );
    }

    G4int totalNumberOfTrack = totalDP.size();
    for(G4int i=0; i<totalNumberOfTrack; i++) 
    {
      theResult->AddSecondary( totalDP.at(i) );
    }

    eventAction->AddCarbon2NReaction();
  }
  else if(ReactionName == "N_C12_NN3Alpha")
  {
    G4double Q5He = 0.88*MeV; G4double Qcont = 17.9*MeV;
    G4double Qnn = 7.3665*MeV; G4double E8Bex = 3.0*MeV;
    G4double QBa = 2.46*MeV; G4double QBn = 1.666*MeV;
    G4double E8Begs = 0.092*MeV; G4double Qaa = 22.5*MeV; G4double Qna = 5.71*MeV;
    G4double Rmass = 0.922461; G4double Rmass2 = 0.666670; // Rmass = (12C)/(n+12C), Rmass2 = (8Be)/(12C)??


    // Convert into CM frame
    G4double Vn = 0; // Velocity of neutron
    G4double Vcom = 0; // Velocity of CM
    G4double EnCM = 0; // Energy of neutron in CM
    G4double EcCM = 0; // Energy of Carbon in CM

    Vn = SFunction.VELOCITY(Neutron, KinEng_Int);
    SFunction.CMTRAN(Neutron, C12, Vn, Vcom, EnCM, EcCM);

    G4double TotalEnergy = EnCM + EcCM;
    G4double AvailableEng = TotalEnergy - Q_3alpha[0];

    G4int Npgo = 0;
    G4double Excit9 = 0;


    G4int AlphaChannel = Select.Get3AlphaChannel(KinEng_Int);
    // Fill Q value for continuum state
    if( AlphaChannel == 10 )
    {
      //---------------
      //goto 15
      //--------------
      AvailableEng = TotalEnergy - Qcont;
      EnCM = SFunction.RCKE(Neutron, C12, AvailableEng);
      G4double Entry = SFunction.GetNeutronEnergy(0, EnCM, KinEng_Int);
      G4double Try = Entry*(SFunction.GetEmass(Neutron) + SFunction.GetEmass(C12))/(SFunction.GetEmass(C12));
      Q_3alpha[10] = TotalEnergy - Try;
    }
    else if( AlphaChannel == 13 )
    {
      //---------------
      //goto 38
      //--------------
      AvailableEng = TotalEnergy - Qaa;
      G4double Eamax = SFunction.RCKE(Alpha, Be9, AvailableEng);
      G4double Eatry = SFunction.GetAlphaEnergy2(Eamax);
      G4double Try = Eatry*(SFunction.GetEmass(Alpha) + SFunction.GetEmass(Be9))/(SFunction.GetEmass(Be9));
      G4double Etry = SFunction.RCKE(Alpha, Be9, Try); 
      Try = Try * Eatry/Etry; 
      Q_3alpha[13] = TotalEnergy - Try;

      Npgo = 0;
      Excit9 = Q_3alpha[13] - Qna;
      if( Excit9 <= 16.89*MeV ) { Npgo = 0; } // 16.89*MeV = Ex9[0]
      else if( G4UniformRand() <= Select.GetProbProtDecay(Excit9) ) Npgo = 1;
    }

    if( AlphaChannel == 0 || AlphaChannel == 1 || AlphaChannel == 4 || AlphaChannel == 6 || AlphaChannel == 8 || AlphaChannel == 9 || AlphaChannel == 10 )
    {
      //---------------
      //goto 20  n+12C -> n + 12C -> n + a + 8Be -> a(1) + n + a(2) + a(3)
      //--------------
      AvailableEng = TotalEnergy - Q_3alpha[AlphaChannel];
      G4double Ena = Rmass*AvailableEng;
      if( AvailableEng > 10*MeV ) Ena = SFunction.RCKE(Neutron, C12, AvailableEng);

      G4double Eca = AvailableEng - Ena;
      G4double Vnca = SFunction.VELOCITY(Neutron, Ena);
      G4double Vcca = SFunction.VELOCITY(C12, Eca);

      G4double Xb = 0; G4double Yb = 0; G4double Zb = 0;
      SFunction.RVECT(Xb, Yb, Zb);

      // Velocity of neutron in CM frame
      G4double Vnxp = Xb*Vnca;
      G4double Vnyp = Yb*Vnca;
      G4double Vnzp = Zb*Vnca;
      G4double VnLX = 0; G4double VnLY = 0; G4double VnLZ = 0;
      SFunction.LABTRAN(Vnxp, Vnyp, Vnzp, Vcom, VnLX, VnLY, VnLZ);
      G4double VnLab = std::sqrt(VnLX*VnLX + VnLY*VnLY + VnLZ*VnLZ);
      G4double EnLab = SFunction.EFROMV(Neutron, VnLab);

      // Velocity of C12 in CM frame
      G4double Vcxp = -Xb*Vcca;
      G4double Vcyp = -Yb*Vcca;
      G4double Vczp = -Zb*Vcca;
      G4double VcLX = 0; G4double VcLY = 0; G4double VcLZ = 0;
      SFunction.LABTRAN(Vcxp, Vcyp, Vczp, Vcom, VcLX, VcLY, VcLZ);
      G4double VcLab = std::sqrt(VcLX*VcLX + VcLY*VcLY + VcLZ*VcLZ);

      AvailableEng = Q_3alpha[AlphaChannel] - Qnn - E8Begs;
      G4int N8Bex = 0; // N8Bex = 0 : Ground state, N8Bex = 1 : Excited states

      if ( AlphaChannel - 4 == 0 )
      {
        // go to 17
        if( G4UniformRand() > 0.6 ) 
        {
          // go to 19
          AvailableEng = AvailableEng - E8Bex;
          N8Bex = 1;
        }
      }
      else if( AlphaChannel - 4 > 0 )
      {
        // go to 18
        if( AlphaChannel != 10 ) 
        {
          AvailableEng = AvailableEng - E8Bex;
          N8Bex = 1;
        }
      }

      G4double Eaa = Rmass2 * AvailableEng;
      if( AvailableEng > 10*MeV ) Eaa = SFunction.RCKE(Alpha, Be8, AvailableEng);

      G4int L3body = 0;
      if( AlphaChannel >= 10 )
      {
        G4double Pcomp = (KinEng_Int - 20.*MeV)/(50.*MeV);
        if( G4UniformRand() < Pcomp )
        {
          L3body = 1;
          G4double Emax = Eaa;
          Eaa = SFunction.GetAlphaEnergy1(Emax);
        }
      }
      G4double Eba = AvailableEng - Eaa;
      G4double Vaa = SFunction.VELOCITY(Alpha, Eaa);

      G4double Xc = 0; G4double Yc = 0; G4double Zc = 0;
      SFunction.RVECT(Xc, Yc, Zc);

      G4double Va1x = Xc*Vaa;
      G4double Va1y = Yc*Vaa;
      G4double Va1z = Zc*Vaa + VcLab;
      G4double Valpha1 = std::sqrt(Va1x*Va1x + Va1y*Va1y + Va1z*Va1z);
      G4double Ealpha1 = SFunction.EFROMV(Alpha, Valpha1);

      G4double Va2 = 0; G4double Va2x = 0; G4double Va2y = 0; G4double Va2z = 0; G4double Valpha2 = 0; G4double Ealpha2 = 0;
      G4double Va3 = 0; G4double Va3x = 0; G4double Va3y = 0; G4double Va3z = 0; G4double Valpha3 = 0; G4double Ealpha3 = 0;

      // 12C -> 3alpha fission 
      if( L3body != 0 )
      {
        G4double Ea2 = 0.5 * Eba;
        Va2 = SFunction.VELOCITY(Alpha, Ea2);
        G4double Vopp = 0.5*Vaa;

        G4double Dirzet = Vopp/Va2;
        G4double SinTheta = std::sqrt(1 - Dirzet*Dirzet);
        G4double Phi = 3.1415926*G4UniformRand();

        G4double SinPhi = sin(Phi);
        G4double CosPhi = cos(Phi);

        Xb = SinTheta*CosPhi;
        Yb = SinTheta*SinPhi;
        Zb = Dirzet;

        // Alpha2
        G4ThreeVector V( 0, 0, 0 );
        G4ThreeVector Vp( Xb, Yb, Zb );
        G4ThreeVector Z( -Xc, -Yc, -Zc );
        SFunction.TRANSVEC( Z, G4ThreeVector( Xb, Yb, Zb ), V );
        G4double Xn = V.x(); G4double Yn = V.y(); G4double Zn = V.z();

        Va2x = Va2*Xn;
        Va2y = Va2*Yn;
        Va2z = Va2*Zn + VcLab;
        Valpha2 = std::sqrt(Va2x*Va2x + Va2y*Va2y + Va2z*Va2z);
        Ealpha2 = SFunction.EFROMV(Alpha, Valpha2);

        // Alpha3
        Phi = Phi + 3.1415926;
        SinPhi = sin(Phi);
        CosPhi = cos(Phi);

        Xb = SinTheta*CosPhi;
        Yb = SinTheta*SinPhi;
        SFunction.TRANSVEC( Z, G4ThreeVector( Xb, Yb, Zb ), V );
        Xn = V.x(); Yn = V.y(); Zn = V.z();

        Va3x = Va2*Xn;
        Va3y = Va2*Yn;
        Va3z = Va2*Zn + VcLab;
        Valpha3 = std::sqrt(Va3x*Va3x + Va3y*Va3y + Va3z*Va3z);
        Ealpha3 = SFunction.EFROMV(Alpha, Valpha3);

      }
      else
      {
        /* goto 26 */
        // Velocity of Be8
        G4double Vba = SFunction.VELOCITY(Be8, Eba);
        G4double Vbwx = -Xc*Vba;
        G4double Vbwy = -Yc*Vba;
        G4double Vbwz = -Zc*Vba + VcLab;
        G4double Vbe = std::sqrt(Vbwx*Vbwx + Vbwy*Vbwy + Vbwz*Vbwz);

        AvailableEng = E8Begs;
        if( N8Bex == 1 ) AvailableEng = AvailableEng + E8Bex;

        // Alpha2
        G4double Ea2 = 0.5*AvailableEng;
        Va2 = SFunction.VELOCITY(Alpha, Ea2);
        SFunction.RVECT(Xc, Yc, Zc);
        Va2x = Xc*Va2;
        Va2y = Yc*Va2;
        Va2z = Zc*Va2 + Vbe;
        Valpha2 = std::sqrt(Va2x*Va2x + Va2y*Va2y + Va2z*Va2z);
        Ealpha2 = SFunction.EFROMV(Alpha, Valpha2);

        // Alpha3
        G4double Ea3 = 0.5*AvailableEng;
        Va3 = SFunction.VELOCITY(Alpha, Ea3);
        SFunction.RVECT(Xc, Yc, Zc);
        Va3x = -Xc*Va3;
        Va3y = -Yc*Va3;
        Va3z = -Zc*Va3 + Vbe;
        Valpha3 = std::sqrt(Va3x*Va3x + Va3y*Va3y + Va3z*Va3z);
        Ealpha3 = SFunction.EFROMV(Alpha, Valpha3);

      }
      // Generate a Secondary Neutron & 3 Alphas
      G4DynamicParticle* theSecNeutron = new G4DynamicParticle;
      G4ParticleDefinition* theSecNeutronDefinition = G4Neutron::Neutron();
      theSecNeutron->SetDefinition(theSecNeutronDefinition);
      theSecNeutron->SetKineticEnergy(EnLab);
      theSecNeutron->SetMomentumDirection( G4ThreeVector(VnLX/VnLab, VnLY/VnLab, VnLZ/VnLab) );

      G4DynamicParticle* theSecAlpha1 = new G4DynamicParticle;
      G4ParticleDefinition* theSecAlpha1Definition = G4Alpha::Alpha();
      theSecAlpha1->SetDefinition(theSecAlpha1Definition);
      theSecAlpha1->SetKineticEnergy(Ealpha1);
      theSecAlpha1->SetMomentumDirection( G4ThreeVector(Va1x/Valpha1, Va1y/Valpha1, Va1z/Valpha1) );
      G4DynamicParticle* theSecAlpha2 = new G4DynamicParticle;
      G4ParticleDefinition* theSecAlpha2Definition = G4Alpha::Alpha();
      theSecAlpha2->SetDefinition(theSecAlpha2Definition);
      theSecAlpha2->SetKineticEnergy(Ealpha2);
      theSecAlpha2->SetMomentumDirection( G4ThreeVector(Va2x/Valpha2, Va2y/Valpha2, Va2z/Valpha2) );
      G4DynamicParticle* theSecAlpha3 = new G4DynamicParticle;
      G4ParticleDefinition* theSecAlpha3Definition = G4Alpha::Alpha();
      theSecAlpha3->SetDefinition(theSecAlpha3Definition);
      theSecAlpha3->SetKineticEnergy(Ealpha3);
      theSecAlpha3->SetMomentumDirection( G4ThreeVector(Va3x/Valpha3, Va3y/Valpha3, Va3z/Valpha3) );


      totalDP.push_back( theSecNeutron );
      totalDP.push_back( theSecAlpha1 );
      totalDP.push_back( theSecAlpha2 );
      totalDP.push_back( theSecAlpha3 );
    }
    else if ( AlphaChannel == 2 || AlphaChannel == 3 || AlphaChannel == 5 || AlphaChannel == 7 || AlphaChannel == 11 || AlphaChannel == 12 || AlphaChannel == 13 )
    {
      //---------------
      //goto 40  n+12C -> a(1) + Be9 -> a(1) + n + Be8 -> a(1) + n + a(2) + a(3)
      //--------------
      AvailableEng = TotalEnergy - Q_3alpha[AlphaChannel];
      // Here we go alpha1 first
      G4double Ealpha = SFunction.RCKE(Alpha, Be9, AvailableEng);

      G4double Va1 = SFunction.VELOCITY(Alpha, Ealpha);
      G4double Xa = 0; G4double Ya = 0; G4double Za = 0;
      SFunction.RVECT(Xa, Ya, Za);
      G4double Va1x = Xa*Va1;
      G4double Va1y = Ya*Va1;
      G4double Va1z = Za*Va1;
      G4double Va1LX = 0; G4double Va1LY = 0; G4double Va1LZ = 0;
      SFunction.LABTRAN(Va1x, Va1y, Va1z, Vcom, Va1LX, Va1LY, Va1LZ);
      Va1x = Va1LX; Va1y = Va1LY; Va1z = Va1LZ;
      G4double Valpha1 = std::sqrt(Va1LX*Va1LX + Va1LY*Va1LY + Va1LZ*Va1LZ);
      G4double Ealpha1 = SFunction.EFROMV(Alpha, Valpha1);

      G4double Va2x = 0; G4double Va2y = 0; G4double Va2z = 0; G4double Valpha2 = 0; G4double Ealpha2 = 0;
      G4double Va3x = 0; G4double Va3y = 0; G4double Va3z = 0; G4double Valpha3 = 0; G4double Ealpha3 = 0;
      G4double VnnLab = 0; G4double EnnLab=0; G4double VnnLX = 0; G4double VnnLY = 0; G4double VnnLZ = 0;

      // Be9
      G4double E9Be = AvailableEng - Ealpha;
      G4double V9Bec = SFunction.VELOCITY(Be9, E9Be);

      G4double V9xc = -Xa*V9Bec;
      G4double V9yc = -Ya*V9Bec;
      G4double V9zc = -Za*V9Bec;
      G4double V9LX = 0; G4double V9LY = 0; G4double V9LZ = 0;
      SFunction.LABTRAN(V9xc, V9yc, V9zc, Vcom, V9LX, V9LY, V9LZ);
      G4double V9Lab = std::sqrt(V9LX*V9LX + V9LY*V9LY + V9LZ*V9LZ);

      if( Npgo == 1 ) 
      {
        // Gamma is generated only this if condition in 12C(n,n3a) reaction

        G4double Egamma = 0.0;
        //G4double Eleftov = 0.0; // Not Used

        /* goto 75 : PP8LI Reaction from 9Be */ 
        // First save the alpha track
        G4DynamicParticle* theSecAlpha1 = new G4DynamicParticle;
        G4ParticleDefinition* theSecAlpha1Definition = G4Alpha::Alpha();
        theSecAlpha1->SetDefinition(theSecAlpha1Definition);
        theSecAlpha1->SetKineticEnergy(Ealpha1);
        theSecAlpha1->SetMomentumDirection( G4ThreeVector(Va1x/Valpha1, Va1y/Valpha1, Va1z/Valpha1) );

        totalDP.push_back( theSecAlpha1 );
        // Then CALL PP8LI Reaction
        Decay.Be9toLi8pp(Excit9, V9Lab, Egamma, totalDP, fEneut2);


        // Now emit the gamma 
        if( Egamma > 0 )
        {
          G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
          SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
          G4DynamicParticle* theSecGamma = new G4DynamicParticle;
          G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
          theSecGamma->SetDefinition(theSecGammaDefinition);
          theSecGamma->SetKineticEnergy(Egamma);
          theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

          totalDP.push_back( theSecGamma );
        }

        G4int totalNumberOfTrack = totalDP.size();
        for(G4int i=0; i<totalNumberOfTrack; i++) 
        {
          theResult->AddSecondary( totalDP.at(i) );
        }
        theResult->SetStatusChange( stopAndKill );
        fEneut2 = std::abs(fEneut2);

        return theResult;
      }

      if( AlphaChannel == 2 )
      {
        //---------------
        //9Be -> a + 5He
        //---------------
        /* goto 48 */
        Va2x = V9LX; Va2y = V9LY; Va2z = V9LZ;
        Valpha2 = V9Lab;
        Ealpha2 = SFunction.EFROMV(Alpha, V9Lab);
        G4double V5HeLab = V9Lab;

        // Label 55 in KSCIN fortran code.
        AvailableEng = Q5He;
        G4double Ena = SFunction.RCKE(Neutron, Alpha, AvailableEng);
        G4double Vnc = SFunction.VELOCITY(Neutron, Ena);
        SFunction.RVECT(Xa, Ya, Za);
        G4double Vnxc = Xa*Vnc;
        G4double Vnyc = Ya*Vnc;
        G4double Vnzc = Za*Vnc;
        VnnLX = 0; VnnLY = 0; VnnLZ = 0;
        SFunction.LABTRAN(Vnxc, Vnyc, Vnzc, V5HeLab, VnnLX, VnnLY, VnnLZ);

        VnnLab = std::sqrt(VnnLX*VnnLX + VnnLY*VnnLY + VnnLZ*VnnLZ);
        EnnLab = SFunction.EFROMV(Neutron, VnnLab);

        G4double Ea3c = AvailableEng - Ena;
        G4double Va3c = SFunction.VELOCITY(Alpha, Ea3c);
        Va3x = -Xa*Va3c;
        Va3y = -Ya*Va3c;
        Va3z = -Za*Va3c;
        G4double Va3LX = 0; G4double Va3LY = 0; G4double Va3LZ = 0;
        SFunction.LABTRAN(Va3x,Va3y,Va3z, V5HeLab, Va3LX, Va3LY, Va3LZ);

        Va3x = Va3LX; Va3y = Va3LY; Va3z = Va3LZ;
        Valpha3 = std::sqrt(Va3LX*Va3LX + Va3LY*Va3LY + Va3LZ*Va3LZ);
        Ealpha3 = SFunction.EFROMV(Alpha, Valpha3);
      }
      else if( (AlphaChannel == 5 && G4UniformRand() < 0.87) || (AlphaChannel == 7 && G4UniformRand() < 0.45) || (AlphaChannel == 11 && G4UniformRand() < 0.88) || (AlphaChannel == 12 && G4UniformRand() < 0.6) )
      {
        /* goto 50 */
        G4double Qq = Qnn + QBa - QBn;
        AvailableEng = Q_3alpha[AlphaChannel] - Qq;

        G4double Ea2c = SFunction.RCKE(Alpha, He5, AvailableEng);
        G4double Va2c = SFunction.VELOCITY(Alpha, Ea2c);
        SFunction.RVECT(Xa, Ya, Za);
        Va2x = Xa*Va2c;
        Va2y = Ya*Va2c;
        Va2z = Za*Va2c + V9Lab;
        Valpha2 = std::sqrt(Va2x*Va2x + Va2y*Va2y + Va2z*Va2z);
        Ealpha2 = SFunction.EFROMV(Alpha, Valpha2);

        // Informations of 5He
        G4double E5Hec = AvailableEng - Ea2c;
        G4double V5Hec = SFunction.VELOCITY(He5, E5Hec);
        G4double V5Hex = -Xa*V5Hec;
        G4double V5Hey = -Ya*V5Hec;
        G4double V5Hez = -Za*V5Hec + V9Lab;
        G4double V5HeLab = std::sqrt(V5Hex*V5Hex + V5Hey*V5Hey + V5Hez*V5Hez);

        // Label 55 in KSCIN fortran code.
        AvailableEng = Q5He;
        G4double Ena = SFunction.RCKE(Neutron, Alpha, AvailableEng);
        G4double Vnc = SFunction.VELOCITY(Neutron, Ena);
        SFunction.RVECT(Xa, Ya, Za);
        G4double Vnxc = Xa*Vnc;
        G4double Vnyc = Ya*Vnc;
        G4double Vnzc = Za*Vnc;
        VnnLX = 0; VnnLY = 0; VnnLZ = 0;
        SFunction.LABTRAN(Vnxc, Vnyc, Vnzc, V5HeLab, VnnLX, VnnLY, VnnLZ);

        VnnLab = std::sqrt(VnnLX*VnnLX + VnnLY*VnnLY + VnnLZ*VnnLZ);
        EnnLab = SFunction.EFROMV(Neutron, VnnLab);

        G4double Ea3c = AvailableEng - Ena;
        G4double Va3c = SFunction.VELOCITY(Alpha, Ea3c);
        Va3x = -Xa*Va3c;
        Va3y = -Ya*Va3c;
        Va3z = -Za*Va3c;
        G4double Va3LX = 0; G4double Va3LY = 0; G4double Va3LZ = 0;
        SFunction.LABTRAN(Va3x,Va3y,Va3z, V5HeLab, Va3LX, Va3LY, Va3LZ);

        Va3x = Va3LX; Va3y = Va3LY; Va3z = Va3LZ;
        Valpha3 = std::sqrt(Va3LX*Va3LX + Va3LY*Va3LY + Va3LZ*Va3LZ);
        Ealpha3 = SFunction.EFROMV(Alpha, Valpha3);

      }
      else
      {
        //-------------------------
        //9Be -> n + 8Be -> n + 2a
        //-------------------------
        G4double Qq = Qnn + E8Begs;
        G4int N8Bex = 0;
        if( AlphaChannel >= 7 ) 
        {
          N8Bex = 1;
          Qq = Qq + E8Bex;
        }

        AvailableEng = Q_3alpha[AlphaChannel] - Qq;
        G4double Enn = SFunction.RCKE(Neutron, Be8, AvailableEng);
        G4double Vnn = SFunction.VELOCITY(Neutron, Enn);

        // Here we go with neutron
        SFunction.RVECT(Xa, Ya, Za);
        G4double Vnx = Xa*Vnn;
        G4double Vny = Ya*Vnn;
        G4double Vnz = Za*Vnn;
        VnnLX = 0; VnnLY = 0; VnnLZ = 0;
        SFunction.LABTRAN(Vnx, Vny, Vnz, V9Lab, VnnLX, VnnLY, VnnLZ);

        VnnLab = std::sqrt(VnnLX*VnnLX + VnnLY*VnnLY + VnnLZ*VnnLZ);
        EnnLab = SFunction.EFROMV(Neutron, VnnLab);

        // 8Be
        G4double E8Be = AvailableEng - Enn;
        G4double V8Be = SFunction.VELOCITY(Be8, E8Be);
        G4double V8x = -Xa*V8Be;
        G4double V8y = -Ya*V8Be;
        G4double V8z = -Za*V8Be + V9Lab;
        G4double VBe = std::sqrt(V8x*V8x + V8y*V8y + V8z*V8z);

        AvailableEng = E8Begs;
        if( N8Bex == 1 ) AvailableEng = AvailableEng + E8Bex;

        // Alpha2
        G4double Ea2 = 0.5*AvailableEng;
        G4double Va2 = SFunction.VELOCITY(Alpha, Ea2);

        G4double Xc = 0; G4double Yc = 0; G4double Zc = 0;
        SFunction.RVECT(Xc, Yc, Zc);
        Va2x = Xc*Va2;
        Va2y = Yc*Va2;
        Va2z = Zc*Va2 + VBe;
        Valpha2 = std::sqrt(Va2x*Va2x + Va2y*Va2y + Va2z*Va2z);
        Ealpha2 = SFunction.EFROMV(Alpha, Valpha2);

        // Alpha3
        G4double Ea3 = 0.5*AvailableEng;
        G4double Va3 = SFunction.VELOCITY(Alpha, Ea3);
        SFunction.RVECT(Xc, Yc, Zc);
        Va3x = -Xc*Va3;
        Va3y = -Yc*Va3;
        Va3z = -Zc*Va3 + VBe;
        Valpha3 = std::sqrt(Va3x*Va3x + Va3y*Va3y + Va3z*Va3z);
        Ealpha3 = SFunction.EFROMV(Alpha, Valpha3);
      }

      // Generate a Secondary Neutron & 3 Alphas
      G4DynamicParticle* theSecNeutron = new G4DynamicParticle;
      G4ParticleDefinition* theSecNeutronDefinition = G4Neutron::Neutron();
      theSecNeutron->SetDefinition(theSecNeutronDefinition);
      theSecNeutron->SetKineticEnergy(EnnLab);
      theSecNeutron->SetMomentumDirection( G4ThreeVector(VnnLX/VnnLab, VnnLY/VnnLab, VnnLZ/VnnLab) );

      G4DynamicParticle* theSecAlpha1 = new G4DynamicParticle;
      G4ParticleDefinition* theSecAlpha1Definition = G4Alpha::Alpha();
      theSecAlpha1->SetDefinition(theSecAlpha1Definition);
      theSecAlpha1->SetKineticEnergy(Ealpha1);
      theSecAlpha1->SetMomentumDirection( G4ThreeVector(Va1x/Valpha1, Va1y/Valpha1, Va1z/Valpha1) );
      G4DynamicParticle* theSecAlpha2 = new G4DynamicParticle;
      G4ParticleDefinition* theSecAlpha2Definition = G4Alpha::Alpha();
      theSecAlpha2->SetDefinition(theSecAlpha2Definition);
      theSecAlpha2->SetKineticEnergy(Ealpha2);
      theSecAlpha2->SetMomentumDirection( G4ThreeVector(Va2x/Valpha2, Va2y/Valpha2, Va2z/Valpha2) );
      G4DynamicParticle* theSecAlpha3 = new G4DynamicParticle;
      G4ParticleDefinition* theSecAlpha3Definition = G4Alpha::Alpha();
      theSecAlpha3->SetDefinition(theSecAlpha3Definition);
      theSecAlpha3->SetKineticEnergy(Ealpha3);
      theSecAlpha3->SetMomentumDirection( G4ThreeVector(Va3x/Valpha3, Va3y/Valpha3, Va3z/Valpha3) );


      totalDP.push_back( theSecNeutron );
      totalDP.push_back( theSecAlpha1 );
      totalDP.push_back( theSecAlpha2 );
      totalDP.push_back( theSecAlpha3 );
    }

    fEneut2 = std::abs(fEneut2);

    G4int totalNumberOfTrack = totalDP.size();
    for(G4int i=0; i<totalNumberOfTrack; i++) 
    {
      theResult->AddSecondary( totalDP.at(i) );
    }

    eventAction->AddCarbonN3AReaction();

  }
  else if(ReactionName == "N_C12_A_Be9")
  {
    G4double A1[10] = { 8.0, 8.64, 8.99, 9.22, 9.41, 9.83, 11.5, 13.9,14.1,15.6 };
    G4double B1[10] = { 0.2447, 0.226, -0.1538, -0.1006, -0.1708, -0.04401, 0.06217, 0.1525, 0.24192, 0.06217 };
    G4double B2[10] = { 0.07407, -0.1602, 0.06007, 0.1265, 0.1833, 0.1678, -0.058, 0.01694, 0.10631, -0.058 };
    G4double B3[10] = { 0.04101, -0.0905, 0.00231, 0.0048, 0.02966, 0.01752, -0.0324, -0.00457, 0.05494, -0.03239 };
    G4double B4[10] = { 0.0236, 0.02001, 0.08777, 0.138, 0.1263, 0.04874, 0.0497, 0.04144, 0.09454, 0.04966 };
    G4double B5[10] = { 0.0, 0.02022, 0.0, 0.00375, -0.01591, -0.105, 0.0259, 0.05025, 0.07588, 0.02585 };
    G4double B6[10] = { 0.0, 0.0, 0.0, 0.01643, 0.03383, -0.0293, -0.02105, -0.0102, 0.015443, -0.02105 };

    G4double Q_value = 5.71*MeV;

    // Convert into CM frame
    G4double Vn = 0; // Velocity of neutron
    G4double Vcom = 0; // Velocity of CM
    G4double EnCM = 0; // Energy of neutron in CM
    G4double EcCM = 0; // Energy of Carbon in CM

    Vn = SFunction.VELOCITY(Neutron, KinEng_Int);
    SFunction.CMTRAN(Neutron, C12, Vn, Vcom, EnCM, EcCM);

    G4double AvailableEng = EnCM + EcCM - Q_value;

    if(AvailableEng <= 0.)
    { AvailableEng = 0.; }

    // Here we go with alpha particle
    G4double EalphaCM = SFunction.RCKE(Alpha, Be9, AvailableEng);
    G4double VaCM = SFunction.VELOCITY(Alpha, EalphaCM);

    // Angular distribution will be changed
    //G4double CosTheta = 1 - 2*G4UniformRand();
    //G4double CosTheta = Angle.GetNAlphaAngle(KinEng_Int);

    //G4double NAlphaArray[6] = {0};
    //Angle.GetNAlphaArray(KinEng_Int, NAlphaArray);
    //G4double CosTheta = SFunction.CHOOSL(NAlphaArray, 6);

    G4double Fi[6] = {0};
    Fi[0] = SFunction.EXTERP(A1,B1,KinEng_Int,10,1);
    Fi[1] = SFunction.EXTERP(A1,B2,KinEng_Int,10,1);
    Fi[2] = SFunction.EXTERP(A1,B3,KinEng_Int,10,1);
    Fi[3] = SFunction.EXTERP(A1,B4,KinEng_Int,10,1);
    Fi[4] = SFunction.EXTERP(A1,B5,KinEng_Int,10,1);
    Fi[5] = SFunction.EXTERP(A1,B6,KinEng_Int,10,1);

    G4double CosTheta = SFunction.CHOOSL(Fi, 6);
    G4double SinTheta = std::sqrt(1 - CosTheta*CosTheta);
    G4double Phi = 2*CLHEP::pi * G4UniformRand();

    G4double Xalpha = SinTheta * cos(Phi);
    G4double Yalpha = SinTheta * sin(Phi);
    G4double Zalpha = CosTheta;

    G4double ValphaX = VaCM * Xalpha;
    G4double ValphaY = VaCM * Yalpha;
    G4double ValphaZ = VaCM * Zalpha;

    G4double VaLX = 0; // x component of Velocity of alpha paritlce in lab frame
    G4double VaLY = 0; // y component of Velocity of alpha paritlce in lab frame
    G4double VaLZ = 0; // z component of Velocity of alpha paritlce in lab frame
    SFunction.LABTRAN(ValphaX, ValphaY, ValphaZ, Vcom, VaLX, VaLY, VaLZ);

    G4double ValphaLab = std::sqrt(VaLX*VaLX + VaLY*VaLY + VaLZ*VaLZ);
    G4double EalphaLab = SFunction.EFROMV(Alpha, ValphaLab);


    // Here we go with 9-Be
    G4double E9Be = AvailableEng - EalphaCM;
    G4double V9BeCM = SFunction.VELOCITY(Be9, E9Be);

    G4double V9BeX = - Xalpha * V9BeCM;
    G4double V9BeY = - Yalpha * V9BeCM;
    G4double V9BeZ = - Zalpha * V9BeCM;

    G4double V9BeLX = 0; // x component of Velocity of alpha paritlce in lab frame
    G4double V9BeLY = 0; // y component of Velocity of alpha paritlce in lab frame
    G4double V9BeLZ = 0; // z component of Velocity of alpha paritlce in lab frame
    SFunction.LABTRAN(V9BeX, V9BeY, V9BeZ, Vcom, V9BeLX, V9BeLY, V9BeLZ);

    G4double V9BeLab = std::sqrt(V9BeLX*V9BeLX + V9BeLY*V9BeLY + V9BeLZ*V9BeLZ);
    G4double E9BeLab = SFunction.EFROMV(Be9, V9BeLab);


    // Generate a Secondary Alpha
    G4DynamicParticle* theSecAlpha = new G4DynamicParticle;
    G4ParticleDefinition* theSecAlphaDefinition = G4Alpha::Alpha();
    theSecAlpha->SetDefinition(theSecAlphaDefinition);
    theSecAlpha->SetKineticEnergy(EalphaLab);
    theSecAlpha->SetMomentumDirection( G4ThreeVector(VaLX/ValphaLab, VaLY/ValphaLab, VaLZ/ValphaLab) );

    // Generate a Secondary Be9
    G4DynamicParticle* theSecBe9 = new G4DynamicParticle;
    G4ParticleDefinition* theSecBe9Definition = G4IonTable::GetIonTable()->GetIon(4,9,0.);
    theSecBe9->SetDefinition(theSecBe9Definition);
    theSecBe9->SetKineticEnergy(E9BeLab);
    theSecBe9->SetMomentumDirection( G4ThreeVector(V9BeLX/V9BeLab, V9BeLY/V9BeLab, V9BeLZ/V9BeLab) );

    theResult->AddSecondary( theSecAlpha );
    theResult->AddSecondary( theSecBe9 );
    eventAction->AddCarbonNAReaction();
  }
  else if(ReactionName == "N_C12_P_B12")
  {
NPREACTION:
    //-----------------------------------------------------
    // This Reaction only takes care for bound state of B12
    //-----------------------------------------------------

    G4double Q_value = 0;
    G4double QvalueExcite[5] = { 12.613*MeV, 13.566*MeV, 14.287*MeV, 15.233*MeV, 15.333*MeV };
    Q_value = QvalueExcite[0];


    // Convert into CM frame
    G4double Vn = 0; // Velocity of neutron
    G4double Vcom = 0; // Velocity of CM
    G4double EnCM = 0; // Energy of neutron in CM
    G4double EcCM = 0; // Energy of Carbon in CM

    G4double Egamma = 0;
    G4double Eleftov = 0;

    Vn = SFunction.VELOCITY(Neutron, KinEng_Int);
    SFunction.CMTRAN(Neutron, C12, Vn, Vcom, EnCM, EcCM);

    G4double AvailableEng = EnCM + EcCM - Q_value;
    G4int B12Channel = Select.Get12BChannel( KinEng_Int );
    AvailableEng = EnCM + EcCM - QvalueExcite[B12Channel];
    Egamma = QvalueExcite[B12Channel] - QvalueExcite[0];
    if( B12Channel == 3 )
    {
      Egamma = QvalueExcite[1] - QvalueExcite[0];
      Eleftov = QvalueExcite[3] - QvalueExcite[1];
    }

    G4double Eprot = SFunction.RCKE(Proton, B12, AvailableEng);
    G4double Vpr = SFunction.VELOCITY(Proton, Eprot);

    // Angular distribution will be changed
    //G4double CosTheta = 1 - 2*G4UniformRand();
    //G4double CosTheta = Angle.GetNPAngle(KinEng_Int);
    G4double RAN = G4UniformRand();
    G4double CosTheta = SFunction.EXTERP(PthetaPB12, Xmu, RAN, 37, 1);
    if( EnCM + EcCM < 51.7 )
    {
      G4double Ciso = 1.0 - 2.0*RAN;
      G4double Slope = (CosTheta - Ciso)/(51.7 - QvalueExcite[B12Channel]);

      CosTheta = Slope*AvailableEng;
      //CosTheta = Slope*(EnCM + EcCM - QvalueExcite[B12Channel]);
      //CosTheta = SFunction.EXTERP(PthetaPB12,Xmu,Rand,37, 1);
    }
    G4double SinTheta = std::sqrt(1 - CosTheta*CosTheta);
    G4double Phi = 2*CLHEP::pi * G4UniformRand();

    G4double Xp = SinTheta * cos(Phi);
    G4double Yp = SinTheta * sin(Phi);
    G4double Zp = CosTheta;

    G4double Vpx = Xp * Vpr;
    G4double Vpy = Yp * Vpr;
    G4double Vpz = Zp * Vpr;
    G4double VpLX = 0; G4double VpLY = 0; G4double VpLZ = 0;
    SFunction.LABTRAN(Vpx, Vpy, Vpz, Vcom, VpLX, VpLY, VpLZ);
    G4double VpLab = std::sqrt(VpLX*VpLX + VpLY*VpLY + VpLZ*VpLZ);
    G4double EpLab = SFunction.EFROMV(Proton, VpLab);

    G4double E12B = SFunction.RCKE(B12, Proton, AvailableEng);
    G4double V12B = SFunction.VELOCITY(B12, E12B);

    G4double Vbcx = -Xp * V12B;
    G4double Vbcy = -Yp * V12B;
    G4double Vbcz = -Zp * V12B;
    G4double VbLX = 0; G4double VbLY = 0; G4double VbLZ = 0;
    SFunction.LABTRAN(Vbcx, Vbcy, Vbcz, Vcom, VbLX, VbLY, VbLZ);
    G4double V12BLab = std::sqrt(VbLX*VbLX + VbLY*VbLY + VbLZ*VbLZ);
    G4double E12BLab = SFunction.EFROMV(B12, V12BLab);

    // Generate a Secondary Proton
    G4DynamicParticle* theSecProton = new G4DynamicParticle;
    G4ParticleDefinition* theSecProtonDefinition = G4Proton::Proton();
    theSecProton->SetDefinition(theSecProtonDefinition);
    theSecProton->SetKineticEnergy(EpLab);
    theSecProton->SetMomentumDirection( G4ThreeVector(VpLX/VpLab, VpLY/VpLab, VpLZ/VpLab) );

    // Generate a Secondary B12
    G4DynamicParticle* theSecB12 = new G4DynamicParticle;
    G4ParticleDefinition* theSecB12Definition = G4IonTable::GetIonTable()->GetIon(5,12,0.);
    theSecB12->SetDefinition(theSecB12Definition);
    theSecB12->SetKineticEnergy(E12BLab);
    theSecB12->SetMomentumDirection( G4ThreeVector(VbLX/V12BLab, VbLY/V12BLab, VbLZ/V12BLab) );

    // Now emit the gamma 
    if( Egamma > 0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Egamma);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );
    }
    else if( Eleftov > 0.0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Eleftov);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );
    }

    totalDP.push_back( theSecProton );
    totalDP.push_back( theSecB12 );

    G4int totalNumberOfTrack = totalDP.size();
    for(G4int i=0; i<totalNumberOfTrack; i++) 
    {
      theResult->AddSecondary( totalDP.at(i) );
    }

    eventAction->AddCarbonNPReaction();
  }
  else if(ReactionName == "N_C12_D_B11")
  {
    G4double Q_value = 13.732*MeV;
    G4double QvalueExcite = 0*MeV;

    G4double TenBpn = 11.46*MeV; // Q-value for 11B -> 10B + n (TenPlusN)
    G4double Li7pa = 8.665*MeV; // Q-value for 11B -> 7Li + a (Li7PlusA)

    // Convert into CM frame
    G4double Vn = 0; // Velocity of neutron
    G4double Vcom = 0; // Velocity of CM
    G4double EnCM = 0; // Energy of neutron in CM
    G4double EcCM = 0; // Energy of Carbon in CM

    Vn = SFunction.VELOCITY(Neutron, KinEng_Int);
    SFunction.CMTRAN(Neutron, C12, Vn, Vcom, EnCM, EcCM);

    G4double AvailableEng = EnCM + EcCM - Q_value;
    G4double AvailableExt = 0;

    if(AvailableEng <= 0.)
    { AvailableEng = 0.; }

    // Here we go with deuteron particle
    G4double EdeuteronCM = SFunction.RCKE(Deuteron, B11, AvailableEng);
    G4double Edeut = EdeuteronCM;
    G4double Excitation = 0;
    G4double Egamma = 0;
    G4double Eleftov = 0; // Energy left over

    G4int Ch = 0; // Determines level of 11B
    G4double Try = 0;
    G4double Edtry = 0;

    G4double GSenhanc = 0;
    if( EdeuteronCM < 2.22*MeV ) goto ReactionND;
    GSenhanc = 0.00543*KinEng_Int; // Ground State Enhanced?
    if( KinEng_Int > 30.0*MeV ) GSenhanc = 0.08 * std::sqrt(KinEng_Int - 25.85*MeV);
    if( G4UniformRand() >= GSenhanc ) 
    {
      Edeut = SFunction.GetDeuteronEnergy(EdeuteronCM, KinEng_Int);
      Try = Edeut * ( SFunction.GetEmass(Deuteron) + SFunction.GetEmass(B11) )/SFunction.GetEmass(B11);
      Edtry = SFunction.RCKE(Deuteron, B11, Try);
      Try = Try*Edeut/Edtry; // Correction
      Excitation = AvailableEng - Try;
    }
    else goto ReactionND;

    if( Excitation > TenBpn+0.5*MeV ) goto ReactionND; // Go to Reaction when Ex > 11.96 MeV : go to 9
    else if( Excitation < TenBpn) // go to 4
    {
      // Selecting excitation level of 11B
      Ch = 0;
      for(G4int i=1; i<14; i++)
      {
        if( Excitation < Exc11[i] ) break;
        Ch++;
      }
      Excitation = Exc11[Ch];

      // For gamma emission from excited 11B
      Egamma = Exc11[Ch];
      if( Ch == 7 || Ch == 8 ) Egamma = Exc11[1];
      if( Ch == 10 ) Egamma = Exc11[2];
      Eleftov = Exc11[Ch] - Egamma;

    }
    else // Excit = TenBpn+0.25 And Then go to 8
    {
      if(AvailableEng >= 11.71*MeV) Excitation = TenBpn+0.25*MeV; // Added 11.71 MeV condition because of Error at transforming to velocity
      //Excitation = TenBpn+0.25*MeV; // Added 11.71 MeV condition because of Error at transforming to velocity
      Ch = 14;
    }

    AvailableExt = AvailableEng - Excitation;
    Edeut = SFunction.RCKE(Deuteron, B11, AvailableExt);

ReactionND:
    QvalueExcite = Q_value + Excitation;

    //G4double CosTheta = 1 - 2*G4UniformRand();
    //G4double CosTheta = Angle.GetNDAngle(KinEng_Int);
    G4double RAN = G4UniformRand();
    G4double CosTheta = SFunction.EXTERP(PthetaDB11, Xmu, RAN, 37, 1);
    if( EnCM + EcCM < 51.7 )
    {
      G4double Ciso = 1.0 - 2.0*RAN;
      G4double Slope = (CosTheta - Ciso)/(51.7 - QvalueExcite);

      CosTheta = Slope*(EnCM + EcCM - QvalueExcite);
      //CosTheta = 1 - 2*RAN;
      CosTheta = SFunction.EXTERP(PthetaDB11,Xmu,RAN,37, 1);
    }

    G4double SinTheta = std::sqrt(1 - CosTheta*CosTheta);
    G4double Phi = 2*CLHEP::pi * G4UniformRand();

    G4double Xdeut = SinTheta * cos(Phi);
    G4double Ydeut = SinTheta * sin(Phi);
    G4double Zdeut = CosTheta;

    G4double VdeutCM = SFunction.VELOCITY(Deuteron, Edeut);
    G4double Vdx = Xdeut * VdeutCM;
    G4double Vdy = Ydeut * VdeutCM;
    G4double Vdz = Zdeut * VdeutCM;

    G4double VdLX = 0; G4double VdLY = 0; G4double VdLZ = 0;
    SFunction.LABTRAN(Vdx, Vdy, Vdz, Vcom, VdLX, VdLY, VdLZ);
    G4double VdeutLab = std::sqrt(VdLX*VdLX + VdLY*VdLY + VdLZ*VdLZ);
    G4double EdeutLab = SFunction.EFROMV(Deuteron, VdeutLab);


    // Here we go with B11
    G4double AvailForB11 = EnCM + EcCM - QvalueExcite;
    G4double E11BCM = SFunction.RCKE(B11, Deuteron, AvailForB11);
    G4double V11BCM = SFunction.VELOCITY(B11, E11BCM);

    G4double Vbx = -Xdeut * V11BCM;
    G4double Vby = -Ydeut * V11BCM;
    G4double Vbz = -Zdeut * V11BCM;

    G4double VbLX = 0; G4double VbLY = 0; G4double VbLZ = 0;
    SFunction.LABTRAN(Vbx, Vby, Vbz, Vcom, VbLX, VbLY, VbLZ);
    G4double V11BLab = std::sqrt(VbLX*VbLX + VbLY*VbLY + VbLZ*VbLZ);
    G4double E11BLab = SFunction.EFROMV(B11, V11BLab);

    // Generate a Secondary Deuteron
    G4DynamicParticle* theSecDeuteron = new G4DynamicParticle;
    G4ParticleDefinition* theSecDeuteronDefinition = G4Deuteron::Deuteron();
    theSecDeuteron->SetDefinition(theSecDeuteronDefinition);
    theSecDeuteron->SetKineticEnergy(EdeutLab);
    theSecDeuteron->SetMomentumDirection( G4ThreeVector(VdLX/VdeutLab, VdLY/VdeutLab, VdLZ/VdeutLab) );

    // Generate a Secondary B11
    G4DynamicParticle* theSecB11 = new G4DynamicParticle;
    G4ParticleDefinition* theSecB11Definition = G4IonTable::GetIonTable()->GetIon(5,11,0.);
    theSecB11->SetDefinition(theSecB11Definition);
    theSecB11->SetKineticEnergy(E11BLab);
    theSecB11->SetMomentumDirection( G4ThreeVector(VbLX/V11BLab, VbLY/V11BLab, VbLZ/V11BLab) );


    totalDP.push_back( theSecDeuteron );
    totalDP.push_back( theSecB11 );

    // Here we start the sequential decay
    G4double Trynn = G4UniformRand();
    if( Excitation <= Li7pa ) goto ENDOFND;
    if( Ch == 9 ) goto ENDOFND;
    if( (Ch == 10 && Trynn < 0.9) ) goto ENDOFND;
    if( (Ch == 12 && Trynn < 0.0001) )  goto ENDOFND;

    if( Excitation <= TenBpn || (Ch == 14  && Trynn < 0.56) ) 
    {
      Egamma = 0.0;
      Eleftov = 0.0;

      removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
      totalDP.pop_back();
      Decay.B11to7Lipa( Excitation, V11BLab, Egamma, true, totalDP, removeDP, fEneut2 );/*11B -> a+7Li Decay*/
      // boolean type indicates where this function called from ND : Ture, NPX : false
      goto ENDOFND;
    }
    // 11-B -> n+10-B
    if( Excitation > TenBpn ) 
    {
      Egamma = 0.0;
      Eleftov = 0.0;

      removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
      totalDP.pop_back();

      G4double dummy=0;

      Decay.B11toB10pn( Excitation, KinEng_Int, Q_value, V11BLab, Egamma, Eleftov, totalDP, removeDP, dummy ); // the 0 is to check if this function called from NPX or ND
      goto ENDOFND;
    }

ENDOFND:
    if( Egamma > 0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Egamma);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );
    }
    if( !fSwitchPSD && Eleftov > 0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Eleftov);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );
    }

    G4int totalNumberOfTrack = totalDP.size();
    for(G4int i=0; i<totalNumberOfTrack; i++) 
    {
      theResult->AddSecondary( totalDP.at(i) );
    }


    eventAction->AddCarbonNDReaction();

  }
  else if(ReactionName == "N_C12_T_B10")
  {
    G4double Q_value = 18.93*MeV;

    // Convert into CM frame
    G4double Vn = 0; // Velocity of neutron
    G4double Vcom = 0; // Velocity of CM
    G4double EnCM = 0; // Energy of neutron in CM
    G4double EcCM = 0; // Energy of Carbon in CM

    Vn = SFunction.VELOCITY(Neutron, KinEng_Int);
    SFunction.CMTRAN(Neutron, C12, Vn, Vcom, EnCM, EcCM);

    G4double AvailableEng = EnCM + EcCM - Q_value;

    G4double EtCM = SFunction.RCKE(Triton, B10, AvailableEng);

    G4double Excitation = 0;
    G4double Egamma = 0;
    G4double Eleftov = 0; // Energy left over
    G4double AvailableExt = 0;
    G4int Level = 0;

    G4double Etrit = EtCM; G4double Try = 0; G4double Etry = 0;

    //if( EtCM < 0.72*MeV || G4UniformRand() < 0.05 ) goto ReactionNT;
    if( !(EtCM < 0.72*MeV || G4UniformRand() < 0.05) ) 
    {
      Level = 9;
      Etrit = SFunction.GetTritonEnergy(EtCM, KinEng_Int);
      Try = Etrit * (SFunction.GetEmass(Triton) + SFunction.GetEmass(B10))/(SFunction.GetEmass(B10));
      Etry = SFunction.RCKE(Triton, B10, Try);
      Try = Try*Etrit/Etry;
      Excitation = AvailableEng - Try;

      if( Excitation <= 6.11*MeV )
      {
        G4int Ch = 0;
        for(G4int i=1; i<9; i++)
        {
          if( Excitation < Exc10[i] ) break;
          Ch++;
        }
        Excitation = Exc10[Ch];
        Level = Ch;

        if( Ch > 0 ) Egamma = Exc10[1];
        Eleftov = Exc10[Ch] - Egamma;
        AvailableExt = AvailableEng - Excitation;
        Etrit = SFunction.RCKE(Triton, B10, AvailableExt);
      }
    }

    //ReactionNT:
    G4double QValueExcite = Q_value + Excitation;

    //G4double CosTheta = 1 - 2*G4UniformRand();
    //G4double CosTheta = Angle.GetNTAngle(KinEng_Int);
    G4double NTArray[6] = {0};
    Angle.GetNTArray(KinEng_Int, NTArray);
    G4double CosTheta = SFunction.CHOOSL(NTArray, 6);
    G4double SinTheta = std::sqrt(1 - CosTheta*CosTheta);
    G4double Phi = 2*CLHEP::pi * G4UniformRand();

    G4double Cx = SinTheta * cos(Phi);
    G4double Cy = SinTheta * sin(Phi);
    G4double Cz = CosTheta;

    G4double Vtri = SFunction.VELOCITY(Triton, Etrit);
    G4double Vtx = Cx*Vtri;
    G4double Vty = Cy*Vtri;
    G4double Vtz = Cz*Vtri;
    G4double VtLX = 0; G4double VtLY = 0; G4double VtLZ = 0;
    SFunction.LABTRAN(Vtx, Vty, Vtz, Vcom, VtLX, VtLY, VtLZ);
    G4double VtLab = std::sqrt(VtLX*VtLX + VtLY*VtLY + VtLZ*VtLZ);
    G4double EtLab = SFunction.EFROMV(Triton, VtLab);

    AvailableExt = EnCM + EcCM - QValueExcite;
    G4double E10B = SFunction.RCKE(B10, Triton, AvailableExt);
    G4double V10B = SFunction.VELOCITY(B10, E10B);

    G4double Vbx = -Cx*V10B;
    G4double Vby = -Cy*V10B;
    G4double Vbz = -Cz*V10B + Vcom;
    V10B = std::sqrt(Vbx*Vbx + Vby*Vby + Vbz*Vbz);
    G4double E10BLab = SFunction.EFROMV(B10, V10B);

    // Generate a Secondary Triton
    G4DynamicParticle* theSecTriton = new G4DynamicParticle;
    G4ParticleDefinition* theSecTritonDefinition = G4Triton::Triton();
    theSecTriton->SetDefinition(theSecTritonDefinition);
    theSecTriton->SetKineticEnergy(EtLab);
    theSecTriton->SetMomentumDirection( G4ThreeVector(VtLX/VtLab, VtLY/VtLab, VtLZ/VtLab) );

    // Generate a Secondary B10
    G4DynamicParticle* theSecB10 = new G4DynamicParticle;
    G4ParticleDefinition* theSecB10Definition = G4IonTable::GetIonTable()->GetIon(5,10,0.);
    theSecB10->SetDefinition(theSecB10Definition);
    theSecB10->SetKineticEnergy(E10BLab);
    theSecB10->SetMomentumDirection( G4ThreeVector(Vbx/V10B, Vby/V10B, Vbz/V10B) );

    // Set final tracks in motion!
    totalDP.push_back( theSecTriton );
    totalDP.push_back( theSecB10 );

    if( Level <= 5 || (Level == 7 && G4UniformRand() < 0.5) ) { /* Do nothing, go to the end of this function */ }
    else
    {
      Eleftov = 0.0; 

      removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
      totalDP.pop_back();

      Decay.B10Decay( Excitation, V10B, Egamma, totalDP, 0, removeDP );
    }

    if( Egamma > 0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Egamma);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );
    }
    if( !fSwitchPSD && Eleftov > 0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Eleftov);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );
    }

    G4int totalNumberOfTrack = totalDP.size();
    for(G4int i=0; i<totalNumberOfTrack; i++) 
    {
      theResult->AddSecondary( totalDP.at(i) );
    }

    eventAction->AddCarbonNTReaction();

  }
  else if(ReactionName == "N_C12_He3_Be10")
  {
    G4double Q_value = 19.47*MeV;
    G4double Be9pn = 6.812*MeV;
    G4double Be8pn = 1.6652*MeV;
    G4double Be8gs = 0.092*MeV;

    // Convert into CM frame
    G4double Vn = 0; // Velocity of neutron
    G4double Vcom = 0; // Velocity of CM
    G4double EnCM = 0; // Energy of neutron in CM
    G4double EcCM = 0; // Energy of Carbon in CM

    Vn = SFunction.VELOCITY(Neutron, KinEng_Int);
    SFunction.CMTRAN(Neutron, C12, Vn, Vcom, EnCM, EcCM);

    G4double AvailableEng = EnCM + EcCM - Q_value;

    G4double Ehcom = SFunction.RCKE(He3, Be10, AvailableEng);
    G4double Ehe = Ehcom;
    G4double Egamma = 0;
    G4double Eleftov = 0;
    G4int Level = 0;

    G4double Try = 0;
    G4double Etry = 0;
    G4double Excitation = 0;
    G4double AvailableExt = 0;
    G4int Ch = 0;

    if( Ehcom < Ex10Be[1] ) { goto ReactionNHe3; }
    if( G4UniformRand() < 0.04 ) { goto ReactionNHe3; }

    Level = 4;

    Ehe = SFunction.Get3HeEnergy(Ehcom, KinEng_Int);
    Try = Ehe*(SFunction.GetEmass(He3) + SFunction.GetEmass(Be10))/(SFunction.GetEmass(Be10));
    Etry = SFunction.RCKE(He3, Be10, Try);
    Try = Try * Ehe/Etry;
    Excitation = AvailableEng - Try;

    if( Excitation <= Be9pn ) 
    { 
      for(G4int i=1; i<4; i++)
      {
        if( Excitation < Ex10Be[i] ) break;
        Ch++;
      }
      Excitation = Ex10Be[Ch];
      Level = Ch;

      if( Ch >= 1) Egamma = Ex10Be[1];
      if( Ch == 3 && G4UniformRand() >= 0.5 ) Egamma = Excitation;
      Eleftov = Excitation - Egamma;
    }

    AvailableExt = AvailableEng - Excitation;
    Ehe = SFunction.RCKE(He3, Be10, AvailableExt);

ReactionNHe3:
    G4double QvalueExt = Q_value + Excitation;

    G4double N3HeArray[6] = {0};
    Angle.GetN3HeArray(KinEng_Int, N3HeArray);
    G4double CosTheta = SFunction.CHOOSL(N3HeArray, 6);
    G4double SinTheta = std::sqrt(1 - CosTheta*CosTheta);
    G4double Phi = 2*CLHEP::pi * G4UniformRand();

    G4double Cx = SinTheta * cos(Phi);
    G4double Cy = SinTheta * sin(Phi);
    G4double Cz = CosTheta;

    G4double Vhe = SFunction.VELOCITY(He3, Ehe);
    G4double Vhx = Cx*Vhe;
    G4double Vhy = Cy*Vhe;
    G4double Vhz = Cz*Vhe;
    G4double VhLX = 0; G4double VhLY = 0; G4double VhLZ = 0;
    SFunction.LABTRAN(Vhx, Vhy, Vhz, Vcom, VhLX, VhLY, VhLZ);
    G4double V3HeLab = std::sqrt(VhLX*VhLX + VhLY*VhLY + VhLZ*VhLZ);
    G4double E3HeLab = SFunction.EFROMV(He3, V3HeLab);

    AvailableExt = EnCM + EcCM - QvalueExt;
    G4double EBe = SFunction.RCKE(Be10, He3, AvailableExt);
    G4double VBe = SFunction.VELOCITY(Be10, EBe);

    G4double Vbx = -Cx*VBe;
    G4double Vby = -Cy*VBe;
    G4double Vbz = -Cz*VBe;
    G4double VbLX = 0; G4double VbLY = 0; G4double VbLZ = 0;
    SFunction.LABTRAN(Vbx, Vby, Vbz, Vcom, VbLX, VbLY, VbLZ);
    G4double V10BeLab = std::sqrt(VbLX*VbLX + VbLY*VbLY + VbLZ*VbLZ);
    G4double E10BeLab = SFunction.EFROMV(Be10, V10BeLab);

    // Generate a Secondary He3
    G4DynamicParticle* theSecHe3 = new G4DynamicParticle;
    G4ParticleDefinition* theSecHe3Definition = G4He3::He3();
    theSecHe3->SetDefinition(theSecHe3Definition);
    theSecHe3->SetKineticEnergy(E3HeLab);
    theSecHe3->SetMomentumDirection( G4ThreeVector(VhLX/V3HeLab, VhLY/V3HeLab, VhLZ/V3HeLab) );

    // Generate a Secondary Be10
    G4DynamicParticle* theSecBe10 = new G4DynamicParticle;
    G4ParticleDefinition* theSecBe10Definition = G4IonTable::GetIonTable()->GetIon(4,10,0.);
    theSecBe10->SetDefinition(theSecBe10Definition);
    theSecBe10->SetKineticEnergy(E10BeLab);
    theSecBe10->SetMomentumDirection( G4ThreeVector(VbLX/V10BeLab, VbLY/V10BeLab, VbLZ/V10BeLab) );

    // Set final tracks in motion!

    totalDP.push_back( theSecHe3 );
    totalDP.push_back( theSecBe10 );

    // Here we go with 10Be -> n + 9Be
    if( Level > 3 ) 
    {
      AvailableEng = Excitation - Be9pn;
      G4double Enmax = SFunction.RCKE(Neutron, Be9, AvailableEng);
      G4double Enn = Enmax;
      G4double Ehat = KinEng_Int - Q_value;

      G4double Entry = SFunction.GetNeutronEnergy(0, Enmax, Ehat);
      Try = Entry*(SFunction.GetEmass(Neutron) + SFunction.GetEmass(Be9))/(SFunction.GetEmass(Be9));
      Etry = SFunction.RCKE(Neutron, Be9, Try);
      Try = Try * Entry/Etry;
      Excitation = AvailableEng - Try; // Excitation Energy for Be9

      G4int Npgo = 0;
      //if( Excitation <= Ex9[0] || G4UniformRand() > Select.GetProbProtDecay(Excitation) ) 
      if( Excitation <= 16.89*MeV || G4UniformRand() > Select.GetProbProtDecay(Excitation) ) // 16.89*MeV = Ex9[0] , goto 10
      {
        if( fEneut2 <= 0.0 ) 
        {
          Npgo = -1;
          if( Excitation < 16*MeV ) // if not, goto 14
          {
            Ch = 0;
            for(G4int i=1; i<6; i++)
            {
              if( Excitation < Exc9Be[i] ) break;
              Ch++;
            }
            Excitation = Exc9Be[Ch];

            if( Ch == 0 ) Npgo = 0;
            Try = AvailableEng - Excitation;
          }
          Enn = SFunction.RCKE(Neutron, Be9, Try); // This is label 14
        }
      }
      else 
      {
        Npgo = 1;
        Enn = SFunction.RCKE(Neutron, Be9, Try);
      }

      G4double Vnn = SFunction.VELOCITY(Neutron, Enn);
      G4double Xp = 0; G4double Yp = 0; G4double Zp = 0;
      SFunction.RVECT(Xp, Yp, Zp);
      G4double Vnx = Xp*Vnn;
      G4double Vny = Yp*Vnn;
      G4double Vnz = Zp*Vnn;
      G4double VnLX = 0; G4double VnLY = 0; G4double VnLZ = 0;
      SFunction.LABTRAN(Vnx, Vny, Vnz, V10BeLab, VnLX, VnLY, VnLZ);

      G4double VnLab = std::sqrt(VnLX*VnLX + VnLY*VnLY + VnLZ*VnLZ);
      G4double EnLab = SFunction.EFROMV(Neutron, VnLab);

      if( Npgo == 0 ) Try = AvailableEng;
      G4double E9Bec = Try - Enn;
      G4double V9Bec = SFunction.VELOCITY(Be9, E9Bec);
      G4double V9x = -Xp*V9Bec;
      G4double V9y = -Yp*V9Bec;
      G4double V9z = -Zp*V9Bec;
      G4double V9LX = 0; G4double V9LY = 0; G4double V9LZ = 0;
      SFunction.LABTRAN(V9x, V9y, V9z, V10BeLab, V9LX, V9LY, V9LZ);

      G4double V9Lab = std::sqrt(V9LX*V9LX + V9LY*V9LY + V9LZ*V9LZ);
      G4double E9Lab = SFunction.EFROMV(Be9, V9Lab);

      // No decays from 9Be
      // Generate a Secondary Neutron
      G4DynamicParticle* theSecNeutron = new G4DynamicParticle;
      G4ParticleDefinition* theSecNeutronDefinition = G4Neutron::Neutron();
      theSecNeutron->SetDefinition(theSecNeutronDefinition);
      theSecNeutron->SetKineticEnergy(EnLab);
      theSecNeutron->SetMomentumDirection( G4ThreeVector(VnLX/VnLab, VnLY/VnLab, VnLZ/VnLab) );

      // Generate a Secondary Be9
      G4DynamicParticle* theSecBe9 = new G4DynamicParticle;
      G4ParticleDefinition* theSecBe9Definition = G4IonTable::GetIonTable()->GetIon(4,9,0.);
      theSecBe9->SetDefinition(theSecBe9Definition);
      theSecBe9->SetKineticEnergy(E9Lab);
      theSecBe9->SetMomentumDirection( G4ThreeVector(V9LX/V9Lab, V9LY/V9Lab, V9LZ/V9Lab) );

      // Set final tracks in motion!

      removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
      totalDP.pop_back();
      totalDP.push_back( theSecNeutron );
      totalDP.push_back( theSecBe9 );

      if( Npgo == 1 )
      {
        Egamma = 0;
        Eleftov = 0;
        // Proton decay from 9Be
        //V9Lab = - V9Lab;
        removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
        totalDP.pop_back(); // Pop out Be9

        if( fEneut2 > 0.0 ) V9Lab = -V9Lab;
        else fEneut2 = EnLab;

        Decay.Be9toLi8pp(Excitation, V9Lab, Egamma, totalDP, fEneut2);

        if( fEneut2 == EnLab ) fEneut2 = -fEneut2;
      }
      else if( Npgo == -1)
      {
        Egamma = 0;
        Eleftov = 0;
        // Neutron emission from 9Be
        AvailableExt = Excitation - Be8gs - Be8pn;
        G4double Enc = SFunction.RCKE(Neutron, Be8, AvailableExt);
        G4double Vnc = SFunction.VELOCITY(Neutron, Enc);
        SFunction.RVECT(Xp, Yp, Zp);
        G4double Vnnx = Xp*Vnc;
        G4double Vnny = Yp*Vnc;
        G4double Vnnz = Zp*Vnc;
        G4double VnnLX = 0; G4double VnnLY = 0; G4double VnnLZ = 0;
        SFunction.LABTRAN(Vnnx, Vnny, Vnnz, V9Lab, VnnLX, VnnLY, VnnLZ);

        // Second neutron from 9Be
        G4double VnnLab = std::sqrt(VnnLX*VnnLX + VnnLY*VnnLY + VnnLZ*VnnLZ);
        G4double EnnLab = SFunction.EFROMV(Neutron, VnnLab);
        fEneut2 = EnnLab;

        // 8Be from 9Be
        G4double E8Bec = AvailableExt - Enc;
        G4double V8Bec = SFunction.VELOCITY(Be8, E8Bec);
        G4double V8x = -Xp*V8Bec;
        G4double V8y = -Yp*V8Bec;
        G4double V8z = -Zp*V8Bec;
        G4double V8LX = 0; G4double V8LY = 0; G4double V8LZ = 0;
        SFunction.LABTRAN(V8x, V8y, V8z, V9Lab, V8LX, V8LY, V8LZ);

        G4double V8Lab = std::sqrt(V8LX*V8LX + V8LY*V8LY + V8LZ*V8LZ);
        //G4double E8Lab = SFunction.EFROMV(Be8, V8Lab);

        AvailableEng = Be8gs;
        G4double Ea = 0.5 * AvailableEng;
        G4double Vac = SFunction.VELOCITY(Alpha, Ea);

        // Alpha1 from 8Be
        SFunction.RVECT(Xp, Yp, Zp);
        G4double Vax = Xp*Vac;
        G4double Vay = Yp*Vac;
        G4double Vaz = Zp*Vac;
        G4double VaLX = 0; G4double VaLY = 0; G4double VaLZ = 0;
        SFunction.LABTRAN(Vax, Vay, Vaz, V8Lab, VaLX, VaLY, VaLZ);

        G4double VaLab = std::sqrt(VaLX*VaLX + VaLY*VaLY + VaLZ*VaLZ);
        G4double EaLab = SFunction.EFROMV(Alpha, VaLab);

        // Alpha2 from 8Be
        G4double Va2x = -Xp*Vac;
        G4double Va2y = -Yp*Vac;
        G4double Va2z = -Zp*Vac;
        G4double Va2LX = 0; G4double Va2LY = 0; G4double Va2LZ = 0;
        SFunction.LABTRAN(Va2x, Va2y, Va2z, V8Lab, Va2LX, Va2LY, Va2LZ);

        G4double Va2Lab = std::sqrt(Va2LX*Va2LX + Va2LY*Va2LY + Va2LZ*Va2LZ);
        G4double Ea2Lab = SFunction.EFROMV(Alpha, Va2Lab);


        // Generate a Secondary Neutron2
        G4DynamicParticle* theSecNeutron2 = new G4DynamicParticle;
        G4ParticleDefinition* theSecNeutron2Definition = G4Neutron::Neutron();
        theSecNeutron2->SetDefinition(theSecNeutron2Definition);
        theSecNeutron2->SetKineticEnergy(EnnLab);
        theSecNeutron2->SetMomentumDirection( G4ThreeVector(VnnLX/VnnLab, VnnLY/VnnLab, VnnLZ/VnnLab) );

        // Generate a Secondart Alpha1
        G4DynamicParticle* theSecAlpha1 = new G4DynamicParticle;
        G4ParticleDefinition* theSecAlpha1Definition = G4Alpha::Alpha();
        theSecAlpha1->SetDefinition(theSecAlpha1Definition);
        theSecAlpha1->SetKineticEnergy(EaLab);
        theSecAlpha1->SetMomentumDirection( G4ThreeVector(VaLX/VaLab, VaLY/VaLab, VaLZ/VaLab) );

        // Generate a Secondart Alpha2
        G4DynamicParticle* theSecAlpha2 = new G4DynamicParticle;
        G4ParticleDefinition* theSecAlpha2Definition = G4Alpha::Alpha();
        theSecAlpha2->SetDefinition(theSecAlpha2Definition);
        theSecAlpha2->SetKineticEnergy(Ea2Lab);
        theSecAlpha2->SetMomentumDirection( G4ThreeVector(Va2LX/Va2Lab, Va2LY/Va2Lab, Va2LZ/Va2Lab) );

        // Set final tracks in motion!
        removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
        totalDP.pop_back(); // Pop out Be9
        totalDP.push_back( theSecNeutron2 );
        totalDP.push_back( theSecAlpha1 );
        totalDP.push_back( theSecAlpha2 );
      }
    }

    fEneut2 = std::abs( fEneut2 );

    if( Egamma > 0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Egamma);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );
    }
    if( !fSwitchPSD && Eleftov > 0 )
    {
      G4double GammaDirX=0; G4double GammaDirY=0; G4double GammaDirZ=0;
      SFunction.RVECT( GammaDirX, GammaDirY, GammaDirZ );
      G4DynamicParticle* theSecGamma = new G4DynamicParticle;
      G4ParticleDefinition* theSecGammaDefinition = G4Gamma::Gamma();
      theSecGamma->SetDefinition(theSecGammaDefinition);
      theSecGamma->SetKineticEnergy(Eleftov);
      theSecGamma->SetMomentumDirection( G4ThreeVector(GammaDirX, GammaDirY, GammaDirZ) );

      totalDP.push_back( theSecGamma );                                                                                                                                                                         
    }

    G4int totalNumberOfTrack = totalDP.size();
    for(G4int i=0; i<totalNumberOfTrack; i++) 
    {
      theResult->AddSecondary( totalDP.at(i) );
    }

    eventAction->AddCarbon3HeReaction();
  }



  for ( std::vector< G4DynamicParticle* >::iterator it = removeDP.begin() ; it != removeDP.end() ; it++ )
    delete *it;

  removeDP.clear();
  totalDP.clear();

  // clean up the primary neutron
  theResult->SetStatusChange( stopAndKill );

  fEventBef = eventAction->GetEventID();

  return theResult;
}

const std::pair<G4double, G4double> KSCINModelInelastic::GetFatalEnergyCheckLevels() const
{
  // max energy non-conservation is mass of heavy nucleus
  //      if ( getenv("G4PHP_DO_NOT_ADJUST_FINAL_STATE") ) return std::pair<G4double, G4double>(5*perCent,250*GeV);
  // This should be same to the hadron default value
  //      return std::pair<G4double, G4double>(10*perCent,10*GeV);
  return std::pair<G4double, G4double>(10*perCent,DBL_MAX);
}

void KSCINModelInelastic::BuildPhysicsTable(const G4ParticleDefinition& ) 
{
}

void KSCINModelInelastic::ModelDescription(std::ostream& outFile) const
{
  outFile << "Extension of High Precision model for inelastic reaction of proton, deuteron, triton, He3 and alpha below 150MeV\n";
}

G4double KSCINModelInelastic::GetNCElasticXS(G4double Energy)
{
  G4double CarbonEnergy[542] = {
    2.53e-08, 1e-07, 1e-05, 0.001, 0.005, 0.01, 0.015, 0.02, 0.04, 0.05,
    0.075, 0.1, 0.125, 0.225, 0.325, 0.425, 0.525, 0.625, 0.725,
    0.85, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7,
    1.8, 1.9, 2, 2.025, 2.05, 2.052, 2.054, 2.056, 2.058,
    2.06, 2.061, 2.062, 2.063, 2.064, 2.065, 2.066, 2.067, 2.068,
    2.069, 2.07, 2.071, 2.072, 2.073, 2.074, 2.075, 2.076, 2.077,
    2.078, 2.079, 2.08, 2.081, 2.082, 2.083, 2.084, 2.085, 2.086,
    2.087, 2.088, 2.089, 2.09, 2.091, 2.092, 2.093, 2.094, 2.095,
    2.096, 2.098, 2.1, 2.102, 2.104, 2.106, 2.108, 2.11, 2.114,
    2.118, 2.12, 2.14, 2.16, 2.18, 2.2, 2.24, 2.28, 2.32,
    2.36, 2.4, 2.44, 2.48, 2.52, 2.56, 2.6, 2.64, 2.66,
    2.68, 2.7, 2.72, 2.74, 2.76, 2.78, 2.79, 2.8, 2.804,
    2.806, 2.808, 2.81, 2.811, 2.812, 2.813, 2.814, 2.815, 2.816,
    2.817, 2.818, 2.819, 2.82, 2.822, 2.824, 2.826, 2.83, 2.835,
    2.84, 2.85, 2.86, 2.865, 2.87, 2.875, 2.88, 2.885, 2.89,
    2.895, 2.9, 2.905, 2.91, 2.915, 2.92, 2.928, 2.932, 2.936,
    2.94, 2.944, 2.948, 2.952, 2.956, 2.96, 2.964, 2.968, 2.972,
    2.976, 2.98, 2.984, 2.988, 2.992, 2.996, 3, 3.01, 3.02,
    3.03, 3.04, 3.06, 3.08, 3.1, 3.12, 3.14, 3.16, 3.18,
    3.2, 3.22, 3.26, 3.3, 3.32, 3.34, 3.36, 3.38, 3.4,
    3.42, 3.44, 3.46, 3.48, 3.5, 3.52, 3.54, 3.56, 3.58,
    3.6, 3.64, 3.66, 3.68, 3.7, 3.74, 3.78, 3.8, 3.84,
    3.92, 3.94, 3.98, 4, 4.02, 4.04, 4.06, 4.08, 4.1,
    4.11, 4.12, 4.13, 4.14, 4.15, 4.16, 4.17, 4.18, 4.19,
    4.2, 4.22, 4.23, 4.24, 4.25, 4.26, 4.27, 4.28, 4.29,
    4.3, 4.31, 4.33, 4.35, 4.37, 4.39, 4.4, 4.42, 4.44,
    4.46, 4.48, 4.5, 4.54, 4.56, 4.6, 4.64, 4.68, 4.7,
    4.74, 4.8, 4.82, 4.85, 4.9, 4.9194, 4.93, 4.9345, 4.9355,
    4.9367, 4.9385, 4.9395, 4.9432, 4.9481, 4.9546, 4.9584, 4.9698, 4.98,
    5, 5.03, 5.1, 5.12, 5.18, 5.2, 5.23, 5.28, 5.3,
    5.33, 5.335, 5.34, 5.36, 5.362, 5.371, 5.378, 5.39, 5.4,
    5.41, 5.42, 5.44, 5.46, 5.5, 5.55, 5.553, 5.6, 5.65,
    5.7, 5.8, 5.9, 6, 6.05, 6.125, 6.16, 6.18, 6.2,
    6.21, 6.22, 6.23, 6.24, 6.25, 6.285, 6.295, 6.303, 6.31,
    6.32, 6.33, 6.34, 6.35, 6.36, 6.37, 6.39, 6.4, 6.41,
    6.42, 6.43, 6.44, 6.45, 6.47, 6.49, 6.51, 6.54, 6.56,
    6.57, 6.58, 6.59, 6.6, 6.62, 6.64, 6.6575, 6.665, 6.68,
    6.7, 6.75, 6.81, 6.92, 7, 7.1, 7.14, 7.18, 7.2,
    7.22, 7.225, 7.25, 7.27, 7.34, 7.35, 7.37, 7.4, 7.42,
    7.47, 7.5417, 7.5937, 7.62, 7.65, 7.6674, 7.68, 7.7, 7.725,
    7.745, 7.75, 7.77, 7.7887, 7.81, 7.8191, 7.86, 7.8884, 7.8971,
    7.93, 8, 8.044, 8.08, 8.1, 8.105, 8.12, 8.138, 8.166,
    8.2, 8.21, 8.24, 8.28, 8.296, 8.32, 8.33, 8.4, 8.426,
    8.45, 8.5, 8.52, 8.6, 8.6641, 8.7, 8.7681, 8.8, 8.85,
    8.9198, 8.94, 8.98, 9, 9.005, 9.02, 9.03, 9.045, 9.08,
    9.149, 9.1625, 9.18, 9.2189, 9.25, 9.2535, 9.3, 9.36, 9.45,
    9.5, 9.522, 9.56, 9.59, 9.63, 9.64, 9.68, 9.692, 9.7,
    9.7259, 9.74, 9.75, 9.8, 9.8299, 9.9, 9.9209, 10, 10.05,
    10.17, 10.25, 10.3, 10.372, 10.4, 10.5, 10.55, 10.62, 10.69,
    10.83, 10.94, 11, 11.053, 11.1, 11.17, 11.25, 11.4, 11.5,
    11.7, 11.8, 11.9, 11.917, 12, 12.05, 12.1, 12.224, 12.25,
    12.3, 12.4, 12.5, 12.599, 12.7, 12.99, 13, 13.1, 13.12,
    13.25, 13.3, 13.54, 13.587, 13.7, 13.822, 13.83, 13.965, 14,
    14.182, 14.25, 14.419, 14.5, 14.566, 14.694, 14.75, 14.767, 14.812,
    14.837, 14.863, 14.888, 14.927, 14.962, 15, 15.045, 15.093, 15.25,
    15.477, 15.731, 15.97, 16, 16.068, 16.256, 16.44, 16.695, 16.82,
    16.974, 17.138, 17.3, 17.467, 17.687, 17.9, 18.087, 18.273, 18.632,
    18.833, 19.03, 19.185, 19.346, 19.511, 19.66, 20, 20.8, 22,
    24, 26, 28.6, 29, 29.25, 29.59, 30, 35, 40,
    45, 50, 55, 60, 65, 70, 80, 90, 110, 150
  };
  G4double CarbonXS[542] = {
    4.7392, 4.7392, 4.7391, 4.7346, 4.7161, 4.6991, 4.6821, 4.6653, 4.5989, 4.5662,
    4.4862, 4.4084, 4.3326, 4.0491, 3.7937, 3.5626, 3.3527, 3.1615, 2.9868,
    2.7888, 2.5774, 2.4503, 2.3331, 2.2249, 2.125, 2.0328, 1.9479, 1.8698,
    1.7981, 1.7321, 1.6704, 1.6591, 1.6849, 1.6951, 1.7089, 1.7278, 1.7542,
    1.7918, 1.8165, 1.8467, 1.8836, 1.9294, 1.9868, 2.0595, 2.1525, 2.2736,
    2.4328, 2.6449, 2.9297, 3.3122, 3.8176, 4.4511, 5.1565, 5.7664, 6.0435,
    5.8719, 5.3728, 4.7654, 4.1989, 3.7282, 3.3559, 3.0658, 2.8399, 2.6626,
    2.5218, 2.4085, 2.3166, 2.2407, 2.1776, 2.1245, 2.0794, 2.0407, 2.0073,
    1.9783, 1.9303, 1.8926, 1.8624, 1.8376, 1.817, 1.7996, 1.7848, 1.7609,
    1.7424, 1.7347, 1.6863, 1.6611, 1.6445, 1.632, 1.6136, 1.6004, 1.5911,
    1.5853, 1.5829, 1.5843, 1.5899, 1.6008, 1.6165, 1.639, 1.6709, 1.6905,
    1.7132, 1.7396, 1.7702, 1.8059, 1.8478, 1.8979, 1.927, 1.9607, 1.9786,
    1.9903, 2.007, 2.0389, 2.0718, 2.14, 2.328, 3.1605, 5.0709, 2.7762,
    2.2895, 2.1589, 2.109, 2.0863, 2.0697, 2.0673, 2.0702, 2.0825, 2.1029,
    2.1265, 2.1795, 2.2425, 2.2774, 2.3149, 2.3555, 2.3994, 2.447, 2.4987,
    2.5548, 2.6157, 2.6818, 2.7532, 2.8296, 2.9103, 3.0432, 3.1067, 3.1633,
    3.207, 3.2297, 3.2212, 3.1707, 3.0686, 2.9106, 2.7013, 2.4557, 2.196,
    1.9458, 1.7235, 1.5395, 1.3962, 1.2908, 1.2176, 1.1704, 1.1295, 1.1503,
    1.1976, 1.2547, 1.3725, 1.4825, 1.5826, 1.6744, 1.76, 1.8404, 1.9171,
    1.9904, 2.0609, 2.1936, 2.3132, 2.3678, 2.4183, 2.4644, 2.5058, 2.542,
    2.5729, 2.5984, 2.6182, 2.6324, 2.641, 2.6442, 2.6422, 2.6353, 2.6238,
    2.6081, 2.5654, 2.5393, 2.5105, 2.4795, 2.412, 2.3394, 2.3019, 2.2257,
    2.0736, 2.0367, 1.9657, 1.9319, 1.9004, 1.8711, 1.8456, 1.8255, 1.8126,
    1.8098, 1.8103, 1.8145, 1.8233, 1.8372, 1.8572, 1.8839, 1.9175, 1.9579,
    2.0043, 2.1066, 2.1559, 2.1988, 2.2319, 2.2528, 2.2609, 2.2568, 2.2422,
    2.2195, 2.1909, 2.124, 2.0534, 1.9854, 1.9226, 1.8933, 1.839, 1.7899,
    1.7454, 1.7049, 1.6677, 1.6015, 1.5717, 1.5175, 1.4688, 1.4245, 1.4036,
    1.3639, 1.3078, 1.2877, 1.26, 1.223, 1.2387, 1.3107, 1.3415, 1.7193,
    1.9671, 1.9407, 1.7372, 1.4172, 1.2776, 1.2301, 1.2072, 1.1818, 1.172,
    1.1583, 1.1448, 1.1201, 1.1125, 1.0746, 1.058, 1.035, 0.99397, 0.97397,
    0.96297, 0.97447, 1.036, 1.5038, 1.5516, 1.7101, 1.5508, 1.3542, 1.2424,
    1.1506, 1.1088, 1.0483, 1.0158, 0.99097, 0.98096, 0.98012, 0.971, 0.94796,
    0.92596, 0.90196, 0.89546, 0.88695, 0.88595, 0.89595, 0.91222, 0.94508, 1.0129,
    1.043, 1.083, 1.1529, 1.243, 1.423, 2.1414, 2.2325, 2.1251, 1.834,
    1.5599, 1.3796, 1.249, 1.1593, 1.0766, 1.0023, 0.91364, 0.8635, 0.828,
    0.812, 0.82164, 0.828, 0.839, 0.8535, 0.83905, 0.7746, 0.63544, 0.5551,
    0.5216, 0.50227, 0.49794, 0.5236, 0.60744, 0.68294, 0.71994, 0.71294, 0.67155,
    0.6448, 0.6387, 0.627, 0.5963, 0.5696, 0.56836, 0.5822, 0.618, 0.64442,
    0.6829, 0.6913, 0.7734, 0.8646, 1.3667, 1.4166, 1.4483, 1.4353, 1.4247,
    1.4085, 1.4056, 1.392, 1.3775, 1.3966, 1.4427, 1.4692, 1.5413, 1.7184,
    1.9003, 1.917, 1.7906, 1.6925, 1.5909, 1.5687, 1.4917, 1.4642, 1.4517,
    1.4123, 1.3597, 1.2955, 1.27765, 1.2459, 1.2464, 1.223, 1.169, 1.09276,
    0.99394, 0.95854, 0.88064, 0.82764, 0.81564, 0.79411, 0.78703, 0.77581, 0.7821,
    0.77684, 0.77778, 0.7679, 0.75438, 0.74355, 0.7327, 0.72074, 0.70652, 0.68353,
    0.65027, 0.63938, 0.63623, 0.64866, 0.64878, 0.68113, 0.68937, 0.67623, 0.66755,
    0.70213, 0.71266, 0.72048, 0.69418, 0.69261, 0.69549, 0.75252, 0.7096, 0.67788,
    0.6738, 0.66661, 0.6542, 0.66894, 0.63361, 0.63353, 0.68819, 0.69409, 0.69591,
    0.66616, 0.64781, 0.64182, 0.64082, 0.63852, 0.62361, 0.61916, 0.62124, 0.61361,
    0.56131, 0.55811, 0.57448, 0.61246, 0.62573, 0.67312, 0.68875, 0.75263, 0.78372,
    0.82552, 0.88923, 0.85707, 0.88929, 0.91773, 0.85653, 0.86087, 0.893, 0.89375,
    0.85125, 0.86114, 0.90718, 0.91882, 0.9785, 1.0188, 1.01411, 0.91976, 0.89953,
    0.87388, 0.8526, 0.84632, 0.85985, 0.87126, 0.91038, 0.9069, 0.873, 0.86616,
    0.8512, 0.8448, 0.86513, 0.84551, 0.79844, 0.80251, 0.80274, 0.80207, 0.79686,
    0.78104, 0.78273, 0.78597, 0.7946, 0.80265, 0.83275, 0.8548, 0.85801, 0.88437,
    0.91573, 0.92163, 0.90352, 0.87374, 0.88093, 0.89, 0.89651, 0.90612, 0.9129,
    0.934, 0.94242, 0.9473, 0.9483, 0.9514, 0.9448, 0.93634, 0.92169, 0.9023,
    0.8771, 0.8562, 0.8483, 0.8527, 0.8711, 0.8894, 0.9005, 0.9073, 0.9144,
    0.921, 0.9339, 0.952, 0.9823, 1.0076, 1.0103, 1.0055, 0.9475, 0.93,
    0.9205, 0.913, 0.885, 0.91, 0.938, 0.964, 0.884, 0.83, 0.78,
    0.73, 0.65, 0.605, 0.545, 0.5, 0.46, 0.389, 0.325, 0.214,
    0.214
  };

  G4double xsection = 0.;

  KSCINFunction SFunction;
  if(Energy < CarbonEnergy[9]) xsection = SFunction.EXTERP(CarbonEnergy, CarbonXS, Energy, 542, 4);
  else xsection = SFunction.EXTERP(CarbonEnergy, CarbonXS, Energy, 542, 1);

  return xsection;
}

G4double KSCINModelInelastic::GetNGAMMAXS(G4double Energy)
{
  G4double NGAMMAEnergy[122] = { 4.812, 4.850, 4.900, 4.920, 4.930, 4.940, 4.9500, 4.9800,
    5.0000, 5.0300, 5.1000, 5.1200, 5.1500, 5.1800, 5.2000, 5.2300,
    5.2800, 5.3600, 5.3700, 5.3800, 5.4300, 5.5000, 5.5500, 5.6000,
    5.6500, 5.9000, 6.0500, 6.2000, 6.2500, 6.3200, 6.3400, 6.3500,
    6.3600, 6.3900, 6.4100, 6.4300, 6.4500, 6.5400, 6.5600, 6.6200,
    6.6400, 6.6700, 6.7500, 6.8100, 6.9200, 7.1400, 7.1800, 7.2200,
    7.2500, 7.3600, 7.4200, 7.4700, 7.5417, 7.5937, 7.6674, 7.7887,
    7.8191, 7.8884, 7.9361, 8.0000, 8.0140, 8.0440, 8.1000, 8.1380,
    8.1660, 8.2000, 8.2400, 8.3200, 8.4260, 8.5000, 8.7500, 8.8330,
    9.0000, 9.0450, 9.1490, 9.2500, 9.5000, 9.6920, 9.7500, 10.000,
    10.250, 10.500, 10.690, 10.750, 10.830, 11.000, 11.250, 11.500,
    11.750, 11.909, 12.000, 12.224, 12.599, 13.000, 13.250, 13.500,
    13.748, 14.000, 14.500, 14.750, 14.807, 14.863, 14.909, 14.954,
    16.443, 18.6,   19.5,   20.000, 20.8,   22.0,   24.0,   26.0,
    30.0,   35.0,   40.0,   45.0,   50.0,   60.0,   65.0,   70.000,
    80.0,   110.0 };
  G4double NGAMMAXS[122] = { 0.0, 0.008, 0.022, 0.028, 0.032, 0.035, 0.037, 0.047,
    0.048,  0.047,  0.038,  0.036,  0.040,  0.045,  0.052,  0.066,
    0.092,  0.148,  0.150,  0.149,  0.133,  0.124,  0.124,  0.124,
    0.1370, 0.1970, 0.2360, 0.2520, 0.2770, 0.340,  0.3510, 0.3490,
    0.340,  0.2880, 0.2650, 0.2550, 0.2520, 0.2720, 0.2640, 0.200,
    0.1870, 0.1750, 0.1620, 0.1560, 0.1560, 0.1670, 0.1750, 0.1920,
    0.2120, 0.310,  0.3510, 0.3480, 0.32156,0.30943,0.31376,0.3857,
    0.38917,0.35883,0.3597, 0.3770, 0.400,  0.450,  0.490,  0.460,
    0.430,  0.400,  0.390,  0.3450, 0.2660, 0.2450, 0.260,  0.2650,
    0.280,  0.310,  0.3140, 0.290,  0.280,  0.3220, 0.350,  0.3250,
    0.3150, 0.310,  0.330,  0.3450, 0.3650, 0.360,  0.3350, 0.270,
    0.260,  0.250,  0.2390, 0.2270, 0.2140, 0.210,  0.2050, 0.2030,
    0.1950 ,0.190,  0.170,  0.1650, 0.190,  0.2150, 0.1983, 0.1817,
    0.1630, 0.126,  0.1192, 0.1305, 0.102,  0.093,  0.079,  0.07,
    0.0577, 0.0475, 0.0397, 0.0331, 0.0275, 0.0195, 0.0166, 0.015,
    0.0126, 0.01 };

  KSCINFunction SFunction;
  G4double xs = SFunction.EXTERP(NGAMMAEnergy, NGAMMAXS, Energy, 122, 1);

  return xs;
}

G4double KSCINModelInelastic::GetN2NXS(G4double Energy)
{
  G4double N2NEnergy[21] = {  20.3,   22.0,  22.8,  23.9,  25.0,  26.0,  26.7,  28.0,
    30.0,  32.0,   36.3,  37.5,  40.0,  42.0,  45.0,  50.0,  56.0,
    60.0,  75.0,   90.0, 110.0 };
  G4double N2NXS[21] = { 0.0,  0.002, 0.003,0.0063,0.0114,0.0139,0.0163,0.0207,
    0.0235,0.0256,  0.028, 0.029,0.0313,0.0323, 0.033,0.0333,0.0325,
    0.0316,0.0283,  0.022, 0.0145 };

  KSCINFunction SFunction;
  G4double xs = SFunction.EXTERP(N2NEnergy, N2NXS, Energy, 21, 1);

  return xs;
}

G4double KSCINModelInelastic::GetN3HEXS(G4double Energy)
{
  G4double N3HEEnergy[22] = { 22.0, 24.0, 26.0, 28.0, 30.0, 32.0, 33.5, 39.7, 42.5, 45.0,
    47.0, 49.0, 51.0, 53.0,  55.0,  57.5,  60.7, 65.0, 70.0, 76.0,
    90.0, 110.0 };
  // Next array -- cross sections in mb, not barns.
  G4double N3HEXS[22] = { 0.0, 0.5, 1.2,  2.4,  3.3,  4.6,  5.8,  10.9, 12.7, 14.0,
    14.8, 15.5, 15.9, 16.15, 16.25, 16.25, 16.0, 15.3, 14.0, 11.7,
    6.0, 2.5 };

  KSCINFunction SFunction;
  G4double xs = 1e-3*SFunction.EXTERP(N3HEEnergy, N3HEXS, Energy, 22, 1);

  return xs;
}

G4double KSCINModelInelastic::GetNALPHAXS(G4double Energy)
{
  G4double NALPHAEnergy[45] = { 6.186, 6.340, 7.180, 7.280, 7.340, 7.400, 7.5287, 7.6977,
    7.8971, 8.0054, 8.1008, 8.2958, 8.4995, 8.6641, 8.7681, 8.9198,
    9.1625, 9.2189, 9.2535, 9.3099, 9.7259, 9.8212, 9.9209, 10.372,
    11.004, 11.4,   12.5,   13.5,   14.5,   15.0,   17.0,   19.0,
    22.0,   23.0,   24.0,   27.0,   30.0,   32.5,   40.0,   50.,
    55.0,   60.0,   70.0,   90.0,  110.0 };
  G4double NALPHAXS[45] = { 0.0, 1.0E-05, 0.001,0.006,0.011, 0.018,0.04391,0.09476,
    0.1589, 0.171,  0.1589, 0.0965, 0.05952,0.05952,0.07338,0.135,
    0.248,  0.293,  0.299,  0.286,  0.186,  0.178,  0.189,  0.1306,
    0.08263,0.0785, 0.074,  0.0716, 0.066,  0.062,  0.0392, 0.026,
    0.0175, 0.0155, 0.0142, 0.0112, 0.0095, 0.0084, 0.00605,0.004,
    0.0034, 0.0029, 0.00215,0.0019, 0.0017 };

  KSCINFunction SFunction;
  G4double xs = 0;
  if(Energy < NALPHAEnergy[2]) xs = SFunction.EXTERP(NALPHAEnergy, NALPHAXS, Energy, 45, 2);
  xs = SFunction.EXTERP(NALPHAEnergy, NALPHAXS, Energy, 45, 1);

  return xs;
}

G4double KSCINModelInelastic::GetNDXS(G4double Energy)
{
  G4double NDEnergy[25] = { 15.25, 15.48, 15.97, 16.44, 16.97, 17.9,  18.46, 18.75,
    19.0,  19.51, 20.0,  21.0,  23.0,  26.5,  33.5,
    42.7,  53.0,  61.0,  70.0,  90.0,
    110.0, 120.0, 130.0, 140.0, 150.0 };
  G4double NDXS[25] = { 0.0, 0.002, 0.02,  0.03,  0.04,  0.06,   0.07, 0.071,
    0.068, 0.06,  0.053, 0.0505,0.049, 0.0485, 0.047,
    0.0449,0.042, 0.0395,0.0356,0.025,
    0.010501, 0.0085761, 0.0075167, 0.0062766, 0.0054025 };

  KSCINFunction SFunction;
  G4double xs = SFunction.EXTERP(NDEnergy, NDXS, Energy, 25, 1);

  return xs;
}

G4double KSCINModelInelastic::GetN3AXS(G4double Energy)
{
  G4double N3AEnergy[31] = {  8.4,  8.7,   9.0,   9.5,   10.0,  10.5,  11.0,  12.0,
    13.0,  13.5,  14.0,  14.5,  15.0,  16.0,  17.0,  18.0,  20.0,
    23.0,  25.0,  27.0,  29.0,  31.0,  35.0,  40.0,  45.0,  50.0,
    55.0,  60.0,  70.0,  90.0, 110.0 };
  G4double N3AXS[31] = { 0.0,  0.006, 0.013, 0.035, 0.05,  0.061, 0.09,  0.15,
    0.205, 0.235, 0.265, 0.292, 0.306, 0.314, 0.308, 0.292, 0.258,
    0.21,  0.179, 0.152, 0.134, 0.117, 0.094, 0.073, 0.06,  0.048,
    0.04,  0.034, 0.0267,0.019, 0.012 };

  KSCINFunction SFunction;

  G4double xs = 0;
  if(Energy < N3AEnergy[3]) xs = SFunction.EXTERP(N3AEnergy, N3AXS, Energy, 31, 2);
  xs = SFunction.EXTERP(N3AEnergy, N3AXS, Energy, 31, 1);

  return xs;
}

G4double KSCINModelInelastic::GetNPXS(G4double Energy)
{
  G4double NPEnergy[27] = { 13.665, 14.0,   14.5,   15.0, 15.477, 15.966, 16.443,
    16.974,17.467,17.901,18.46,  19.034, 19.522, 20.0, 21.0,
    22.0,  23.0,  25.0,  27.0,   28.4,   30.0,  34.8,  40.0,
    45.0,  55.0,  74.0, 110.0 };
  G4double NPXS[27] = { 0.0, 0.00014, 0.0004, 0.001,  0.004, 0.008, 0.011,
    0.013, 0.016, 0.019, 0.019,  0.018,  0.015, 0.013, 0.0088,
    0.0088,0.01,  0.0121,0.0133, 0.0135, 0.0133,0.012, 0.0108,
    0.0098,0.0085,0.0068,0.005 };

  KSCINFunction SFunction;
  G4double xs = SFunction.EXTERP(NPEnergy, NPXS, Energy, 27, 3);

  return xs;
}

G4double KSCINModelInelastic::GetNPNXS(G4double Energy)
{
  G4double NPNEnergy[28] = { 17.35, 18.0,  18.7,  19.3,  20.0,  21.0,  22.0, 23.0,
    24.5,  26.0,  28.0,  30.0,  33.0,  36.0,  40.0,  42.0, 45.0,
    47.0,  50.0,  53.0,  58.0,  65.0,  70.0,  80.0,  85.0, 90.0,
    100.0, 110.0 };
  G4double NPNXS[28] = { 0.0, 0.005, 0.009, 0.012, 0.016, 0.02,  0.0235,0.0275,
    0.0355, 0.04, 0.0465,0.05,  0.0545,0.0575,0.06,  0.0615,0.0625,
    0.0627,0.0625,0.062, 0.062, 0.0635,0.065, 0.074, 0.083, 0.095,
    0.117, 0.141 };

  KSCINFunction SFunction;
  G4double xs = SFunction.EXTERP(NPNEnergy, NPNXS, Energy, 28, 1);

  //if( Energy >= 18 ) return 999;
  return xs;
}

G4double KSCINModelInelastic::GetNTXS(G4double Energy)
{
  G4double NTEnergy[12] = { 21.5,22.5,25.0,27.4,30.0, 39.7, 45., 50., 54., 60.7, 90.0, 110.0 };
  // Next array -- cross sections in mb, not barns.
  G4double NTXS[12] = { 0.0, 1.0, 3.8, 7.1,10.5, 23.3, 28.5,30.7,31.3,30.5, 22.0, 13.0 };

  KSCINFunction SFunction;
  G4double xs = 1e-3*SFunction.EXTERP(NTEnergy, NTXS, Energy, 12, 1);

  return xs;
}
