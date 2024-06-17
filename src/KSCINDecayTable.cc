#include "KSCINDecayTable.hh"
#include "Randomize.hh"

KSCINDecayTable::KSCINDecayTable()
{
}

KSCINDecayTable::~KSCINDecayTable()
{
}

void KSCINDecayTable::Li6todpa(G4double Excitation, G4double V6Li, std::vector<G4DynamicParticle*> &totalDP)
{
  G4double He4pd = 1.474*MeV;
  G4double AvailableEng = Excitation - He4pd;

  G4double Ed = SFunction.RCKE(Deuteron, Alpha, AvailableEng);
  G4double Vd = SFunction.VELOCITY(Deuteron, Ed);

  G4double Xd = 0; G4double Yd = 0; G4double Zd = 0;
  SFunction.RVECT(Xd, Yd, Zd);

  G4double Vdx = Xd*Vd;
  G4double Vdy = Yd*Vd;
  G4double Vdz = Zd*Vd;
  G4double VdLX = 0; G4double VdLY = 0; G4double VdLZ = 0;
  SFunction.LABTRAN(Vdx, Vdy, Vdz, V6Li, VdLX, VdLY, VdLZ);

  G4double VdLab = std::sqrt(VdLX*VdLX + VdLY*VdLY + VdLZ*VdLZ);
  G4double EdLab = SFunction.EFROMV(Deuteron, VdLab);

  G4double Eac = AvailableEng - Ed;
  G4double Vac = SFunction.VELOCITY(Alpha, Eac);

  G4double Vax = -Xd*Vac;
  G4double Vay = -Yd*Vac;
  G4double Vaz = -Zd*Vac;
  G4double VaLX = 0; G4double VaLY = 0; G4double VaLZ = 0;
  SFunction.LABTRAN(Vax, Vay, Vaz, V6Li, VaLX, VaLY, VaLZ);

  G4double VaLab = std::sqrt(VaLX*VaLX + VaLY*VaLY + VaLZ*VaLZ);
  G4double EaLab = SFunction.EFROMV(Alpha, VaLab);

  G4DynamicParticle* theSecDeuteron = new G4DynamicParticle;
  G4ParticleDefinition* theSecDeuteronDefinition = G4Deuteron::Deuteron();
  theSecDeuteron->SetDefinition(theSecDeuteronDefinition);
  theSecDeuteron->SetKineticEnergy(EdLab);
  theSecDeuteron->SetMomentumDirection( G4ThreeVector(VdLX/VdLab, VdLY/VdLab, VdLZ/VdLab) );

  G4DynamicParticle* theSecAlpha = new G4DynamicParticle;
  G4ParticleDefinition* theSecAlphaDefinition = G4Alpha::Alpha();
  theSecAlpha->SetDefinition(theSecAlphaDefinition);
  theSecAlpha->SetKineticEnergy(EaLab);
  theSecAlpha->SetMomentumDirection( G4ThreeVector(VaLX/VaLab, VaLY/VaLab, VaLZ/VaLab) );

  totalDP.push_back( theSecDeuteron );
  totalDP.push_back( theSecAlpha );
}

void KSCINDecayTable::Li7totpa(G4double Excitation, G4double V7Li, std::vector<G4DynamicParticle*> &totalDP)
{
  G4double He4pt = 2.467*MeV;
  G4double AvailableEng = Excitation - He4pt;

  G4double Et = SFunction.RCKE(Triton, Alpha, AvailableEng);
  G4double Vt = SFunction.VELOCITY(Triton, Et);

  G4double Xt = 0; G4double Yt = 0; G4double Zt = 0;
  SFunction.RVECT(Xt, Yt, Zt);

  G4double Vtx = Xt*Vt;
  G4double Vty = Yt*Vt;
  G4double Vtz = Zt*Vt;
  G4double VtLX = 0; G4double VtLY = 0; G4double VtLZ = 0;
  SFunction.LABTRAN(Vtx, Vty, Vtz, V7Li, VtLX, VtLY, VtLZ);

  G4double VtLab = std::sqrt(VtLX*VtLX + VtLY*VtLY + VtLZ*VtLZ);
  G4double EtLab = SFunction.EFROMV(Triton, VtLab);

  G4double Eac = AvailableEng - Et;
  G4double Vac = SFunction.VELOCITY(Alpha, Eac);

  G4double Vax = -Xt*Vac;
  G4double Vay = -Yt*Vac;
  G4double Vaz = -Zt*Vac;
  G4double VaLX = 0; G4double VaLY = 0; G4double VaLZ = 0;
  SFunction.LABTRAN(Vax, Vay, Vaz, V7Li, VaLX, VaLY, VaLZ);

  G4double VaLab = std::sqrt(VaLX*VaLX + VaLY*VaLY + VaLZ*VaLZ);
  G4double EaLab = SFunction.EFROMV(Alpha, VaLab);

  G4DynamicParticle* theSecTriton = new G4DynamicParticle;
  G4ParticleDefinition* theSecTritonDefinition = G4Triton::Triton();
  theSecTriton->SetDefinition(theSecTritonDefinition);
  theSecTriton->SetKineticEnergy(EtLab);
  theSecTriton->SetMomentumDirection( G4ThreeVector(VtLX/VtLab, VtLY/VtLab, VtLZ/VtLab) );

  G4DynamicParticle* theSecAlpha = new G4DynamicParticle;
  G4ParticleDefinition* theSecAlphaDefinition = G4Alpha::Alpha();
  theSecAlpha->SetDefinition(theSecAlphaDefinition);
  theSecAlpha->SetKineticEnergy(EaLab);
  theSecAlpha->SetMomentumDirection( G4ThreeVector(VaLX/VaLab, VaLY/VaLab, VaLZ/VaLab) );

  totalDP.push_back( theSecTriton );
  totalDP.push_back( theSecAlpha );
}

void KSCINDecayTable::Li8Decay(G4double Excitation, G4double V8Li, G4double &Eg, std::vector<G4DynamicParticle*> &totalDP, G4double &Eneut2 )
{
  // Initialize Energy of gamma = 0;
  Eg = 0;

  G4double Li7pn = 2.033*MeV; 
  G4double Li6pn = 7.251*MeV;                      
  static G4double ExLi7[6] = { 0.0*MeV, 0.478*MeV, 4.63*MeV, 6.68*MeV, 7.456*MeV, 9.7*MeV };
  static G4double ExLi6[6] = { 0.0*MeV, 2.185*MeV, 3.563*MeV, 4.31*MeV, 5.37*MeV, 5.65*MeV };

  G4double AvailableEng = Excitation;
  G4double AvailableExt = AvailableEng - Li7pn;
  if( AvailableExt <= 0 ) return;

  G4double Enmax = SFunction.RCKE(Neutron, Li7, AvailableExt);
  G4double Ehat = Enmax + 5;
  G4double Eloww = 0;

  G4double Tryy = Enmax - Li6pn;
  if( Eneut2 > 0.0 && Tryy > 0 ) Eloww = Tryy;
  G4double Enn = SFunction.GetNeutronEnergy(Eloww, Enmax, Ehat);
  G4double Try = Enn*(SFunction.GetEmass(Neutron) + SFunction.GetEmass(Li7))/(SFunction.GetEmass(Li7));
  G4double Entry = SFunction.RCKE(Neutron, Li7, Try);
  Try = Try * Enn/Entry;
  G4double Excitn = AvailableExt - Try;

  G4int Level = 6;
  if( Excitn <= 11*MeV ) 
  {
    G4int K = 0;
    for(G4int i=1; i<6; i++)
    {
      if( Excitn < ExLi7[i] ) break;
      K++;
    }
    Excitn = ExLi7[K];
    Level = K;
  }

  AvailableExt = AvailableExt - Excitn;
  Enn = SFunction.RCKE(Neutron, Li7, AvailableExt);
  G4double Vnn = SFunction.VELOCITY(Neutron, Enn);
  G4double Xp = 0; G4double Yp = 0; G4double Zp = 0;
  SFunction.RVECT(Xp, Yp, Zp);
  G4double Vnx = Xp*Vnn;
  G4double Vny = Yp*Vnn;
  G4double Vnz = Zp*Vnn;
  G4double VnLX = 0; G4double VnLY = 0; G4double VnLZ = 0;
  SFunction.LABTRAN(Vnx, Vny, Vnz, V8Li, VnLX, VnLY, VnLZ);
  G4double VnLab = std::sqrt(VnLX*VnLX + VnLY*VnLY + VnLZ*VnLZ);
  G4double EnLab = SFunction.EFROMV(Neutron, VnLab);

  G4double E7Li = AvailableExt - Enn;
  G4double V7Li = SFunction.VELOCITY(Li7, E7Li);
  G4double V7x = -Xp*V7Li;
  G4double V7y = -Yp*V7Li;
  G4double V7z = -Zp*V7Li;
  G4double V7LX = 0; G4double V7LY = 0; G4double V7LZ = 0;
  SFunction.LABTRAN(V7x, V7y, V7z, V8Li, V7LX, V7LY, V7LZ);
  G4double V7Lab = std::sqrt(V7LX*V7LX + V7LY*V7LY + V7LZ*V7LZ);
  G4double E7Lab = SFunction.EFROMV(Li7, V7Lab);

  G4DynamicParticle* theSecNeutron = new G4DynamicParticle;
  G4ParticleDefinition* theSecNeutronDefinition = G4Neutron::Neutron();
  theSecNeutron->SetDefinition(theSecNeutronDefinition);
  theSecNeutron->SetKineticEnergy(EnLab);
  theSecNeutron->SetMomentumDirection( G4ThreeVector(VnLX/VnLab, VnLY/VnLab, VnLZ/VnLab) );

  totalDP.push_back( theSecNeutron );

  if( Level < 2 )
  {
    /* End up to 7Li */
    G4DynamicParticle* theSecLi7 = new G4DynamicParticle;
    G4ParticleDefinition* theSecLi7Definition = G4IonTable::GetIonTable()->GetIon(3,7,0.);
    theSecLi7->SetDefinition(theSecLi7Definition);
    theSecLi7->SetKineticEnergy(E7Lab);
    theSecLi7->SetMomentumDirection( G4ThreeVector(V7LX/V7Lab, V7LY/V7Lab, V7LZ/V7Lab) );

    totalDP.push_back( theSecLi7 );
    Eg = Excitn;

    return;
  }
  else
  {
    if( Level < 4 )
    {
      /* Li7 -> a + t reaction */
      Li7totpa(Excitn, V7Lab, totalDP);
    }
    else
    {
      //-------------------------------------
      //Li7 -> n + 6Li and 6Li decay if possible
      //-------------------------------------
      AvailableEng = Excitn - Li6pn;

      Enmax = SFunction.RCKE(Neutron, Li6, AvailableEng);
      Ehat = Enmax + 5;
      Eloww = 0;
      Enn = SFunction.GetNeutronEnergy(Eloww, Enmax, Ehat);
      Try = Enn*(SFunction.GetEmass(Neutron) + SFunction.GetEmass(Li6))/(SFunction.GetEmass(Li6));
      Entry = SFunction.RCKE(Neutron, Li6, Try);
      Try = Try * Enn/Entry;
      G4double Excitn2 = AvailableEng - Try;

      G4int Level2 = 7;
      if( Excitn2 <= 20*MeV )
      {
        G4int K = 0;
        for(G4int i=1; i<6; i++)
        {
          if( Excitn2 < ExLi6[i] ) break;
          K++;
        }
        Excitn2 = ExLi6[K];
        Level2 = K;
      }

      AvailableExt = AvailableEng - Excitn2;

      // Second neutron emission
      G4double En2c = SFunction.RCKE(Neutron, Li6, AvailableExt);
      G4double Vn2c = SFunction.VELOCITY(Neutron, En2c);
      SFunction.RVECT(Xp, Yp, Zp);
      G4double Vn2x = Xp*Vn2c;
      G4double Vn2y = Yp*Vn2c;
      G4double Vn2z = Zp*Vn2c;
      G4double Vn2LX = 0; G4double Vn2LY = 0; G4double Vn2LZ = 0;
      SFunction.LABTRAN(Vn2x, Vn2y, Vn2z, V7Lab, Vn2LX, Vn2LY, Vn2LZ);
      G4double Vn2Lab = std::sqrt(Vn2LX*Vn2LX + Vn2LY*Vn2LY + Vn2LZ*Vn2LZ);
      G4double En2Lab = SFunction.EFROMV(Neutron, Vn2Lab);
      Eneut2 = -En2Lab;

      // Li6
      G4double E6Li = AvailableExt - En2c;
      G4double V6Li = SFunction.VELOCITY(Li6, E6Li);
      G4double V6x = -Xp*V6Li;
      G4double V6y = -Yp*V6Li;
      G4double V6z = -Zp*V6Li;
      G4double V6LX = 0; G4double V6LY = 0; G4double V6LZ = 0;
      SFunction.LABTRAN(V6x, V6y, V6z, V7Lab, V6LX, V6LY, V6LZ);
      G4double V6Lab = std::sqrt(V6LX*V6LX + V6LY*V6LY + V6LZ*V6LZ);
      G4double E6Lab = SFunction.EFROMV(Li6, V6Lab);

      if( Level2 == 1 || Level2 >= 3 )
      {
        G4DynamicParticle* theSecNeutron2 = new G4DynamicParticle;
        G4ParticleDefinition* theSecNeutron2Definition = G4Neutron::Neutron();
        theSecNeutron2->SetDefinition(theSecNeutron2Definition);
        theSecNeutron2->SetKineticEnergy(En2Lab);
        theSecNeutron2->SetMomentumDirection( G4ThreeVector(Vn2LX/Vn2Lab, Vn2LY/Vn2Lab, Vn2LZ/Vn2Lab) );

        totalDP.push_back( theSecNeutron2 );
        /* Li6 -> a + d reaction */
        Li6todpa(Excitn2, V6Lab, totalDP);
      }
      else
      {
        /* End up to Li6 */
        G4DynamicParticle* theSecNeutron2 = new G4DynamicParticle;
        G4ParticleDefinition* theSecNeutron2Definition = G4Neutron::Neutron();
        theSecNeutron2->SetDefinition(theSecNeutron2Definition);
        theSecNeutron2->SetKineticEnergy(En2Lab);
        theSecNeutron2->SetMomentumDirection( G4ThreeVector(Vn2LX/Vn2Lab, Vn2LY/Vn2Lab, Vn2LZ/Vn2Lab) );

        G4DynamicParticle* theSecLi6 = new G4DynamicParticle;
        G4ParticleDefinition* theSecLi6Definition = G4IonTable::GetIonTable()->GetIon(3,6,0.);
        theSecLi6->SetDefinition(theSecLi6Definition);
        theSecLi6->SetKineticEnergy(E6Lab);
        theSecLi6->SetMomentumDirection( G4ThreeVector(V6LX/V6Lab, V6LY/V6Lab, V6LZ/V6Lab) );

        totalDP.push_back( theSecNeutron2 );
        totalDP.push_back( theSecLi6 );
      }
    }
  }


}

void KSCINDecayTable::Be9toLi8pp(G4double Excitation, G4double V9Be, G4double &Eg, std::vector<G4DynamicParticle*> &totalDP, G4double &Eneut2 )
{
  G4double Li8pp = 16.888*MeV;
  G4double Li7pn = 2.033*MeV;

  G4double AvailableEng = Excitation - Li8pp;
  G4double Excitp = 0; G4int Ix = 0;

  Excitp = Select.Get8LiExFrom9Be(Excitation);
  Ix = 1;
  if( V9Be <= 0.0 ) 
  {
    V9Be = -V9Be;
    Excitp = 0;
    if( G4UniformRand() < 0.3 ) Excitp = 0.9808;

    Eg = Excitp;
    Ix = 0;
  }
  else if( Excitp <= Li7pn ) 
  {
    Eg = Excitp;
    Ix = 0;
  }

  G4double AvailableExt = AvailableEng - Excitp;

  G4double Epp = SFunction.RCKE(Proton, Li8, AvailableExt);
  G4double Vpp = SFunction.VELOCITY(Proton, Epp);
  G4double Xp = 0; G4double Yp = 0; G4double Zp = 0;
  SFunction.RVECT(Xp, Yp, Zp);
  G4double Vpx = Xp*Vpp;
  G4double Vpy = Yp*Vpp;
  G4double Vpz = Zp*Vpp;
  G4double VpLX = 0; G4double VpLY = 0; G4double VpLZ = 0;
  SFunction.LABTRAN(Vpx, Vpy, Vpz, V9Be, VpLX, VpLY, VpLZ);
  G4double VpLab = std::sqrt(VpLX*VpLX + VpLY*VpLY + VpLZ*VpLZ);
  G4double EpLab = SFunction.EFROMV(Proton, VpLab);

  G4double E8Li = AvailableExt - Epp;
  G4double V8Li = SFunction.VELOCITY(Li8, E8Li);
  G4double V8x = -Xp*V8Li;
  G4double V8y = -Yp*V8Li;
  G4double V8z = -Zp*V8Li;
  G4double V8LX = 0; G4double V8LY = 0; G4double V8LZ = 0;
  SFunction.LABTRAN(V8x, V8y, V8z, V9Be, V8LX, V8LY, V8LZ);
  G4double V8Lab = std::sqrt(V8LX*V8LX + V8LY*V8LY + V8LZ*V8LZ);
  G4double E8Lab = SFunction.EFROMV(Li8, V8Lab);


  G4DynamicParticle* theSecProton = new G4DynamicParticle;
  G4ParticleDefinition* theSecProtonDefinition = G4Proton::Proton();
  theSecProton->SetDefinition(theSecProtonDefinition);
  theSecProton->SetKineticEnergy(EpLab);
  theSecProton->SetMomentumDirection( G4ThreeVector(VpLX/VpLab, VpLY/VpLab, VpLZ/VpLab) );

  if( Ix == 1 )
  {
    /* ELi8DK with Excitp as Excitation */
    // To check wether this gamma comes from
    G4double Egamma = 0.0;
    totalDP.push_back(theSecProton);
    Li8Decay(Excitp, V8Lab, Egamma, totalDP, Eneut2);
    Eg = Egamma;
  }
  else
  {
    G4DynamicParticle* theSecLi8 = new G4DynamicParticle;
    G4ParticleDefinition* theSecLi8Definition = G4IonTable::GetIonTable()->GetIon(3,8,0.);
    theSecLi8->SetDefinition(theSecLi8Definition);
    theSecLi8->SetKineticEnergy(E8Lab);
    theSecLi8->SetMomentumDirection( G4ThreeVector(V8LX/V8Lab, V8LY/V8Lab, V8LZ/V8Lab) );

    // End. No more decay from Li8
    totalDP.push_back(theSecProton);
    totalDP.push_back(theSecLi8);
  }

}

void KSCINDecayTable::Be9toLi7pd(G4double Excitation, G4double V9Be, std::vector<G4DynamicParticle*> &totalDP)
{
  G4double Dp7Li = 16.6965*MeV;

  G4double AvailableEng = Excitation - Dp7Li;

  // Deuteron Informations
  G4double Ed = SFunction.RCKE(Deuteron, Li7, AvailableEng);
  G4double Xd = 0; G4double Yd = 0; G4double Zd = 0;
  SFunction.RVECT(Xd, Yd, Zd);
  G4double Vdc = SFunction.VELOCITY(Deuteron, Ed);
  G4double Vdx = Xd*Vdc;
  G4double Vdy = Yd*Vdc;
  G4double Vdz = Zd*Vdc;

  G4double VdLX = 0; G4double VdLY = 0; G4double VdLZ = 0;
  SFunction.LABTRAN(Vdx, Vdy, Vdz, V9Be, VdLX, VdLY, VdLZ);

  G4double VdLab = std::sqrt(VdLX*VdLX + VdLY*VdLY + VdLZ*VdLZ);
  G4double EdLab = SFunction.EFROMV(Deuteron, VdLab);

  // Li7 Informations
  G4double E7Li = AvailableEng - Ed;
  G4double V7c = SFunction.VELOCITY(Li7, E7Li);

  G4double V7x = -Xd*V7c;
  G4double V7y = -Yd*V7c;
  G4double V7z = -Zd*V7c;

  G4double V7LX = 0; G4double V7LY = 0; G4double V7LZ = 0;
  SFunction.LABTRAN(V7x, V7y, V7z, V9Be, V7LX, V7LY, V7LZ);

  G4double V7Lab = std::sqrt(V7LX*V7LX + V7LY*V7LY + V7LZ*V7LZ);
  G4double E7Lab = SFunction.EFROMV(Li7, V7Lab);

  G4DynamicParticle* theSecDeuteron = new G4DynamicParticle;
  G4ParticleDefinition* theSecDeuteronDefinition = G4Deuteron::Deuteron();
  theSecDeuteron->SetDefinition(theSecDeuteronDefinition);
  theSecDeuteron->SetKineticEnergy(EdLab);
  theSecDeuteron->SetMomentumDirection( G4ThreeVector(VdLX/VdLab, VdLY/VdLab, VdLZ/VdLab) );

  G4DynamicParticle* theSecLi7 = new G4DynamicParticle;
  G4ParticleDefinition* theSecLi7Definition = G4IonTable::GetIonTable()->GetIon(3,7,0.);
  theSecLi7->SetDefinition(theSecLi7Definition);
  theSecLi7->SetKineticEnergy(E7Lab);
  theSecLi7->SetMomentumDirection( G4ThreeVector(V7LX/V7Lab, V7LY/V7Lab, V7LZ/V7Lab) );

  totalDP.push_back( theSecDeuteron );
  totalDP.push_back( theSecLi7 );
}

void KSCINDecayTable::B10Decay(G4double Excitation, G4double V10B, G4double &Eg, std::vector<G4DynamicParticle*> &totalDP, G4int IsNeutronEmitted, std::vector<G4DynamicParticle*> &removeDP)
{
  // Initialize Egamma = 0
  Eg = 0.0;

  static G4double ExLi6[6] = { 0.0*MeV, 2.185*MeV, 3.563*MeV, 4.31*MeV, 5.37*MeV, 5.65*MeV };
  static G4double Ex9Be[6] = { 0.0*MeV, 2.9*MeV, 4.7*MeV, 6.8*MeV, 11.5*MeV, 14.0*MeV };

  //G4double Qnt = 18.93*MeV;
  G4double Be8pd = 6.026*MeV; G4double Be9pp = 6.585*MeV; G4double Be8aa = 0.092*MeV; G4double Be8pn = 1.6652*MeV;
  /*G4double He4pd = 1.474*MeV;*/ G4double Li6pa = 4.46*MeV;

  G4double AvailableEng = Excitation;
  G4double AvailableExt = 0;
  G4int Ch = 0;

  if( AvailableEng <= Be8pd )
  {
    // Label 10
Li6paDecay:
    AvailableExt = AvailableEng - Li6pa;
    G4double Eax = SFunction.RCKE(Alpha, Li6, AvailableExt);
    Eg = 0.0;
    G4double Excita = 0;
    Ch = 0;

    if( G4UniformRand() > 0.03 )
    {
      G4double Eatry = SFunction.GetAlphaEnergy2(Eax);
      G4double Try = Eatry*(SFunction.GetEmass(Alpha) + SFunction.GetEmass(Li6))/(SFunction.GetEmass(Li6));
      G4double Etry = SFunction.RCKE(Alpha, Li6, Try);
      Try = Try * Eatry/Etry;
      Excita = AvailableExt - Try;

      Ch = 6;
      if( Excita <= 20 )
      {
        Ch = 0;
        for(G4int i=1; i<6; i++)
        {
          if( Excita < ExLi6[i] ) break;
          Ch++;
        }
        Excita = ExLi6[Ch];
        if( Ch == 2 ) Eg = Excita;
      }
    }

    // Label 18
    AvailableExt = AvailableExt - Excita;

    // Alpha Informations
    G4double Eaa = SFunction.RCKE(Alpha, Li6, AvailableExt);
    G4double Vaa = SFunction.VELOCITY(Alpha, Eaa);

    G4double Xa = 0; G4double Ya = 0; G4double Za = 0;
    SFunction.RVECT(Xa, Ya, Za);
    G4double Vax = Xa*Vaa;
    G4double Vay = Ya*Vaa;
    G4double Vaz = Za*Vaa;
    G4double VaLX = 0; G4double VaLY = 0; G4double VaLZ = 0;
    SFunction.LABTRAN(Vax, Vay, Vaz, V10B, VaLX, VaLY, VaLZ);

    G4double VaLab = std::sqrt(VaLX*VaLX + VaLY*VaLY + VaLZ*VaLZ);
    G4double EaLab = SFunction.EFROMV(Alpha, VaLab);


    // Li6 Informations
    G4double E6Lic = SFunction.RCKE(Li6, Alpha, AvailableExt);
    G4double V6Lic = SFunction.VELOCITY(Li6, E6Lic);

    G4double V6x = -Xa*V6Lic;
    G4double V6y = -Ya*V6Lic;
    G4double V6z = -Za*V6Lic;

    G4double V6LX = 0; G4double V6LY = 0; G4double V6LZ = 0;
    SFunction.LABTRAN(V6x, V6y, V6z, V10B, V6LX, V6LY, V6LZ);

    G4double V6Lab = std::sqrt(V6LX*V6LX + V6LY*V6LY + V6LZ*V6LZ);
    G4double E6Lab = SFunction.EFROMV(Li6, V6Lab);

    // Generate a Secondary Alpha
    G4DynamicParticle* theSecAlpha = new G4DynamicParticle;
    G4ParticleDefinition* theSecAlphaDefinition = G4Alpha::Alpha();
    theSecAlpha->SetDefinition(theSecAlphaDefinition);
    theSecAlpha->SetKineticEnergy(EaLab);
    theSecAlpha->SetMomentumDirection( G4ThreeVector(VaLX/VaLab, VaLY/VaLab, VaLZ/VaLab) );

    // Generate a Secondary Li6
    G4DynamicParticle* theSecLi6 = new G4DynamicParticle;
    G4ParticleDefinition* theSecLi6Definition = G4IonTable::GetIonTable()->GetIon(3,6,0.);
    theSecLi6->SetDefinition(theSecLi6Definition);
    theSecLi6->SetKineticEnergy(E6Lab);
    theSecLi6->SetMomentumDirection( G4ThreeVector(V6LX/V6Lab, V6LY/V6Lab, V6LZ/V6Lab) );

    // Set final tracks in motion!

    totalDP.push_back( theSecAlpha );
    totalDP.push_back( theSecLi6 );

    // Reaction Remove
       /*
       if( Ch == 1 || Ch >= 3 )
       {
       removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
       totalDP.pop_back();
       Li6todpa( Excita, V6Lab, totalDP );
       }
       */
    return;
  }
  else if( AvailableEng <= Be9pp )
  {
    // Label 5
Be8pdDecay:
    if( G4UniformRand() >= 0.5 ) { goto Li6paDecay; }
    else
    {

      // 10B -> d + 8Be
      AvailableExt = AvailableEng - Be8pd;

      // Deuteron Informations
      G4double Ed = SFunction.RCKE(Deuteron, Be8, AvailableExt);
      G4double Vd = SFunction.VELOCITY(Deuteron, Ed);

      G4double Xd = 0; G4double Yd = 0; G4double Zd = 0;
      SFunction.RVECT(Xd, Yd, Zd);
      G4double Vdx = Xd*Vd;
      G4double Vdy = Yd*Vd;
      G4double Vdz = Zd*Vd;

      G4double VdLX = 0; G4double VdLY = 0; G4double VdLZ = 0;
      SFunction.LABTRAN(Vdx, Vdy, Vdz, V10B, VdLX, VdLY, VdLZ);

      G4double VdLab = std::sqrt(VdLX*VdLX + VdLY*VdLY + VdLZ*VdLZ);
      G4double EdLab = SFunction.EFROMV(Deuteron, VdLab);


      // Be8 Informations
      G4double E8Bec = AvailableExt - Ed;
      G4double V8Bec = SFunction.VELOCITY(Be8, E8Bec);

      G4double V8x = -Xd*V8Bec;
      G4double V8y = -Yd*V8Bec;
      G4double V8z = -Zd*V8Bec;
      G4double V8LX = 0; G4double V8LY = 0; G4double V8LZ = 0;
      SFunction.LABTRAN(V8x, V8y, V8z, V10B, V8LX, V8LY, V8LZ);

      G4double V8Lab = std::sqrt(V8LX*V8LX + V8LY*V8LY + V8LZ*V8LZ);

      // Label 16
      // 8Be -> 2a
      // Alpha1
      G4double Ea = 0.5 * Be8aa;
      G4double Va = SFunction.VELOCITY(Alpha, Ea);

      G4double Xc = 0; G4double Yc = 0; G4double Zc = 0;
      SFunction.RVECT(Xc, Yc, Zc);
      G4double Vax = Xc*Va;
      G4double Vay = Yc*Va;
      G4double Vaz = Zc*Va;
      G4double VaLX = 0; G4double VaLY = 0; G4double VaLZ = 0;
      SFunction.LABTRAN(Vax, Vay, Vaz, V8Lab, VaLX, VaLY, VaLZ);

      G4double VaLab = std::sqrt(VaLX*VaLX + VaLY*VaLY + VaLZ*VaLZ);
      G4double EaLab = SFunction.EFROMV(Alpha, VaLab);

      // Alpha2
      G4double Va2x = -Vax;
      G4double Va2y = -Vay;
      G4double Va2z = -Vaz;
      G4double Va2LX = 0; G4double Va2LY = 0; G4double Va2LZ = 0;
      SFunction.LABTRAN(Va2x, Va2y, Va2z, V8Lab, Va2LX, Va2LY, Va2LZ);

      G4double Va2Lab = std::sqrt(Va2LX*Va2LX + Va2LY*Va2LY + Va2LZ*Va2LZ);
      G4double Ea2Lab = SFunction.EFROMV(Alpha, Va2Lab);

      // Generate a Secondary Deuteron
      G4DynamicParticle* theSecDeuteron = new G4DynamicParticle;
      G4ParticleDefinition* theSecDeuteronDefinition = G4Deuteron::Deuteron();
      theSecDeuteron->SetDefinition(theSecDeuteronDefinition);
      theSecDeuteron->SetKineticEnergy(EdLab);
      theSecDeuteron->SetMomentumDirection( G4ThreeVector(VdLX/VdLab, VdLY/VdLab, VdLZ/VdLab) );

      // Generate a Secondary Alpha1
      G4DynamicParticle* theSecAlpha1 = new G4DynamicParticle;
      G4ParticleDefinition* theSecAlpha1Definition = G4Alpha::Alpha();
      theSecAlpha1->SetDefinition(theSecAlpha1Definition);
      theSecAlpha1->SetKineticEnergy(EaLab);
      theSecAlpha1->SetMomentumDirection( G4ThreeVector(VaLX/VaLab, VaLY/VaLab, VaLZ/VaLab) );
      // Generate a Secondary Alpha2
      G4DynamicParticle* theSecAlpha2 = new G4DynamicParticle;
      G4ParticleDefinition* theSecAlpha2Definition = G4Alpha::Alpha();
      theSecAlpha2->SetDefinition(theSecAlpha2Definition);
      theSecAlpha2->SetKineticEnergy(Ea2Lab);
      theSecAlpha2->SetMomentumDirection( G4ThreeVector(Va2LX/Va2Lab, Va2LY/Va2Lab, Va2LZ/Va2Lab) );

      totalDP.push_back( theSecDeuteron );
      totalDP.push_back( theSecAlpha1 );
      totalDP.push_back( theSecAlpha2 );
    }
    return;
  }

  if( AvailableEng > Be9pp )
  {
    if( G4UniformRand() >= 0.5 ) goto Be8pdDecay;
    // 10B -> p + 9Be
    AvailableExt = AvailableEng - Be9pp;
    G4double Try = AvailableExt;
    G4double Ep = SFunction.RCKE(Proton, Be9, Try);

    G4int Npgo = -1;
    G4double Excit = 0;

    if( G4UniformRand() > 0.04 && !IsNeutronEmitted )
    {
      // IsNeutronEmitted == 1 is equivalent with Eneut > 0
      // IsNeutronEmitted == 0 is equivalent with Eneut == 0
      G4double Ehat = Ep + 5.0*MeV;
      G4double Eprot = SFunction.GetProtonEnergy(Ep,Ehat);

      Try = Eprot*(SFunction.GetEmass(Proton) + SFunction.GetEmass(Be9))/(SFunction.GetEmass(Be9));
      G4double Eptry = SFunction.RCKE(Proton, Be9, Try);
      Try = Try * Eprot/Eptry;
      Excit = AvailableExt - Try;

      if( Excit < 17.4 || G4UniformRand() > 0.09 ) 
      {
        // Label 2
        Npgo = 0;
        if( Excit < 16 )
        {
          Ch = 0;
          for(G4int i=1; i<6; i++)
          {
            if( Excit < Ex9Be[i] ) break;
            Ch++;
          }
          Excit = Ex9Be[Ch];
          if( Ch == 0 ) Npgo = -1;
          Try = AvailableExt - Excit;
        }
      }
      else Npgo = 1;
      // else -> Npgo = 1, goto 9
      // Label 9
      Ep = SFunction.RCKE(Proton, Be9, Try);
    }

    // Get Proton Information
    // Label 4
    G4double Vp = SFunction.VELOCITY(Proton, Ep);
    G4double Xp = 0; G4double Yp = 0; G4double Zp = 0;
    SFunction.RVECT(Xp, Yp, Zp);

    G4double Vpx = Xp*Vp;
    G4double Vpy = Yp*Vp;
    G4double Vpz = Zp*Vp;
    G4double VpLX = 0; G4double VpLY = 0; G4double VpLZ = 0;
    SFunction.LABTRAN(Vpx, Vpy, Vpz, V10B, VpLX, VpLY, VpLZ);

    G4double VpLab = std::sqrt(VpLX*VpLX + VpLY*VpLY + VpLZ*VpLZ);
    G4double EpLab = SFunction.EFROMV(Proton, VpLab);

    // Get 9Be Information
    G4double E9Bec = Try - Ep;
    G4double V9Bec = SFunction.VELOCITY(Be9, E9Bec);

    G4double V9x = -Xp*V9Bec;
    G4double V9y = -Yp*V9Bec;
    G4double V9z = -Zp*V9Bec;
    G4double V9LX = 0; G4double V9LY = 0; G4double V9LZ = 0;
    SFunction.LABTRAN(V9x, V9y, V9z, V10B, V9LX, V9LY, V9LZ);

    G4double V9Lab = std::sqrt(V9LX*V9LX + V9LY*V9LY + V9LZ*V9LZ);
    G4double E9Lab = SFunction.EFROMV(Be9, V9Lab);

    // Generate a Secondary Proton
    G4DynamicParticle* theSecProton = new G4DynamicParticle;
    G4ParticleDefinition* theSecProtonDefinition = G4Proton::Proton();
    theSecProton->SetDefinition(theSecProtonDefinition);
    theSecProton->SetKineticEnergy(EpLab);
    theSecProton->SetMomentumDirection( G4ThreeVector(VpLX/VpLab, VpLY/VpLab, VpLZ/VpLab) );

    // Generate a Secondary Be9
    G4DynamicParticle* theSecBe9 = new G4DynamicParticle;
    G4ParticleDefinition* theSecBe9Definition = G4IonTable::GetIonTable()->GetIon(4,9,0.);
    theSecBe9->SetDefinition(theSecBe9Definition);
    theSecBe9->SetKineticEnergy(E9Lab);
    theSecBe9->SetMomentumDirection( G4ThreeVector(V9LX/V9Lab, V9LY/V9Lab, V9LZ/V9Lab) );

    totalDP.push_back( theSecProton );
    totalDP.push_back( theSecBe9 );

    if( Npgo == -1 ) { /* End to 9Be */ return; }
    if( Npgo == 1 ) 
    {
      /* DPLI7 */ 
      removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
      totalDP.pop_back();
      Be9toLi7pd( Excit, V9Lab, totalDP );
    }
    if( Npgo == 0 ) 
    {
      // If program counter here, pop out the Be9 and create a neutron and two alphas.
      removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
      totalDP.pop_back();

      //-----------------------
      // 9Be -> n + 8Be
      //-----------------------

      // Neutron Informations
      G4double AvailableX = Excit - Be8aa - Be8pn;
      G4double Enc = SFunction.RCKE(Neutron, Be8, AvailableX);
      G4double Vnc = SFunction.VELOCITY(Neutron, Enc);

      SFunction.RVECT(Xp, Yp, Zp);
      G4double Vnx = Xp*Vnc;
      G4double Vny = Yp*Vnc;
      G4double Vnz = Zp*Vnc;

      G4double VnLX = 0; G4double VnLY = 0; G4double VnLZ = 0;
      SFunction.LABTRAN(Vnx, Vny, Vnz, V9Lab, VnLX, VnLY, VnLZ);

      G4double VnLab = std::sqrt(VnLX*VnLX + VnLY*VnLY + VnLZ*VnLZ);
      G4double EnLab = SFunction.EFROMV(Neutron, VnLab);

      // Be8 Informations
      G4double E8Bec = AvailableX - Enc;
      G4double V8Bec = SFunction.VELOCITY(Be8, E8Bec);

      G4double V8x = -Xp*V8Bec;
      G4double V8y = -Yp*V8Bec;
      G4double V8z = -Zp*V8Bec;
      G4double V8LX = 0; G4double V8LY = 0; G4double V8LZ = 0;
      SFunction.LABTRAN(V8x, V8y, V8z, V9Lab, V8LX, V8LY, V8LZ);

      G4double V8Lab = std::sqrt(V8LX*V8LX + V8LY*V8LY + V8LZ*V8LZ);

      // Label 16
      // 8Be -> 2a
      // Alpha1
      G4double Ea = 0.5 * Be8aa;
      G4double Va = SFunction.VELOCITY(Alpha, Ea);

      G4double Xc = 0; G4double Yc = 0; G4double Zc = 0;
      SFunction.RVECT(Xc, Yc, Zc);
      G4double Vax = Xc*Va;
      G4double Vay = Yc*Va;
      G4double Vaz = Zc*Va;
      G4double VaLX = 0; G4double VaLY = 0; G4double VaLZ = 0;
      SFunction.LABTRAN(Vax, Vay, Vaz, V8Lab, VaLX, VaLY, VaLZ);

      G4double VaLab = std::sqrt(VaLX*VaLX + VaLY*VaLY + VaLZ*VaLZ);
      G4double EaLab = SFunction.EFROMV(Alpha, VaLab);

      // Alpha2
      G4double Va2x = -Vax;
      G4double Va2y = -Vay;
      G4double Va2z = -Vaz;
      G4double Va2LX = 0; G4double Va2LY = 0; G4double Va2LZ = 0;
      SFunction.LABTRAN(Va2x, Va2y, Va2z, V8Lab, Va2LX, Va2LY, Va2LZ);

      G4double Va2Lab = std::sqrt(Va2LX*Va2LX + Va2LY*Va2LY + Va2LZ*Va2LZ);
      G4double Ea2Lab = SFunction.EFROMV(Alpha, Va2Lab);

      // Generate a Secondary Neutron
      G4DynamicParticle* theSecNeutron = new G4DynamicParticle;
      G4ParticleDefinition* theSecNeutronDefinition = G4Neutron::Neutron();
      theSecNeutron->SetDefinition(theSecNeutronDefinition);
      theSecNeutron->SetKineticEnergy(EnLab);
      theSecNeutron->SetMomentumDirection( G4ThreeVector(VnLX/VnLab, VnLY/VnLab, VnLZ/VnLab) );

      // Generate a Secondary Alpha1
      G4DynamicParticle* theSecAlpha1 = new G4DynamicParticle;
      G4ParticleDefinition* theSecAlpha1Definition = G4Alpha::Alpha();
      theSecAlpha1->SetDefinition(theSecAlpha1Definition);
      theSecAlpha1->SetKineticEnergy(EaLab);
      theSecAlpha1->SetMomentumDirection( G4ThreeVector(VaLX/VaLab, VaLY/VaLab, VaLZ/VaLab) );
      // Generate a Secondary Alpha2
      G4DynamicParticle* theSecAlpha2 = new G4DynamicParticle;
      G4ParticleDefinition* theSecAlpha2Definition = G4Alpha::Alpha();
      theSecAlpha2->SetDefinition(theSecAlpha2Definition);
      theSecAlpha2->SetKineticEnergy(Ea2Lab);
      theSecAlpha2->SetMomentumDirection( G4ThreeVector(Va2LX/Va2Lab, Va2LY/Va2Lab, Va2LZ/Va2Lab) );

      // Set final tracks in motion!

      totalDP.push_back( theSecNeutron );
      totalDP.push_back( theSecAlpha1 );
      totalDP.push_back( theSecAlpha2 );
    }
    return;
  }

}

void KSCINDecayTable::B11to7Lipa(G4double Excitation, G4double V11BLab, G4double &Eg, G4bool /*FromND*/, std::vector<G4DynamicParticle*> &totalDP, std::vector<G4DynamicParticle*> &removeDP, G4double &Eneut2)
{
  G4double Li7pa = 8.665*MeV;
  G4double Li6pn = 7.251*MeV;
  static G4double Ex7Li[6] = { 0.0*MeV, 0.478*MeV, 4.63*MeV, 6.68*MeV, 7.456*MeV, 9.7*MeV };
  static G4double Ex6Li[6] = { 0.0*MeV, 2.185*MeV, 3.563*MeV, 4.31*MeV, 5.37*MeV, 5.65*MeV }; 

  G4double DecayAvail = Excitation - Li7pa; // This is Ta for AP7LI in KSCIN
  G4double Eax = SFunction.RCKE(Alpha, Li7, DecayAvail);
  G4double Eamin = 0.0;
  G4int Ndx = 0;

  // If this function was called from NPN reaction,
  // Make Ndx = 1 ; and set minimum alpha Energy

  if( Eneut2 <= 0. ) Eamin = DecayAvail - Li6pn;
  else Ndx = 1;

  G4double Eatry = SFunction.GetAlphaEnergy2(Eax);
  while( Eatry < Eamin )
  {
    Eatry = SFunction.GetAlphaEnergy2(Eax);
  }

  G4double Try = Eatry*( SFunction.GetEmass(Alpha) + SFunction.GetEmass(Li7) )/(SFunction.GetEmass(Li7));
  G4double Etry = SFunction.RCKE( Alpha, Li7, Try );
  Try = Try*Eatry/Etry;
  G4double Excit = DecayAvail - Try;

  G4int Level = 6;
  if( Excit <= 11.0*MeV )
  {
    G4int K=0;
    for(G4int i=1; i<6; i++)
    {
      if( Excit < Ex7Li[i] ) break;
      K++;
    }
    Excit = Ex7Li[K];
    Level = K;
  }

  G4double TotalAvailEx = DecayAvail - Excit;
  G4double Eaa = SFunction.RCKE(Alpha, Li7, TotalAvailEx);
  G4double Xp = 0; G4double Yp = 0; G4double Zp = 0; SFunction.RVECT(Xp, Yp, Zp);

  G4double Vaa = SFunction.VELOCITY(Alpha, Eaa);
  G4double Vax = Xp*Vaa;
  G4double Vay = Yp*Vaa;
  G4double Vaz = Zp*Vaa;
  G4double VaLX = 0; G4double VaLY = 0; G4double VaLZ = 0; 
  SFunction.LABTRAN(Vax, Vay, Vaz, V11BLab, VaLX, VaLY, VaLZ);
  G4double VaLab = std::sqrt(VaLX*VaLX + VaLY*VaLY + VaLZ*VaLZ);
  G4double EaLab = SFunction.EFROMV(Alpha, VaLab);

  G4double E7Lic = TotalAvailEx - Eaa;

  G4double V7Lic = SFunction.VELOCITY(Li7, E7Lic);
  G4double V7x = -Xp*V7Lic;
  G4double V7y = -Yp*V7Lic;
  G4double V7z = -Zp*V7Lic;
  G4double V7LX = 0; G4double V7LY = 0; G4double V7LZ = 0; 
  SFunction.LABTRAN(V7x, V7y, V7z, V11BLab, V7LX, V7LY, V7LZ);
  G4double V7LiLab = std::sqrt(V7LX*V7LX + V7LY*V7LY + V7LZ*V7LZ);
  G4double E7LiLab = SFunction.EFROMV(Li7, V7LiLab);

  // Generate a Secondary Alpha
  G4DynamicParticle* theSecAlpha = new G4DynamicParticle;
  G4ParticleDefinition* theSecAlphaDefinition = G4Alpha::Alpha();
  theSecAlpha->SetDefinition(theSecAlphaDefinition);
  theSecAlpha->SetKineticEnergy(EaLab);
  theSecAlpha->SetMomentumDirection( G4ThreeVector(VaLX/VaLab, VaLY/VaLab, VaLZ/VaLab) );

  // Generate a Secondary Li7
  G4DynamicParticle* theSecLi7 = new G4DynamicParticle;
  G4ParticleDefinition* theSecLi7Definition = G4IonTable::GetIonTable()->GetIon(3,7,0.);
  theSecLi7->SetDefinition(theSecLi7Definition);
  theSecLi7->SetKineticEnergy(E7LiLab);
  theSecLi7->SetMomentumDirection( G4ThreeVector(V7LX/V7LiLab, V7LY/V7LiLab, V7LZ/V7LiLab) );

  // Set final tracks in motion!

  totalDP.push_back( theSecAlpha );
  totalDP.push_back( theSecLi7 );

  if( Level >= 2 )
  {
    if( Level >= 4 )
    {
      // Label 20
      // Li7 -> Li6 + n
      removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
      totalDP.pop_back();

      G4double AvailableEng = Excit - Li6pn;
      G4double Enmax = SFunction.RCKE(Neutron, Li6, AvailableEng);
      G4double Ehat = Enmax + 5.0;
      G4double Eloww = 0;

      G4double Enn = SFunction.GetNeutronEnergy(Eloww, Enmax, Ehat);
      Try = Enn*(SFunction.GetEmass(Neutron) + SFunction.GetEmass(Li6))/(SFunction.GetEmass(Li6));
      G4double Entry = SFunction.RCKE(Neutron, Li6, Try);
      Try = Try * Enn/Entry;
      G4double Excitn2 = AvailableEng - Try;

      G4int LevelN = 6; // Level variable for choosing E6Li
      if( Excitn2 <= 20 )
      {
        G4int K = 0;
        for(G4int i=1; i<6; i++)
        {
          if( Excitn2 < Ex6Li[i] ) break;
          K++;
        }
        Excitn2 = Ex6Li[K];
        LevelN = K;

        if( K == 2 ) Eg = Excitn2;
      }

      G4double AvailableExt = AvailableEng - Excitn2;

      G4double En2CM = SFunction.RCKE(Neutron, Li6, AvailableExt);
      G4double Vn2CM = SFunction.VELOCITY(Neutron, En2CM);

      SFunction.RVECT(Xp, Yp, Zp);

      G4double Vn2x = Xp*Vn2CM;
      G4double Vn2y = Yp*Vn2CM;
      G4double Vn2z = Zp*Vn2CM;
      G4double Vn2LX = 0; G4double Vn2LY = 0; G4double Vn2LZ = 0;
      SFunction.LABTRAN(Vn2x, Vn2y, Vn2z, V7LiLab, Vn2LX, Vn2LY, Vn2LZ);
      G4double Vn2Lab = std::sqrt(Vn2LX*Vn2LX + Vn2LY*Vn2LY + Vn2LZ*Vn2LZ);
      G4double En2Lab = SFunction.EFROMV(Neutron, Vn2Lab);

      if( Ndx == 1 ) Eneut2 = -En2Lab;

      G4double E6Lix = AvailableExt - En2CM;
      G4double V6Lic = SFunction.VELOCITY(Li6, E6Lix);

      G4double V6x = -Xp*V6Lic;
      G4double V6y = -Yp*V6Lic;
      G4double V6z = -Zp*V6Lic;
      G4double V6LiLX = 0; G4double V6LiLY = 0; G4double V6LiLZ = 0;
      SFunction.LABTRAN(V6x, V6y, V6z, V7LiLab, V6LiLX, V6LiLY, V6LiLZ);
      G4double V6LiLab = std::sqrt(V6LiLX*V6LiLX + V6LiLY*V6LiLY + V6LiLZ*V6LiLZ);
      G4double E6LiLab = SFunction.EFROMV(Li6, V6LiLab);

      // Generate a Secondary Neutron
      G4DynamicParticle* theSecNeutron = new G4DynamicParticle;
      G4ParticleDefinition* theSecNeutronDefinition = G4Neutron::Neutron();
      theSecNeutron->SetDefinition(theSecNeutronDefinition);
      theSecNeutron->SetKineticEnergy(En2Lab);
      theSecNeutron->SetMomentumDirection( G4ThreeVector(Vn2LX/Vn2Lab, Vn2LY/Vn2Lab, Vn2LZ/Vn2Lab) );

      // Generate a Secondary Li6
      G4DynamicParticle* theSecLi6 = new G4DynamicParticle;
      G4ParticleDefinition* theSecLi6Definition = G4IonTable::GetIonTable()->GetIon(3,6,0.);
      theSecLi6->SetDefinition(theSecLi6Definition);
      theSecLi6->SetKineticEnergy(E6LiLab);
      theSecLi6->SetMomentumDirection( G4ThreeVector(V6LiLX/V6LiLab, V6LiLY/V6LiLab, V6LiLZ/V6LiLab) );

      totalDP.push_back( theSecNeutron );
      totalDP.push_back( theSecLi6 );


      if( LevelN == 1 || LevelN > 3 )
      {
        removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
        totalDP.pop_back();
        Li6todpa(Excitn2, V6LiLab, totalDP);
      }

    }
    else
    {
      // Li7 -> Alpha + Triton
      removeDP.push_back( totalDP.at( totalDP.size() -1 ) );
      totalDP.pop_back();
      Li7totpa(Excit, V7LiLab, totalDP);
    }
  }
  else
  {
    // End this function.
    // return Egamma 
    Eg = Excit;
    return;
  }
}

void KSCINDecayTable::B11toB10pn(G4double Excitation, G4double EnInit, G4double Q_value, G4double V11BLab, G4double &Eg, G4double &Eleft, std::vector<G4DynamicParticle*> &totalDP, std::vector<G4DynamicParticle*> &removeDP, G4double &Eneut2)
{
  G4double TenBpn = 11.46*MeV;
  static G4double Exc10B[9] = { 0.0*MeV, 0.7183*MeV, 1.7402*MeV, 2.154*MeV, 3.587*MeV, 4.774*MeV, 5.11*MeV, 5.17*MeV, 5.92*MeV };

  // Variables that we need : Excitation Energy, Initial neutron energy,
  // Velocity or Energy of residuals
  G4double DecayAvail = Excitation - TenBpn;
  G4double EnCM = SFunction.RCKE(Neutron, B10, DecayAvail);

  G4double Enn = SFunction.GetNeutronEnergy( 0, EnCM, EnInit - Q_value );
  G4double Try = Enn*( SFunction.GetEmass(Neutron) + SFunction.GetEmass(B10) )/SFunction.GetEmass(B10);
  G4double Entry = SFunction.RCKE(Neutron, B10, Try);
  if( Q_value == 3.37*MeV ) Try = Try*Enn/Entry;

  G4double NewExcit = DecayAvail - Try;

  Eg = 0.0;
  Eleft = 0.0;
  G4int Ch = 9;
  if( NewExcit <= 6.11*MeV ) 
  {
    Ch = 0;
    for(G4int i=1; i<8; i++)
    {
      if( NewExcit < Exc10B[i] ) break;
      Ch++;
    }
    NewExcit = Exc10B[Ch];

    if( Ch > 0 ) Eg = Exc10B[1];
    Eleft = Exc10B[Ch] - Eg;
  }

  G4double AvailableExt = DecayAvail - NewExcit;

  Enn = SFunction.RCKE(Neutron, B10, AvailableExt);
  G4double VnnCM = SFunction.VELOCITY(Neutron, Enn);

  G4double Xnn, Ynn, Znn;
  SFunction.RVECT(Xnn, Ynn, Znn);

  G4double Vxc = VnnCM*Xnn;
  G4double Vyc = VnnCM*Ynn;
  G4double Vzc = VnnCM*Znn;

  G4double VnLX = 0; G4double VnLY = 0; G4double VnLZ = 0;
  SFunction.LABTRAN(Vxc, Vyc, Vzc, V11BLab, VnLX, VnLY, VnLZ);

  G4double VnLab = std::sqrt(VnLX*VnLX + VnLY*VnLY + VnLZ*VnLZ);
  G4double EnLab = SFunction.EFROMV(Neutron, VnLab);
  if( Q_value == 3.37*MeV) Eneut2 = -EnLab;

  G4double E10BCM = AvailableExt - Enn;
  G4double V10BCM = SFunction.VELOCITY(B10, E10BCM);

  G4double Vbx = -Xnn*V10BCM;
  G4double Vby = -Ynn*V10BCM;
  G4double Vbz = -Znn*V10BCM + V11BLab;
  G4double V10BLab = std::sqrt(Vbx*Vbx + Vby*Vby + Vbz*Vbz);
  G4double E10BLab = SFunction.EFROMV(B10, V10BLab);

  // Generate a Secondary Neutron
  G4DynamicParticle* theSecNeutron = new G4DynamicParticle;
  G4ParticleDefinition* theSecNeutronDefinition = G4Neutron::Neutron();
  theSecNeutron->SetDefinition(theSecNeutronDefinition);
  theSecNeutron->SetKineticEnergy(EnLab);
  theSecNeutron->SetMomentumDirection( G4ThreeVector(VnLX/VnLab, VnLY/VnLab, VnLZ/VnLab) );

  if( Ch <= 5 || (Ch == 7 && G4UniformRand() < 0.5) )
  {
    //-----------------------------
    //No 10B Decay
    //----------------------------

    // Generate a Secondary B10
    G4DynamicParticle* theSecB10 = new G4DynamicParticle;
    G4ParticleDefinition* theSecB10Definition = G4IonTable::GetIonTable()->GetIon(5,10,0.);
    theSecB10->SetDefinition(theSecB10Definition);
    theSecB10->SetKineticEnergy(E10BLab);
    theSecB10->SetMomentumDirection( G4ThreeVector(Vbx/V10BLab, Vby/V10BLab, Vbz/V10BLab) );

    totalDP.push_back(theSecNeutron);
    totalDP.push_back(theSecB10);
  }
  else
  {
    Eleft = 0.0;

    // Fill neutron and B10 decay
    totalDP.push_back(theSecNeutron);
    B10Decay( NewExcit, V10BLab, Eg, totalDP, 1, removeDP );
  }

}
