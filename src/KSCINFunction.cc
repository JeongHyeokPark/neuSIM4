#include "KSCINFunction.hh"
#include "Randomize.hh"

#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "G4Pow.hh"

KSCINFunction::KSCINFunction()
{
}

KSCINFunction::~KSCINFunction()
{
}

G4double KSCINFunction::CHOOSL(G4double *Fi, G4int N)
{
  G4double P[10] = {0};
  G4double A = 1.;
  for(G4int i=0; i<N; i++)
  {
    A = A + G4double(i+i+3) * std::abs(Fi[i]);
  }

  P[0] = 2*G4UniformRand() - 1; // Label 20
  P[1] = (3.*P[0]*P[0] - 1.)/2.;
  G4int NM = N-1;
  G4double FL = 1;
  for(G4int l=1; l<NM; l++)
  {
    FL = FL+1;
    P[l+1] = ( P[0]*(FL + FL + 1.)*P[l] - FL*P[l-1] )/(FL+1);
  }
  G4double X = 1;
  FL = 0;
  for(G4int l=0; l<N; l++)
  {
    FL = FL+1;
    X = X + (FL + FL + 1.)*Fi[l] * P[l];
  }

  G4double R = G4UniformRand();
  while( X < A*R ) 
  {
    P[0] = 2*G4UniformRand() - 1; // Label 20
    P[1] = (3.*P[0]*P[0] - 1.)/2.;
    NM = N-1;
    FL = 1;
    for(G4int l=1; l<NM; l++)
    {
      FL = FL+1;
      P[l+1] = ( P[0]*(FL + FL + 1.)*P[l] - FL*P[l-1] )/(FL+1);
    }
    X = 1;
    FL = 0;
    for(G4int l=0; l<N; l++)
    {
      FL = FL+1;
      X = X + (FL + FL + 1.)*Fi[l] * P[l];
    }

    R = G4UniformRand();
  }


  G4double choosl = P[0];
  return choosl;

}

G4double KSCINFunction::EXTERP(G4double *a, G4double *b, G4double cc, G4int N, G4int Ntype)
{
  G4double Amin = 3.72008e-24;

  // Return Minimum(Maximum) value when the cc is out of range of "b"
  G4double ex = b[0];
  if(cc <= a[0]) return ex;
  ex = b[N-1];
  if(cc >= a[N-1]) return ex;

  for(G4int i=0; i<N; i++)
  {
    if(cc-a[i] < 0)
    {
      G4int j = i;
      i = j-1;

      G4int LL = Ntype;
      G4double Ac = cc;
      G4double Ae = a[i];
      G4double Af = a[j];
      G4double Xb = b[i];
      G4double Xc = b[j];

      if( LL <= 2 ) goto Four;
      if( Ac < Amin ) Ac = Amin;
      Ac = std::log(Ac);
      if( Ae < Amin ) Ae = Amin;
      Ae = std::log(Ae);
      if( Af < Amin ) Af = Amin;
      Af = std::log(Af);

Four:
      if( LL <= 1 || LL == 3 ) goto Seven;
      if( Xb < Amin) Xb = Amin;
      Xb = std::log(Xb);
      if( Xc < Amin) Xc = Amin;
      Xc = std::log(Xc);

Seven:
      G4double R = (Ac-Ae)/(Af-Ae);
      G4double Y = Xb + R*(Xc-Xb);
      G4double Z = Y;
      if( LL == 2 || LL == 4 ) Z = std::exp(Y);

      ex = Z;
      return ex;
    }
    if(cc-a[i] == 0)
    {
      ex = b[i];
      return ex;
    }
    if(cc-a[i] > 0) continue;
  }

  return ex;

}

G4double KSCINFunction::VELOCITY(G4int N, G4double Energy)
{
  //--------------------------------------------------------------------------------
  // N=0  Particle=neutron
  //   1     "    =proton
  //   2     "    =alpha
  //   3     "    =9-Be
  //   4     "    =11-B
  //   5     "    =12-B
  //   6     "    =12-C
  //   7     "    =8-Be
  //   8     "    =11-C
  //   9     "    =deuteron
  //  10     "    =5-He
  //  11     "    =10-B
  //  12     "    =triton
  //  13     "    =11-Be
  //  14     "    =10-Be
  //  15     "    =8-Li
  //  16     "    =7-Li
  //  17     "    =6-Li
  //  18     "    =3-He
  //--------------------------------------------------------------------------------

  G4double Velo = 0;

  G4double Gamma = Energy/fEmass[N] + D1;
  G4double GammaSquare = Gamma*Gamma;

  G4double Beta = std::sqrt(D1 - D1/GammaSquare);

  G4double c = 2.997925e+8 * m/s;
  Velo = c*Beta;
  return Velo;
}

G4double KSCINFunction::RCKE(G4int N1, G4int N2, G4double TotalKineticEnergy)
{
  //--------------------------------------------------------------------------------
  //
  // TotalKineticEnergy is the total kinetic energy available in the center of mass
  // of the system of particles having masses EM1 and EM2.  RCKE
  // computes the kinetic energy for the particle having mass "EM1".
  //
  //--------------------------------------------------------------------------------

  G4double Em1 = 0;
  G4double Em2 = 0;
  G4double E = 0;
  G4double Etot = 0;
  G4double Dhalf = 0.5;

  Em1 = fEmass[N1];
  Em2 = fEmass[N2];
  Etot = TotalKineticEnergy + Em1 + Em2;
  E = Dhalf * ( Etot * Etot + Em1 * Em1 - Em2 * Em2 )/Etot; // Total Kinetic Energy in Relativistic
  E = E - Em1;

  G4double RelCorKineticEnergy=E;
  return RelCorKineticEnergy;
}

void KSCINFunction::CMTRAN(G4int N1, G4int N2, G4double v1, G4double &vCM, G4double &Energy1, G4double &Energy2)
{
  G4double Em1 = fEmass[N1];
  G4double Em2 = fEmass[N2];

  //--------------------------------------------------------------------------------
  // Let particle of mass Em1 approach particle of mass Em2 with
  //  velocity V.  Particle of mass Em2 is at rest.  Then compute
  //  velocity of the center of mass of the Em1-Em2 system with respect
  //  to the mass-Em2-at-rest system, and compute the relativistic
  //  kinetic energies, E1 and E2, of the two particles (respectively)
  //  in the center-of-mass system.
  //--------------------------------------------------------------------------------

  G4double c = 2.997925e+8 * m/s;
  G4double Beta = v1/c;
  G4double Gamma = D1/std::sqrt(D1 - Beta*Beta);

  G4double GammaEm1 = Gamma * Em1;
  G4double TotalEnergy = GammaEm1 + Em2;

  G4double P1 = GammaEm1 * Beta;
  G4double BetaCM = P1/TotalEnergy;

  vCM = BetaCM*c;
  G4double GammaCM = D1/std::sqrt(D1 - BetaCM*BetaCM);

  Energy2 = GammaCM*Em2 - Em2;
  Energy1 = GammaCM*(GammaEm1 - BetaCM*P1) - Em1;

  return;
}

void KSCINFunction::LABTRAN(G4double Vxp, G4double Vyp, G4double Vzp, G4double Vcom, G4double &Vx, G4double &Vy, G4double &Vz)
{
  G4double c = 2.99792458e+8 * m/s;

  G4double Vxx = Vxp;
  G4double Vyy = Vyp;
  G4double Vzz = Vzp;
  G4double Vv = Vcom;
  G4double Beta=Vv/c;

  G4double Denom = D1+Beta*Vzz/c;
  G4double Sqr = std::sqrt(D1-Beta*Beta);

  Vxx = Vxx*Sqr/Denom;
  Vyy = Vyy*Sqr/Denom;
  Vzz = (Vzz+Vv)/Denom;

  Vx=Vxx;
  Vy=Vyy;
  Vz=Vzz;

  return;
}

void KSCINFunction::RVECT(G4double &x, G4double &y, G4double &z)
{
  G4double Z = 1.0-2.0*G4UniformRand();
  z = Z;
  G4double Zet = Z;
  G4double THETA = 6.283185*G4UniformRand();
  G4double S = std::sqrt(1.0-Zet*Zet);
  G4double SINZ = S;
  x = cos(THETA)*SINZ;
  y = sin(THETA)*SINZ;
}

void KSCINFunction::DIRCOS( G4ThreeVector V, G4ThreeVector& cV )
{
  G4double cx = V.x()/V.mag();
  G4double cy = V.y()/V.mag();
  G4double cz = V.z()/V.mag();

  G4double X = cx;
  G4double Y = cy;
  G4double Z = cz;

  cV.set( cx, cy, cz );

  G4double Csq=X*X + Y*Y + Z*Z;
  if( Csq <= D1 ) return;
  G4double C=std::sqrt(Csq);
  if( C < 1.00001) C=1.00001;

  cx=cx/C;
  cy=cy/C;
  cz=cz/C;
  cV.set( cx, cy, cz );
}

void KSCINFunction::TRANSVEC(G4ThreeVector Z, G4ThreeVector Vp, G4ThreeVector& V)
{
  G4double Zx = Z.x(); G4double Zy = Z.y(); G4double Zz = Z.z();
  //G4double Vx = V.x(); G4double Vy = V.y(); G4double Vz = V.z();
  G4double Vpx = Vp.x(); G4double Vpy = Vp.y(); G4double Vpz = Vp.z();

  G4double Dum1 = Zz;
  G4double Dum2 = std::sqrt(D1 - Dum1*Dum1);
  G4double Xz = -Dum2;
  G4double Yx=Zy/Xz;
  G4double Yy=-Zx/Xz;
  G4double Xx=Yy*Zz;
  G4double Xy=-Yx*Zz;

  G4double x = 0; G4double y = 0; G4double z = 0;

  //if( Zz >= 1 || Xz > -0.0004 )
  if( Zz >= 1 || Xz > -1e-2 )
  {
    x = Vpx;
    y = Vpy;
    z = Vpz;
  }
  else
  {
    x = Xx*Vpx + Yx*Vpy + Zx*Vpz;
    y = Xy*Vpx + Yy*Vpy + Zy*Vpz;
    z = Xz*Vpx          + Zz*Vpz;
  }

  V.set( x, y, z );
}

G4double KSCINFunction::EFROMV(G4int N, G4double V)
{
  G4double Energy = 0.0;

  G4double c = 2.997925e+8 * m/s;

  G4double Beta = V/c;
  G4double Gamma = D1/std::sqrt(D1 - Beta*Beta) - D1;
  Energy = fEmass[N]*Gamma;

  G4double Efromv=Energy;
  return Efromv;
}

G4double KSCINFunction::GetProtonEnergy(G4double Emax, G4double En)
{
  G4double Temp = (0.1245+0.001*std::abs(En-45.0))*En;

  G4int N = 99;
  G4int M = 0;
  G4double Epr[401] = { 0 };
  G4double Sp[401] = { 0 };
  G4double B = 1.93333;

  G4double E = Emax;
  G4double Eold = 0;
  G4double Told = 0;
  G4double Spx = 0;

  if( !(E == Eold && Temp == Told) )
  {
    Told = Temp;
    Eold = E;
    if( E > 10.0 )
    {
      N=10*(G4int)E;
      if( N > 399 ) N = 399;
    }
    G4double D = E/(G4double)N;
    G4double Halfd=0.5*D;

    for(G4int i=0; i<=N; i++)
    {
      G4double Eprj = Epr[i]+Halfd;
      Epr[i+1] = Eprj+Halfd;
      G4double Phi = Eprj*std::exp(-Eprj/Temp) * (1.0 - std::exp(-Eprj/B));
      Sp[i+1] = Sp[i]+Phi;
    }

    M = N+1;
    Spx = Sp[M];
  }

  G4double Rspx = Spx*G4UniformRand();
  G4double Chosen = EXTERP(Sp,Epr,Rspx,M,1);

  return Chosen;
}

G4double KSCINFunction::GetDeuteronEnergy(G4double Emax, G4double En)
{
  G4double Temp = 0.13*En;
  if( En < 30.0 ) Temp = 12.6 - 1.07*En + 0.026*En*En;

  G4int N = 99;
  G4int M = 0;
  G4double Epr[401] = { 0 };
  G4double Sp[401] = { 0 };
  G4double B = 1.93333;

  G4double E = Emax;
  G4double Eold = 0;
  G4double Told = 0;
  G4double Spx = 0;

  if( !(E == Eold && Temp == Told) )
  {
    Told = Temp;
    Eold = E;
    if( E > 10.0 )
    {
      N=10*(G4int)E;
      if( N > 399 ) N = 399;
    }
    G4double D = E/(G4double)N;
    G4double Halfd=0.5*D;

    for(G4int i=0; i<=N; i++)
    {
      G4double Eprj = Epr[i]+Halfd;
      Epr[i+1] = Eprj+Halfd;
      G4double Phi = Eprj*std::exp(-Eprj/Temp) * (1.0 - std::exp(-Eprj/B));
      Sp[i+1] = Sp[i]+Phi;
    }

    M = N+1;
    Spx = Sp[M];
  }

  G4double Rspx = Spx*G4UniformRand();
  G4double Chosen = EXTERP(Sp,Epr,Rspx,M,1);

  return Chosen;
}

G4double KSCINFunction::GetTritonEnergy(G4double Emax, G4double En)
{
  G4double Temp = 0.5 + 0.04*En;

  G4int N = 99;
  G4int M = 0;
  G4double Epr[401] = { 0 };
  G4double Sp[401] = { 0 };
  G4double B = 1.93333;

  G4double E = Emax;
  G4double Eold = 0;
  G4double Told = 0;
  G4double Spx = 0;

  if( !(E == Eold && Temp == Told) )
  {
    Told = Temp;
    Eold = E;
    if( E > 10.0 )
    {
      N=10*(G4int)E;
      if( N > 399 ) N = 399;
    }
    G4double D = E/(G4double)N;
    G4double Halfd=0.5*D;

    for(G4int i=0; i<=N; i++)
    {
      G4double Eprj = Epr[i]+Halfd;
      Epr[i+1] = Eprj+Halfd;
      G4double Phi = Eprj*std::exp(-Eprj/Temp) * (1.0 - std::exp(-Eprj/B));
      Sp[i+1] = Sp[i]+Phi;
    }

    M = N+1;
    Spx = Sp[M];
  }

  G4double Rspx = Spx*G4UniformRand();
  G4double Chosen = EXTERP(Sp,Epr,Rspx,M,1);

  return Chosen;
}

G4double KSCINFunction::Get3HeEnergy(G4double Emax, G4double )
{
  G4double Temp = 3;

  G4int N = 99;
  G4int M = 0;
  G4double Epr[401] = { 0 };
  G4double Sp[401] = { 0 };
  G4double B = 1.93333;

  G4double E = Emax;
  G4double Eold = 0;
  G4double Told = 0;
  G4double Spx = 0;

  if( !(E == Eold && Temp == Told) )
  {
    Told = Temp;
    Eold = E;
    if( E > 10.0 )
    {
      N=10*(G4int)E;
      if( N > 399 ) N = 399;
    }
    G4double D = E/(G4double)N;
    G4double Halfd=0.5*D;

    for(G4int i=0; i<=N; i++)
    {
      G4double Eprj = Epr[i]+Halfd;
      Epr[i+1] = Eprj+Halfd;
      G4double Phi = Eprj*std::exp(-Eprj/Temp) * (1.0 - std::exp(-Eprj/B));
      Sp[i+1] = Sp[i]+Phi;
    }

    M = N+1;
    Spx = Sp[M];
  }

  G4double Rspx = Spx*G4UniformRand();
  G4double Chosen = EXTERP(Sp,Epr,Rspx,M,1);

  return Chosen;
}

G4double KSCINFunction::GetAlphaEnergy1(G4double Emax)
{
  G4double E[101] = { 0 };
  G4double S[101] = { 0 };

  G4double Em = Emax;
  G4double Eold = 0;
  G4double Sx = 0;

  if( Eold != Em )
  {
    Eold = Em;
    G4double D = 0.01*Em;
    G4double Halfd = 0.5*D;

    for(G4int i=0; i<100; i++)
    {
      G4double Ek = E[i]+Halfd;
      E[i+1] = Ek+Halfd;
      G4double Sqrtphi = (Em-Ek)*Ek;
      S[i+1] = S[i] + Sqrtphi*Sqrtphi;
    }

  }
  Sx = S[100];

  G4double R = Sx*G4UniformRand();
  G4double Chosen = EXTERP(S, E, R, 101, 1);

  return Chosen;
}

G4double KSCINFunction::GetAlphaEnergy2(G4double Emax)
{
  G4double Temp = 4;

  G4int N = 99;
  G4int M = 0;
  G4double Epr[401] = { 0 };
  G4double Sp[401] = { 0 };
  G4double B = 1.93333;

  G4double E = Emax;
  G4double Eold = 0;
  G4double Told = 0;
  G4double Spx = 0;

  if( !(E == Eold && Temp == Told) )
  {
    Told = Temp;
    Eold = E;
    if( E > 10.0 )
    {
      N=10*(G4int)E;
      if( N > 399 ) N = 399;
    }
    G4double D = E/(G4double)N;
    G4double Halfd=0.5*D;

    for(G4int i=0; i<=N; i++)
    {
      G4double Eprj = Epr[i]+Halfd;
      Epr[i+1] = Eprj+Halfd;
      G4double Phi = Eprj*std::exp(-Eprj/Temp) * (1.0 - std::exp(-Eprj/B));
      Sp[i+1] = Sp[i]+Phi;
    }

    M = N+1;
    Spx = Sp[M];
  }

  G4double Rspx = Spx*G4UniformRand();
  G4double Chosen = EXTERP(Sp,Epr,Rspx,M,1);

  return Chosen;
}

G4double KSCINFunction::GetNeutronEnergy(G4double Elow, G4double Emax, G4double Parameter)
{
  G4double Temp = 0.065*Parameter + 0.001*Parameter*Parameter;

  G4int N = 99;
  G4double En[401] = { 0 };
  G4double Sn[401] = { 0 };

  G4double Elo = Elow;
  G4double T = Temp;
  G4double E = Emax;
  G4double Edel = 0;
  G4double Eold = 0;
  G4double Ellow = 0;
  G4double Told = 0;
  G4double Snx = 0;
  G4double Sny = 0;
  G4int M = 0;

  if( !(E == Eold && Temp == Told) )
  {
    Told = T;
    Eold = E;
    Edel = E;
    if( Edel > 10.0 )
    {
      if( Edel > 20*T ) Edel = 20*T;
      N=10*(G4int)Edel;
      if( N > 399 ) N = 399;
    }
    G4double D = E/(G4double)N;
    G4double Halfd=0.5*D;

    for(G4int i=0; i<=N; i++)
    {
      G4double Ek = En[i]+Halfd;
      En[i+1] = Ek+Halfd;
      G4double Phi = std::pow(Ek, 1.5) * std::exp(-Ek/T);
      Sn[i+1] = Sn[i]+Phi;
    }

    M = N+1;
    Snx = Sn[M];
  }

  if( Elo != Ellow )
  {
    Ellow = Elo;
    Sny = EXTERP(En,Sn,Elo,M,1);
  }
  G4double R = Sny + (Snx - Sny)*G4UniformRand();
  G4double Chosen = EXTERP(Sn,En,R,M,1);

  return Chosen;
}

G4double KSCINFunction::GetCosTheta( G4double KE, G4int Z, G4int A )
{
  //return 2.*G4UniformRand() - 1.;

  G4double dsigp[100] = {0};
  G4double dsiga[100] = {0};

  G4double ianm  = 100.;
  G4double andif = 180.0 / ianm;

  //G4int iz = Z;
  //G4int ia = A;

  G4double InelXS = GetReactionCrossSection( 2, Z, A, KE, 2 );

  G4double sek = 0.;
  for( G4int ian=1; ian<=ianm; ian++ )
  {
    G4double aplow = G4double(ian-1) * andif;
    G4double aphig = G4double(ian-1) * andif + andif;
    G4double apoin = ( aplow + aphig ) /2.0;
    G4double aprad = apoin * pi / 180.0;
    G4double apsin = sin( aprad );
    G4double adrad = ( aphig - aplow ) * pi / 180.0;

    G4double sigs  = InelXS;

    // ---------------------- SUBROUTINE -----------------------------
    G4double dsigs = dsdarc(KE, A, apoin, sigs);
    // ---------------------- SUBROUTINE -----------------------------

    dsigp[ian-1] = aplow;
    dsiga[ian-1] = dsigs * 2. * pi * apsin * adrad;

    sek = sek + dsiga[ian-1];
  }
  G4double fnorm = sek;
  sek = 0.;

  if ( fnorm != 0. )
  {
    for( G4int ian=1; ian<=ianm; ian++ )
    {

      sek = sek + dsiga[ian-1] / fnorm;
      dsiga[ian-1] = sek;
    }
  }

  G4double ram1 = G4UniformRand();
  G4double ram2 = G4UniformRand();
  G4int ii = 0;
  for( ii=1; ii<=ianm; ii++ )
  {
    if( dsiga[ii-1] > ram1 ) break;
  }

  G4double angcm = ( dsigp[ii-1] + ram2 * andif ) * pi / 180.0;
  return std::cos( angcm );
}

G4double KSCINFunction::GetReactionCrossSection( G4int type, G4int iz, G4int ia, G4double Energy, G4int ixs )
{
  //G4int type = 2; G4int ia = 12; G4int iz = 6;
  G4double C[4][3] = {
    {1.353,0.4993,1.076},
    {0.6653,0.9900,1.040},
    {2.456,2.060,0.9314},
    {0.1167,1.623,0.9736},
  };

  G4double rz = 0.14;

  G4double a = float(ia);
  G4double z = float(iz);


  G4double a13 = std::pow( a, 0.3333333 );
  //G4double a23 = std::pow( a, 0.6666667 );
  G4double alg = G4Log(a);

  G4double ecst = 82.0;
  G4double acst = 238.0;

  G4double c1 =  0.0825; G4double c2 = -0.0057; G4double c3 =  0.14;
  G4double c4 = -0.2; G4double c5 =  2.72; G4double c6 =  1.62; G4double c7 = -5.3;

  G4double ap = 1.0;
  //G4double pi = 3.1415927;

  //     modified by Niita
  G4double cmev = 0.0575 * a + 12.31;

  G4double facp = std::min( 1.0, 0.684 + 1.327e-3 * a );
  G4double facc = 1.0 - facp;

  G4double g1 = 1.0 - 0.62 * G4Exp( -cmev / 200. ) * std::sin( 10.9 / std::pow( cmev, 0.28 ) );
  g1 = g1 * 1.1;
  G4double g2 = 1.0 + 0.016 * std::sin( 5.3 - 2.63 * G4Log(a) );

  G4double sigpa = 0.045 * std::pow( a, 0.7 ) * g1 * g2;

  G4double eroot = std::sqrt(cmev);
  G4double RAD   = rz * std::pow( a, 0.3333 );
  G4double wvl   = 0.1 * 1.22 * ( a + ap ) / a * std::sqrt(14.1) / eroot;

  G4double sigcr = pi * ( RAD + wvl )*( RAD + wvl );
  G4double sigpc = facp * sigcr + facc * sigpa;


  G4double ftpa = sigpc / sigpa;
  G4double ftcr = sigpc / sigcr;

  G4double enpa = ftpa * 1.1 - 1.0;

  G4double par[4] = {0};
  for( G4int k=0; k<4; k++ )
  {
    par[k] = G4Log( C[k][0] )+G4Log( C[k][1] )*alg+G4Log( C[k][2] )*alg*alg;
    par[k] = G4Exp(par[k]);
  }

  G4double epk   = par[2] * a13;
  G4double fexp1 = par[1] * G4Log(epk/cmev);

  G4double sigtp  = sigpc * ( 1.0 + par[3] ) + par[0] * a13 * G4Exp( -fexp1*fexp1 );

  G4double esub = ecst * a13 / std::pow( acst, 0.3333 );
  G4double epk2 = epk - esub; 

  G4double fexp2=0.0;
  if( epk2 > 0.0 ) 
  {
    fexp2 = par[1] * G4Log( epk2 / cmev );
    sigtp = sigtp + par[0] * a13 * G4Exp( -fexp2*fexp2 );
  }

  G4double as = 0.0;
  if( eroot <  3.0 ) as = 1.0 - c1 * ( 3.0 - eroot )*( 3.0 - eroot );
  if( eroot >= 3.0 ) as = 1.0;

  G4double p = c2 * eroot + c3;
  G4double q = c4 * eroot + c5;

  G4double r = 0;
  if( eroot >= 4.0 ) r = 1.2;
  if( eroot <  4.0 ) r = c6 * eroot + c7;

  G4double sigtc = 2.0 * sigpc * ( as - p * std::cos( q * std::pow( a, 0.3333 ) - r ) );

  facp = std::min( 1.0, 0.578 + 1.77e-3 * a );
  facc = 1.0 - facp;

  G4double sigtpc = facp * sigtc + facc * sigtp;

  G4double fttp = sigtpc / sigtp;
  G4double fttc = sigtpc / sigtc;
  /*
   *-----------------------------------------------------------------------
   *     calculation of InelXS as
   *     J.Letaw etal., Astrophys. J. Supp. series 51,271-276(1983).
   *     sigrb = asymptotic high energy reaction cross-section
   *-----------------------------------------------------------------------
   */
  G4double sigrb = 0.045 * std::pow( a, 0.7 );

  // energy dependent factor
  G4double f1 = 1.0 - 0.62 * G4Exp( -Energy / 200. ) * std::sin( 10.9 / std::pow( Energy, 0.28 ) );

  // Pearlstein added low energy enhancement factor of 10%
  f1 = f1 * ( 1.0 + enpa * G4Exp( -std::min( 50., ( Energy - cmev ) / 10. )) );

  // mass dependent factor
  G4double f2 = 1.0 + 0.016 * std::sin( 5.3 - 2.63 * G4Log(a) );
  G4double InelXS = sigrb * f1 * f2;
  G4double TotalXS = 0;

  //TotalXS according to fit by S. Pearlstein, June 86.
  if( Energy >= cmev ) 
  {
    for( G4int k=0; k<4; k++ )
    {
      par[k] = G4Log( C[k][0] )+G4Log( C[k][1] )*alg+G4Log( C[k][2] )*alg*alg;
      par[k] = G4Exp( par[k] );
    }

    epk   = par[2] * a13;
    fexp1 = par[1] * G4Log(epk/Energy);

    TotalXS  = InelXS * ( 1.0 + par[3] ) + par[0] * a13 * G4Exp( -fexp1*fexp1 );

    ecst = 82.0;
    acst = 238.;
    esub = ecst * a13 / std::pow( acst, 0.3333 );
    epk2 = epk - esub;


    if( epk2 > 0.0 ) 
    {
      fexp2 = par[1] * G4Log( epk2 / Energy );
      TotalXS = TotalXS + par[0] * a13 * G4Exp( -fexp2*fexp2 );
    }

    G4double factp = 1.0 + ( fttp - 1.0 ) * G4Exp( - std::min( 50.,( Energy - cmev ) / 10.0 ));

    TotalXS = TotalXS * factp;
  }
  else
  {
    /*
     *-----------------------------------------------------------------------
     *     calculates xsects according to Ramsauer effect
     *     ref: Angeli and Csikai, NP A170,577-583(1971)
     *     TotalXS/signe=as-p*cos(q*a**0.3333-r)
     *-----------------------------------------------------------------------
     */
    eroot = std::sqrt(Energy);

    if( eroot <  3.0 ) as = 1.0 - c1 * ( 3.0 - eroot )*( 3.0 - eroot );
    if( eroot >= 3.0 ) as = 1.0;

    p = c2 * eroot + c3;
    q = c4 * eroot + c5;

    if( eroot >= 4.0 ) r = 1.2;
    if( eroot <  4.0 ) r = c6 * eroot + c7;

    RAD = rz * std::pow( a, 0.3333 );
    wvl = 0.1 * 1.22 * ( a + ap ) / a * std::sqrt(14.1) / eroot;

    G4double facr = 1.0 + ( ftcr - 1.0 ) * G4Exp( - std::min( 50.,( cmev - Energy ) / 10.0 ));

    InelXS = pi * ( RAD + wvl )*( RAD + wvl ) * facr;
    TotalXS = 2.0 * InelXS * ( as - p * std::cos( q * std::pow( a, 0.3333 ) - r ) );

    G4double factc = 1.0 + ( fttc - 1.0 ) * G4Exp( - std::min( 50., ( cmev - Energy ) / 10.0 ));
    TotalXS = TotalXS * factc;
  }


  /*
   *-----------------------------------------------------------------------
   *     coulomb factor
   *     ec, coulomb barrier half-height, similar to s. pearlstein,
   *     j. nuc. energy 23,87(1975) using optical model inverse p cs's.
   *-----------------------------------------------------------------------
   */


  if( type == 1 && Energy < 200.0 ) 
  {
    G4double ec = 1.44 * z / ( 8.2 + 0.68 * a13 );

    G4double w1    = 3.816 + 0.1974 * z;
    G4double fexc1 = G4Exp( std::max( -50., ( ec - Energy ) / w1 ));
    G4double qfac1 = 1.0 / ( 1.0 + fexc1 );

    G4double w2    = 0.07246 * z + 6.058;
    if( z < 10.0 ) w2 = 12.0;
    G4double qfac2 =  1.0 - G4Exp( - std::min( 50., ( Energy / w2 )*( Energy / w2 ) ));

    G4double w3    = 2.0;
    G4double fexc3 = G4Exp( std::max( -50., ( ec - Energy ) / w3 ));
    G4double qfac3 = 1.0 / ( 1.0 + fexc3 );

    G4double fcoul = qfac1 * qfac2 * qfac3;

    TotalXS = TotalXS * fcoul;
    InelXS = InelXS * fcoul;
  }
  G4double ElXS = TotalXS - InelXS;

  G4double res = 0.;
  if( ixs == 0 ) res = TotalXS;
  if( ixs == 1 ) res = ElXS;
  if( ixs == 2 ) res = InelXS;
  return res;
}

G4double KSCINFunction::dsdarc(G4double KE, G4int A, G4double angle, G4double sigs)
{
  //G4double rz = 0.14;

  G4double angzlm = 0.;
  G4double vk = 0.;
  G4double conv = 0.;

  // ---------------------- SUBROUTINE -----------------------------
  syscrc( KE, A, angle, vk, angzlm, conv);
  // ---------------------- SUBROUTINE -----------------------------

  G4int ia = A;

  // icc = 2
  //-----------------------------------------------------------------------
  //        new parametrization by K. Niita
  //-----------------------------------------------------------------------

  G4double r = ( std::sqrt( sigs * 100. ) / pi + 0.0 ) * 1.e-13;
  r = r * ( -43.78 / ( G4double(ia) + 136.6 ) + 2.23 );
  r = r * ( 1.0 + ( ( 0.8 + 0.2 *  std::exp( - std::min( 50.0, std::pow( ( G4double(ia) / 100.0 ),4 ) )) ) - 1.0 ) *  std::exp( - std::min( 50.0,( KE / 40.0 )*( KE / 40.0 ) )) );

  G4double del = 0.45 * 1.e-13;
  G4double rfac = 0.66 * std::exp( - std::min( 50.0,( 541.4 / KE )*( 541.4 / KE )) );
  G4double dfac = 1.80 * std::exp( - std::min( 50.0,( 61.43 / G4double(ia) )*( 61.43 / G4double(ia) )) );

  r = r * ( 1.0 + rfac );
  del = del * ( 1.0 + dfac * rfac * 1.35 );

  //-----------------------------------------------------------------------
  //     differential cross section
  //-----------------------------------------------------------------------

  G4double y0 = ( vk * r * r )*( vk * r * r ) * 1.e+24;

  G4double u = std::cos( angzlm / 180.0 * pi );
  G4double S = std::sqrt( ( 1.0 - u ) / 2.0 );

  if( u == 1.0 ) S = 0.0;

  G4double xav = 2.0 * vk * r * S;

  G4double y1 = 0.; G4double y2 = 0.;
  if( xav <= 1.e-2 ) 
  {
    G4double xj1x = 0.5;
    y1   = xj1x * xj1x;
    y2   = 1.0;
  }
  else
  {

    G4double xpl = 2.0 * vk * ( r + del ) * S;
    G4double xmi = 2.0 * vk * ( r - del ) * S;

    // ---------------------- SUBROUTINE -----------------------------
    G4double xj1pl = bessel( xpl );
    G4double xj1mi = bessel( xmi );
    // ---------------------- SUBROUTINE -----------------------------

    G4double fp1 = 1.4;                                                                                                                                                                             
    G4double fp2 = 2.0 - fp1;

    y1 = 0.5 * ( fp1 * ( xj1pl / xpl )*( xj1pl / xpl ) + fp2 * ( xj1mi / xmi )*( xj1mi / xmi ) );

    //-----------------------------------------------------------------------
    //           following fits Hutcheon PRL 47,315(81)
    //           data 200-400 mev p+pb data
    //           icc = 0 -> Pearlstein
    //                 1 -> Pearlstein + Hutcheon
    //                 2 -> Niita
    //-----------------------------------------------------------------------


    G4double cf2 = 0.1 * std::pow( ( 100. / G4double(ia) ), 0.3333 );
    G4double facc = std::exp( - std::min( 50.0, cf2 * xav + cf2 / 40. * (xav*xav) ) );

    G4double emas = ( -14512.0 / ( G4double(ia) + 103.5 ) + 146.7 );
    G4double fac2 = 1.0 + ( facc - 1.0 ) * ( 1.0 - std::exp( - std::min( 50.0, std::pow( ( KE / emas ), 4 ) ) ) );

    G4double cf3 = 2.5 * std::pow( ( 80. / G4double(ia) ), 0.3333 );
    G4double angc = 160.0 * 50.0 / ( KE + 50.0 ) + 20.0;
    G4double angd = - 15.0 / 190.0 * G4double(ia) + 20.79;
    G4double ange =   15.0 / 190.0 * G4double(ia) + 49.2;

    angc = ( 180.0 - angd ) * ange / ( KE + ange ) + angd;
    G4double faca = std::exp( - std::min( 50.0, cf3 * ( angzlm / angc )*( angzlm / angc ) ) );
    G4double fac3 = 1.0 + ( faca - 1.0 ) * ( 1.0 - std::exp( - std::min( 50.0, ( KE / 60.0 )*( KE / 60.0 ) ) ) );

    y2 = fac2 * fac3;


  }

  G4double dsigs = conv * y0 * y1 * y2;
  if( std::abs(dsigs) <= 1.e-12 ) dsigs = 0.0;

  return dsigs;
}

G4double KSCINFunction::bessel( G4double val )
{
  G4double xjne = 0.;

  //G4double A[7] = { 1.0,-2.2499997, 1.2656208,-.3163866, .0444479, -.0039444, .0002100 };
  //G4double B[7] = {  .79788456,-.00000077,-.00552740,-.00009512, .00137237, -.00072805, .00014476 };
  //G4double C[7] = { -.78539816,-.04166397,-.00003954, .00262573,-.00054125, -.00029333, .00013558 };
  G4double D[7] = {  .5,-.56249985, .21093573,-.03954289, .00443319, -.00031761, .00001109 };
  G4double E[7] = {  .79788456, .0000156, .01659667, .00017105,-.00249511, .00113653,-.00020033 };
  G4double G[7] = { -2.35619449, .12499612, .00005650,-.00637879, .00074348, .00079824,-.00029166 };

  if( val-3. <= 0 )
  {
    if( val-1e-6 <= 0. ) return 0.;
    else
    {
      xjne = D[0];
      G4int k = 0;
      for( int i=1; i<7; i++ )
      {
        k = 2*i;
        xjne += D[i]* std::pow( (val/3.), k );
      }
      xjne = val*xjne; 
      return xjne;
    }
  }
  else
  {
    G4double fzne=E[0];
    for( int i=1; i<7; i++ ) fzne += E[i]* std::pow( (3./val), i );
    G4double thetn = val;
    for( int i=1; i<7; i++ ) thetn += G[i]* std::pow( (3./val), i );

    xjne=fzne*std::cos(thetn)/std::sqrt(val);
    return xjne;
  }

}

void KSCINFunction::syscrc( G4double KE, G4int A, G4double angle, G4double &vk, G4double &angzlm, G4double &conv )
{
  G4double rmass = 939.58;
  //G4double ang = angle * pi / 180.;
  G4double rat = KE / rmass;
  //G4double gz  = 1. + rat;
  //G4double S   = 1. + 2. * A * gz + A*A;

  vk = 2.197e+12 * std::sqrt(KE);

  G4double add = 1.;
  vk  = vk * A / ( A + add ) * std::sqrt( ( 1. + rat / 2. ) / std::pow( ( 1. + rat ), 2 ) );

  angzlm = angle;

  //G4double cosa = std::cos( angzlm * pi / 180. );
  conv = 1.0;

  //escat = rmass * ( gz - 1. ) / S * ( 1. + A * ( gz - 1. + ( gz + 1. ) * cosa ) + A**2 )
}
