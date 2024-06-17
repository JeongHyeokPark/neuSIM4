#include "KSCINSelectChannel.hh"
#include "KSCINFunction.hh"

#include "Randomize.hh"
#include "globals.hh"

KSCINSelectChannel::KSCINSelectChannel()
{
}

G4int KSCINSelectChannel::Get3AlphaChannel(G4double Energy)
{
  static G4double Eofp[26] = { 9.7, 10.2,  10.5,  11.0,  11.85, 12.0,  12.5, 13.0, 13.2,  13.7,  14.3,  15.3,  16.2,  17.5,  18.5,  19.6,  20., 22.,   23.2,  25.,   30.,   35.,   40.,   50.,   60.,   70. };
  static G4double P1[26] = { 1.0,   0.86,  0.672, 0.244, 0.105, 0.095, 0.074, 0.059, 0.054, 0.045, 0.04,  0.032, 0.029, 0.031, 0.31,  0.034, 0.034, 0.022, 0.017, 0.02,  0.026, 0.023, 0.016, 0.01,  0.0,   0.0 };
  static G4double P2[26] = { 1.0,   0.86,  0.672, 0.478, 0.476, 0.473, 0.493, 0.469, 0.455, 0.43,  0.413, 0.369, 0.337, 0.322, 0.271, 0.238, 0.222, 0.174, 0.180, 0.181, 0.183, 0.201, 0.196, 0.195, 0.195, 0.195 };
  static G4double P3[26] = { 1.0,   1.0,   0.943, 0.822, 0.748, 0.738, 0.729, 0.666, 0.636, 0.577, 0.531, 0.449, 0.397, 0.369, 0.309, 0.272, 0.253, 0.196, 0.196, 0.194, 0.191, 0.206, 0.196, 0.195, 0.195, 0.195 };
  static G4double P4[26] = { 1.0,   1.0,   1.0,   1.0,   1.0,   0.99,  0.955, 0.863, 0.819, 0.73,  0.659, 0.536, 0.463, 0.422, 0.351, 0.309, 0.288, 0.220, 0.214, 0.209, 0.199, 0.21,  0.196, 0.195, 0.195, 0.195 };
  static G4double P5[26] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   0.991, 0.921, 0.88,  0.79,  0.729, 0.601, 0.52,  0.472, 0.391, 0.346, 0.322, 0.242, 0.229, 0.218, 0.203, 0.212, 0.196, 0.195, 0.195, 0.195 };
  static G4double P6[26] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 0.994, 0.875, 0.938, 0.802, 0.696, 0.601, 0.508, 0.447, 0.416, 0.305, 0.278, 0.254, 0.222, 0.222, 0.201, 0.195, 0.195, 0.195 };
  static G4double P7[26] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   0.997, 0.907, 0.827, 0.766, 0.662, 0.598, 0.563, 0.407, 0.349, 0.301, 0.276, 0.256, 0.217, 0.197, 0.195, 0.195 };
  static G4double P8[26] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   1.0,   0.986, 0.96,  0.833, 0.755, 0.709, 0.505, 0.425, 0.358, 0.301, 0.269, 0.224, 0.197, 0.195, 0.195 };
  static G4double P9[26] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   0.94,  0.792, 0.744, 0.535, 0.452, 0.384, 0.317, 0.278, 0.229, 0.197, 0.195, 0.195 };
  static G4double P10[26] = { 1.0,  1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   0.985, 0.93, 0.653, 0.533, 0.441, 0.373, 0.307, 0.247, 0.203, 0.195, 0.195 };
  static G4double P11[26] = { 1.0,  1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   0.985, 0.977, 0.92,  0.894, 0.86,  0.81,  0.764, 0.745, 0.767, 0.765, 0.75 };
  static G4double P12[26] = { 1.0,  1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   0.98,  0.94,  0.845, 0.780, 0.753, 0.767, 0.765, 0.75 };
  static G4double P13[26] = { 1.0,  1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   0.96,  0.865, 0.809, 0.79,  0.765, 0.75 };

  KSCINFunction SFunction;
  G4double Pbar[13] = {0};
  Pbar[0] = SFunction.EXTERP(Eofp, P1, Energy, 26, 1);
  Pbar[1] = SFunction.EXTERP(Eofp, P2, Energy, 26, 1);
  Pbar[2] = SFunction.EXTERP(Eofp, P3, Energy, 26, 1);
  Pbar[3] = SFunction.EXTERP(Eofp, P4, Energy, 26, 1);
  Pbar[4] = SFunction.EXTERP(Eofp, P5, Energy, 26, 1);
  Pbar[5] = SFunction.EXTERP(Eofp, P6, Energy, 26, 1);
  Pbar[6] = SFunction.EXTERP(Eofp, P7, Energy, 26, 1);
  Pbar[7] = SFunction.EXTERP(Eofp, P8, Energy, 26, 1);
  Pbar[8] = SFunction.EXTERP(Eofp, P9, Energy, 26, 1);
  Pbar[9] = SFunction.EXTERP(Eofp, P10, Energy, 26, 1);
  Pbar[10] = SFunction.EXTERP(Eofp, P11, Energy, 26, 1);
  Pbar[11] = SFunction.EXTERP(Eofp, P12, Energy, 26, 1);
  Pbar[12] = SFunction.EXTERP(Eofp, P13, Energy, 26, 1);

  G4int channel=0;
  G4double running = G4UniformRand();

  for(G4int i=0; i<13; i++)
  {
    if(running <= Pbar[i]) break;
    channel++;
  }

  return channel;
}

G4int KSCINSelectChannel::Get12BChannel(G4double Energy)
{
  static G4double Ei[12] = { 14.75, 15.5, 16.5, 17.0, 18.0, 18.25, 19.0, 20.0, 21.0, 23.0, 25.0, 40.0 };
  static G4double Pgs[12] = { 1.0, 0.691, 0.468, 0.368, 0.287, 0.279, 0.246, 0.224, 0.215, 0.203, 0.198, 0.180 };
  static G4double P1ex[12] = { 1.0, 1.0, 0.85, 0.779, 0.658, 0.646, 0.592, 0.552, 0.53, 0.511, 0.502, 0.475 };
  static G4double P2ex[12] = { 1.0, 1.0, 1.0, 0.985, 0.904, 0.894, 0.857, 0.827, 0.808, 0.79, 0.782, 0.762 };
  static G4double P3ex[12] = { 1.0, 1.0, 1.0, 0.998, 0.976, 0.974, 0.966, 0.959, 0.955, 0.95, 0.947, 0.939 };

  KSCINFunction SFunction;
  G4double Pbar[4] = {0};
  Pbar[0] = SFunction.EXTERP(Ei, Pgs, Energy, 12, 1);
  Pbar[1] = SFunction.EXTERP(Ei, P1ex, Energy, 12, 1);
  Pbar[2] = SFunction.EXTERP(Ei, P2ex, Energy, 12, 1);
  Pbar[3] = SFunction.EXTERP(Ei, P3ex, Energy, 12, 1);

  G4int channel=0;
  G4double running = G4UniformRand();

  for(G4int i=0; i<4; i++)
  {
    if(running <= Pbar[i]) break;
    channel++;
  }

  return channel;
}

G4double KSCINSelectChannel::Get8LiExFrom12B(G4double Energy)
{
  G4int channel = 0;
  G4double ExLi8 = 0;
  G4double Li8pa = 10.002;

  static G4double E8Li12B[10] = { 0.0,0.981,2.255, 3.21, 5.4, 6.1, 6.53, 7.1, 9.0, 10.82 };
  static G4double Ei[28] = { 11.0,  11.4,  12.3,  13.3,  14.2,  15,  15.5,  16.5,  17.5,  18.5,  19.5,  20,  21,  22,  23,  24,  25,  26,  27,  28,  30,  32,  34,  36,  38,  40,  44,  48.0 };
  static G4double P1[28] = {  1.0,  .9815, .985,  .8606, .6478, .574,  .513,  .41, .341,  .288,  .3448, .338,  .315,  .28,   .25,   .226,  .215, .2066, .2004, .186,  .1582, .141,  .1235, .1087, .0933, .089, .079,  .0665 };
  static G4double P2[28] = {  1.0,   1.0,   1.0,  .9996, .9808, .899,  .813,  .66, .553,  .483,  .5268, .518,  .49,   .45,   .415,  .388,  .373, .3616, .3514, .333,  .3002, .275,  .2505, .2257, .1983, .179, .149,  .1115 };
  static G4double P3[28] = {  1.0,   1.0,   1.0,   1.0,  .9998, .989,  .983,  .95, .893,  .783,  .7798, .758,  .71,   .66,   .616,  .583,  .56, .5416, .5264, .502,  .4572, .42,   .3845, .3507, .3133, .284, .235,  .1815 };
  static G4double P4[28] = {  1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,  .984, .968,  .903,  .9048, .888,  .838,  .7843, .733,  .6943, .665, .6406, .6204, .591,  .5382, .494,  .4535, .4147, .3733, .338, .276,  .2115 };
  static G4double P5[28] = {  1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, .999,  .988,  .9798, .958,  .918,  .8773, .838,  .8093, .786, .7656, .7454, .715,  .6532, .595,  .5405, .4977, .4433, .4, .322,  .2445 };
  static G4double P6[28] = {  1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,  .994,  .9898, .973,  .947,  .9233, .903,  .8833, .866, .8486, .8284, .796,  .7294, .666,  .6075, .5557, .5033, .455, .366,  .2785 };
  static G4double P7[28] = {  1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,  .9998, .988,  .97,   .9553, .943,  .9313, .921, .9086, .8924, .863,  .7954, .73,   .6675, .6127, .5583, .507, .414,  .3235 };
  static G4double P8[28] = {  1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,  .998,  .99,   .9843, .978,  .9723, .9665, .9576, .9424, .913,  .8444, .777,  .7115, .6527, .5953, .542, .4433, .3475 };
  static G4double P9[28] = {  1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   1.0,   1.0,  .9998, .9985, .9973, .9947, .9886, .9754, .9472, .8804, .8152, .7495, .6897, .6303, .5762, .4733, .3755 };
  static G4double P10[28] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,  .9999, .9995, .998, .993,  .981,  .954,  .889,  .825,  .76,   .7,    .64,   .585, .48,   .38 };

  KSCINFunction SFunction;
  G4double Pbar[10] = {0};
  Pbar[0] = SFunction.EXTERP(Ei, P1, Energy, 28, 1);
  Pbar[1] = SFunction.EXTERP(Ei, P2, Energy, 28, 1);
  Pbar[2] = SFunction.EXTERP(Ei, P3, Energy, 28, 1);
  Pbar[3] = SFunction.EXTERP(Ei, P4, Energy, 28, 1);
  Pbar[4] = SFunction.EXTERP(Ei, P5, Energy, 28, 1);
  Pbar[5] = SFunction.EXTERP(Ei, P6, Energy, 28, 1);
  Pbar[6] = SFunction.EXTERP(Ei, P7, Energy, 28, 1);
  Pbar[7] = SFunction.EXTERP(Ei, P8, Energy, 28, 1);
  Pbar[8] = SFunction.EXTERP(Ei, P9, Energy, 28, 1);
  Pbar[9] = SFunction.EXTERP(Ei, P10, Energy, 28, 1);

  G4double running = G4UniformRand();

  for(G4int i=0; i<10; i++)
  {
    if(running <= Pbar[i]) break;
    channel++;
  }


  // Energy = Excitation Energy
  if( channel == 10 )
  {
    ExLi8 = E8Li12B[9];
    G4double Emax = Energy - 22.5;
    if( Emax <= 0 ) return ExLi8;
    G4double Ea = SFunction.GetAlphaEnergy2(Emax);
    ExLi8 = Energy - Ea - Li8pa;
  }
  else
  {
    ExLi8 = E8Li12B[channel];
  }

  return ExLi8;
}

G4double KSCINSelectChannel::Get8LiExFrom9Be(G4double Energy)
{
  G4int channel = 0;
  G4double ExLi8 = 0;
  G4double Li8pp = 16.888;

  static G4double E8Li9Be[10] = { 0.0,0.981,2.255, 3.21, 5.4, 6.1, 6.53, 7.1, 9.0, 10.82 };
  static G4double Ei[28] = { 17.9,  18.25,  19.2,  19.6,  20.15,  20.6,  22.35,  22.7,  23.05,  23.45,  24.15,  25,  25.9,  26.8,  27.7,  28.7,  30,  32,  34,  36,  28,  40,  42,  44,  46,  48,  50,  55 };
  static G4double P1[28] = { 1.0,  .99,   .67,   .629,  .585,  .551,  .514,  .497, .417,  .388,  .3367, .323,  .31,   .3042, .3042, .2822, .28, .236,  .195,  .151,  .113,  .08,   .056,  .038,  .025,  .0165, .0106, .003 };
  static G4double P2[28] = { 1.0,   1.0,   1.0,  .989,  .97,   .936,  .834,  .795, .697,  .655,  .5667, .525,  .483,  .4472, .4282, .3842, .358, .288,  .2295, .273,  .127,  .089,  .0616, .0415, .0271, .0177, .0113, .003 };
  static G4double P3[28] = { 1.0,   1.0,   1.0,   1.0,   1.0,  .991,  .93,   .908, .885,  .857,  .7847, .745,  .697,  .6472, .6102, .5442, .493, .386,  .2985, .22,   .158,  .109,  .0743, .0492, .0318, .0204, .0128, .003 };
  static G4double P4[28] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,  .998, .995,  .989,  .9687, .942,  .894,  .8352, .7702, .6962, .623, .484,  .3695, .27,   .193,  .1325, .0909, .0597, .0388, .0248, .0156, .0035 };
  static G4double P5[28] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,  .9976, .9917, .98,   .952,  .9142, .8672, .8062, .741, .594,  .4564, .335,  .241,  .1665, .1149, .0762, .0503, .0328, .021,  .0054 };
  static G4double P6[28] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,  .998,  .992,  .977,  .9562, .9292, .8922, .841, .697,  .5485, .407,  .294,  .2045, .1419, .0947, .0628, .0416, .0268, .0074 };
  static G4double P7[28] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,  .998,  .992,  .9822, .9687, .9462, .908, .769,  .6135, .46,   .335,  .2363, .1659, .1127, .0758, .0511, .0336, .0104 };
  static G4double P8[28] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   1.0,   1.0,  .9997, .9967, .9882, .966, .8375, .6815, .518,  .381,  .2713, .1916, .1307, .0878, .0591, .0386, .012 };
  static G4double P9[28] = { 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,  .9997, .991, .8855, .7395, .576,  .431,  .3108, .2216, .1532, .1044, .0711, .0471, .0153 };
  static G4double P10[28] = {1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0, 1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,   1.0,  .992, .8917, .7532, .5925, .447,  .3252, .2336, .1627, .1114, .0759, .0501, .0163 };

  KSCINFunction SFunction;
  G4double Pbar[10] = {0};
  Pbar[0] = SFunction.EXTERP(Ei, P1, Energy, 28, 1);
  Pbar[1] = SFunction.EXTERP(Ei, P2, Energy, 28, 1);
  Pbar[2] = SFunction.EXTERP(Ei, P3, Energy, 28, 1);
  Pbar[3] = SFunction.EXTERP(Ei, P4, Energy, 28, 1);
  Pbar[4] = SFunction.EXTERP(Ei, P5, Energy, 28, 1);
  Pbar[5] = SFunction.EXTERP(Ei, P6, Energy, 28, 1);
  Pbar[6] = SFunction.EXTERP(Ei, P7, Energy, 28, 1);
  Pbar[7] = SFunction.EXTERP(Ei, P8, Energy, 28, 1);
  Pbar[8] = SFunction.EXTERP(Ei, P9, Energy, 28, 1);
  Pbar[9] = SFunction.EXTERP(Ei, P10, Energy, 28, 1);

  G4double running = G4UniformRand();

  for(G4int i=0; i<10; i++)
  {
    if(running <= Pbar[i]) break;
    channel++;
  }


  // Energy = Excitation Energy
  if( channel == 10 )
  {
    ExLi8 = E8Li9Be[9];
    G4double Emax = Energy - 29.4;
    if( Emax <= 0 ) return ExLi8;
    G4double Ehat = Emax + 5;
    G4double Ep = SFunction.GetProtonEnergy(Emax, Ehat);
    ExLi8 = Energy - Ep - Li8pp;
  }
  else
  {
    ExLi8 = E8Li9Be[channel];
  }

  return ExLi8;
}

G4double KSCINSelectChannel::GetProbProtDecay(G4double Energy)
{
  static G4double Ex9[14] = { 16.89*MeV, 17.11*MeV, 17.33*MeV, 18.1*MeV, 18.7*MeV, 18.94*MeV, 19.7*MeV, 19.94*MeV, 21.1*MeV, 26.0*MeV, 32.0*MeV, 38.6*MeV, 44.0*MeV, 51.3*MeV };
  static G4double Pprot[14] = { 0.0, 0.000036, 0.0134, 0.0484, 0.1226, 0.0965, 0.156, 0.1237, 0.2, 0.22, 0.175, 0.18, 0.2, 0.25 };

  KSCINFunction SFunction;
  return SFunction.EXTERP(Ex9, Pprot, Energy, 14, 1);
}

G4double KSCINSelectChannel::GetProbPP2P(G4double Energy)
{
  // This is come from NPX.FOR
  static G4double Ex12B[18] = { 14.1*MeV, 14.45*MeV, 15.06*MeV,  16.0*MeV,  16.8*MeV,  18.0*MeV,  19.2*MeV, 20.0*MeV, 22.0*MeV, 24.0*MeV, 25.6*MeV, 27.6*MeV, 29.4*MeV, 32.4*MeV, 34.6*MeV, 36.4*MeV, 39.0*MeV, 45.0*MeV };
  static G4double  PP2P[18] = { 0.0,0.0012, 0.0039, 0.011, 0.019, 0.032, 0.042, 0.05, 0.068, 0.085, 0.1, 0.13, 0.17, 0.24, 0.30, 0.35, 0.40, 0.42 };

  KSCINFunction SFunction;
  return SFunction.EXTERP( Ex12B, PP2P, Energy, 18, 1 );
}

G4double KSCINSelectChannel::GetProbPpalpha(G4double Energy)
{
  // This is come from NPX.FOR
  static G4double Ex12B1[12] = { 10.003*MeV, 10.14*MeV, 11.4*MeV, 12.5*MeV, 13.6*MeV, 19.6*MeV, 22.0*MeV, 26.0*MeV, 30.0*MeV, 38.0*MeV, 50.0*MeV, 100.0*MeV };
  static G4double Ppalpha[12] = { 0.0, 0.00036, 0.047, 0.1, 0.15, 0.15, 0.1, 0.075, 0.048, 0.03, 0.024, 0.018 };

  KSCINFunction SFunction;
  return SFunction.EXTERP( Ex12B1, Ppalpha, Energy, 12, 1 );
}
