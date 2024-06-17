#include "KSCINAngularDistribution.hh"
#include "KSCINFunction.hh"

#include "Randomize.hh"
#include "globals.hh"

void KSCINAngularDistribution::GetNAlphaArray(G4double Energy, G4double* Array)
{
  static G4double En[10] = {8, 8.64, 8.99, 9.22, 9.41, 9.83, 11.5, 13.9, 14.1, 15.6};
  static G4double B1[10] = { 0.2447, 0.226, -0.1538, -0.1006, -0.1708, -0.04401, 0.06217, 0.1525, 0.24192, 0.06217 };
  static G4double B2[10] = { 0.07407, -0.1602, 0.06007, 0.1265, 0.1833, 0.1678, -0.058, 0.01694, 0.10631, -0.058 };
  static G4double B3[10] = { 0.04101, -0.0905, 0.00231, 0.0048, 0.02966, 0.01752, -0.0324, -0.00457, 0.05494, -0.03239 };
  static G4double B4[10] = { 0.0236, 0.02001, 0.08777, 0.138, 0.1263, 0.04874, 0.0497, 0.04144, 0.09454, 0.04966 };
  static G4double B5[10] = { 0.0, 0.02022, 0.0, 0.00375, -0.01591, -0.105, 0.0259, 0.05025, 0.07588, 0.02585 };
  static G4double B6[10] = { 0.0, 0.0, 0.0, 0.01643, 0.03383, -0.0293, -0.02105, -0.0102, 0.015443, -0.02105 };

  KSCINFunction SFunction;
  Array[0] = SFunction.EXTERP(En, B1, Energy, 10, 1);
  Array[1] = SFunction.EXTERP(En, B2, Energy, 10, 1);
  Array[2] = SFunction.EXTERP(En, B3, Energy, 10, 1);
  Array[3] = SFunction.EXTERP(En, B4, Energy, 10, 1);
  Array[4] = SFunction.EXTERP(En, B5, Energy, 10, 1);
  Array[5] = SFunction.EXTERP(En, B6, Energy, 10, 1);
}

void KSCINAngularDistribution::GetNTArray(G4double Energy, G4double* Array)
{
  static G4double En[3] = {27.4, 39.7, 60.7};

  static G4double B1[3] = { 0.42035, 0.3074, 0.3681 };
  static G4double B2[3] = { 0.209, 0.1459, 0.1619 };
  static G4double B3[3] = { 0.0925, 0.1106, 0.1018 };
  static G4double B4[3] = { 0.03296, 0.0228, 0.03733 };
  static G4double B5[3] = { 0.01292, -0.01512, -0.00044 };
  static G4double B6[3] = { 0.00382, -0.00692, -0.00318 };

  KSCINFunction SFunction;
  Array[0] = SFunction.EXTERP(En, B1, Energy, 3, 1);
  Array[1] = SFunction.EXTERP(En, B2, Energy, 3, 1);
  Array[2] = SFunction.EXTERP(En, B3, Energy, 3, 1);
  Array[3] = SFunction.EXTERP(En, B4, Energy, 3, 1);
  Array[4] = SFunction.EXTERP(En, B5, Energy, 3, 1);
  Array[5] = SFunction.EXTERP(En, B6, Energy, 3, 1);
}

void KSCINAngularDistribution::GetN3HeArray(G4double Energy, G4double* Array)
{
  static G4double En[3] = {27.4, 39.7, 60.7};
  static G4double B1[3] = { 0.4204, 0.4207, 0.3993 };
  static G4double B2[3] = { 0.209, 0.1761, 0.1569 };
  static G4double B3[3] = { 0.0925, 0.046,  0.09874 };
  static G4double B4[3] = { 0.033, 0.0234, 0.04945 };
  static G4double B5[3] = { 0.001,  0.00243,0.01223 };
  static G4double B6[3] = { 0.004, 0.01271,0.00558 };

  KSCINFunction SFunction;
  Array[0] = SFunction.EXTERP(En, B1, Energy, 3, 1);
  Array[1] = SFunction.EXTERP(En, B2, Energy, 3, 1);
  Array[2] = SFunction.EXTERP(En, B3, Energy, 3, 1);
  Array[3] = SFunction.EXTERP(En, B4, Energy, 3, 1);
  Array[4] = SFunction.EXTERP(En, B5, Energy, 3, 1);
  Array[5] = SFunction.EXTERP(En, B6, Energy, 3, 1);
}
