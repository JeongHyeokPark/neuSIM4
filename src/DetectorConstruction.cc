#include "DetectorConstruction.hh"

#include "G4MaterialPropertiesTable.hh"
#include "G4MaterialPropertyVector.hh"

#include "G4RunManager.hh"
#include "G4UniformMagField.hh"
#include "G4FieldManager.hh"
#include "G4TransportationManager.hh"
#include "G4SubtractionSolid.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4Element.hh"
#include "G4Material.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4VisAttributes.hh"
#include "G4Color.hh"
#include "G4RotationMatrix.hh"
#include "G4Ellipsoid.hh"

#include "G4DataInterpolation.hh"

#include "G4LogicalBorderSurface.hh"
#include "G4OpticalSurface.hh"

#include "G4UnionSolid.hh"
#include "G4Trd.hh"
#include "G4Trap.hh"
#include "G4Orb.hh"
#include "G4Cons.hh"

using namespace CLHEP;

DetectorConstruction::DetectorConstruction( G4String DetType, std::vector< G4double > detSize, std::vector< G4String > detUnit, G4double dist, G4String dist_unit )
  : G4VUserDetectorConstruction()
{

  nist = G4NistManager::Instance();

  if( DetType == "Cylinder" ) 
  {
    IsCylinder = true;

    G4double sizes[2];
    for( G4int i=0; i<2; i++ )
    {
      if( detUnit[i] == "mm" ) sizes[i] = detSize[i] * mm;
      if( detUnit[i] == "cm" ) sizes[i] = detSize[i] * cm;
      if( detUnit[i] == "m"  ) sizes[i] = detSize[i] *  m;
    }
    fRadius = sizes[0];
    fLength = sizes[1];
  }
  if( DetType == "Bar" ) 
  {
    IsBar = true;

    G4double sizes[3];
    for( G4int i=0; i<3; i++ )
    {
      if( detUnit[i] == "mm" ) sizes[i] = detSize[i] * mm;
      if( detUnit[i] == "cm" ) sizes[i] = detSize[i] * cm;
      if( detUnit[i] == "m"  ) sizes[i] = detSize[i] *  m;
    }
    fBoxX = sizes[0];
    fBoxY = sizes[1];
    fBoxZ = sizes[2];
  }

  G4double distance = 0;
  if( dist_unit == "mm" ) distance = dist * mm;
  if( dist_unit == "cm" ) distance = dist * cm;
  if( dist_unit == "m"  ) distance = dist *  m;
  fDistFromTarget = distance;

}

DetectorConstruction::~DetectorConstruction()
{
}

G4VPhysicalVolume* DetectorConstruction::Construct()
{  
  //Elements
  elH = new G4Element("H", "H", 1., 1.*g/mole);
  elC = new G4Element("C", "C", 6., 12.*g/mole);
  elN = new G4Element("N", "N", 7., 14.00674*g/mole);
  elO = new G4Element("O", "O", 8., 15.9994*g/mole);

  NE213 = new G4Material("NE213", 0.8742*g/cm3, 2, kStateLiquid);
  NE213 -> AddElement(elH, 4833);
  NE213 -> AddElement(elC, 3984);

  PyrexGlass = nist -> FindOrBuildMaterial("G4_Pyrex_Glass");


  // World
  //G4Material* world_mat = nist -> FindOrBuildMaterial("G4_AIR"); //World material is AIR NOT USE FOR NOW
  G4double world_size = 40*m;

  G4double density;
  density = universe_mean_density;

  Vacuum = new G4Material("Vacuum", density, 2);
  Vacuum -> AddElement(elN, .7);
  Vacuum -> AddElement(elO, .3);

  // Total World
  G4Box* solidWorld = new G4Box("World", 0.5*world_size, 0.5*world_size, 0.5*world_size);
  logicWorld = new G4LogicalVolume(solidWorld, Vacuum, "World");
  logicWorld->SetVisAttributes( G4VisAttributes::GetInvisible() );
  G4VPhysicalVolume* physWorld = new G4PVPlacement(0, G4ThreeVector(), logicWorld, "World", 0, false, -1, true);


  // -----------------------------------------------------
  // Detector
  G4double HeightNE213 = fLength;
  G4double RadiusNE213 = fRadius;

  G4LogicalVolume* logicNE213= nullptr;
  G4PVPlacement* pvNE213= nullptr;

  //NE213 - Cylinder
  if( IsCylinder )
  {
    G4Tubs* NE213Tub = new G4Tubs("NE213Tub", 0, RadiusNE213, HeightNE213/2, 0*deg, 360*deg);
    logicNE213 = new G4LogicalVolume(NE213Tub, NE213, "NE213Tub");
    pvNE213 = new G4PVPlacement(0, G4ThreeVector(0,0,fDistFromTarget+HeightNE213/2), logicNE213, "NE213Tub", logicWorld, false, 20, true);

    G4OpticalSurface* opNE213Surface = new G4OpticalSurface("NE213Surface");
    opNE213Surface->SetType(dielectric_dielectric);
    opNE213Surface->SetFinish(ground);
    opNE213Surface->SetModel(unified);

    G4LogicalBorderSurface* NE213Surface = new G4LogicalBorderSurface("NE213Surface", pvNE213,physWorld,opNE213Surface);

    G4OpticalSurface* opticalSurface = dynamic_cast <G4OpticalSurface*> (NE213Surface->GetSurface(pvNE213,physWorld)-> GetSurfaceProperty());
    if (opticalSurface) opticalSurface->DumpInfo();

    return physWorld;
  }


  // LANA in FRIB
  // NE213 + Pyrex Box
  G4double boxX = fBoxX;
  G4double boxY = fBoxY;
  G4double boxZ = fBoxZ;
  G4double boxThickness = 0.6*cm;

  G4Box* NE213Box = new G4Box("NE213Box", 0.5*(boxX-boxThickness), 0.5*(boxY-boxThickness), 0.5*(boxZ-boxThickness));
  logicNE213 = new G4LogicalVolume(NE213Box, NE213, "NE213Box");

  G4Box* outerBox = new G4Box("Outer Box",boxX/2.,boxY/2.,boxZ/2.);
  G4Box* innerBox = new G4Box("Inner Box",(boxX-boxThickness)/2.,(boxY-boxThickness)/2.,(boxZ-boxThickness)/2.); // Full covered by Pyrex Glass
  G4SubtractionSolid *PyrexBox = new G4SubtractionSolid("PyrexBox",outerBox,innerBox);
  G4LogicalVolume* logicPyrex = new G4LogicalVolume(PyrexBox, PyrexGlass, "PyrexBox");

  if( IsBar )
  {
    pvNE213 = new G4PVPlacement(0, G4ThreeVector(0,0,fDistFromTarget+boxZ/2), logicNE213, "NE213Box", logicWorld, false, 200, true);
    new G4PVPlacement(0, G4ThreeVector(0,0,fDistFromTarget+boxZ/2), logicPyrex, "PyrexBox", logicWorld, false, 300, true);
  }


  return physWorld;
}

