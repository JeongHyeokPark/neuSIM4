#ifndef DETECTORCONSTRUCTION_HH
#define DETECTORCONSTRUCTION_HH

#include "G4VUserDetectorConstruction.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4RotationMatrix.hh"
#include "globals.hh"

using namespace CLHEP;

class G4VPhysicalVolume;
class G4LogicalVolume;

class DetectorConstruction : public G4VUserDetectorConstruction
{
  public:
    DetectorConstruction( G4String DetType, std::vector< G4double > detSize, std::vector< G4String > detUnit, G4double dist, G4String dist_unit );
    virtual ~DetectorConstruction();

    virtual G4VPhysicalVolume* Construct();

    void SetRadius(G4double val) { if(val > 0 && val != fRadius) fRadius = val; };
    void SetLength(G4double val) { if(val > 0 && val != fLength) fLength = val; };

  private:
    G4double fDistFromTarget = 0;

    G4Material* Vacuum;
    G4Material* NE213;
    G4Material* PyrexGlass;

    G4NistManager* nist;
    G4Element* elH; G4Element* elC; G4Element* elN; G4Element* elO;

    G4LogicalVolume* logicWorld;

    G4bool IsCylinder = false;
    G4bool IsBar = false;

    G4double fRadius = 0;
    G4double fLength = 0;

    G4double fBoxX = 0;
    G4double fBoxY = 0;
    G4double fBoxZ = 0;


};

#endif
