#include "globals.hh"
#include <sstream>

#include "G4RunManager.hh"
#include "G4VisExecutive.hh"
#include "G4UImanager.hh"
#include "G4UIExecutive.hh"
#include "G4ParticleDefinition.hh"
#include "G4IonTable.hh"
#include "G4ProcessManager.hh"
#include "G4UIterminal.hh"
#include "G4UItcsh.hh"
#include "G4EmStandardPhysics.hh"
#include "QGSP_BIC.hh"

#include "PhysicsList.hh"
#include "DetectorConstruction.hh"
#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"
#include "SteppingAction.hh"
#include "EventAction.hh"
#include "TrackingAction.hh"

#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

using namespace std;

int main(int argc, char** argv)
{

  // Determine Neutron Energy
  G4int nEvents = 0;
  G4double neutronEnergy = 0.;

  G4String DetType = "";
  std::vector< G4double > DetSize; std::vector< G4String > DetUnit;

  G4double distance; G4String distance_unit;

  G4double resolutionA, resolutionB, resolutionC;

  G4bool PSDOption = true;

  G4String theModel = "INCL";
  G4double SwitchMinEnergy = 80*MeV;
  G4double SwitchMaxEnergy = 110*MeV;
  G4String energy_unit;

  G4String dummy;
  G4String inputFileName = argv[1];
  ifstream inputFile( inputFileName );
  while( !inputFile.eof() )
  {
    inputFile >> dummy >> nEvents;
    if( inputFile.eof() ) break;
    inputFile >> dummy >> neutronEnergy;
    if( inputFile.eof() ) break;

    inputFile >> dummy >> DetType;
    if( inputFile.eof() ) break;

    if( DetType == "Cylinder" )
    {
      G4String det_unit;
      G4double det_size;

      inputFile >> dummy >> det_size >> det_unit;
      if( inputFile.eof() ) break;
      DetSize.push_back(det_size);
      DetUnit.push_back(det_unit);

      inputFile >> dummy >> det_size >> det_unit;
      if( inputFile.eof() ) break;
      DetSize.push_back(det_size);
      DetUnit.push_back(det_unit);
    }
    if( DetType == "Bar" )
    {
      G4String det_unit;
      G4double det_size;

      inputFile >> dummy >> det_size >> det_unit; // Bar Length in X
      if( inputFile.eof() ) break;
      DetSize.push_back(det_size);
      DetUnit.push_back(det_unit);

      inputFile >> dummy >> det_size >> det_unit; // Bar Length in Y
      if( inputFile.eof() ) break;
      DetSize.push_back(det_size);
      DetUnit.push_back(det_unit);

      inputFile >> dummy >> det_size >> det_unit; // Bar Length in Z
      if( inputFile.eof() ) break;
      DetSize.push_back(det_size);
      DetUnit.push_back(det_unit);
    }

    inputFile >> dummy >> distance >> distance_unit;
    if( inputFile.eof() ) break;

    inputFile >> dummy >> resolutionA;
    if( inputFile.eof() ) break;
    inputFile >> dummy >> resolutionB;
    if( inputFile.eof() ) break;
    inputFile >> dummy >> resolutionC;
    if( inputFile.eof() ) break;

    inputFile >> dummy >> PSDOption;
    if( inputFile.eof() ) break;

    inputFile >> dummy >> theModel;
    if( inputFile.eof() ) break;
    inputFile >> dummy >> SwitchMinEnergy >> energy_unit;
    if( inputFile.eof() ) break;
    inputFile >> dummy >> SwitchMaxEnergy >> energy_unit;
    if( inputFile.eof() ) break;
  }



  G4RunManager* runManager = new G4RunManager;
  DetectorConstruction* det = new DetectorConstruction( DetType, DetSize, DetUnit, distance, distance_unit );
  runManager -> SetUserInitialization( det );
  runManager -> SetUserInitialization(new PhysicsList( PSDOption, theModel, SwitchMinEnergy, SwitchMaxEnergy ));
  runManager -> SetUserAction(new RunAction());
  runManager -> SetUserAction(new PrimaryGeneratorAction((G4double) neutronEnergy));
  runManager -> SetUserAction(new EventAction( resolutionA, resolutionB, resolutionC ));
  runManager -> SetUserAction(new TrackingAction());
  runManager -> SetUserAction(new SteppingAction( PSDOption ));
  runManager -> Initialize();


  G4VisManager* visManager = new G4VisExecutive;
  visManager -> Initialize();
  G4UImanager* UImanager = G4UImanager::GetUIpointer();


  if(argc > 2)
  {
    G4String command = "/control/execute ";
    G4String fileName = argv[2];
    UImanager -> ApplyCommand(command+fileName);
  }
  else if(argc <= 2) 
  {
    //G4UIExecutive* ui = new G4UIExecutive(argc, argv);
    auto ui = new G4UIterminal(new G4UItcsh);
    UImanager -> ApplyCommand("/control/execute vis.mac");
    ui -> SessionStart();
    delete ui;
  }

  delete visManager;
  delete runManager;
  return 0;
}
