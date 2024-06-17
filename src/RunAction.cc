#include "RunAction.hh"
#include "EventAction.hh"
#include "G4EventManager.hh"
#include "DetectorConstruction.hh"

#include "G4UIcommand.hh"
#include "G4UnitsTable.hh"
#include "G4SystemOfUnits.hh"

RunAction::RunAction()
  :G4UserRunAction()
{
  G4AnalysisManager* analysisManager = G4AnalysisManager::Instance();

  // Open an output file
  G4String fileName = "output.root";
  analysisManager->OpenFile(fileName);

  G4cout << "Using " << analysisManager->GetType() << G4endl;

  analysisManager->SetVerboseLevel(1);
  analysisManager->SetFirstHistoId(0); // default is 0
}

RunAction::~RunAction()
{
  delete G4AnalysisManager::Instance();
}

void RunAction::BeginOfRunAction(const G4Run* )
{
  EventAction* eventAction = (EventAction*) G4EventManager::GetEventManager()->GetUserEventAction();
  eventAction->ResetReactions();

  G4AnalysisManager* analysisManager = G4AnalysisManager::Instance();

  analysisManager -> CreateNtuple("event", "");
  analysisManager -> CreateNtupleIColumn("eventID");
  analysisManager -> CreateNtupleDColumn("totalLight");
  analysisManager -> FinishNtuple();

  analysisManager->CreateH1("histResponse","Light Output Response", 1000, 0, 200); // 1000 bins (0~200)
  analysisManager->SetH1XAxisTitle(0, "Light Output (MeVee)");
  analysisManager->SetH1YAxisTitle(0, "Counts");
}

void RunAction::EndOfRunAction(const G4Run* theRun)
{
  G4AnalysisManager* analysisManager = G4AnalysisManager::Instance();

  analysisManager->Write();
  analysisManager->CloseFile();

  G4int NumberOfNeutrons = theRun->GetNumberOfEvent();
  analysisManager->ScaleH1( 0, G4double( 1./(NumberOfNeutrons*analysisManager->GetH1Width(0)) ) );

  EventAction* eventAction = (EventAction*) G4EventManager::GetEventManager()->GetUserEventAction();
  eventAction->ReportAllReactions(true);
}
