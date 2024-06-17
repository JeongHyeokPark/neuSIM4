#include "EventAction.hh"

#include "G4Event.hh"
#include "G4RunManager.hh"
#include "G4SDManager.hh"
#include "G4PhysicalConstants.hh"
#include "G4DataInterpolation.hh"

#include "g4root.hh"

using namespace CLHEP;
EventAction::EventAction( G4double resolutionA, G4double resolutionB, G4double resolutionC )
{
  fResolutions.push_back( resolutionA );
  fResolutions.push_back( resolutionB );
  fResolutions.push_back( resolutionC );
}

EventAction::~EventAction()
{
}

void EventAction::BeginOfEventAction(const G4Event* evt)
{
  fEventID = evt->GetEventID();
  fTotalLight = 0.;

  if( fEventID%10000 == 0 ) G4cout << fEventID << " Running." << G4endl;
}

void EventAction::EndOfEventAction(const G4Event* evt)
{
  G4int eventID = evt->GetEventID();

  G4AnalysisManager* analysisManager = G4AnalysisManager::Instance();

  G4double resA = fResolutions[0];
  G4double resB = fResolutions[1];
  G4double resC = fResolutions[2];

  G4double sigma = std::sqrt( resA*resA*fTotalLight*fTotalLight + resB*resB*fTotalLight + resC*resC )/2.355; // FWHM to sigma
  G4double final_light = G4RandGauss::shoot( fTotalLight, sigma );

  analysisManager->FillNtupleIColumn( 0, eventID );
  analysisManager->FillNtupleDColumn( 1, final_light );
  analysisManager->FillH1( 0, final_light );
}

void EventAction::ReportAllReactions( G4bool verbose )
{
  if( !verbose ) return;

  G4cout << "------------------------ Start Reporting Total Reactions ------------------------" << G4endl; 
  G4cout << "Number of 1H(n,p) Elastic Reaction = " << fHydrogen << G4endl;
  G4cout << "Number of 12C(n,n)12C Elastic Reaction = " << fCarbonElastic << G4endl;
  G4cout << "Number of 12C(n,n'gamma)12C Reaction = " << fCarbonInelastic << G4endl;
  G4cout << "Number of 12C(n,a)9Be Reaction = " << fCarbonNA << G4endl;
  G4cout << "Number of 12C(n,n'3a) Reaction = " << fCarbonN3A << G4endl;
  G4cout << "Number of 12C(n,p)12B Reaction = " << fCarbonNP << G4endl;
  G4cout << "Number of 12C(n,np)11B Reaction = " << fCarbonNNP << G4endl;
  G4cout << "Number of 12C(n,d)11B Reaction = " << fCarbonND << G4endl;
  G4cout << "Number of 12C(n,t)10B Reaction = " << fCarbonNT << G4endl;
  G4cout << "Number of 12C(n,2n)11C Reaction = " << fCarbon2N << G4endl;
  G4cout << "Number of 12C(n,3He)10Be Reaction = " << fCarbon3He << G4endl;
  G4cout << "Number of QMD Reaction = " << fQMDReaction << G4endl;
  G4cout << G4endl;
  G4cout << "Number of Escaped Proton = " << fEscapedProton << G4endl;
  G4cout << "Number of Escaped Deuteron = " << fEscapedDeuteron << G4endl;
  G4cout << "------------------------- End Reporting Total Reactions -------------------------" << G4endl; 
}

void EventAction::ResetReactions()
{
  fHydrogen = 0;
  fCarbonElastic = 0;
  fCarbonInelastic = 0;
  fCarbonNA = 0;
  fCarbonN3A = 0;
  fCarbonNP = 0;
  fCarbonNNP = 0;
  fCarbonND = 0;
  fCarbonNT = 0;
  fCarbon2N = 0;
  fCarbon3He = 0;
  fQMDReaction = 0;

  fEscapedProton = 0;
  fEscapedDeuteron = 0;
}
