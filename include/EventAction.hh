#ifndef EventAction_h
#define EventAction_h 1

//#include "Data.hh"

#include "G4UserEventAction.hh"
#include "G4ThreeVector.hh"
#include "globals.hh"
#include "G4AnalysisManager.hh"

class G4Event;

class EventAction : public G4UserEventAction
{
  public: // Without description

    EventAction( G4double resolutionA, G4double resolutionB, G4double resolutionC );
    virtual ~EventAction();

    virtual void BeginOfEventAction(const G4Event*);
    virtual void   EndOfEventAction(const G4Event*);

    void AccumulateLights( G4double val ) { fTotalLight += val; }

    void AddHydrogenReaction() { fHydrogen++; }
    void AddCarbonElasticReaction() { fCarbonElastic++; }
    void AddCarbonInelasticReaction() { fCarbonInelastic++; }
    void AddCarbonNAReaction() { fCarbonNA++; }
    void AddCarbonN3AReaction() { fCarbonN3A++; }
    void AddCarbonNPReaction() { fCarbonNP++; }
    void AddCarbonNNPReaction() { fCarbonNNP++; }
    void AddCarbonNDReaction() { fCarbonND++; }
    void AddCarbonNTReaction() { fCarbonNT++; }
    void AddCarbon2NReaction() { fCarbon2N++; }
    void AddCarbon3HeReaction() { fCarbon3He++; }
    void AddQMDReaction() { fQMDReaction++; }

    void ResetReactions();
    void ReportAllReactions( G4bool verbose );

    void CountEscapedProton() { fEscapedProton++; }
    void CountEscapedDeuteron() { fEscapedDeuteron++; }
    void CountEscapedParticles() { fEscapedParticles++; }

    void EnergyDeposit( G4double edep ) { fTotalEdep += edep; }

    void SetVirtexEnergy(G4double val) { fEn = val; } 
    G4double GetVirtexEnergy() { return fEn; }

    G4int GetEventID() { return fEventID; }

    G4bool GetKSCINswitch() { return fKSCIN; }
    void SetKSCINswitch( G4bool val ) { fKSCIN = val; }

  private:
    EventAction & operator=(const EventAction &right);
    EventAction(const EventAction&);

    std::vector< G4double > fResolutions;

    G4double fTotalEdep = 0;
    G4double fEn = 0;
    G4double fTotalLight = 0;

    G4int fHydrogen = 0;
    G4int fCarbonElastic = 0;
    G4int fCarbonInelastic = 0;
    G4int fCarbonNA = 0;
    G4int fCarbonN3A = 0;
    G4int fCarbonNP = 0;
    G4int fCarbonNNP = 0;
    G4int fCarbonND = 0;
    G4int fCarbonNT = 0;
    G4int fCarbon2N = 0;
    G4int fCarbon3He = 0;
    G4int fQMDReaction = 0;

    G4int fEscapedProton = 0;
    G4int fEscapedDeuteron = 0;
    G4int fEscapedParticles = 0;

    G4int fEventID = 0;

    G4bool fKSCIN = true;

};
#endif
