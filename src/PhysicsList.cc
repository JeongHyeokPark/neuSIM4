#include "PhysicsList.hh"
#include "G4ParticleTypes.hh"

#include "G4ParticleDefinition.hh"
#include "G4ProcessManager.hh"

#include "G4EmProcessOptions.hh"
#include "G4ProductionCutsTable.hh"
#include "G4FastSimulationManagerProcess.hh"
#include "G4Region.hh"
#include "G4RegionStore.hh"
#include "G4ExtDEDXTable.hh"

#include "G4Cerenkov.hh"
#include "G4Scintillation.hh"
#include "G4OpAbsorption.hh"
#include "G4OpRayleigh.hh"
#include "G4OpMieHG.hh"
#include "G4OpBoundaryProcess.hh"
#include "G4HadronicInteractionRegistry.hh"
#include "G4VPreCompoundModel.hh"
#include "G4INCLXXInterface.hh"

#include "G4LossTableManager.hh"

#include "G4PhysicsListHelper.hh"
#include "G4GammaGeneralProcess.hh"

#include "G4EmStandardPhysics_option3.hh"
#include "G4EmStandardPhysics.hh"
#include "G4EmLivermorePhysics.hh"
#include "G4EmPenelopePhysics.hh"
#include "G4EmDNAPhysics.hh"
#include "G4PenelopePhotoElectricModel.hh"

#include "G4ionIonisation.hh"
#include "G4PhotoElectricEffect.hh"
#include "G4LivermorePhotoElectricModel.hh"
#include "G4LivermoreComptonModel.hh"
#include "G4GammaConversion.hh"
#include "G4LivermoreGammaConversionModel.hh"
#include "G4RayleighScattering.hh"
#include "G4LivermoreRayleighModel.hh"
#include "G4eMultipleScattering.hh"
#include "G4eIonisation.hh"
#include "G4LivermoreIonisationModel.hh"
#include "G4eBremsstrahlung.hh"
#include "G4LivermoreBremsstrahlungModel.hh"
#include "G4hMultipleScattering.hh"
#include "G4IonParametrisedLossModel.hh"
#include "G4ComptonScattering.hh"
#include "G4UniversalFluctuation.hh"
#include "G4NuclearStopping.hh"
#include "G4CoulombScattering.hh"
#include "G4MuMultipleScattering.hh"
#include "G4MuIonisation.hh"
#include "G4hIonisation.hh"
#include "G4hPairProduction.hh"
#include "G4WentzelVIModel.hh"
#include "G4eplusAnnihilation.hh"
#include "G4hBremsstrahlung.hh"
#include "G4MuPairProduction.hh"
#include "G4MuBremsstrahlung.hh"

// cross sections
#include "G4BGGNucleonElasticXS.hh"
#include "G4BGGNucleonInelasticXS.hh"
#include "G4BGGPionElasticXS.hh"
#include "G4BGGPionInelasticXS.hh"
#include "G4ParticleHPThermalScatteringData.hh"
#include "G4PionPlusInelasticProcess.hh"
#include "G4PionMinusInelasticProcess.hh"
#include "G4PiNuclearCrossSection.hh"
#include "G4ChipsPionPlusElasticXS.hh"
#include "G4ChipsPionPlusInelasticXS.hh"
#include "G4ChipsPionMinusElasticXS.hh"
#include "G4ChipsPionMinusInelasticXS.hh"
#include "G4NeutronElasticXS.hh"
#include "G4NeutronInelasticXS.hh"
#include "G4CrossSectionDataSetRegistry.hh"

#include "G4HadronElasticProcess.hh"
#include "G4IonInelasticProcess.hh"
#include "G4NeutronInelasticProcess.hh"
#include "G4HadronFissionProcess.hh"
#include "G4HadronCaptureProcess.hh"
#include "G4NeutronInelasticCrossSection.hh"
#include "G4ParticleHPElasticData.hh"
#include "G4ParticleHPInelasticData.hh"
#include "G4ComponentGGNuclNuclXsc.hh"
#include "G4VCrossSectionDataSet.hh"
#include "G4CrossSectionElastic.hh"
#include "G4CrossSectionInelastic.hh"
#include "G4ChipsProtonInelasticXS.hh"
#include "G4IonsShenCrossSection.hh"


// KSCIN Models
#include "KSCINModelElastic.hh"
#include "KSCINModelInelastic.hh"
#include "KSCINInelasticCrossSection.hh"
#include "KSCINElasticCrossSection.hh"
#include "NxQMDReaction.hh"

// models
#include "G4CascadeInterface.hh"
#include "G4TheoFSGenerator.hh"
#include "G4GeneratorPrecompoundInterface.hh"
#include "G4ExcitationHandler.hh"
#include "G4PreCompoundModel.hh"
#include "G4QGSMFragmentation.hh"
#include "G4QGSParticipants.hh"
#include "G4QGSModel.hh"
#include "G4ParticleHPElastic.hh"
#include "G4ParticleHPThermalScattering.hh"
#include "G4ParticleHPInelastic.hh"
#include "G4BinaryLightIonReaction.hh"
#include "G4BinaryCascade.hh"
#include "G4ChipsElasticModel.hh"
#include "G4NuclNuclDiffuseElastic.hh"
#include "G4LFission.hh"

// Baryons
#include "G4Proton.hh"
#include "G4Neutron.hh"

// Nuclei
#include "G4Deuteron.hh"
#include "G4Triton.hh"
#include "G4Alpha.hh"
#include "G4GenericIon.hh"

#include "G4Gamma.hh"
#include "G4OpticalPhoton.hh"

// leptons
#include "G4MuonPlus.hh"
#include "G4MuonMinus.hh"
#include "G4NeutrinoMu.hh"

#include "G4Electron.hh"
#include "G4Positron.hh"
#include "G4NeutrinoE.hh"
#include "G4KaonPlus.hh"
#include "G4KaonMinus.hh"

#include "G4Geantino.hh"
#include "G4ShortLivedConstructor.hh"
#include "G4BaryonConstructor.hh"
#include "G4MesonConstructor.hh"

#include "G4AntiProton.hh"
#include "G4AntiNeutron.hh"
#include "G4AntiNeutrinoMu.hh"                                                                                                                                                                          
#include "G4AntiNeutrinoE.hh"


using namespace CLHEP;

G4ThreadLocal G4int PhysicsList::fVerboseLevel = 1;
G4ThreadLocal G4int PhysicsList::fMaxNumPhotonStep = 20;
G4ThreadLocal G4Cerenkov* PhysicsList::fCerenkovProcess = 0;
G4ThreadLocal G4Scintillation* PhysicsList::fScintillationProcess = 0;
G4ThreadLocal G4OpAbsorption* PhysicsList::fAbsorptionProcess = 0;
G4ThreadLocal G4OpRayleigh* PhysicsList::fRayleighScatteringProcess = 0;
G4ThreadLocal G4OpMieHG* PhysicsList::fMieHGScatteringProcess = 0;
G4ThreadLocal G4OpBoundaryProcess* PhysicsList::fBoundaryProcess = 0;

PhysicsList::PhysicsList( G4bool PSDOption, G4String theModel, G4double SwitchMinEnergy, G4double SwitchMaxEnergy ) :  G4VUserPhysicsList()
{
  fSwitchPSD = PSDOption;
  if( theModel=="INCL" || theModel=="NxQMD" ) fModelName = theModel;
  fSwitchMinEnergy = SwitchMinEnergy;
  fSwitchMaxEnergy = SwitchMaxEnergy;
}


PhysicsList::~PhysicsList()
{;}

void PhysicsList::ConstructParticle()
{
  // In this method, static member functions should be called
  // for all particles which you want to use.
  // This ensures that objects of these particle types will be
  // created in the program. 

  // ions
  G4Neutron::Neutron();
  G4Proton::Proton();
  G4Deuteron::Deuteron();
  G4Triton::Triton();
  G4He3::He3();
  G4Alpha::Alpha();
  G4GenericIon::GenericIonDefinition();


  G4OpticalPhoton::OpticalPhotonDefinition();

  //G4Geantino::Definition();

  //  Construct  resonaces and quarks
  G4ShortLivedConstructor pShortLivedConstructor;
  pShortLivedConstructor.ConstructParticle(); 

  G4MesonConstructor pMesonConstructor;
  pMesonConstructor.ConstructParticle();

  //  Construct all baryons
  G4BaryonConstructor pBaryonConstructor;
  pBaryonConstructor.ConstructParticle();

  G4NeutrinoE::NeutrinoEDefinition();
  G4AntiNeutrinoE::AntiNeutrinoEDefinition();
  G4NeutrinoMu::NeutrinoMuDefinition();                                                                                                                                                                 
  G4AntiNeutrinoMu::AntiNeutrinoMuDefinition();
  G4NeutrinoTau::NeutrinoTauDefinition();
  G4AntiNeutrinoTau::AntiNeutrinoTauDefinition();

  G4Electron::ElectronDefinition();
  G4Positron::PositronDefinition();
  G4MuonMinus::MuonMinusDefinition();
  G4MuonPlus::MuonPlusDefinition();
  G4PionPlus::PionPlusDefinition();
  G4PionMinus::PionMinusDefinition();

  // pseudo-particles
  G4Geantino::GeantinoDefinition();
  G4ChargedGeantino::ChargedGeantinoDefinition();
  // gamma
  G4Gamma::GammaDefinition();  

}

void PhysicsList::ConstructProcess()
{
  // Define transportation process
  //G4bool fThermal = false;
  AddTransportation();
  //ConstructOp();

  G4PhysicsListHelper* ph = G4PhysicsListHelper::GetPhysicsListHelper();

  auto theParticleIterator = GetParticleIterator();
  theParticleIterator->reset();

  while( (*theParticleIterator)() ){

    G4ParticleDefinition* particle = theParticleIterator->value();
    G4ProcessManager* pmanager = particle->GetProcessManager();
    G4String particleName = particle->GetParticleName();

    //Applicability range for Livermore models
    //for higher energies, the Standard models are used   
    G4double LivermoreHighEnergyLimit = GeV;

    if (particleName == "gamma") {

      G4PhotoElectricEffect* thePhotoElectricEffect = new G4PhotoElectricEffect();
      G4LivermorePhotoElectricModel* theLivermorePhotoElectricModel = new G4LivermorePhotoElectricModel();
      //G4PenelopePhotoElectricModel* theLivermorePhotoElectricModel = new G4PenelopePhotoElectricModel();
      theLivermorePhotoElectricModel->SetHighEnergyLimit(LivermoreHighEnergyLimit);
      thePhotoElectricEffect->AddEmModel(0, theLivermorePhotoElectricModel);
      pmanager->AddDiscreteProcess(thePhotoElectricEffect);

      G4ComptonScattering* theComptonScattering = new G4ComptonScattering();
      G4LivermoreComptonModel* theLivermoreComptonModel = 
        new G4LivermoreComptonModel();
      theLivermoreComptonModel->SetHighEnergyLimit(LivermoreHighEnergyLimit);
      theComptonScattering->AddEmModel(0, theLivermoreComptonModel);
      pmanager->AddDiscreteProcess(theComptonScattering);

      G4GammaConversion* theGammaConversion = new G4GammaConversion();
      G4LivermoreGammaConversionModel* theLivermoreGammaConversionModel = 
        new G4LivermoreGammaConversionModel();
      theLivermoreGammaConversionModel->SetHighEnergyLimit(LivermoreHighEnergyLimit);
      theGammaConversion->AddEmModel(0, theLivermoreGammaConversionModel);
      pmanager->AddDiscreteProcess(theGammaConversion);

      G4RayleighScattering* theRayleigh = new G4RayleighScattering();
      G4LivermoreRayleighModel* theRayleighModel = new G4LivermoreRayleighModel();
      theRayleighModel->SetHighEnergyLimit(LivermoreHighEnergyLimit);
      theRayleigh->AddEmModel(0, theRayleighModel);
      pmanager->AddDiscreteProcess(theRayleigh);

    } else if (particleName == "e-") {

      G4eMultipleScattering* msc = new G4eMultipleScattering();
      //msc->AddEmModel(0, new G4UrbanMscModel93());
      msc->SetStepLimitType(fUseDistanceToBoundary);
      pmanager->AddProcess(msc,                   -1, 1, 1);

      // Ionisation
      G4eIonisation* eIoni = new G4eIonisation();
      G4LivermoreIonisationModel* theIoniLivermore = new
        G4LivermoreIonisationModel();
      theIoniLivermore->SetHighEnergyLimit(LivermoreHighEnergyLimit); 
      eIoni->AddEmModel(0, theIoniLivermore, new G4UniversalFluctuation() );
      //eIoni->SetStepFunction(0.05, 100*um); //     
      pmanager->AddProcess(eIoni,                 -1, 3, 3);

      // Bremsstrahlung
      G4eBremsstrahlung* eBrem = new G4eBremsstrahlung();
      G4LivermoreBremsstrahlungModel* theBremLivermore = new
        G4LivermoreBremsstrahlungModel();
      theBremLivermore->SetHighEnergyLimit(LivermoreHighEnergyLimit);
      eBrem->AddEmModel(0, theBremLivermore);
      pmanager->AddProcess(eBrem, -1,-4, 4);

    } else if (particleName == "mu+" ||
        particleName == "mu- ") {

      G4MuBremsstrahlung* mub = new G4MuBremsstrahlung();
      G4MuPairProduction* mup = new G4MuPairProduction();
      G4MuMultipleScattering* mumsc = new G4MuMultipleScattering();
      mumsc->SetEmModel(new G4WentzelVIModel());
      G4CoulombScattering* muss = new G4CoulombScattering();


      ph->RegisterProcess(mumsc, particle);
      ph->RegisterProcess(new G4MuIonisation(), particle);
      ph->RegisterProcess(mub, particle);
      ph->RegisterProcess(mup, particle);
      ph->RegisterProcess(muss, particle);


    } else if (particleName == "e+") {

      // Identical to G4EmStandardPhysics_option3

      G4eMultipleScattering* msc = new G4eMultipleScattering();
      //msc->AddEmModel(0, new G4UrbanMscModel93());
      msc->SetStepLimitType(fUseDistanceToBoundary);
      pmanager->AddProcess(msc,                   -1, 1, 1);

      G4eIonisation* eIoni = new G4eIonisation();
      //eIoni->SetStepFunction(0.2, 100*um);      

      pmanager->AddProcess(eIoni,                 -1, 2, 2);
      pmanager->AddProcess(new G4eBremsstrahlung, -1,-3, 3);      
      pmanager->AddProcess(new G4eplusAnnihilation,0,-1, 4);

    }  else if (particleName == "GenericIon") {


      // Hadron Elastic process
      G4HadronElasticProcess* ionElasticProcess = new G4HadronElasticProcess("ionElastic");

      G4NuclNuclDiffuseElastic* ionNNDiffModel = new G4NuclNuclDiffuseElastic();
      ionNNDiffModel->SetMinEnergy(0*MeV);
      ionElasticProcess->RegisterMe(ionNNDiffModel);

      G4ComponentGGNuclNuclXsc* ionElasticXS = new G4ComponentGGNuclNuclXsc;
      G4VCrossSectionDataSet* ionElasticXSDataSet = new G4CrossSectionElastic(ionElasticXS);
      ionElasticXSDataSet->SetMinKinEnergy(0.0);
      ionElasticProcess->AddDataSet(ionElasticXSDataSet);
      //pmanager->AddDiscreteProcess(ionElasticProcess);

      G4HadronInelasticProcess* ionInelasticProcess = new G4HadronInelasticProcess("ionInelastic", particle);
      G4INCLXXInterface* theModel = new G4INCLXXInterface( );
      theModel->SetMinEnergy( 1. );
      theModel->SetMaxEnergy(9.9*GeV);
      ionInelasticProcess->RegisterMe(theModel);

      G4ComponentGGNuclNuclXsc* ionInelasticXS = new G4ComponentGGNuclNuclXsc;
      G4VCrossSectionDataSet* ionInelasticXSDataSet = new G4CrossSectionInelastic(ionInelasticXS);
      ionInelasticXSDataSet->SetMinKinEnergy(0.0);
      ionInelasticProcess->AddDataSet(ionInelasticXSDataSet);
      pmanager->AddDiscreteProcess(ionInelasticProcess);

      pmanager->AddProcess(new G4hMultipleScattering, -1, 1, 1);

      G4ionIonisation* ionIoni = new G4ionIonisation();
      ionIoni->SetEmModel(new G4IonParametrisedLossModel());
      pmanager->AddProcess(ionIoni,                   -1, 2, 2);
      pmanager->AddProcess(new G4NuclearStopping(),   -1, 3,-1);

    } else if (particleName == "alpha" ||                                                                                                                                                               
        particleName == "deuteron" || 
        particleName == "triton" ||
        particleName == "He3" ) {

      // Identical to G4EmStandardPhysics_option3

      pmanager->AddProcess(new G4hMultipleScattering, -1, 1, 1);

      G4ionIonisation* ionIoni = new G4ionIonisation();
      pmanager->AddProcess(ionIoni,                   -1, 2, 2);


      G4HadronInelasticProcess* hadInelasticProcess = new G4HadronInelasticProcess(particleName+"Inelastic", particle);
      G4INCLXXInterface* theModel = new G4INCLXXInterface( );
      theModel->SetMinEnergy( 1. );
      theModel->SetMaxEnergy(9.9*GeV);

      G4IonsShenCrossSection* dataSetInel = new G4IonsShenCrossSection();
      hadInelasticProcess->AddDataSet(dataSetInel);
      hadInelasticProcess->RegisterMe(theModel);

      pmanager->AddDiscreteProcess(hadInelasticProcess);


    } else if (particleName == "pi+" ||
        particleName == "pi-" ||
        particleName == "kaon+" ||
        particleName == "kaon-") {

      // Identical to G4EmStandardPhysics_option3

      pmanager->AddProcess(new G4hMultipleScattering, -1, 1, 1);

      G4hIonisation* hIoni = new G4hIonisation();
      pmanager->AddProcess(hIoni,                     -1, 2, 2);      

    }
    else if(particleName == "proton"){

      // Identical to G4EmStandardPhysics_option3

      G4hMultipleScattering* pmsc = new G4hMultipleScattering();
      pmsc->SetEmModel(new G4WentzelVIModel());
      pmanager->AddProcess(pmsc, -1, 1, 1);

      G4hIonisation* hIoni = new G4hIonisation();

      pmanager->AddProcess(hIoni,                     -1, 2, 2);      

      // Hadron Elastic process
      G4HadronElasticProcess* hadElProcess = new G4HadronElasticProcess();
      G4ChipsElasticModel* hadChipsElasticModel = new G4ChipsElasticModel();
      hadElProcess->RegisterMe(hadChipsElasticModel);
      hadElProcess->AddDataSet(new G4BGGNucleonElasticXS(particle));
      //pmanager->AddDiscreteProcess(hadElProcess);

      // Hadron Inelastic process
      G4HadronInelasticProcess* hadInelasticProcess = new G4HadronInelasticProcess("protonInelastic", particle);


      G4INCLXXInterface* theModel = new G4INCLXXInterface();
      theModel->SetMinEnergy( 1. );
      theModel->SetMaxEnergy(9.9*GeV);

      //G4ChipsProtonInelasticXS* dataSetProtonInelastic = new G4ChipsProtonInelasticXS();
      //hadInelasticProcess->AddDataSet(dataSetProtonInelastic);
      //hadInelasticProcess->RegisterMe(theModel); // INCL

      NxQMDReaction* theQMD = new NxQMDReaction();
      theQMD->SetMinEnergy(80*MeV);
      theQMD->SetMaxEnergy(9.9*GeV);
      hadInelasticProcess->AddDataSet(new KSCINInelasticCrossSection());
      hadInelasticProcess->RegisterMe(theQMD); // JQMD

      pmanager->AddDiscreteProcess(hadInelasticProcess);
    }
    else if(particleName == "neutron")
    {

      G4VProcess* process = 0;
      process = pmanager->GetProcess("hadElastic");
      if (process) pmanager->RemoveProcess(process);
      //
      process = pmanager->GetProcess("neutronInelastic");
      if (process) pmanager->RemoveProcess(process);

      // (re) create process: elastic
      //
         G4HadronElasticProcess* process1 = new G4HadronElasticProcess();

      // model1a
      KSCINModelElastic*  model1a = new KSCINModelElastic();
      model1a->SetMinEnergy(0*MeV);
      model1a->SetMaxEnergy(800*MeV);

      KSCINElasticCrossSection* ElasticData1 = new KSCINElasticCrossSection();

      process1->RegisterMe(model1a);
      process1->AddDataSet(ElasticData1);

      // (re) create process: inelastic
      //
      G4NeutronInelasticProcess* process2 = new G4NeutronInelasticProcess();
      KSCINModelInelastic* model2 = new KSCINModelInelastic( particle, fSwitchPSD );
      model2->SetMinEnergy(0*MeV);
      model2->SetMaxEnergy(fSwitchMaxEnergy*MeV);

      NxQMDReaction* theQMD = new NxQMDReaction();
      theQMD->SetMinEnergy(fSwitchMinEnergy*MeV);
      theQMD->SetMaxEnergy(9.9*GeV);

      G4INCLXXInterface* theModel = new G4INCLXXInterface();
      theModel->SetMinEnergy(fSwitchMinEnergy*MeV);
      theModel->SetMaxEnergy(9.9*GeV);

      process2->AddDataSet(new KSCINInelasticCrossSection());
      process2->RegisterMe(model2); // KSCIN
      if( fModelName == "INCL" ) process2->RegisterMe(theModel); // INCL
      if( fModelName == "NxQMD" ) process2->RegisterMe(theQMD); // NxQMD

      pmanager->AddDiscreteProcess(process1);
      pmanager->AddDiscreteProcess(process2);

    }
    if (particleName == "pi+")
    {
      G4HadronElasticProcess* hadElProcess = new G4HadronElasticProcess("PionPlusElastic");
      G4ChipsElasticModel* hadChipsElasticModel = new G4ChipsElasticModel();
      hadElProcess->RegisterMe(hadChipsElasticModel);
      G4BGGPionElasticXS* PiPElasticXS = new G4BGGPionElasticXS(particle);
      hadElProcess->AddDataSet(PiPElasticXS);
      pmanager->AddDiscreteProcess(hadElProcess);


      G4PionPlusInelasticProcess* PiP = new G4PionPlusInelasticProcess("PionPlusInelastic");
      NxQMDReaction* theQMD = new NxQMDReaction();
      theQMD->SetMinEnergy(150*MeV);
      G4BGGPionInelasticXS* PiPInelasticXS = new G4BGGPionInelasticXS(particle);
      PiP->RegisterMe(theQMD);
      PiP->AddDataSet(PiPInelasticXS);

      pmanager->AddDiscreteProcess(PiP);
    }
    if (particleName == "pi-")
    {
      G4HadronElasticProcess* hadElProcess = new G4HadronElasticProcess("PionMinusElastic");
      G4ChipsElasticModel* hadChipsElasticModel = new G4ChipsElasticModel();
      hadElProcess->RegisterMe(hadChipsElasticModel);
      G4BGGPionElasticXS* PiMElasticXS = new G4BGGPionElasticXS(particle);
      hadElProcess->AddDataSet(PiMElasticXS);
      pmanager->AddDiscreteProcess(hadElProcess);

      G4PionMinusInelasticProcess* PiM = new G4PionMinusInelasticProcess("PionMinusInelastic");
      NxQMDReaction* theQMD = new NxQMDReaction();
      theQMD->SetMinEnergy(150*MeV);
      G4BGGPionInelasticXS* PiMInelasticXS = new G4BGGPionInelasticXS(particle);
      PiM->RegisterMe(theQMD);
      PiM->AddDataSet(PiMInelasticXS);

      pmanager->AddDiscreteProcess(PiM);
    }

  }
  ConstructGeneral();
  G4cout << "Finished Constructing PhysicsList" << G4endl;
}  

void PhysicsList::ConstructOp()
{
  fCerenkovProcess = new G4Cerenkov("Cerenkov");
  fCerenkovProcess->SetMaxNumPhotonsPerStep(fMaxNumPhotonStep);
  fCerenkovProcess->SetMaxBetaChangePerStep(10.0);
  fCerenkovProcess->SetTrackSecondariesFirst(true);
  fScintillationProcess = new G4Scintillation("Scintillation");
  fScintillationProcess->SetScintillationYieldFactor(1.);
  fScintillationProcess->SetTrackSecondariesFirst(true);
  fAbsorptionProcess = new G4OpAbsorption();
  fRayleighScatteringProcess = new G4OpRayleigh();
  fMieHGScatteringProcess = new G4OpMieHG();
  fBoundaryProcess = new G4OpBoundaryProcess();

  fCerenkovProcess->SetVerboseLevel(0);
  fScintillationProcess->SetVerboseLevel(0);
  fAbsorptionProcess->SetVerboseLevel(0);
  fRayleighScatteringProcess->SetVerboseLevel(0);
  fMieHGScatteringProcess->SetVerboseLevel(0);
  fBoundaryProcess->SetVerboseLevel(0);

  // Use Birks Correction in the Scintillation process
  if(G4Threading::IsMasterThread())
  {
    G4EmSaturation* emSaturation =
      G4LossTableManager::Instance()->EmSaturation();
    fScintillationProcess->AddSaturation(emSaturation);
  }
  fScintillationProcess->SetScintillationByParticleType(true);

  auto particleIterator=GetParticleIterator();
  particleIterator->reset();
  while( (*particleIterator)() ){
    G4ParticleDefinition* particle = particleIterator->value();
    G4ProcessManager* pmanager = particle->GetProcessManager();
    G4String particleName = particle->GetParticleName();
    if (fCerenkovProcess->IsApplicable(*particle)) {
      //pmanager->AddProcess(fCerenkovProcess);
      //pmanager->SetProcessOrdering(fCerenkovProcess,idxPostStep);
    }
    if (fScintillationProcess->IsApplicable(*particle)) {
      pmanager->AddProcess(fScintillationProcess);
      pmanager->SetProcessOrderingToLast(fScintillationProcess, idxAtRest);
      pmanager->SetProcessOrderingToLast(fScintillationProcess, idxPostStep);
    }
    if (particleName == "opticalphoton") {
      G4cout << " AddDiscreteProcess to OpticalPhoton " << G4endl;
      pmanager->AddDiscreteProcess(fAbsorptionProcess);
      pmanager->AddDiscreteProcess(fRayleighScatteringProcess);
      pmanager->AddDiscreteProcess(fMieHGScatteringProcess);
      pmanager->AddDiscreteProcess(fBoundaryProcess);
    }
  }
}


//_______________________________________________________________________
void PhysicsList::ConstructGeneral()
{
  // Add Decay Process
  /*
     G4Decay* theDecayProcess = new G4Decay();
     auto theParticleIterator = GetParticleIterator();
     theParticleIterator->reset();
     while( (*theParticleIterator)() ){
     G4ParticleDefinition* particle = theParticleIterator->value();
     G4ProcessManager* pmanager = particle->GetProcessManager();
  //G4cout << "HEREHREHRE "  << particle->GetParticleName() << G4endl;
  G4String particleName = particle->GetParticleName();
  if (theDecayProcess->IsApplicable(*particle) && !particleName.contains("kaon0L") && !particleName.contains("neutron")) {
  //G4cout << "Inside Decay" << G4endl;
  pmanager ->AddProcess(theDecayProcess);
  // set ordering for PostStepDoIt and AtRestDoIt
  pmanager ->SetProcessOrdering(theDecayProcess, idxPostStep);
  pmanager ->SetProcessOrdering(theDecayProcess, idxAtRest);
  }
  }
   */

}

void PhysicsList::SetCuts()
{
  SetCutsWithDefault();
  SetCutValue(0*mm, "proton");
  SetCutValue(0*mm, "deuteron");
  SetCutValue(0*mm, "triton");
  SetCutValue(0*mm, "He3");
  SetCutValue(0*mm, "alpha");
  SetCutValue(0*mm, "GenericIon");
  SetCutValue(0.7*mm, "e-");
}

