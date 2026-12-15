// CR4ERMES, two Geant4 stages around an external vein module.   Usage: cr4ermes <macro>
//   stage 1: sea-level muons on D1 -> rock 1 -> state on the vein entry face   (/cr4ermes/det/stage 1, gen/mode flux)
//   stage 2: muons from a file on the vein exit face -> rock 2 -> bottom plane  (/cr4ermes/det/stage 2, gen/mode file)
// Physics list: env PHYSLIST (any Geant4 reference list), default FTFP_BERT_EMZ.
#include "Actions.hh"
#include "Detector.hh"

#include "G4PhysListFactory.hh"
#include "G4RunManagerFactory.hh"
#include "G4UImanager.hh"
#include "G4VModularPhysicsList.hh"
#include <cstdlib>

int main(int argc, char** argv)
{
  if (argc < 2) { G4cerr << "usage: " << argv[0] << " <macro>" << G4endl; return 1; }

  auto rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Default);
  auto det = new Detector();
  rm->SetUserInitialization(det);

  const char* env = std::getenv("PHYSLIST");
  const G4String plName = env ? env : "FTFP_BERT_EMZ";
  G4PhysListFactory factory;
  auto phys = factory.GetReferencePhysList(plName);
  if (!phys) { G4cerr << "Unknown physics list " << plName << G4endl; return 1; }
  phys->SetVerboseLevel(0);
  rm->SetUserInitialization(phys);

  auto cfg = new Config();
  cfg->physList = plName;
  rm->SetUserInitialization(new ActionInitialization(det, cfg));

  G4UImanager::GetUIpointer()->ApplyCommand("/control/execute " + G4String(argv[1]));

  delete rm;
  delete cfg;
  return 0;
}
