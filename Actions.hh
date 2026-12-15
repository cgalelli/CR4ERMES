#pragma once
#include "Detector.hh"

#include "G4Accumulable.hh"
#include "G4ThreeVector.hh"
#include "G4UserEventAction.hh"
#include "G4UserRunAction.hh"
#include "G4UserStackingAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "globals.hh"
#include <fstream>
#include <string>

class G4GenericMessenger;
class G4ParticleGun;
class G4StepPoint;
class G4Track;

// ---------------------------------------------------------------------------------------------
// Shared configuration (one instance, owned by main; commands run on the master, workers read it)
// ---------------------------------------------------------------------------------------------
struct Config {
  // /cr4ermes/gen/
  G4String mode = "flux";          // "flux": sea-level muons on D1 (stage 1); "file": muons read from inputFile (stage 2)
  G4String inputFile;              // CSV with columns evt,q,x,y,z,px,py,pz (D1 frame; m and GeV/c)
  G4String charge = "mixed";       // flux: "mu-", "mu+", "mixed"
  G4double chargeRatio = 1.27;     // flux: N(mu+)/N(mu-)
  G4double Emin, Emax;             // flux: total energy range
  G4bool spreadOnD1 = true;        // flux: uniform start point on D1 (else its centre)
  G4double aimX = 0., aimY = 0., aimZ = 0., aimHX = 0., aimHY = 0.;   // flux: aim window on the plane z = aimZ
  // /cr4ermes/run/
  G4String output = "cr4ermes";
  G4int seed = 0;
  G4String physList;

  Config();
  ~Config();
  G4String Describe() const;
private:
  G4GenericMessenger *fGen = nullptr, *fRun = nullptr;
};

namespace flux {
G4double Intensity(G4double E_GeV, G4double cosZenith);   // Guan et al. 2015, cm^-2 s^-1 sr^-1 GeV^-1
G4double Rate(G4double Emin_GeV, G4double Emax_GeV, const G4ThreeVector& skyNormal, G4double area_cm2);   // Hz
}

// ---------------------------------------------------------------------------------------------
// One output row per event. Units: positions m, momenta GeV/c, energies GeV (total), time ns, path m, angles rad.
// Positions, directions and momenta in the D1 frame.
// ---------------------------------------------------------------------------------------------
struct EventRecord {
  G4int evt = 0, evt_in = -1, pdg = 0, q = 0;
  G4int fate = -1;   // 0: reached the end face (vein entry in stage 1, bottom plane in stage 2), 1: left through the
                     // side, 2: stopped or decayed in the rock, 3: went back or other
  G4double E0 = 0, zen0 = 0, azi0 = 0;             // start: total energy, lab zenith/azimuth of the arrival direction
  G4double x0 = 0, y0 = 0, z0 = 0, u0x = 0, u0y = 0, u0z = 0;   // start point and direction
  G4double x = 0, y = 0, z = 0, px = 0, py = 0, pz = 0, E = 0, t = 0, L = 0;   // state at the end

  template <class F> void Visit(F&& f) {
    f("evt", evt); f("evt_in", evt_in); f("pdg", pdg); f("q", q); f("fate", fate);
    f("E0", E0); f("zen0", zen0); f("azi0", azi0);
    f("x0", x0); f("y0", y0); f("z0", z0); f("u0x", u0x); f("u0y", u0y); f("u0z", u0z);
    f("x", x); f("y", y); f("z", z); f("px", px); f("py", py); f("pz", pz); f("E", E); f("t", t); f("L", L);
  }
};

class RunAction;
class EventAction;

class PrimaryGenerator : public G4VUserPrimaryGeneratorAction {
public:
  PrimaryGenerator(const Detector* det, const Config* cfg, RunAction* run, EventAction* ev);
  ~PrimaryGenerator() override;
  void GeneratePrimaries(G4Event*) override;
private:
  void FromFlux(G4Event*);
  void FromFile(G4Event*);
  void PrepareFlux();
  const Detector* fDet;
  const Config* fCfg;
  RunAction* fRun;
  EventAction* fEv;
  G4ParticleGun* fGun;
  G4double fCacheEmin = -1, fCacheEmax = -1, fMaxRatio = 0;
  G4ThreeVector fCacheN;
  static constexpr G4double kGamma = 2.7;
};

class RunAction : public G4UserRunAction {
public:
  RunAction(const Detector* det, const Config* cfg);
  void BeginOfRunAction(const G4Run*) override;
  void EndOfRunAction(const G4Run*) override;
  void CountFlux(G4bool aimed) { fNFlux += 1.; if (aimed) fNAim += 1.; }
  void WriteRow(EventRecord& r);
private:
  std::ofstream fOut;
  const Detector* fDet;
  const Config* fCfg;
  G4Accumulable<G4double> fNFlux{0.}, fNAim{0.};
  G4String fBase;
  G4int fSeed = 0;
  G4double fRateHz = 0;
};

class EventAction : public G4UserEventAction {
public:
  EventAction(const Detector* det, RunAction* run) : fDet(det), fRun(run) {}
  void BeginOfEventAction(const G4Event*) override;
  void EndOfEventAction(const G4Event*) override;
  EventRecord& Rec() { return fRec; }
private:
  const Detector* fDet;
  RunAction* fRun;
  EventRecord fRec;
};

class SteppingAction : public G4UserSteppingAction {
public:
  SteppingAction(const Detector* det, EventAction* ev) : fDet(det), fEv(ev) {}
  void UserSteppingAction(const G4Step*) override;
private:
  void Finish(G4int fate, const G4StepPoint* pt, G4Track* trk);
  const Detector* fDet;
  EventAction* fEv;
};

class StackingAction : public G4UserStackingAction {
public:
  G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track* trk) override;
};

class ActionInitialization : public G4VUserActionInitialization {
public:
  ActionInitialization(const Detector* det, const Config* cfg) : fDet(det), fCfg(cfg) {}
  void BuildForMaster() const override;
  void Build() const override;
private:
  const Detector* fDet;
  const Config* fCfg;
};
