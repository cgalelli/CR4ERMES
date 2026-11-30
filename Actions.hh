#pragma once
#include "Detector.hh"

#include "G4UserEventAction.hh"
#include "G4UserRunAction.hh"
#include "G4UserStackingAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4Accumulable.hh"
#include "G4ThreeVector.hh"
#include "globals.hh"
#include <string>
#include <vector>

class G4GenericMessenger;
class G4ParticleGun;
class G4StepPoint;
class G4Track;

// ---------------------------------------------------------------------------------------------
// Shared configuration (one instance, owned by main; commands run on the master, workers read it)
// ---------------------------------------------------------------------------------------------
struct Config {
  // generator: /cr4ermes/gen/...
  G4String mode = "flux";        // "flux": sea-level spectrum (Guan et al. 2015) | "gun": fixed E and direction
  G4String charge = "mixed";     // "mu-", "mu+", "mixed"
  G4double chargeRatio = 1.27;   // N(mu+)/N(mu-) for "mixed"
  G4double Emin, Emax;           // total energy range for "flux"
  G4double energy;               // total energy for "gun"
  G4double gunTheta = 0., gunPhi = 0.;   // "gun" direction: angles of the arrival direction (where it comes from)
  G4String gunFrame = "stack";   // "stack": theta measured from the D1 normal | "lab": zenith angle
  G4bool spreadOnD1 = true;      // start point uniform on D1 (true) or its centre (false)
  // flux mode, optional aim window on the D2 top plane (stack frame): keep only muons whose STRAIGHT
  // line from the start point lands inside it. Make it larger than any D2 cut you will apply offline
  // (margin >> scattering displacement). Exposure in the .json accounts for the rejected muons.
  G4double aimX = 0., aimY = 0., aimHX = 0., aimHY = 0.;   // half sizes 0 = no aiming
  // run: /cr4ermes/run/...
  G4String output = "cr4ermes";  // output base name -> <output>_run<N>.json + <output>_run<N>_nt_muons_t<thread>.csv
  G4bool keepSecondaries = false;  // track secondaries born within `secWindow` of D1 or D2
  G4double secWindow;
  G4int seed = 0;                // 0 = draw a fresh seed per run; else seed+runID (recorded in the .json)
  G4String physList;             // set by main (env PHYSLIST, default FTFP_BERT_EMZ)

  Config();
  ~Config();
  G4String Describe() const;
private:
  G4GenericMessenger *fGen = nullptr, *fRun = nullptr;
};

// ---------------------------------------------------------------------------------------------
// Sea-level muon flux: Guan et al., arXiv:1509.06176 (Gaisser formula with low-energy and
// curved-Earth corrections). E = total energy in GeV; returns cm^-2 s^-1 sr^-1 GeV^-1.
// ---------------------------------------------------------------------------------------------
namespace flux {
G4double Intensity(G4double E_GeV, G4double cosZenith);
// rate (Hz) of muons crossing a flat area A whose outward normal is n (lab), E in [Emin, Emax]
G4double Rate(G4double Emin_GeV, G4double Emax_GeV, const G4ThreeVector& n, G4double area_cm2);
}

// ---------------------------------------------------------------------------------------------
class RunAction;
class PrimaryGenerator : public G4VUserPrimaryGeneratorAction {
public:
  PrimaryGenerator(const Detector* det, const Config* cfg, RunAction* run);
  ~PrimaryGenerator() override;
  void GeneratePrimaries(G4Event*) override;
private:
  void PrepareFlux();
  const Detector* fDet;
  const Config* fCfg;
  RunAction* fRun;
  G4ParticleGun* fGun;
  // rejection-sampling cache (power-law proposal E^-gamma, uniform solid angle)
  G4double fCacheEmin = -1, fCacheEmax = -1, fMaxRatio = 0;
  G4ThreeVector fCacheN;
  static constexpr G4double kGamma = 2.7;
};

// ---------------------------------------------------------------------------------------------
// One output row per event. Units: positions mm, energies GeV (edep MeV), time ns, path length m,
// angles rad. Coordinates and directions in the STACK frame (see Detector.hh).
// ---------------------------------------------------------------------------------------------
struct PlaneHit {
  G4int hit = 0;
  G4double x = 0, y = 0, z = 0, ux = 0, uy = 0, uz = 0, E = 0, t = 0, L = 0;
};

struct EventRecord {
  G4int evt = 0, pdg = 0;
  G4double E0 = 0, zen0 = 0, azi0 = 0;            // primary total energy, lab zenith/azimuth of arrival
  G4double x0 = 0, y0 = 0, u0x = 0, u0y = 0, u0z = 0;  // start point on D1, direction (stack)
  G4int fate = -1;      // 0 = left through D2 bottom, 1 = escaped elsewhere (sides/back), 2 = stopped/decayed
  G4int fateVol = -1;   // volume where the track ended (Vol enum, -1 = outside)
  G4int endProc = -1;   // process code of the last step (see ProcCode)
  G4double xEnd = 0, yEnd = 0, zEnd = 0, Eend = 0;
  G4double edepD1 = 0, edepD2 = 0;               // muon energy deposit in D1, D2 (MeV)
  G4double maxLoss = 0, maxLossZ = 0;            // largest single-step energy loss (GeV) and where (z, mm)
  G4int maxLossProc = -1;
  G4double maxDefl = 0, maxDeflZ = 0;            // largest single-step direction change (rad) and where
  G4int maxDeflProc = -1;
  G4int nRecross = 0;                            // plane crossings beyond the first (backscatter)
  G4int nSecD1 = 0, nSecD2 = 0;                  // charged secondaries entering D1 / D2 (keepSecondaries)
  G4double edepSecD1 = 0, edepSecD2 = 0;         // their energy deposit (MeV)
  PlaneHit p[kNPlanes];

  template <class F> void Visit(F&& f) {
    f("evt", evt); f("pdg", pdg); f("E0", E0); f("zen0", zen0); f("azi0", azi0);
    f("x0", x0); f("y0", y0); f("u0x", u0x); f("u0y", u0y); f("u0z", u0z);
    f("fate", fate); f("fateVol", fateVol); f("endProc", endProc);
    f("xEnd", xEnd); f("yEnd", yEnd); f("zEnd", zEnd); f("Eend", Eend);
    f("edepD1", edepD1); f("edepD2", edepD2);
    f("maxLoss", maxLoss); f("maxLossZ", maxLossZ); f("maxLossProc", maxLossProc);
    f("maxDefl", maxDefl); f("maxDeflZ", maxDeflZ); f("maxDeflProc", maxDeflProc);
    f("nRecross", nRecross); f("nSecD1", nSecD1); f("nSecD2", nSecD2);
    f("edepSecD1", edepSecD1); f("edepSecD2", edepSecD2);
    for (G4int k = 0; k < kNPlanes; ++k) {
      const std::string s = "p" + std::to_string(k) + "_";
      auto& h = p[k];
      f(s + "hit", h.hit); f(s + "x", h.x); f(s + "y", h.y); f(s + "z", h.z);
      f(s + "ux", h.ux); f(s + "uy", h.uy); f(s + "uz", h.uz);
      f(s + "E", h.E); f(s + "t", h.t); f(s + "L", h.L);
    }
  }
};

G4int ProcCode(const G4String& processName);

// ---------------------------------------------------------------------------------------------
class RunAction : public G4UserRunAction {
public:
  RunAction(const Detector* det, const Config* cfg);
  void BeginOfRunAction(const G4Run*) override;
  void EndOfRunAction(const G4Run*) override;
  void CountFlux(G4bool aimed) { fNFlux += 1.; if (aimed) fNAim += 1.; }
private:
  const Detector* fDet;
  const Config* fCfg;
  G4Accumulable<G4double> fNFlux{0.}, fNAim{0.};   // flux-distributed muons generated / passing the aim window
  G4String fBase;
  G4int fSeed = 0;
  G4double fRateHz = 0;
};

class EventAction : public G4UserEventAction {
public:
  explicit EventAction(const Detector* det) : fDet(det) {}
  void BeginOfEventAction(const G4Event*) override;
  void EndOfEventAction(const G4Event*) override;
  EventRecord& Rec() { return fRec; }
private:
  const Detector* fDet;
  EventRecord fRec;
};

class SteppingAction : public G4UserSteppingAction {
public:
  SteppingAction(const Detector* det, EventAction* ev) : fDet(det), fEv(ev) {}
  void UserSteppingAction(const G4Step*) override;
private:
  void Record(G4int k, const G4StepPoint* pt, const G4Track* trk);
  const Detector* fDet;
  EventAction* fEv;
};

class StackingAction : public G4UserStackingAction {
public:
  StackingAction(const Detector* det, const Config* cfg) : fDet(det), fCfg(cfg) {}
  G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track*) override;
private:
  const Detector* fDet;
  const Config* fCfg;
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
