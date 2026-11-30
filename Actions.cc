#include "Actions.hh"

#include "G4AccumulableManager.hh"
#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4Exception.hh"
#include "G4GenericMessenger.hh"
#include "G4MuonMinus.hh"
#include "G4MuonPlus.hh"
#include "G4ParticleGun.hh"
#include "G4PhysicalConstants.hh"
#include "G4Run.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4VProcess.hh"
#include "G4Version.hh"
#include "Randomize.hh"

#include <cmath>
#include <fstream>
#include <random>
#include <sstream>

// =============================================================================================
// Config
// =============================================================================================
Config::Config() : Emin(1 * GeV), Emax(100 * TeV), energy(100 * GeV), secWindow(5 * m)
{
  using Cmd = G4GenericMessenger::Command;
  auto idle = [](Cmd& c) -> Cmd& { c.SetStates(G4State_PreInit, G4State_Idle); c.SetToBeBroadcasted(false); return c; };

  fGen = new G4GenericMessenger(this, "/cr4ermes/gen/", "Primary muons");
  idle(fGen->DeclareProperty("mode", mode, "flux = sea-level spectrum on D1; gun = fixed energy and direction"))
    .SetCandidates("flux gun");
  idle(fGen->DeclareProperty("charge", charge, "mu-, mu+ or mixed")).SetCandidates("mu- mu+ mixed");
  idle(fGen->DeclareProperty("chargeRatio", chargeRatio, "N(mu+)/N(mu-) for charge = mixed"));
  idle(fGen->DeclarePropertyWithUnit("Emin", "GeV", Emin, "flux mode: minimum total energy"));
  idle(fGen->DeclarePropertyWithUnit("Emax", "GeV", Emax, "flux mode: maximum total energy"));
  idle(fGen->DeclarePropertyWithUnit("energy", "GeV", energy, "gun mode: total energy"));
  idle(fGen->DeclarePropertyWithUnit("theta", "deg", gunTheta, "gun mode: polar angle of the arrival direction"));
  idle(fGen->DeclarePropertyWithUnit("phi", "deg", gunPhi, "gun mode: azimuth of the arrival direction"));
  idle(fGen->DeclareProperty("frame", gunFrame, "gun mode: angles w.r.t. the D1 normal (stack) or the vertical (lab)"))
    .SetCandidates("stack lab");
  idle(fGen->DeclareProperty("spreadOnD1", spreadOnD1, "start uniformly on D1 (true) or at its centre (false)"));
  idle(fGen->DeclarePropertyWithUnit("aimX", "m", aimX, "flux mode: aim window centre x on D2 top (stack frame)"));
  idle(fGen->DeclarePropertyWithUnit("aimY", "m", aimY, "flux mode: aim window centre y"));
  idle(fGen->DeclarePropertyWithUnit("aimHalfX", "m", aimHX, "flux mode: aim window half size x (0 = off)"));
  idle(fGen->DeclarePropertyWithUnit("aimHalfY", "m", aimHY, "flux mode: aim window half size y (0 = off)"));

  fRun = new G4GenericMessenger(this, "/cr4ermes/run/", "Output and bookkeeping");
  idle(fRun->DeclareProperty("output", output, "output base name: <output>_run<N>.json and _nt_muons_t*.csv"));
  idle(fRun->DeclareProperty("keepSecondaries", keepSecondaries,
                             "track secondaries born within secWindow of D1/D2 (else all are killed)"));
  idle(fRun->DeclarePropertyWithUnit("secWindow", "m", secWindow, "see keepSecondaries"));
  idle(fRun->DeclareProperty("seed", seed, "0 = fresh random seed per run, else seed+runID"));
}

Config::~Config() { delete fGen; delete fRun; }

G4String Config::Describe() const
{
  std::ostringstream s;
  s << "{\"mode\": \"" << mode << "\", \"charge\": \"" << charge << "\", \"chargeRatio\": " << chargeRatio
    << ", \"Emin_GeV\": " << Emin / GeV << ", \"Emax_GeV\": " << Emax / GeV << ", \"energy_GeV\": " << energy / GeV
    << ", \"gunTheta_deg\": " << gunTheta / deg << ", \"gunPhi_deg\": " << gunPhi / deg << ", \"gunFrame\": \""
    << gunFrame << "\", \"spreadOnD1\": " << (spreadOnD1 ? "true" : "false")
    << ", \"aim_m\": [" << aimX / m << ", " << aimY / m << ", " << aimHX / m << ", " << aimHY / m << "]"
    << ", \"keepSecondaries\": " << (keepSecondaries ? "true" : "false") << ", \"secWindow_m\": " << secWindow / m
    << ", \"physList\": \"" << physList << "\"}";
  return s.str();
}

// =============================================================================================
// Flux model
// =============================================================================================
namespace flux {
static G4double CosStar(G4double c)  // Chirkin's effective cos(zenith) for a curved atmosphere
{
  const G4double P1 = 0.102573, P2 = -0.068287, P3 = 0.958633, P4 = 0.0407253, P5 = 0.817285;
  return std::sqrt((c * c + P1 * P1 + P2 * std::pow(c, P3) + P4 * std::pow(c, P5)) / (1 + P1 * P1 + P2 + P4));
}

G4double Intensity(G4double E, G4double c)
{
  if (c <= 0 || E <= 0) return 0;
  const G4double cs = CosStar(c);
  return 0.14 * std::pow(E * (1 + 3.64 / (E * std::pow(cs, 1.29))), -2.7) *
         (1 / (1 + 1.1 * E * cs / 115) + 0.054 / (1 + 1.1 * E * cs / 850));
}

G4double Rate(G4double Emin, G4double Emax, const G4ThreeVector& n, G4double area_cm2)
{
  const G4int nE = 400, nC = 200, nP = 360;
  std::vector<G4double> proj(nC);  // P(c) = integral over azimuth of max(0, s.n)
  for (G4int ic = 0; ic < nC; ++ic) {
    const G4double c = (ic + 0.5) / nC, s = std::sqrt(1 - c * c);
    G4double acc = 0;
    for (G4int ip = 0; ip < nP; ++ip) {
      const G4double ph = (ip + 0.5) * twopi / nP;
      const G4double d = s * std::cos(ph) * n.x() + s * std::sin(ph) * n.y() + c * n.z();
      if (d > 0) acc += d;
    }
    proj[ic] = acc * twopi / nP;
  }
  const G4double l0 = std::log(Emin), dl = (std::log(Emax) - l0) / nE;
  G4double sum = 0;
  for (G4int ie = 0; ie < nE; ++ie) {
    const G4double E = std::exp(l0 + (ie + 0.5) * dl);
    for (G4int ic = 0; ic < nC; ++ic) sum += Intensity(E, (ic + 0.5) / nC) * E * dl * proj[ic] / nC;
  }
  return sum * area_cm2;
}
}  // namespace flux

// =============================================================================================
// Primary generator
// =============================================================================================
PrimaryGenerator::PrimaryGenerator(const Detector* det, const Config* cfg, RunAction* run)
  : fDet(det), fCfg(cfg), fRun(run), fGun(new G4ParticleGun(1)) {}

PrimaryGenerator::~PrimaryGenerator() { delete fGun; }

void PrimaryGenerator::PrepareFlux()
{
  const G4double Emin = fCfg->Emin / GeV, Emax = fCfg->Emax / GeV;
  const G4ThreeVector n = fDet->NormalLab();
  if (Emin == fCacheEmin && Emax == fCacheEmax && n == fCacheN) return;
  fCacheEmin = Emin; fCacheEmax = Emax; fCacheN = n;
  fMaxRatio = 0;
  const G4int nE = 300, nC = 300;
  for (G4int ie = 0; ie <= nE; ++ie) {
    const G4double E = Emin * std::pow(Emax / Emin, G4double(ie) / nE);
    for (G4int ic = 1; ic <= nC; ++ic)
      fMaxRatio = std::max(fMaxRatio, flux::Intensity(E, G4double(ic) / nC) * std::pow(E, kGamma));
  }
  fMaxRatio *= 1.2;   // safety margin (projection factor <= 1 is already accounted for)
}

void PrimaryGenerator::GeneratePrimaries(G4Event* evt)
{
  // charge
  G4ParticleDefinition* pd = G4MuonMinus::Definition();
  if (fCfg->charge == "mu+") pd = G4MuonPlus::Definition();
  else if (fCfg->charge == "mixed" && G4UniformRand() < fCfg->chargeRatio / (1 + fCfg->chargeRatio))
    pd = G4MuonPlus::Definition();

  // start point: on the D1 top face, 1 um outside it
  G4double lx = 0, ly = 0;
  auto samplePos = [&] {
    if (fCfg->spreadOnD1) { lx = (G4UniformRand() - 0.5) * fDet->D1X(); ly = (G4UniformRand() - 0.5) * fDet->D1Y(); }
  };
  samplePos();
  const G4ThreeVector n = fDet->NormalLab();

  G4double Etot;       // total energy
  G4ThreeVector sky;   // unit vector pointing to where the muon comes from (lab)
  if (fCfg->mode == "gun") {
    Etot = fCfg->energy;
    const G4double th = fCfg->gunTheta, ph = fCfg->gunPhi;
    const G4ThreeVector s(std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th));
    sky = (fCfg->gunFrame == "lab") ? s : fDet->ToLab(s);
    if (sky.dot(n) <= 0)
      G4Exception("PrimaryGenerator", "CR4-101", JustWarning, "gun direction does not enter D1 from above");
  } else {
    PrepareFlux();
    const G4double a = std::pow(fCacheEmin, 1 - kGamma), b = std::pow(fCacheEmax, 1 - kGamma);
    G4double E = 0;
    for (;;) {
      E = std::pow(a + G4UniformRand() * (b - a), 1 / (1 - kGamma));   // E^-gamma proposal (GeV)
      const G4double c = G4UniformRand(), s = std::sqrt(1 - c * c), ph = twopi * G4UniformRand();
      sky.set(s * std::cos(ph), s * std::sin(ph), c);                  // uniform in solid angle, upper hemisphere
      const G4double proj = sky.dot(n);                                 // muons must enter the D1 top face
      if (proj <= 0) continue;
      const G4double r = flux::Intensity(E, c) * std::pow(E, kGamma) * proj;
      if (r > fMaxRatio)
        G4Exception("PrimaryGenerator", "CR4-102", JustWarning, "rejection bound exceeded");
      if (G4UniformRand() * fMaxRatio >= r) continue;
      // accepted from the flux; optional aim window (straight line to the D2 top plane)
      const G4bool aiming = fCfg->aimHX > 0 && fCfg->aimHY > 0;
      G4bool hit = true;
      if (aiming) {
        const G4ThreeVector d = fDet->ToStack(-sky);
        const G4double s = fDet->PlaneZ(4) / d.z();
        hit = std::abs(lx + s * d.x() - fCfg->aimX) < fCfg->aimHX && std::abs(ly + s * d.y() - fCfg->aimY) < fCfg->aimHY;
      }
      fRun->CountFlux(hit);
      if (hit) break;
      samplePos();
    }
    Etot = E * GeV;
  }

  const G4double Ekin = Etot - pd->GetPDGMass();
  fGun->SetParticleDefinition(pd);
  fGun->SetParticleEnergy(Ekin > 0 ? Ekin : 1 * keV);
  fGun->SetParticlePosition(fDet->ToLab(G4ThreeVector(lx, ly, 1 * um)));
  fGun->SetParticleMomentumDirection(-sky);
  fGun->GeneratePrimaryVertex(evt);
}

// =============================================================================================
// Process codes (also written to the .json)
// =============================================================================================
G4int ProcCode(const G4String& n)
{
  static const std::pair<const char*, G4int> table[] = {
    {"Transportation", 0}, {"CoupledTransportation", 0}, {"muMsc", 1}, {"msc", 1}, {"muIoni", 2},
    {"muBrems", 3}, {"muPairProd", 4}, {"muonNuclear", 5}, {"CoulombScat", 6}, {"Decay", 7},
    {"DecayWithSpin", 7}, {"muMinusCaptureAtRest", 8}};
  for (const auto& p : table) if (n == p.first) return p.second;
  return 99;
}
static const char* kProcCodesJson =
  "{\"0\": \"Transportation\", \"1\": \"muMsc\", \"2\": \"muIoni\", \"3\": \"muBrems\", \"4\": \"muPairProd\", "
  "\"5\": \"muonNuclear\", \"6\": \"CoulombScat\", \"7\": \"Decay\", \"8\": \"muMinusCaptureAtRest\", \"99\": \"other\"}";

// =============================================================================================
// Run action
// =============================================================================================
namespace {
struct Booker {
  G4AnalysisManager* am;
  void operator()(const std::string& n, G4int&) { am->CreateNtupleIColumn(n); }
  void operator()(const std::string& n, G4double&) { am->CreateNtupleDColumn(n); }
};
struct Filler {
  G4AnalysisManager* am;
  G4int id = 0;
  void operator()(const std::string&, G4int& v) { am->FillNtupleIColumn(id++, v); }
  void operator()(const std::string&, G4double& v) { am->FillNtupleDColumn(id++, v); }
};
}  // namespace

RunAction::RunAction(const Detector* det, const Config* cfg) : fDet(det), fCfg(cfg)
{
  auto am = G4AnalysisManager::Instance();
  am->SetDefaultFileType("csv");   // plain text; one file per worker thread (see cr4ermes_io.load)
  am->SetVerboseLevel(0);
  am->CreateNtuple("muons", "CR4ERMES primary muons");
  EventRecord r;
  r.Visit(Booker{am});
  am->FinishNtuple();
  auto acc = G4AccumulableManager::Instance();
  acc->Register(fNFlux);
  acc->Register(fNAim);
}

void RunAction::BeginOfRunAction(const G4Run* run)
{
  G4AccumulableManager::Instance()->Reset();
  fBase = fCfg->output + "_run" + std::to_string(run->GetRunID());
  if (IsMaster()) {
    fSeed = fCfg->seed ? fCfg->seed + run->GetRunID() : G4int(std::random_device{}() & 0x7fffffff);
    G4Random::setTheSeed(fSeed);
    fRateHz = (fCfg->mode == "flux")
      ? flux::Rate(fCfg->Emin / GeV, fCfg->Emax / GeV, fDet->NormalLab(), fDet->D1X() * fDet->D1Y() / cm2) : 0;
    G4cout << "### Run " << run->GetRunID() << " -> " << fBase << " (.json, _nt_muons*.csv)  seed=" << fSeed;
    if (fRateHz > 0) G4cout << "  flux rate on D1 = " << fRateHz << " Hz";
    G4cout << G4endl;
  }
  G4AnalysisManager::Instance()->OpenFile(fBase + ".csv");
}

void RunAction::EndOfRunAction(const G4Run* run)
{
  auto am = G4AnalysisManager::Instance();
  am->Write();
  am->CloseFile();
  G4AccumulableManager::Instance()->Merge();
  if (!IsMaster()) return;

  const G4int N = run->GetNumberOfEvent();
  const G4double aimFrac = fNFlux.GetValue() > 0 ? fNAim.GetValue() / fNFlux.GetValue() : 1.;
  const G4double rateEff = fRateHz * aimFrac;   // real-time rate of the muons that were actually simulated
  std::ofstream js(fBase + ".json");
  js << "{\n  \"run\": " << run->GetRunID() << ",\n  \"nEvents\": " << N << ",\n  \"seed\": " << fSeed
     << ",\n  \"geant4\": \"" << G4Version << "\""
     << ",\n  \"fluxModel\": \"Guan et al. 2015 (arXiv:1509.06176), sea level\""
     << ",\n  \"fluxRate_Hz\": " << fRateHz
     << ",\n  \"aimFraction\": " << aimFrac << ",\n  \"nFluxGenerated\": " << fNFlux.GetValue()
     << ",\n  \"exposure_s\": " << (rateEff > 0 ? N / rateEff : 0.)
     << ",\n  \"geometry\": " << fDet->Describe() << ",\n  \"config\": " << fCfg->Describe()
     << ",\n  \"processCodes\": " << kProcCodesJson
     << ",\n  \"fateCodes\": {\"0\": \"exited through D2 bottom\", \"1\": \"escaped elsewhere\", \"2\": \"stopped or decayed\"}"
     << ",\n  \"volumeCodes\": {\"-1\": \"outside\", \"0\": \"D1\", \"1\": \"Slab1\", \"2\": \"Vein\", \"3\": \"Slab2\", \"4\": \"D2\"}"
     << ",\n  \"planes\": [\"D1 top\", \"D1 bottom / slab1 top\", \"vein top\", \"vein bottom / slab2 top\", \"D2 top\", \"D2 bottom\"]"
     << ",\n  \"units\": {\"position\": \"mm (stack frame)\", \"E\": \"GeV, total energy\", \"edep\": \"MeV\", "
        "\"t\": \"ns\", \"L\": \"m (path length)\", \"angles\": \"rad\"}\n}\n";
}

// =============================================================================================
// Event action
// =============================================================================================
void EventAction::BeginOfEventAction(const G4Event* evt)
{
  fRec = EventRecord();
  fRec.evt = evt->GetEventID();
}

void EventAction::EndOfEventAction(const G4Event* evt)
{
  const auto vtx = evt->GetPrimaryVertex(0);
  const auto prim = vtx->GetPrimary(0);
  const G4ThreeVector dir = prim->GetMomentumDirection(), sky = -dir;
  const G4ThreeVector p0 = fDet->ToStack(vtx->GetPosition()), u0 = fDet->ToStack(dir);
  fRec.pdg = prim->GetPDGcode();
  fRec.E0 = prim->GetTotalEnergy() / GeV;
  fRec.zen0 = std::acos(sky.z());
  fRec.azi0 = std::atan2(sky.y(), sky.x());
  fRec.x0 = p0.x() / mm; fRec.y0 = p0.y() / mm;
  fRec.u0x = u0.x(); fRec.u0y = u0.y(); fRec.u0z = u0.z();

  auto am = G4AnalysisManager::Instance();
  fRec.Visit(Filler{am});
  am->AddNtupleRow();
}

// =============================================================================================
// Stepping action
// =============================================================================================
void SteppingAction::Record(G4int k, const G4StepPoint* pt, const G4Track* trk)
{
  auto& r = fEv->Rec();
  auto& h = r.p[k];
  if (h.hit) { ++r.nRecross; return; }   // keep the first crossing
  const G4ThreeVector x = fDet->ToStack(pt->GetPosition()), u = fDet->ToStack(pt->GetMomentumDirection());
  h.hit = 1;
  h.x = x.x() / mm; h.y = x.y() / mm; h.z = x.z() / mm;
  h.ux = u.x(); h.uy = u.y(); h.uz = u.z();
  h.E = pt->GetTotalEnergy() / GeV;
  h.t = pt->GetGlobalTime() / ns;
  h.L = trk->GetTrackLength() / m;
}

void SteppingAction::UserSteppingAction(const G4Step* step)
{
  const G4Track* trk = step->GetTrack();
  const G4StepPoint* pre = step->GetPreStepPoint();
  const G4StepPoint* post = step->GetPostStepPoint();
  const Vol vPre = fDet->Classify(pre->GetTouchableHandle()->GetVolume()->GetLogicalVolume());
  const auto postPV = post->GetTouchableHandle()->GetVolume();
  const Vol vPost = postPV ? fDet->Classify(postPV->GetLogicalVolume()) : kOther;
  const G4bool entering = post->GetStepStatus() == fGeomBoundary && vPost != vPre;
  auto& r = fEv->Rec();

  // --- secondaries (only present with keepSecondaries) ---
  if (trk->GetParentID() != 0) {
    if (entering && trk->GetDefinition()->GetPDGCharge() != 0) {
      if (vPost == kD1) ++r.nSecD1;
      if (vPost == kD2) ++r.nSecD2;
    }
    if (vPre == kD1) r.edepSecD1 += step->GetTotalEnergyDeposit() / MeV;
    if (vPre == kD2) r.edepSecD2 += step->GetTotalEnergyDeposit() / MeV;
    return;
  }

  // --- primary muon ---
  if (vPre == kD1) r.edepD1 += step->GetTotalEnergyDeposit() / MeV;
  if (vPre == kD2) r.edepD2 += step->GetTotalEnergyDeposit() / MeV;

  const G4VProcess* proc = post->GetProcessDefinedStep();
  const G4int pc = proc ? ProcCode(proc->GetProcessName()) : -1;
  if (vPre != kOther) {   // single-step extremes, in matter only
    const G4double dE = (pre->GetKineticEnergy() - post->GetKineticEnergy()) / GeV;
    const G4double dTh = pre->GetMomentumDirection().angle(post->GetMomentumDirection());
    const G4double z = fDet->ToStack(post->GetPosition()).z() / mm;
    if (dE > r.maxLoss) { r.maxLoss = dE; r.maxLossZ = z; r.maxLossProc = pc; }
    if (dTh > r.maxDefl) { r.maxDefl = dTh; r.maxDeflZ = z; r.maxDeflProc = pc; }
  }

  if (entering) {
    G4int k = -1;
    switch (vPost) {
      case kD1: k = 0; break;
      case kSlab1: k = 1; break;
      case kVein: k = 2; break;
      case kSlab2: k = 3; break;
      case kD2: k = 4; break;
      default: if (vPre == kD2) k = 5;
    }
    if (k >= 0) Record(k, post, trk);
  }

  const G4bool leftWorld = post->GetStepStatus() == fWorldBoundary;
  if (leftWorld || trk->GetTrackStatus() == fStopAndKill || trk->GetTrackStatus() == fKillTrackAndSecondaries) {
    r.fate = r.p[5].hit ? 0 : (leftWorld ? 1 : 2);
    r.fateVol = leftWorld ? kOther : vPre;
    r.endProc = pc;
    const G4ThreeVector x = fDet->ToStack(post->GetPosition());
    r.xEnd = x.x() / mm; r.yEnd = x.y() / mm; r.zEnd = x.z() / mm;
    r.Eend = post->GetTotalEnergy() / GeV;
  }
}

// =============================================================================================
// Stacking action
// =============================================================================================
G4ClassificationOfNewTrack StackingAction::ClassifyNewTrack(const G4Track* trk)
{
  if (trk->GetParentID() == 0) return fUrgent;
  if (!fCfg->keepSecondaries) return fKill;
  const auto pd = trk->GetDefinition();
  if (pd->GetPDGCharge() == 0 && pd->GetLeptonNumber() != 0) return fKill;   // neutrinos
  const G4double z = fDet->ToStack(trk->GetPosition()).z(), w = fCfg->secWindow;
  return (z > fDet->PlaneZ(1) - w || z < fDet->PlaneZ(4) + w) ? fUrgent : fKill;
}

// =============================================================================================
void ActionInitialization::BuildForMaster() const { SetUserAction(new RunAction(fDet, fCfg)); }

void ActionInitialization::Build() const
{
  auto run = new RunAction(fDet, fCfg);
  SetUserAction(run);
  SetUserAction(new PrimaryGenerator(fDet, fCfg, run));
  auto ev = new EventAction(fDet);
  SetUserAction(ev);
  SetUserAction(new SteppingAction(fDet, ev));
  SetUserAction(new StackingAction(fDet, fCfg));
}
