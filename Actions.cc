#include "Actions.hh"

#include "G4AccumulableManager.hh"
#include "G4Threading.hh"
#include "G4AutoLock.hh"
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
#include "G4Version.hh"
#include "Randomize.hh"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <map>
#include <random>
#include <sstream>
#include <vector>

// =============================================================================================
// Config
// =============================================================================================
Config::Config() : Emin(1 * GeV), Emax(100 * TeV)
{
  using Cmd = G4GenericMessenger::Command;
  auto idle = [](Cmd& c) -> Cmd& { c.SetStates(G4State_PreInit, G4State_Idle); c.SetToBeBroadcasted(false); return c; };
  fGen = new G4GenericMessenger(this, "/cr4ermes/gen/", "Primary muons");
  idle(fGen->DeclareProperty("mode", mode, "flux (stage 1) or file (stage 2)")).SetCandidates("flux file");
  idle(fGen->DeclareProperty("inputFile", inputFile, "file mode: CSV with evt,q,x,y,z,px,py,pz (D1 frame, m, GeV/c)"));
  idle(fGen->DeclareProperty("charge", charge, "flux: mu-, mu+ or mixed")).SetCandidates("mu- mu+ mixed");
  idle(fGen->DeclareProperty("chargeRatio", chargeRatio, "flux: N(mu+)/N(mu-) for mixed"));
  idle(fGen->DeclarePropertyWithUnit("Emin", "GeV", Emin, "flux: minimum total energy"));
  idle(fGen->DeclarePropertyWithUnit("Emax", "GeV", Emax, "flux: maximum total energy"));
  idle(fGen->DeclareProperty("spreadOnD1", spreadOnD1, "flux: uniform start point on D1 (else its centre)"));
  idle(fGen->DeclarePropertyWithUnit("aimX", "m", aimX, "flux: aim window centre x on the plane z = aimZ"));
  idle(fGen->DeclarePropertyWithUnit("aimY", "m", aimY, "flux: aim window centre y"));
  idle(fGen->DeclarePropertyWithUnit("aimZ", "m", aimZ, "flux: depth of the aim plane (0: rock1Depth)"));
  idle(fGen->DeclarePropertyWithUnit("aimHalfX", "m", aimHX, "flux: aim window half size x (0 = off)"));
  idle(fGen->DeclarePropertyWithUnit("aimHalfY", "m", aimHY, "flux: aim window half size y (0 = off)"));
  fRun = new G4GenericMessenger(this, "/cr4ermes/run/", "Output and bookkeeping");
  idle(fRun->DeclareProperty("output", output, "output base name: <output>_run<N>.json and _nt_muons_t*.csv"));
  idle(fRun->DeclareProperty("seed", seed, "0 = fresh random seed per run, else seed + runID"));
}

Config::~Config() { delete fGen; delete fRun; }

G4String Config::Describe() const
{
  std::ostringstream s;
  s << std::setprecision(12) << "{\"mode\": \"" << mode << "\", \"inputFile\": \"" << inputFile << "\", \"charge\": \"" << charge
    << "\", \"chargeRatio\": " << chargeRatio << ", \"Emin_GeV\": " << Emin / GeV << ", \"Emax_GeV\": " << Emax / GeV
    << ", \"spreadOnD1\": " << (spreadOnD1 ? "true" : "false") << ", \"aim_m\": [" << aimX / m << ", " << aimY / m
    << ", " << aimZ / m << ", " << aimHX / m << ", " << aimHY / m << "], \"physList\": \"" << physList << "\"}";
  return s.str();
}

// =============================================================================================
// Flux model: Guan et al. 2015 (arXiv:1509.06176), sea level
// =============================================================================================
namespace flux {
static G4double CosStar(G4double c)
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
  std::vector<G4double> proj(nC);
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
// Input file (stage 2): loaded once, shared by all threads
// =============================================================================================
namespace {
struct InRow { G4int evt, q; G4double x, y, z, px, py, pz; };
std::vector<InRow> gRows;
G4String gLoaded;
G4Mutex gMutex = G4MUTEX_INITIALIZER;

void LoadInput(const G4String& path)
{
  G4AutoLock lock(&gMutex);
  if (gLoaded == path) return;
  std::ifstream in(path);
  if (!in) G4Exception("PrimaryGenerator", "CR4-101", FatalException, ("cannot open input file " + path).c_str());
  std::string line;
  std::getline(in, line);
  std::map<std::string, int> col;
  { std::stringstream ss(line); std::string name; int i = 0;
    while (std::getline(ss, name, ',')) { name.erase(name.find_last_not_of(" \r\n\t") + 1); col[name] = i++; } }
  for (const char* need : {"evt", "q", "x", "y", "z", "px", "py", "pz"})
    if (!col.count(need))
      G4Exception("PrimaryGenerator", "CR4-102", FatalException, (std::string("input file lacks column ") + need).c_str());
  gRows.clear();
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    std::vector<double> v; std::stringstream ss(line); std::string tok;
    while (std::getline(ss, tok, ',')) v.push_back(std::stod(tok));
    gRows.push_back({G4int(v[col["evt"]]), G4int(v[col["q"]]), v[col["x"]], v[col["y"]], v[col["z"]],
                     v[col["px"]], v[col["py"]], v[col["pz"]]});
  }
  gLoaded = path;
  G4cout << "### read " << gRows.size() << " muons from " << path << G4endl;
}
}  // namespace

// =============================================================================================
// Primary generator
// =============================================================================================
PrimaryGenerator::PrimaryGenerator(const Detector* det, const Config* cfg, RunAction* run, EventAction* ev)
  : fDet(det), fCfg(cfg), fRun(run), fEv(ev), fGun(new G4ParticleGun(1)) {}

PrimaryGenerator::~PrimaryGenerator() { delete fGun; }

void PrimaryGenerator::GeneratePrimaries(G4Event* evt)
{
  if (fCfg->mode == "file") FromFile(evt);
  else FromFlux(evt);
}

void PrimaryGenerator::PrepareFlux()
{
  const G4double Emin = fCfg->Emin / GeV, Emax = fCfg->Emax / GeV;
  const G4ThreeVector n = fDet->SkyNormalLab();
  if (Emin == fCacheEmin && Emax == fCacheEmax && n == fCacheN) return;
  fCacheEmin = Emin; fCacheEmax = Emax; fCacheN = n;
  fMaxRatio = 0;
  for (G4int ie = 0; ie <= 300; ++ie) {
    const G4double E = Emin * std::pow(Emax / Emin, ie / 300.);
    for (G4int ic = 1; ic <= 300; ++ic)
      fMaxRatio = std::max(fMaxRatio, flux::Intensity(E, ic / 300.) * std::pow(E, kGamma));
  }
  fMaxRatio *= 1.2;
}

void PrimaryGenerator::FromFlux(G4Event* evt)
{
  G4ParticleDefinition* pd = G4MuonMinus::Definition();
  if (fCfg->charge == "mu+") pd = G4MuonPlus::Definition();
  else if (fCfg->charge == "mixed" && G4UniformRand() < fCfg->chargeRatio / (1 + fCfg->chargeRatio))
    pd = G4MuonPlus::Definition();

  const G4double half = 0.5 * fDet->D1Size();
  G4double lx = 0, ly = 0;
  auto samplePos = [&] {
    if (fCfg->spreadOnD1) { lx = (2 * G4UniformRand() - 1) * half; ly = (2 * G4UniformRand() - 1) * half; }
  };
  samplePos();
  const G4ThreeVector n = fDet->SkyNormalLab();
  const G4double zAim = fCfg->aimZ > 0 ? fCfg->aimZ : fDet->Rock1Depth();
  const G4bool aiming = fCfg->aimHX > 0 && fCfg->aimHY > 0;

  PrepareFlux();
  const G4double a = std::pow(fCacheEmin, 1 - kGamma), b = std::pow(fCacheEmax, 1 - kGamma);
  G4double E = 0;
  G4ThreeVector sky;
  for (;;) {
    E = std::pow(a + G4UniformRand() * (b - a), 1 / (1 - kGamma));
    const G4double c = G4UniformRand(), s = std::sqrt(1 - c * c), ph = twopi * G4UniformRand();
    sky.set(s * std::cos(ph), s * std::sin(ph), c);
    const G4double proj = sky.dot(n);
    if (proj <= 0) continue;
    const G4double r = flux::Intensity(E, c) * std::pow(E, kGamma) * proj;
    if (r > fMaxRatio) G4Exception("PrimaryGenerator", "CR4-103", JustWarning, "rejection bound exceeded");
    if (G4UniformRand() * fMaxRatio >= r) continue;
    G4bool hit = true;
    if (aiming) {
      const G4ThreeVector d = fDet->ToFrame(-sky);
      const G4double sl = zAim / d.z();
      hit = std::abs(lx + sl * d.x() - fCfg->aimX) < fCfg->aimHX && std::abs(ly + sl * d.y() - fCfg->aimY) < fCfg->aimHY;
    }
    fRun->CountFlux(hit);
    if (hit) break;
    samplePos();
  }
  const G4double Ekin = E * GeV - pd->GetPDGMass();
  fGun->SetParticleDefinition(pd);
  fGun->SetParticleEnergy(Ekin > 0 ? Ekin : 1 * keV);
  fGun->SetParticlePosition(fDet->ToLab(G4ThreeVector(lx, ly, -1 * um)));
  fGun->SetParticleMomentumDirection(-sky);
  fGun->GeneratePrimaryVertex(evt);
}

void PrimaryGenerator::FromFile(G4Event* evt)
{
  LoadInput(fCfg->inputFile);
  const G4int i = evt->GetEventID();
  if (i >= G4int(gRows.size()))
    G4Exception("PrimaryGenerator", "CR4-104", FatalException, "more events requested than rows in the input file");
  const InRow& r = gRows[i];
  G4ParticleDefinition* pd = G4MuonMinus::Definition();
  if (r.q > 0) pd = G4MuonPlus::Definition();
  const G4ThreeVector p(r.px, r.py, r.pz);   // GeV/c, D1 frame
  const G4double pmag = p.mag() * GeV, mass = pd->GetPDGMass();
  const G4ThreeVector u = p.unit();
  fEv->Rec().evt_in = r.evt;
  fGun->SetParticleDefinition(pd);
  fGun->SetParticleEnergy(std::sqrt(pmag * pmag + mass * mass) - mass);
  fGun->SetParticlePosition(fDet->ToLab(G4ThreeVector(r.x, r.y, r.z) * m + 1 * um * u));
  fGun->SetParticleMomentumDirection(fDet->ToLab(u));
  fGun->GeneratePrimaryVertex(evt);
}

// =============================================================================================
// Run action
// =============================================================================================
namespace {
struct HeaderWriter {
  std::ostream& o; bool first = true;
  template <class T> void operator()(const std::string& n, T&) { o << (first ? "" : ",") << n; first = false; }
};
struct RowWriter {
  std::ostream& o; bool first = true;
  template <class T> void operator()(const std::string&, T& v) { o << (first ? "" : ",") << v; first = false; }
};
}  // namespace

RunAction::RunAction(const Detector* det, const Config* cfg) : fDet(det), fCfg(cfg)
{
  auto acc = G4AccumulableManager::Instance();
  acc->Register(fNFlux);
  acc->Register(fNAim);
}

void RunAction::WriteRow(EventRecord& r)
{
  if (!fOut.is_open()) return;
  r.Visit(RowWriter{fOut});
  fOut << "\n";
}

void RunAction::BeginOfRunAction(const G4Run* run)
{
  G4AccumulableManager::Instance()->Reset();
  fBase = fCfg->output + "_run" + std::to_string(run->GetRunID());
  if (IsMaster()) {
    fSeed = fCfg->seed ? fCfg->seed + run->GetRunID() : G4int(std::random_device{}() & 0x7fffffff);
    G4Random::setTheSeed(fSeed);
    fRateHz = (fCfg->mode == "flux")
      ? flux::Rate(fCfg->Emin / GeV, fCfg->Emax / GeV, fDet->SkyNormalLab(),
                   fDet->D1Size() * fDet->D1Size() / cm2) : 0;
    G4cout << "### Run " << run->GetRunID() << " (stage " << fDet->Stage() << ") -> " << fBase << "  seed=" << fSeed;
    if (fRateHz > 0) G4cout << "  flux rate on D1 = " << fRateHz << " Hz";
    G4cout << G4endl;
  }
  if (!IsMaster()) {
    fOut.open(fBase + "_t" + std::to_string(G4Threading::G4GetThreadId()) + ".csv");
    fOut << std::setprecision(12);
    EventRecord r;
    r.Visit(HeaderWriter{fOut});
    fOut << "\n";
  }
}

void RunAction::EndOfRunAction(const G4Run* run)
{
  if (fOut.is_open()) fOut.close();
  G4AccumulableManager::Instance()->Merge();
  if (!IsMaster()) return;
  {  // merge the per-thread files into <base>.csv
    std::ofstream all(fBase + ".csv");
    G4bool header = false;
    for (G4int t = 0; t < 1024; ++t) {
      const std::string f = fBase + "_t" + std::to_string(t) + ".csv";
      std::ifstream in(f);
      if (!in) { if (t > 0) break; else continue; }
      std::string line;
      std::getline(in, line);
      if (!header) { all << line << "\n"; header = true; }
      while (std::getline(in, line)) all << line << "\n";
      in.close();
      std::remove(f.c_str());
    }
  }
  const G4int N = run->GetNumberOfEvent();
  const G4double aimFrac = fNFlux.GetValue() > 0 ? fNAim.GetValue() / fNFlux.GetValue() : 1.;
  const G4double rateEff = fRateHz * aimFrac;
  std::ofstream js(fBase + ".json");
  js << std::setprecision(12);
  js << "{\n  \"run\": " << run->GetRunID() << ",\n  \"stage\": " << fDet->Stage() << ",\n  \"nEvents\": " << N
     << ",\n  \"seed\": " << fSeed << ",\n  \"geant4\": \"" << G4Version << "\""
     << ",\n  \"fluxModel\": \"Guan et al. 2015 (arXiv:1509.06176), sea level\""
     << ",\n  \"fluxRate_Hz\": " << fRateHz << ",\n  \"aimFraction\": " << aimFrac
     << ",\n  \"exposure_s\": " << (rateEff > 0 ? N / rateEff : 0.)
     << ",\n  \"geometry\": " << fDet->Describe() << ",\n  \"config\": " << fCfg->Describe()
     << ",\n  \"fateCodes\": {\"0\": \"reached the end face\", \"1\": \"left through the side\", "
        "\"2\": \"stopped or decayed\", \"3\": \"went back or other\"}"
     << ",\n  \"units\": {\"position\": \"m (D1 frame)\", \"momentum\": \"GeV/c (D1 frame)\", \"E\": \"GeV, total\", "
        "\"t\": \"ns\", \"L\": \"m (path length)\", \"angles\": \"rad\"}\n}\n";
}

// =============================================================================================
// Event action
// =============================================================================================
void EventAction::BeginOfEventAction(const G4Event* evt)
{
  const G4int keep = fRec.evt_in;   // set by the generator before this call in file mode
  fRec = EventRecord();
  fRec.evt = evt->GetEventID();
  fRec.evt_in = keep;
}

void EventAction::EndOfEventAction(const G4Event* evt)
{
  const auto vtx = evt->GetPrimaryVertex(0);
  const auto prim = vtx->GetPrimary(0);
  const G4ThreeVector dir = prim->GetMomentumDirection(), sky = -dir;
  const G4ThreeVector p0 = fDet->ToFrame(vtx->GetPosition()), u0 = fDet->ToFrame(dir);
  fRec.pdg = prim->GetPDGcode();
  fRec.q = fRec.pdg == -13 ? 1 : -1;
  fRec.E0 = prim->GetTotalEnergy() / GeV;
  fRec.zen0 = std::acos(sky.z());
  fRec.azi0 = std::atan2(sky.y(), sky.x());
  fRec.x0 = p0.x() / m; fRec.y0 = p0.y() / m; fRec.z0 = p0.z() / m;
  fRec.u0x = u0.x(); fRec.u0y = u0.y(); fRec.u0z = u0.z();
  fRun->WriteRow(fRec);
  fRec.evt_in = -1;
}

// =============================================================================================
// Stepping action: record the muon where it leaves the rock, then stop it
// =============================================================================================
void SteppingAction::Finish(G4int fate, const G4StepPoint* pt, G4Track* trk)
{
  auto& r = fEv->Rec();
  if (r.fate >= 0) return;
  const G4ThreeVector x = fDet->ToFrame(pt->GetPosition()), p = fDet->ToFrame(pt->GetMomentum());
  r.fate = fate;
  r.x = x.x() / m; r.y = x.y() / m; r.z = x.z() / m;
  r.px = p.x() / GeV; r.py = p.y() / GeV; r.pz = p.z() / GeV;
  r.E = pt->GetTotalEnergy() / GeV;
  r.t = pt->GetGlobalTime() / ns;
  r.L = trk->GetTrackLength() / m;
  trk->SetTrackStatus(fStopAndKill);
}

void SteppingAction::UserSteppingAction(const G4Step* step)
{
  G4Track* trk = step->GetTrack();
  if (trk->GetParentID() != 0) return;
  const G4StepPoint* pre = step->GetPreStepPoint();
  const G4StepPoint* post = step->GetPostStepPoint();
  const auto postPV = post->GetTouchableHandle()->GetVolume();
  const G4bool inRock = fDet->IsRock(pre->GetTouchableHandle()->GetVolume()->GetLogicalVolume());
  const G4bool leaving = inRock && post->GetStepStatus() == fGeomBoundary &&
                         !(postPV && fDet->IsRock(postPV->GetLogicalVolume()));
  const G4double tol = 1e-3 * mm;

  if (leaving) {
    const G4ThreeVector x = fDet->ToFrame(post->GetPosition());
    G4int fate = 1;
    if (fDet->Stage() == 1) {
      if (std::abs((x - fDet->VeinEntryPoint()).dot(fDet->VeinNormal())) < tol) fate = 0;
      else if (std::abs(x.z()) < tol) fate = 3;
    } else {
      if (std::abs((x - fDet->EndPoint()).dot(fDet->EndNormal())) < tol) fate = 0;
      else if (std::abs((x - fDet->VeinExitPoint()).dot(fDet->VeinNormal())) < tol) fate = 3;
    }
    Finish(fate, post, trk);
    return;
  }
  if (post->GetStepStatus() == fWorldBoundary) { Finish(3, post, trk); return; }
  if (trk->GetTrackStatus() == fStopAndKill || trk->GetTrackStatus() == fKillTrackAndSecondaries)
    Finish(2, post, trk);
}

G4ClassificationOfNewTrack StackingAction::ClassifyNewTrack(const G4Track* trk)
{
  return trk->GetParentID() == 0 ? fUrgent : fKill;
}

// =============================================================================================
void ActionInitialization::BuildForMaster() const { SetUserAction(new RunAction(fDet, fCfg)); }

void ActionInitialization::Build() const
{
  auto run = new RunAction(fDet, fCfg);
  SetUserAction(run);
  auto ev = new EventAction(fDet, run);
  SetUserAction(ev);
  SetUserAction(new PrimaryGenerator(fDet, fCfg, run, ev));
  SetUserAction(new SteppingAction(fDet, ev));
  SetUserAction(new StackingAction());
}
