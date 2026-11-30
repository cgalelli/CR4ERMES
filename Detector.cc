#include "Detector.hh"

#include "G4Box.hh"
#include "G4ChordFinder.hh"
#include "G4ClassicalRK4.hh"
#include "G4EqMagElectricField.hh"
#include "G4Exception.hh"
#include "G4FieldManager.hh"
#include "G4GenericMessenger.hh"
#include "G4LogicalVolume.hh"
#include "G4MagIntegratorDriver.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4Transform3D.hh"
#include "G4UniformElectricField.hh"
#include <cmath>
#include <sstream>

Detector::Detector()
  : fSlab1T(50 * m), fVeinT(1 * m), fSlab2T(50 * m),
    fD1X(1 * m), fD1Y(1 * m), fD1T(1 * cm), fD2T(1 * cm), fLateral(2 * km)
{
  DefineMaterials();

  fMsg = new G4GenericMessenger(this, "/cr4ermes/det/", "Geometry (PreInit only: one geometry per job)");
  auto pre = [](G4GenericMessenger::Command& c) { c.SetStates(G4State_PreInit); c.SetToBeBroadcasted(false); };

  pre(fMsg->DeclarePropertyWithUnit("tiltTheta", "deg", fTiltTheta,
      "Zenith angle of the D1 normal (slope of the hillside). The whole stack is rotated."));
  pre(fMsg->DeclarePropertyWithUnit("tiltPhi", "deg", fTiltPhi, "Azimuth of the D1 normal in the lab."));
  pre(fMsg->DeclarePropertyWithUnit("slab1", "m", fSlab1T, "Thickness of rock slab between D1 and the vein."));
  pre(fMsg->DeclarePropertyWithUnit("vein", "m", fVeinT, "Vein thickness (0 = no vein)."));
  pre(fMsg->DeclarePropertyWithUnit("slab2", "m", fSlab2T, "Thickness of rock slab between the vein and D2."));
  pre(fMsg->DeclarePropertyWithUnit("d1X", "cm", fD1X, "D1 full size along stack x."));
  pre(fMsg->DeclarePropertyWithUnit("d1Y", "cm", fD1Y, "D1 full size along stack y."));
  pre(fMsg->DeclarePropertyWithUnit("d1Thickness", "mm", fD1T, "D1 thickness."));
  pre(fMsg->DeclarePropertyWithUnit("d2Thickness", "mm", fD2T, "D2 thickness (D2 spans the full lateral size)."));
  pre(fMsg->DeclarePropertyWithUnit("lateral", "m", fLateral, "Full lateral size of slabs and D2."));
  pre(fMsg->DeclareProperty("rockMaterial", fRockMat, "Material of the two slabs (StdRock, Quartz or any G4_ name)."));
  pre(fMsg->DeclareProperty("veinMaterial", fVeinMat, "Material of the vein."));
  pre(fMsg->DeclareProperty("detMaterial", fDetMat, "Material of D1 and D2."));
  pre(fMsg->DeclareProperty("veinEField", fVeinE_kVm,
      "Uniform E field in the vein, stack-frame components in kV/m (0 0 0 = off)."));
}

Detector::~Detector() { delete fMsg; }

void Detector::DefineMaterials()
{
  auto nist = G4NistManager::Instance();
  nist->FindOrBuildMaterial("G4_Galactic");
  nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");

  // Standard rock, the reference medium of muon range tables
  // (Groom, Mokhov & Striganov, At. Data Nucl. Data Tables 78 (2001) 183): Z=11, A=22, 2.65 g/cm3, I=136.4 eV.
  auto rock = new G4Material("StdRock", 11., 22. * g / mole, 2.65 * g / cm3, kStateSolid);
  rock->GetIonisation()->SetMeanExcitationEnergy(136.4 * eV);

  // alpha-quartz, SiO2 by atom count (NIST's G4_SILICON_DIOXIDE has the fused-silica density 2.32).
  auto quartz = new G4Material("Quartz", 2.65 * g / cm3, 2, kStateSolid);
  quartz->AddElement(nist->FindOrBuildElement("Si"), 1);
  quartz->AddElement(nist->FindOrBuildElement("O"), 2);
  quartz->GetIonisation()->SetMeanExcitationEnergy(139.2 * eV);
}

G4Material* Detector::GetMat(const G4String& name) const
{
  G4Material* m = G4Material::GetMaterial(name, false);
  if (!m) m = G4NistManager::Instance()->FindOrBuildMaterial(name);
  if (!m) G4Exception("Detector::GetMat", "CR4-001", FatalException, ("Unknown material " + name).c_str());
  return m;
}

G4VPhysicalVolume* Detector::Construct()
{
  if (fD1X > fLateral || fD1Y > fLateral)
    G4Exception("Detector::Construct", "CR4-002", FatalException, "D1 larger than the lateral size.");

  // plane z positions in the stack frame
  fPlaneZ[0] = 0.;
  fPlaneZ[1] = fPlaneZ[0] - fD1T;
  fPlaneZ[2] = fPlaneZ[1] - fSlab1T;
  fPlaneZ[3] = fPlaneZ[2] - fVeinT;
  fPlaneZ[4] = fPlaneZ[3] - fSlab2T;
  fPlaneZ[5] = fPlaneZ[4] - fD2T;

  // rotation: stack +z -> lab direction (sin th cos ph, sin th sin ph, cos th)
  fRot = G4RotationMatrix();
  fRot.rotateY(fTiltTheta);
  fRot.rotateZ(fTiltPhi);
  fRotInv = fRot.inverse();

  auto vac = GetMat("G4_Galactic");
  const G4double above = 1 * m, below = 1 * m;
  const G4double envTop = above, envBot = fPlaneZ[5] - below;
  const G4double envHZ = 0.5 * (envTop - envBot), envZc = 0.5 * (envTop + envBot);
  const G4double envHXY = 0.5 * fLateral + 1 * m;

  const G4double worldH = 1.05 * (std::sqrt(2 * envHXY * envHXY + envHZ * envHZ) + std::abs(envZc)) + 1 * m;
  auto worldLV = new G4LogicalVolume(new G4Box("World", worldH, worldH, worldH), vac, "World");
  auto worldPV = new G4PVPlacement(nullptr, {}, worldLV, "World", nullptr, false, 0);

  // Envelope = the stack frame. Placed so that the stack origin coincides with the lab origin.
  auto envLV = new G4LogicalVolume(new G4Box("Envelope", envHXY, envHXY, envHZ), vac, "Envelope");
  new G4PVPlacement(G4Transform3D(fRot, fRot * G4ThreeVector(0, 0, envZc)), envLV, "Envelope", worldLV, false, 0, true);

  struct Layer { Vol id; const char* name; G4double hx, hy, zTop, zBot; G4String mat; };
  const Layer layers[] = {
    {kD1,    "D1",    0.5 * fD1X,     0.5 * fD1Y,     fPlaneZ[0], fPlaneZ[1], fDetMat},
    {kSlab1, "Slab1", 0.5 * fLateral, 0.5 * fLateral, fPlaneZ[1], fPlaneZ[2], fRockMat},
    {kVein,  "Vein",  0.5 * fLateral, 0.5 * fLateral, fPlaneZ[2], fPlaneZ[3], fVeinMat},
    {kSlab2, "Slab2", 0.5 * fLateral, 0.5 * fLateral, fPlaneZ[3], fPlaneZ[4], fRockMat},
    {kD2,    "D2",    0.5 * fLateral, 0.5 * fLateral, fPlaneZ[4], fPlaneZ[5], fDetMat},
  };
  fLV.fill(nullptr);
  for (const auto& L : layers) {
    const G4double hz = 0.5 * (L.zTop - L.zBot);
    if (hz <= 0) continue;   // zero-thickness layer: skipped
    auto lv = new G4LogicalVolume(new G4Box(L.name, L.hx, L.hy, hz), GetMat(L.mat), L.name);
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, 0.5 * (L.zTop + L.zBot) - envZc), lv, L.name, envLV, false, 0, true);
    fLV[L.id] = lv;
  }
  return worldPV;
}

void Detector::ConstructSDandField()
{
  // Hook for the piezoelectric field. Today: optional uniform field in the vein (per worker thread).
  // Replace G4UniformElectricField with a field-map class when the piezo model is available.
  if (fVeinE_kVm.mag2() == 0. || !fLV[kVein]) return;
  const G4ThreeVector E = fRot * (fVeinE_kVm * (kilovolt / m));   // Geant4 fields live in the global frame
  auto field = new G4UniformElectricField(E);
  auto eq = new G4EqMagElectricField(field);
  auto stepper = new G4ClassicalRK4(eq, 8);
  auto driver = new G4MagInt_Driver(1e-3 * mm, stepper, stepper->GetNumberOfVariables());
  auto fm = new G4FieldManager();
  fm->SetDetectorField(field);
  fm->SetChordFinder(new G4ChordFinder(driver));
  fm->SetFieldChangesEnergy(true);
  fLV[kVein]->SetFieldManager(fm, true);
}

Vol Detector::Classify(const G4LogicalVolume* lv) const
{
  for (G4int i = 0; i < 5; ++i)
    if (lv && lv == fLV[i]) return static_cast<Vol>(i);
  return kOther;
}

G4String Detector::Describe() const
{
  std::ostringstream s;
  s << "{\"tiltTheta_deg\": " << fTiltTheta / deg << ", \"tiltPhi_deg\": " << fTiltPhi / deg
    << ", \"slab1_m\": " << fSlab1T / m << ", \"vein_m\": " << fVeinT / m << ", \"slab2_m\": " << fSlab2T / m
    << ", \"d1X_m\": " << fD1X / m << ", \"d1Y_m\": " << fD1Y / m << ", \"d1Thickness_mm\": " << fD1T / mm
    << ", \"d2Thickness_mm\": " << fD2T / mm << ", \"lateral_m\": " << fLateral / m
    << ", \"rockMaterial\": \"" << fRockMat << "\", \"veinMaterial\": \"" << fVeinMat
    << "\", \"detMaterial\": \"" << fDetMat << "\", \"veinEField_kVm_stack\": [" << fVeinE_kVm.x() << ", "
    << fVeinE_kVm.y() << ", " << fVeinE_kVm.z() << "], \"planeZ_mm\": [";
  for (G4int k = 0; k < kNPlanes; ++k) s << (k ? ", " : "") << fPlaneZ[k] / mm;
  s << "]}";
  return s.str();
}
