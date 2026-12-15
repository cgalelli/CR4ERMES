#include "Detector.hh"

#include "G4Box.hh"
#include "G4Exception.hh"
#include "G4GenericMessenger.hh"
#include "G4IntersectionSolid.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "G4Transform3D.hh"
#include <cmath>
#include <iomanip>
#include <sstream>

Detector::Detector() : fD1Size(1 * m), fRock1(50 * m), fVeinT(1 * m), fRock2(50 * m), fLateral(2 * km)
{
  auto nist = G4NistManager::Instance();
  nist->FindOrBuildMaterial("G4_Galactic");
  // Standard rock (Groom, Mokhov & Striganov 2001): Z = 11, A = 22, 2.65 g/cm3, I = 136.4 eV
  auto rock = new G4Material("StdRock", 11., 22. * g / mole, 2.65 * g / cm3, kStateSolid);
  rock->GetIonisation()->SetMeanExcitationEnergy(136.4 * eV);
  // alpha-quartz, SiO2 by atom count, 2.65 g/cm3
  auto quartz = new G4Material("Quartz", 2.65 * g / cm3, 2, kStateSolid);
  quartz->AddElement(nist->FindOrBuildElement("Si"), 1);
  quartz->AddElement(nist->FindOrBuildElement("O"), 2);
  quartz->GetIonisation()->SetMeanExcitationEnergy(139.2 * eV);

  fMsg = new G4GenericMessenger(this, "/cr4ermes/det/", "Geometry (PreInit only: one geometry per job)");
  auto pre = [](G4GenericMessenger::Command& c) { c.SetStates(G4State_PreInit); c.SetToBeBroadcasted(false); };
  pre(fMsg->DeclareProperty("stage", fStage, "1: D1 -> rock 1 -> vein entry face; 2: vein exit face -> rock 2 -> end face"));
  pre(fMsg->DeclarePropertyWithUnit("d1Zenith", "deg", fD1Zenith, "Lab zenith angle of the sky-facing normal of D1"));
  pre(fMsg->DeclarePropertyWithUnit("d1Azimuth", "deg", fD1Azimuth, "Lab azimuth of the sky-facing normal of D1"));
  pre(fMsg->DeclarePropertyWithUnit("d1Size", "m", fD1Size, "Side of the square D1"));
  pre(fMsg->DeclarePropertyWithUnit("rock1Depth", "m", fRock1, "Distance from D1 to the vein entry face, along the D1 axis"));
  pre(fMsg->DeclarePropertyWithUnit("veinThickness", "m", fVeinT, "Vein thickness, along its normal"));
  pre(fMsg->DeclarePropertyWithUnit("veinZenith", "deg", fVeinZenith, "Angle of the vein normal from the D1 +z axis"));
  pre(fMsg->DeclarePropertyWithUnit("veinAzimuth", "deg", fVeinAzimuth, "Azimuth of the vein normal from the D1 x axis"));
  pre(fMsg->DeclarePropertyWithUnit("rock2Depth", "m", fRock2, "Rock 2 thickness along the D1 axis, from the vein exit face"));
  pre(fMsg->DeclarePropertyWithUnit("endZenith", "deg", fEndZenith, "Angle of the rock-2 end-face normal from the D1 +z axis"));
  pre(fMsg->DeclarePropertyWithUnit("endAzimuth", "deg", fEndAzimuth, "Azimuth of the rock-2 end-face normal from the D1 x axis"));
  pre(fMsg->DeclarePropertyWithUnit("lateral", "m", fLateral, "Full lateral size of both rocks (D1 frame x and y)"));
  pre(fMsg->DeclareProperty("rockMaterial", fRockMat, "Rock material (StdRock, Quartz or any G4_ name)"));
}

Detector::~Detector() { delete fMsg; }

G4Material* Detector::GetMat(const G4String& name) const
{
  G4Material* m = G4Material::GetMaterial(name, false);
  if (!m) m = G4NistManager::Instance()->FindOrBuildMaterial(name);
  if (!m) G4Exception("Detector", "CR4-001", FatalException, ("Unknown material " + name).c_str());
  return m;
}

G4VPhysicalVolume* Detector::Construct()
{
  if (fStage != 1 && fStage != 2) G4Exception("Detector", "CR4-002", FatalException, "stage must be 1 or 2");

  // lab <- D1 frame: flip z (D1 +z points into the ground), then tilt and turn the sky normal
  fRot = G4RotationMatrix();
  fRot.rotateX(pi);
  fRot.rotateY(fD1Zenith);
  fRot.rotateZ(fD1Azimuth);
  fRotInv = fRot.inverse();

  fN = G4ThreeVector(std::sin(fVeinZenith) * std::cos(fVeinAzimuth), std::sin(fVeinZenith) * std::sin(fVeinAzimuth),
                     std::cos(fVeinZenith));
  const G4double nz = fN.z();
  if (nz < 0.05) G4Exception("Detector", "CR4-003", FatalException, "veinZenith too close to 90 deg");
  fM = G4ThreeVector(std::sin(fEndZenith) * std::cos(fEndAzimuth), std::sin(fEndZenith) * std::sin(fEndAzimuth),
                     std::cos(fEndZenith));
  if (fM.z() < 0.05) G4Exception("Detector", "CR4-006", FatalException, "endZenith too close to 90 deg");

  const G4double L = 0.5 * fLateral;
  const G4double dz = (std::abs(fN.x()) + std::abs(fN.y())) * L / nz;   // span of an inclined face over the rocks
  const G4double dzEnd = (std::abs(fM.x()) + std::abs(fM.y())) * L / fM.z();
  const G4double zIn = fRock1, zOut = fRock1 + fVeinT / nz;
  fZbot = zOut + fRock2;
  if (zIn - dz <= 1 * cm) {
    std::ostringstream msg; msg << "the vein entry face reaches D1 within the lateral size: need rock1Depth > " << dz / m << " m";
    G4Exception("Detector", "CR4-004", FatalException, msg.str().c_str());
  }
  if (fRock2 <= dz + dzEnd + 1 * cm) {
    std::ostringstream msg; msg << "the vein exit face and the rock-2 end face cross within the lateral size: need rock2Depth > "
                              << (dz + dzEnd) / m << " m";
    G4Exception("Detector", "CR4-005", FatalException, msg.str().c_str());
  }

  auto vac = GetMat("G4_Galactic");
  const G4double envH = fZbot + dzEnd + fLateral + 10 * m;
  auto worldLV = new G4LogicalVolume(new G4Box("World", 2 * envH, 2 * envH, 2 * envH), vac, "World");
  auto worldPV = new G4PVPlacement(nullptr, {}, worldLV, "World", nullptr, false, 0);
  auto envLV = new G4LogicalVolume(new G4Box("Envelope", envH, envH, envH), vac, "Envelope");
  new G4PVPlacement(G4Transform3D(fRot, G4ThreeVector()), envLV, "Envelope", worldLV, false, 0, true);

  // half-space next to an inclined face: a huge box rotated so that one face lies on the plane
  G4RotationMatrix rn; rn.rotateY(fVeinZenith); rn.rotateZ(fVeinAzimuth);   // rn * z = n
  const G4double B = 4 * envH;
  auto hs = new G4Box("HalfSpace", B, B, B);

  G4VSolid* rock = nullptr;
  G4double zc = 0;
  if (fStage == 1) {
    const G4double z0 = 0, z1 = zIn + dz + 1 * cm;
    zc = 0.5 * (z0 + z1);
    auto slab = new G4Box("Rock1Slab", L, L, 0.5 * (z1 - z0));
    const G4ThreeVector c = VeinEntryPoint() - B * fN - G4ThreeVector(0, 0, zc);   // box on the D1 side of the face
    rock = new G4IntersectionSolid("Rock1", slab, hs, G4Transform3D(rn, c));
  } else {
    const G4double z0 = zOut - dz - 1 * cm, z1 = fZbot + dzEnd + 1 * cm;
    zc = 0.5 * (z0 + z1);
    auto slab = new G4Box("Rock2Slab", L, L, 0.5 * (z1 - z0));
    const G4ThreeVector c = VeinExitPoint() + B * fN - G4ThreeVector(0, 0, zc);    // box on the deep side of the exit face
    auto cut = new G4IntersectionSolid("Rock2Cut", slab, hs, G4Transform3D(rn, c));
    G4RotationMatrix rm; rm.rotateY(fEndZenith); rm.rotateZ(fEndAzimuth);         // rm * z = m
    const G4ThreeVector ce = EndPoint() - B * fM - G4ThreeVector(0, 0, zc);        // box on the rock side of the end face
    rock = new G4IntersectionSolid("Rock2", cut, hs, G4Transform3D(rm, ce));
  }
  fRockLV = new G4LogicalVolume(rock, GetMat(fRockMat), fStage == 1 ? "Rock1" : "Rock2");
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, zc), fRockLV, fStage == 1 ? "Rock1" : "Rock2", envLV, false, 0, true);
  return worldPV;
}

G4String Detector::Describe() const
{
  const G4ThreeVector pin = VeinEntryPoint(), pout = VeinExitPoint();
  std::ostringstream s;
  s << std::setprecision(12) << "{\"stage\": " << fStage << ", \"d1Zenith_deg\": " << fD1Zenith / deg << ", \"d1Azimuth_deg\": "
    << fD1Azimuth / deg << ", \"d1Size_m\": " << fD1Size / m << ", \"rock1Depth_m\": " << fRock1 / m
    << ", \"veinThickness_m\": " << fVeinT / m << ", \"veinZenith_deg\": " << fVeinZenith / deg
    << ", \"veinAzimuth_deg\": " << fVeinAzimuth / deg << ", \"rock2Depth_m\": " << fRock2 / m
    << ", \"lateral_m\": " << fLateral / m << ", \"rockMaterial\": \"" << fRockMat << "\""
    << ", \"veinNormal\": [" << fN.x() << ", " << fN.y() << ", " << fN.z() << "]"
    << ", \"veinEntryPoint_m\": [" << pin.x() / m << ", " << pin.y() / m << ", " << pin.z() / m << "]"
    << ", \"veinExitPoint_m\": [" << pout.x() / m << ", " << pout.y() / m << ", " << pout.z() / m << "]"
    << ", \"zBottom_m\": " << fZbot / m << ", \"endZenith_deg\": " << fEndZenith / deg
    << ", \"endAzimuth_deg\": " << fEndAzimuth / deg
    << ", \"endNormal\": [" << fM.x() << ", " << fM.y() << ", " << fM.z() << "]"
    << ", \"endPoint_m\": [0, 0, " << fZbot / m << "]}";
  return s.str();
}
