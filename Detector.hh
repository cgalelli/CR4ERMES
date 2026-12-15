#pragma once
// D1 FRAME (every input and output coordinate):
//   origin = centre of D1; x, y in the D1 plane; +z = direction of motion of a muon crossing D1 perpendicularly,
//   i.e. into the ground. The lab +z is the local vertical (up). The sky-facing normal of D1 (the -z axis of the
//   D1 frame) has lab zenith d1Zenith and azimuth d1Azimuth; for d1Azimuth = 0 the D1 x axis points down-slope.
//
// STAGE 1: muons generated on D1 (a virtual surface, no material) -> rock 1 -> recorded on the vein ENTRY face.
// STAGE 2: muons read from a file, started on the vein EXIT face -> rock 2 -> recorded on the bottom plane.
//
// Vein: a slab of thickness veinThickness. Its unit normal n (pointing deeper, n_z > 0) has polar angle veinZenith
//   from the D1 +z axis and azimuth veinAzimuth from the D1 x axis. The entry face contains the point
//   (0, 0, rock1Depth); the exit face is the entry face shifted by veinThickness along n. The vein itself is not
//   simulated by Geant4: it is the external vein module, run between the stages.
// Rock 1: between D1 (z = 0) and the vein entry face. Rock 2: between the vein exit face and its END FACE, a plane
//   through (0, 0, Zbottom), Zbottom = rock1Depth + veinThickness / n_z + rock2Depth (rock2Depth along the D1 axis),
//   whose normal m (pointing out of the rock, m_z > 0) has polar angle endZenith from the D1 +z axis and azimuth
//   endAzimuth from the D1 x axis. endZenith = 0: end face parallel to D1.
// Both rocks extend over |x|, |y| < lateral / 2.

#include "G4VUserDetectorConstruction.hh"
#include "G4RotationMatrix.hh"
#include "G4ThreeVector.hh"
#include "globals.hh"

class G4GenericMessenger;
class G4LogicalVolume;
class G4Material;

class Detector : public G4VUserDetectorConstruction {
public:
  Detector();
  ~Detector() override;
  G4VPhysicalVolume* Construct() override;

  G4int Stage() const { return fStage; }
  G4bool IsRock(const G4LogicalVolume* lv) const { return lv && lv == fRockLV; }
  G4ThreeVector ToFrame(const G4ThreeVector& v) const { return fRotInv * v; }   // lab -> D1 frame
  G4ThreeVector ToLab(const G4ThreeVector& v) const { return fRot * v; }        // D1 frame -> lab
  G4ThreeVector SkyNormalLab() const { return fRot * G4ThreeVector(0, 0, -1); }
  G4double D1Size() const { return fD1Size; }
  G4ThreeVector VeinNormal() const { return fN; }
  G4ThreeVector VeinEntryPoint() const { return G4ThreeVector(0, 0, fRock1); }
  G4ThreeVector VeinExitPoint() const { return G4ThreeVector(0, 0, fRock1) + fVeinT * fN; }
  G4double Zbottom() const { return fZbot; }
  G4ThreeVector EndNormal() const { return fM; }
  G4ThreeVector EndPoint() const { return G4ThreeVector(0, 0, fZbot); }
  G4double Rock1Depth() const { return fRock1; }
  G4String Describe() const;

private:
  G4Material* GetMat(const G4String& name) const;
  G4GenericMessenger* fMsg = nullptr;

  // parameters (macro /cr4ermes/det/..., PreInit only)
  G4int fStage = 1;
  G4double fD1Zenith = 0., fD1Azimuth = 0., fD1Size;
  G4double fRock1, fVeinT, fVeinZenith = 0., fVeinAzimuth = 0., fRock2, fLateral;
  G4double fEndZenith = 0., fEndAzimuth = 0.;
  G4String fRockMat = "StdRock";

  // derived
  G4RotationMatrix fRot, fRotInv;
  G4ThreeVector fN, fM;
  G4double fZbot = 0.;
  G4LogicalVolume* fRockLV = nullptr;
};
