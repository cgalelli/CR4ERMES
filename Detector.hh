#pragma once
// Geometry: D1 (finite, on the surface) / rock slab 1 / vein / rock slab 2 / D2 (laterally "infinite").
//
// STACK FRAME (used for every coordinate written to the output):
//   origin = centre of the D1 top face (the ground surface),
//   +z     = outward normal of D1 (towards the sky); muons travel towards -z,
//   x, y   = in the plane of D1. With tiltPhi = 0, +x points down-slope in the lab.
// The whole stack is rotated rigidly in the lab so that its +z has zenith angle tiltTheta and
// azimuth tiltPhi (this is how a hillside is modelled). The lab +z is the local vertical.
//
// Recording planes (index k of the p<k>_* output columns), z in the stack frame:
//   0: D1 top (= ground surface, z=0)   1: D1 bottom / top of slab 1
//   2: top of vein                       3: bottom of vein / top of slab 2
//   4: top of D2                         5: bottom of D2

#include "G4VUserDetectorConstruction.hh"
#include "G4RotationMatrix.hh"
#include "G4ThreeVector.hh"
#include "globals.hh"
#include <array>

class G4GenericMessenger;
class G4LogicalVolume;
class G4Material;

enum Vol : G4int { kOther = -1, kD1 = 0, kSlab1 = 1, kVein = 2, kSlab2 = 3, kD2 = 4 };
constexpr G4int kNPlanes = 6;

class Detector : public G4VUserDetectorConstruction {
public:
  Detector();
  ~Detector() override;

  G4VPhysicalVolume* Construct() override;
  void ConstructSDandField() override;   // optional uniform E field in the vein (hook for the piezo field)

  Vol Classify(const G4LogicalVolume* lv) const;
  G4ThreeVector ToStack(const G4ThreeVector& v) const { return fRotInv * v; }  // positions and directions
  G4ThreeVector ToLab(const G4ThreeVector& v) const { return fRot * v; }
  G4ThreeVector NormalLab() const { return fRot * G4ThreeVector(0, 0, 1); }

  G4double PlaneZ(G4int k) const { return fPlaneZ[k]; }
  G4double D1X() const { return fD1X; }
  G4double D1Y() const { return fD1Y; }

  // for the run metadata
  G4String Describe() const;   // JSON fragment

private:
  void DefineMaterials();
  G4Material* GetMat(const G4String& name) const;

  G4GenericMessenger* fMsg = nullptr;

  // --- parameters (macro: /cr4ermes/det/..., PreInit only) ---
  G4double fTiltTheta = 0., fTiltPhi = 0.;
  G4double fSlab1T, fVeinT, fSlab2T;
  G4double fD1X, fD1Y, fD1T, fD2T;
  G4double fLateral;
  G4String fRockMat = "StdRock", fVeinMat = "Quartz", fDetMat = "G4_PLASTIC_SC_VINYLTOLUENE";
  G4ThreeVector fVeinE_kVm;   // uniform E field in the vein, stack frame, kV/m (0 = off)

  // --- derived ---
  G4RotationMatrix fRot, fRotInv;
  std::array<G4double, kNPlanes> fPlaneZ{};
  std::array<G4LogicalVolume*, 5> fLV{};
};
