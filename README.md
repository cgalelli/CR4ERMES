# CR4ERMES — muons through D1 / rock / vein / rock / D2

Five source files: `cr4ermes.cc` (main), `Detector.hh/.cc` (geometry, materials, E-field hook),
`Actions.hh/.cc` (generator + flux model, run/event/stepping/stacking actions).
Physics list: any Geant4 reference list via the `PHYSLIST` env variable (default `FTFP_BERT_EMZ`).

## Build and run
```
mkdir build && cd build && cmake .. && make -j && cd ..
mkdir -p out
./build/cr4ermes macros/flux.mac        # atmospheric muons on a tilted hillside
./build/cr4ermes macros/gun_scan.mac    # monoenergetic energy scan
```
Tested with Geant4 11.4.3 (conda-forge), multithreaded.

## Geometry and frames
```
   sky                 +z (stack) = outward normal of D1
 ───[ D1 ]───────────  plane 0 (z=0, ground surface) / plane 1
 ░░░░ slab 1 (rock) ░  
 ▓▓▓▓ vein (quartz) ▓  plane 2 / plane 3
 ░░░░ slab 2 (rock) ░  
 ══════ D2 ══════════  plane 4 / plane 5   (full lateral size: cut it offline)
```
The whole stack is rotated rigidly: its +z has lab zenith `tiltTheta` and azimuth `tiltPhi` (hillside).
All output coordinates/directions are in the **stack frame** (origin = D1 top centre). Muons are
generated on the D1 top face, so D1 is the physical, finite detector; D2 is a recording plane.

## Macro commands
| command | default | notes |
|---|---|---|
| **/cr4ermes/det/** (before `/run/initialize`, one geometry per job) | | |
| `tiltTheta`, `tiltPhi` | 0 deg | orientation of the D1 normal |
| `slab1`, `vein`, `slab2` | 50, 1, 50 m | thicknesses; `vein 0` removes the vein |
| `d1X`, `d1Y`, `d1Thickness` | 100 cm, 100 cm, 10 mm | D1 |
| `d2Thickness`, `lateral` | 10 mm, 2000 m | D2 and slab lateral size |
| `rockMaterial`, `veinMaterial`, `detMaterial` | StdRock, Quartz, G4_PLASTIC_SC_VINYLTOLUENE | any G4_ name also works |
| `veinEField` | 0 0 0 | uniform field in the vein, kV/m, stack frame (piezo hook) |
| **/cr4ermes/gen/** (between runs) | | |
| `mode` | flux | `flux` (Guan et al. 2015 sea-level spectrum) or `gun` |
| `charge`, `chargeRatio` | mixed, 1.27 | `mu-`, `mu+`, `mixed` |
| `Emin`, `Emax` | 1 GeV, 100 TeV | flux: total-energy range |
| `energy`, `theta`, `phi`, `frame` | 100 GeV, 0, 0, stack | gun: direction it comes from, w.r.t. D1 normal (`stack`) or vertical (`lab`) |
| `spreadOnD1` | true | uniform start point on D1, else its centre |
| `aimX`, `aimY`, `aimHalfX`, `aimHalfY` | 0 (off) | flux: keep only muons whose straight line hits this D2 window |
| **/cr4ermes/run/** | | |
| `output` | cr4ermes | → `<output>_run<N>.json` + `<output>_run<N>_nt_muons_t*.csv` |
| `seed` | 0 | 0 = fresh random seed per run, else seed+runID; always written to the .json |
| `keepSecondaries`, `secWindow` | false, 5 m | track secondaries born within secWindow of D1/D2 |

Materials: `StdRock` is the reference standard rock of muon range tables (Z=11, A=22, 2.65 g/cm³,
I=136.4 eV). `Quartz` is SiO2 by atom count, 2.65 g/cm³.

## Output (plain CSV, one row per event; units in the .json)
Each run writes `<output>_run<N>.json` plus one `<output>_run<N>_nt_muons_t<thread>.csv` per worker
thread (Geant4 CSV format: `#column <type> <name>` header lines, then comma-separated rows).
`cr4ermes_io.load()` reads all of them, checks the row count against the .json and sorts by `evt`
(threads write rows in any order). It needs only numpy and pandas.

- **Truth:** `evt`, `pdg`, `E0` (total GeV), `zen0`/`azi0` (lab arrival direction), `x0`,`y0`, `u0x..u0z`
- **Fate:** `fate` (0 exited D2 bottom, 1 escaped elsewhere, 2 stopped/decayed), `fateVol`, `endProc`, `xEnd..zEnd`, `Eend`
- **Per plane k=0..5:** `pk_hit`, `pk_x,y,z` (mm), `pk_ux,uy,uz`, `pk_E` (GeV), `pk_t` (ns), `pk_L` (m)
- **Detector signals:** `edepD1`, `edepD2` (muon, MeV); with secondaries: `nSecD1/2`, `edepSecD1/2`
- **Tails:** `maxLoss` (+`Z`, `Proc`) largest single-step energy loss; `maxDefl` (+`Z`, `Proc`) largest
  single-step direction change. `Proc` is the step-limiting process (codes in the .json). `nRecross`.

The `.json` file holds geometry, configuration, seed, Geant4 version, the flux rate on D1 and the
**exposure in seconds** (flux mode, corrected for the aim window). Use it to convert counts to rates.

`cr4ermes_io.add_derived()` adds the projected angles, the deflection `dthx/dthy` and displacement
`dx/dy` at D2 relative to the straight line from D1, the kick inside the vein `vein_dthx/dthy`, and
`d2_window()` for the offline D2 cut.

## Checks done
- 1 TeV μ through 100 m StdRock + 1 m quartz: θ rms at D2 626–750 µrad, Highland 545–593 µrad; x rms 31 mm vs 32–35 mm.
- `veinEField 100000 0 0` (10⁸ V/m, 1 m) at ~920 GeV: kick −113 µrad (μ⁻) / +113 µrad (μ⁺), expected ≈ 109 µrad.
- Same seed and configuration → identical events.

## Practical notes
- Set `Emin` below the rock threshold but not far below (e.g. 30 GeV for ~100 m): the exposure stays
  correct and you don't waste time on muons that stop immediately.
- Use the aim window for coincidence studies, several metres larger than your offline D2 cut. Example
  (30° slope, 50+1+50 m, D1 1 m², aim ±10 m): about 4 coincidences/day in a 1×1 m D2 window directly
  below D1, with a median energy of only 13 GeV at D2 and about 0.5 m rms displacement (preliminary, N=26).
