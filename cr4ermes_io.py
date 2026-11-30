"""Load CR4ERMES output and add derived observables.

    df, meta = load("out/flux_tilt30_run0")      # reads the .json and all per-thread CSV files
    df = add_derived(df)
    sel = df[passed(df) & d2_window(df, cx=0, cy=0, hx=500, hy=500)]   # D2 cut offline (mm, stack frame)

All coordinates are in the stack frame (origin at the D1 top centre, +z = D1 outward normal).
Projected angles are atan2(u_x, -u_z) and atan2(u_y, -u_z): 0 along the detector axis.
"""
import glob
import json
import numpy as np
import pandas as pd

PLANES = ["D1top", "D1bot", "veinTop", "veinBot", "D2top", "D2bot"]
MU_MASS = 0.1056583755  # GeV


def _read_csv(path):
    # Geant4 CSV ntuple: '#column <type> <name>' header lines, then comma-separated rows
    names, types = [], {}
    with open(path) as f:
        for line in f:
            if not line.startswith("#"):
                break
            if line.startswith("#column"):
                _, t, n = line.split()
                names.append(n)
                types[n] = "int64" if t == "int" else "float64"
    return pd.read_csv(path, comment="#", header=None, names=names, dtype=types)


def load(base):
    meta = json.load(open(base + ".json"))
    files = sorted(glob.glob(base + "_nt_muons*.csv"))   # one file per worker thread
    if not files:
        raise FileNotFoundError(base + "_nt_muons*.csv")
    df = pd.concat([_read_csv(f) for f in files], ignore_index=True)
    if len(df) != meta["nEvents"]:
        print(f"warning: {len(df)} rows but nEvents = {meta['nEvents']}")
    return df.sort_values("evt").reset_index(drop=True), meta   # threads write rows in any order


def _ang(ux, uz):
    return np.arctan2(ux, -uz)


def add_derived(df):
    d = df.copy()
    d["charge"] = np.where(d.pdg == -13, 1, -1)
    d["p0"] = np.sqrt(np.maximum(d.E0**2 - MU_MASS**2, 0))
    d["thx0"], d["thy0"] = _ang(d.u0x, d.u0z), _ang(d.u0y, d.u0z)         # incoming direction
    d["axis0"] = np.arccos(np.clip(-d.u0z, -1, 1))                          # angle to the detector axis
    for k in range(6):
        d[f"p{k}_thx"], d[f"p{k}_thy"] = _ang(d[f"p{k}_ux"], d[f"p{k}_uz"]), _ang(d[f"p{k}_uy"], d[f"p{k}_uz"])
    # at D2 top: deflection w.r.t. the incoming direction, and displacement w.r.t. the straight line from D1
    d["dthx"], d["dthy"] = d.p4_thx - d.thx0, d.p4_thy - d.thy0
    s = d.p4_z / d.u0z                                                        # straight-line path length to D2
    d["dx"], d["dy"] = d.p4_x - (d.x0 + s * d.u0x), d.p4_y - (d.y0 + s * d.u0y)
    # kick acquired inside the vein (planes 2 -> 3)
    d["vein_dthx"], d["vein_dthy"] = d.p3_thx - d.p2_thx, d.p3_thy - d.p2_thy
    d["Eloss_total"] = d.E0 - d.p4_E.where(d.p4_hit == 1)
    return d


def passed(df):
    return df.fate == 0


def d2_window(df, cx, cy, hx, hy):
    """Rectangular D2 acceptance (mm, stack frame), applied offline."""
    return (df.p4_hit == 1) & (np.abs(df.p4_x - cx) < hx) & (np.abs(df.p4_y - cy) < hy)


def exposure_seconds(meta):
    return meta["exposure_s"]
