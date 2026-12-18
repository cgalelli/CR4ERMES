# -*- coding: utf-8 -*-
"""
quartz_polycrystal_propagation.py
=================================

Portable module for muon-beam propagation through a PURE POLYCRYSTALLINE
QUARTZ structure: a sequence of N_crystals consecutive quartz micro-crystals,
each one of length L_crystal, with RANDOM crystallographic orientation
(assigned independently at every crystal, exactly as in the original
MuAEGIS simulation `5.4_.py`).

Physics model (extracted verbatim from the original "CASE P: Piezo only"
branch of `simulate_particle`, with the requested simplifications):

  * Piezoelectric kicks
    Each micro-crystal develops a piezoelectric field

        Emax  = 5e6 [V/m per kbar] * Press [kbar] * tcoeff(temp)   [V/m]
        El    = Emax * L_crystal                                   [V]

    i.e. the total voltage dropped across one crystal.  A muon of charge
    q*e (q = +1 for mu+, -1 for mu-) crossing the crystal receives a
    transverse momentum kick (in eV/c, numerically q times the voltage):

        dPx = -q * cos(angle) * sin(theta) * El
        dPy = +q * sin(angle) * sin(theta) * El

    (q = +1 reproduces the original code, which assumed positive muons.)

    with the random crystal orientation drawn as in the original code:

        angle ~ U(0, 2*pi)                    (azimuthal orientation)
        cos(theta) ~ U(-1, 1)  =>  sin(theta) = sin(arccos(cos(theta)))
                                               (isotropic polar orientation)

  * Drift between (and through) crystals
    At every crystal the particle is propagated with the original
    ultra-relativistic relation:

        Ptot  = sqrt(Px^2 + Py^2 + Pz^2)
        gamma = sqrt(1 + Ptot^2 / me^2)
        dx    = Px * L_crystal / (me * gamma)
        dy    = Py * L_crystal / (me * gamma)

    then the piezoelectric kick of that crystal is applied (drift first,
    kick second, same order as the original loop).

  * Multiple Coulomb scattering: IGNORED (requested simplification).
    The `sig0` / normal-distribution branch of the original code is omitted.

  * Energy loss (ionization dE/dx): IGNORED (requested simplification).
    The interpolation table `interp_dEdx` and the `P_factor` rescaling are
    omitted, therefore Pz stays constant along the whole structure.

INPUT / OUTPUT DISTRIBUTION STRUCTURE
-------------------------------------
`propagate_polycrystal_quartz()` accepts the incoming beam distribution in
either of these two forms:

  1) A dictionary with numpy arrays (recommended):

         beam = {
             'x':  array (N,)   transverse position x          [m],
             'y':  array (N,)   transverse position y          [m],
             'Px': array (N,)   transverse momentum            [eV/c],
             'Py': array (N,)   transverse momentum            [eV/c],
             'Pz': array (N,) or scalar
                              longitudinal momentum            [eV/c]
                              (optional: if absent, the `initial_Pz`
                               argument of the function is used)
             'q':  array (N,) or scalar
                              charge sign, +1 (mu+) or -1 (mu-)
                              (optional: if absent, +1 for all particles,
                               as in the original code)
         }

     Extra keys (e.g. 'z', 't', particle id, weights) are ignored by the
     tracking but are copied unchanged into the output dictionary, so the
     caller can keep metadata attached to the distribution.

  2) A 2D numpy array of shape (N, 4), (N, 5) or (N, 6) with columns

         [x, y, Px, Py]            (Pz taken from `initial_Pz`, q = +1)
         [x, y, Px, Py, Pz]        (per-particle longitudinal momentum, q = +1)
         [x, y, Px, Py, Pz, q]     (per-particle momentum and charge sign)

     The same convention as the original `Muons.ini` reader (which uses
     only the x, y, px, py columns and fixes Pz), with a helper function
     `load_muons_ini()` provided for that file format.

The output has the same structure as the input (dictionary with the same
keys, with 'x', 'y', 'Px', 'Py', 'Pz' replaced by their post-structure
values and 'q' added; or, if the input was an array, an (N, 5) array
[x, y, Px, Py, Pz], or (N, 6) [x, y, Px, Py, Pz, q] for a 6-column input).  All particles exit AFTER the last (N_crystals-th)
micro-crystal, i.e. after a total path length N_crystals * L_crystal.

Usage example (from a separate script):

    import numpy as np
    from quartz_polycrystal_propagation import (
        propagate_polycrystal_quartz, calculate_emittance)

    N = 10000
    beam = {
        'x':  np.random.normal(0, 1e-4, N),      # m
        'y':  np.random.normal(0, 1e-4, N),      # m
        'Px': np.random.normal(0, 1e7, N),       # eV/c
        'Py': np.random.normal(0, 1e7, N),       # eV/c
        'Pz': 500e9,                             # eV/c (scalar is fine)
    }

    out = propagate_polycrystal_quartz(
        beam,
        L_crystal = 2e-2,     # m   length of one quartz micro-crystal
        n_crystals = 20000,   # -   number of consecutive crystals
        Press = 8.0,          # kbar applied pressure
        temp = 20.0,          # deg C
        seed = 42,            # reproducible random orientations
        nproc = 8,            # optional multiprocessing workers
    )

    sig = calculate_emittance(out['x'], out['Px'], out['y'], out['Py'])
"""

import time
import numpy as np
from multiprocessing import Pool

# ============================================================================
# PHYSICAL CONSTANTS (identical to the original script)
# ============================================================================
q = 1.60217663e-19      # Elementary charge (C)  [kept for reference]
c = 299792458           # Speed of light (m/s)   [kept for reference]
me = 105658375.5        # Muon rest mass energy (eV)
me2 = me**2             # Square of the muon mass (for gamma calculation)

# Piezoelectric conversion: 1 kbar of applied pressure -> ~5 MV/m field.
# Identical factor to the original script (Emax = 5e6 * Press * tcoeff).
PIEZO_FIELD_PER_KBAR = 5e6   # [V/m per kbar]

# ============================================================================
# DEFAULT USER-CONFIGURABLE PARAMETERS
# ----------------------------------------------------------------------------
# These defaults can be edited here, or (preferably, when the module is
# imported by another code) passed as keyword arguments to
# propagate_polycrystal_quartz(), which always takes precedence.
# ============================================================================
DEFAULT_L_CRYSTAL  = 2e-2    # Length of one quartz micro-crystal (m).
                             # Original script: l1 = 2e-2 (quartz layer).
DEFAULT_N_CRYSTALS = 20000   # Number of consecutive quartz micro-crystals.
                             # Original script: Ncrystals = int(1/(l1+l2) *
                             # simulation_length) = 600 m / 0.03 m = 20000.
DEFAULT_PRESS      = 8.0     # Applied pressure (kbar). 0 -> no piezo effect.
DEFAULT_TEMP       = 20.0    # Crystal temperature (deg C).
DEFAULT_INITIAL_PZ = 500e9   # Longitudinal momentum (eV/c) used when the
                             # input distribution does not carry 'Pz'.


def tcoeff(temp):
    """
    Temperature coefficient for the quartz piezoelectric effect.

    (Copied verbatim from the original script.)
    Reduces piezoelectric efficiency at high temperatures.
    Curie temperature for quartz is ~576 deg C, where piezoelectricity
    vanishes.

    Parameters:
    -----------
    temp : float
        Temperature in Celsius

    Returns:
    --------
    float : Efficiency factor (1 = full efficiency, 0 = no effect)
    """
    if temp < 200:
        return 1
    elif temp > 576:
        return 0
    else:
        return 1 - (temp - 200) / 376


def piezoelectric_voltage(Press, temp, L_crystal):
    """
    Total piezoelectric voltage El dropped across one micro-crystal.

    El = Emax * L_crystal with Emax = 5e6 * Press * tcoeff(temp), exactly as
    in the original script (there: El = Emax * l1).

    Parameters:
    -----------
    Press : float
        Applied pressure (kbar)
    temp : float
        Crystal temperature (deg C)
    L_crystal : float
        Length of one quartz micro-crystal (m)

    Returns:
    --------
    float : El, momentum kick magnitude scale (in eV/c for a charge-1 muon)
    """
    Emax = PIEZO_FIELD_PER_KBAR * Press * tcoeff(temp)   # [V/m]
    return Emax * L_crystal                              # [V]


def generate_piezo_kicks(n_crystals, El, rng=None):
    """
    Random piezoelectric momentum kicks for one particle crossing
    `n_crystals` consecutively oriented micro-crystals.

    This reproduces EXACTLY the random-orientation logic of the original
    `simulate_particle`:

        angles  = rand(n) * 2*pi                       (azimuthal angle)
        sinsx3d = sin(arccos(uniform(-1, 1, n)))       (polar angle)
        dPxi    = -cos(angles) * sinsx3d * El          (x kick component)
        dPyi    = +sin(angles) * sinsx3d * El          (y kick component)

    Each crystal gets an INDEPENDENT random orientation (the original code
    draws one orientation per crystal per particle; the physical picture is
    a polycrystal whose grains are randomly oriented).

    Note: the original script also draws a second random angle `phi` per
    crystal, but it is used ONLY by the multiple-Coulomb-scattering branch,
    which is ignored here, so it is not generated.

    Parameters:
    -----------
    n_crystals : int
        Number of micro-crystals (kick components generated per crystal)
    El : float
        Piezoelectric voltage across one crystal (eV/c kick scale)
    rng : numpy.random.Generator or None
        If given, all random numbers come from this generator (reproducible
        runs).  If None, the legacy global numpy RNG is used, exactly as in
        the original script.

    Returns:
    --------
    (dPxi, dPyi) : tuple of numpy arrays, shape (n_crystals,)
        Transverse momentum kicks in eV/c, one per crystal.
    """
    if rng is None:
        # Legacy global RNG: identical calls to the original script
        angles  = np.random.rand(n_crystals) * 2 * np.pi
        cos_th  = np.random.uniform(-1, 1, n_crystals)
    else:
        angles  = rng.random(n_crystals) * 2 * np.pi
        cos_th  = rng.uniform(-1, 1, n_crystals)

    sinsx3d = np.sin(np.arccos(cos_th))       # sin(theta), isotropic polar

    dPxi = -np.cos(angles) * sinsx3d * El     # x-component of the kick
    dPyi =  np.sin(angles) * sinsx3d * El     # y-component of the kick
    return dPxi, dPyi


def simulate_particle_quartz(x, y, Px, Py, Pz, L_crystal, n_crystals, El,
                             rng=None, q=1.0):
    """
    Track a SINGLE muon through a sequence of `n_crystals` consecutive
    quartz micro-crystals (pure polycrystalline quartz, no absorber).

    Direct transcription of the original CASE P ("Piezoelectric only") loop,
    with the two requested omissions:

      * no multiple Coulomb scattering (CASE C / combined branches removed);
      * no ionization energy loss (the dE/dx interpolation and the
        P_factor rescaling are removed -> Pz is constant).

    Per crystal the original order of operations is kept:
      1) compute gamma from the current total momentum;
      2) drift the particle over one crystal length L_crystal;
      3) add the piezoelectric kick of that crystal.

    Parameters:
    -----------
    x, y : float
        Initial transverse positions (m)
    Px, Py, Pz : float
        Initial momenta (eV/c)
    L_crystal : float
        Length of one micro-crystal (m)
    n_crystals : int
        Number of consecutive micro-crystals
    El : float
        Piezoelectric voltage across one crystal (eV/c kick scale)
    rng : numpy.random.Generator or None
        Random generator for the crystal orientations (see above)
    q : float
        Charge sign of the muon: +1 (mu+) or -1 (mu-).  The kicks scale with
        it; +1 reproduces the original code.

    Returns:
    --------
    (x, y, Px, Py, Pz) : tuple of floats
        Final coordinates and momenta after the last micro-crystal.
    """
    # Useful constant of the original script: lme = ltot / me.
    # Here the "layer" is a single quartz crystal, so ltot = L_crystal.
    lme = L_crystal / me

    # Random piezoelectric kicks of all crystals, drawn upfront
    # (exactly as in the original: angles = rand(Ncrystals)*2*pi, ...)
    dPxi, dPyi = generate_piezo_kicks(int(n_crystals), q * El, rng=rng)

    for i in range(int(n_crystals)):
        # --- Kinematics (original CASE P lines) ---
        Ptot = np.sqrt(Px**2 + Py**2 + Pz**2)
        gamma = np.sqrt(1 + Ptot**2 / me2)

        # --- Particle propagation over one micro-crystal ---
        dx = Px * lme / gamma
        dy = Py * lme / gamma
        x += dx
        y += dy

        # --- Apply the piezoelectric kick of crystal i ---
        Px += dPxi[i]
        Py += dPyi[i]

        # --- Omitted on purpose (requested simplifications): ---
        #   * Coulomb scattering:  sigma = sig0(gamma, L, L_SiO2); ...
        #   * Energy loss:         loss = -interp_dEdx(...) * ds;
        #                          P_factor = 1 + loss / Ptot;  Px,Py,Pz *= ...
        # Without energy loss Pz is unchanged:  Pz_new = Pz * P_factor = Pz.

    return x, y, Px, Py, Pz


def calculate_emittance(x_a, Px_a, y_a, Py_a):
    """
    Calculate normalized transverse emittance for a particle beam.

    (Copied verbatim from the original script.)
    Uses the correlation coefficient method for numerical stability.
    Emittance formula: epsilon = sigma_x * sigma_Px * sqrt(1 - rho^2) / m_muon

    Parameters:
    -----------
    x_a, y_a : array-like
        Transverse positions (m)
    Px_a, Py_a : array-like
        Transverse momenta (eV/c)

    Returns:
    --------
    tuple : (sigx, meanx, sigy, meany, sigPx, meanPx, sigPy, meanPy,
             emit_x, emit_y)
        Statistical properties and normalized emittances
    """
    # Convert to numpy arrays if they are tuples (from multiprocessing)
    x_a = np.array(x_a)
    Px_a = np.array(Px_a)
    y_a = np.array(y_a)
    Py_a = np.array(Py_a)

    sigx = np.std(x_a)
    meanx = np.mean(x_a)

    sigy = np.std(y_a)
    meany = np.mean(y_a)

    sigPx = np.std(Px_a)
    meanPx = np.mean(Px_a)

    sigPy = np.std(Py_a)
    meanPy = np.mean(Py_a)

    # Calculate emittance using correlation coefficient (more numerically stable)
    # This avoids numerical issues when cov^2 ~= sigma_x^2 * sigma_Px^2
    # epsilon = sigma_x * sigma_Px * sqrt(1 - rho^2) / m_muon
    # where rho is the Pearson correlation coefficient

    corr_matrix_x = np.corrcoef(x_a, Px_a)
    rho_x = corr_matrix_x[0, 1]

    corr_matrix_y = np.corrcoef(y_a, Py_a)
    rho_y = corr_matrix_y[0, 1]

    # Clip correlation to [-1, 1] to avoid numerical errors
    rho_x = np.clip(rho_x, -1, 1)
    rho_y = np.clip(rho_y, -1, 1)

    # Normalized emittance (divided by muon rest mass energy)
    emit_x = (sigx * sigPx * np.sqrt(1 - rho_x**2)) / 105658375.5
    emit_y = (sigy * sigPy * np.sqrt(1 - rho_y**2)) / 105658375.5

    return sigx, meanx, sigy, meany, sigPx, meanPx, sigPy, meanPy, emit_x, emit_y


def load_muons_ini(path):
    """
    Helper to read the original `Muons.ini` beam file into the dictionary
    format expected by `propagate_polycrystal_quartz`.

    The original script reads a 10-column whitespace-separated file:

        x, y, z, px, py, pz, t, q, f1, f2

    and uses only the x, y, px, py columns (positions in m, momenta in eV/c),
    fixing Pz to a constant `initial_Pz`.  This helper returns the same
    usable columns as a dictionary; 'Pz' is included only if the caller asks
    for it, because the original simulation OVERWRITES it anyway.

    Parameters:
    -----------
    path : str
        Path to the Muons.ini (or any 10-column) file

    Returns:
    --------
    dict : {'x', 'y', 'Px', 'Py'}  (+ 'Pz' if include_Pz=True)
    """
    data = np.loadtxt(path, unpack=True)
    beam = {'x': data[0], 'y': data[1], 'Px': data[3], 'Py': data[4]}
    return beam


def _run_particle(args):
    """
    Picklable worker for multiprocessing: unpacks one particle's state and
    runs `simulate_particle_quartz`.  Internal use only.
    """
    x, y, Px, Py, Pz, q, L_crystal, n_crystals, El, rng = args
    return simulate_particle_quartz(x, y, Px, Py, Pz,
                                    L_crystal, n_crystals, El, rng=rng, q=q)


def propagate_polycrystal_quartz(beam,
                                 L_crystal=DEFAULT_L_CRYSTAL,
                                 n_crystals=DEFAULT_N_CRYSTALS,
                                 Press=DEFAULT_PRESS,
                                 temp=DEFAULT_TEMP,
                                 initial_Pz=DEFAULT_INITIAL_PZ,
                                 seed=None,
                                 nproc=1):
    """
    Propagate a beam distribution through a pure polycrystalline quartz
    structure: `n_crystals` consecutive quartz micro-crystals, each of
    length `L_crystal`, with random orientation per crystal (piezoelectric
    kicks only; no multiple Coulomb scattering, no energy loss).

    Parameters:
    -----------
    beam : dict or numpy.ndarray
        Input distribution.  Two accepted forms (see module docstring):

        * dict with keys 'x', 'y', 'Px', 'Py' (arrays, shape (N,)), and
          optional 'Pz' (array (N,) or scalar, eV/c) and 'q' (charge sign,
          array (N,) or scalar, +1 or -1; default +1).  Any extra keys
          (metadata) are ignored by the tracking and copied to the output.
        * 2D array of shape (N, 4) with columns [x, y, Px, Py], (N, 5)
          with columns [x, y, Px, Py, Pz] or (N, 6) with columns
          [x, y, Px, Py, Pz, q].

    L_crystal : float
        Length of one quartz micro-crystal (m).  User-settable.
    n_crystals : int
        Number of consecutive micro-crystals (the random orientations are
        drawn as in the original code).  User-settable.
    Press : float
        Applied pressure (kbar).  0 disables the piezoelectric effect.
    temp : float
        Crystal temperature (deg C).
    initial_Pz : float
        Longitudinal momentum (eV/c) used only if the input carries no 'Pz'.
    seed : int or None
        If an integer, the random crystal orientations become reproducible
        (one independent sub-stream per particle).  If None, the global
        numpy RNG is used, exactly like in the original script.
    nproc : int
        Number of multiprocessing workers (1 = sequential).  When > 1 the
        caller's code must be import-safe (on Windows the call must happen
        under `if __name__ == '__main__':`).  NOTE: with seed=None and
        nproc>1 the random streams are not reproducible (same behaviour as
        the original Pool-based script).

    Returns:
    --------
    dict or numpy.ndarray
        If the input was a dict: a dict with the SAME keys, where 'x', 'y',
        'Px', 'Py', 'Pz' hold the final coordinates and momenta of all
        particles AFTER the last micro-crystal (total length
        n_crystals * L_crystal), 'q' the charge signs; metadata keys are
        passed through unchanged.
        If the input was an array: an (N, 5) array with columns
        [x, y, Px, Py, Pz], or (N, 6) [x, y, Px, Py, Pz, q] for a
        6-column input.
    """
    # ------------------------------------------------------------------
    # 1) Normalize the input distribution to the internal dictionary form
    # ------------------------------------------------------------------
    metadata = {}          # extra keys carried through to the output
    if isinstance(beam, dict):
        x  = np.asarray(beam['x'], dtype=float)
        y  = np.asarray(beam['y'], dtype=float)
        Px = np.asarray(beam['Px'], dtype=float)
        Py = np.asarray(beam['Py'], dtype=float)
        if 'Pz' in beam:
            Pz = np.asarray(beam['Pz'], dtype=float)
            Pz = np.broadcast_to(Pz, x.shape).copy()   # accept scalar Pz
        else:
            Pz = np.full(x.shape, float(initial_Pz))
        qs = np.broadcast_to(np.asarray(beam.get('q', 1.0), dtype=float),
                             x.shape).copy()
        metadata = {k: v for k, v in beam.items()
                    if k not in ('x', 'y', 'Px', 'Py', 'Pz', 'q')}
        as_dict = True
        with_q = True
    else:
        arr = np.asarray(beam, dtype=float)
        if arr.ndim != 2 or arr.shape[1] not in (4, 5, 6):
            raise ValueError(
                "Array input must have shape (N, 4) [x, y, Px, Py], "
                "(N, 5) [x, y, Px, Py, Pz] or (N, 6) [x, y, Px, Py, Pz, q]; "
                "got shape {}.".format(arr.shape))
        x, y, Px, Py = arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]
        if arr.shape[1] >= 5:
            Pz = arr[:, 4].copy()
        else:
            Pz = np.full(x.shape, float(initial_Pz))
        with_q = arr.shape[1] == 6
        qs = arr[:, 5].copy() if with_q else np.ones(x.shape)
        as_dict = False

    n_particles = x.size
    if not (x.shape == y.shape == Px.shape == Py.shape == Pz.shape == qs.shape):
        raise ValueError("All input arrays must have the same shape N.")
    if not np.all(np.abs(qs) == 1):
        raise ValueError("The charge sign 'q' must be +1 or -1.")

    # ------------------------------------------------------------------
    # 2) Piezoelectric parameters (same formulas as the original script)
    # ------------------------------------------------------------------
    Emax = PIEZO_FIELD_PER_KBAR * Press * tcoeff(temp)   # [V/m]
    El = Emax * L_crystal                                # [V] per crystal

    # ------------------------------------------------------------------
    # 3) Random streams: one independent generator per particle when a
    #    seed is given (so parallel runs stay reproducible); otherwise the
    #    legacy global RNG, exactly as in the original script.
    # ------------------------------------------------------------------
    if seed is not None:
        child_seeds = np.random.SeedSequence(seed).spawn(n_particles)
        rngs = [np.random.default_rng(s) for s in child_seeds]
    else:
        rngs = [None] * n_particles

    # ------------------------------------------------------------------
    # 4) Tracking loop (sequential, or via multiprocessing.Pool like the
    #    original script's `with Pool(...) as pool: ... imap(...)`)
    # ------------------------------------------------------------------
    tasks = [(x[i], y[i], Px[i], Py[i], Pz[i], qs[i],
              L_crystal, n_crystals, El, rngs[i])
             for i in range(n_particles)]

    if nproc and nproc > 1 and n_particles > 1:
        with Pool(processes=nproc) as pool:
            results = list(pool.imap(_run_particle, tasks))
    else:
        results = [_run_particle(t) for t in tasks]

    xf, yf, Pxf, Pyf, Pzf = zip(*results)

    # ------------------------------------------------------------------
    # 5) Build the output distribution with the same structure as the input
    # ------------------------------------------------------------------
    xf, yf, Pxf, Pyf, Pzf = (np.asarray(a) for a in (xf, yf, Pxf, Pyf, Pzf))

    if as_dict:
        out = dict(metadata)                 # pass metadata keys through
        out.update({'x': xf, 'y': yf, 'Px': Pxf, 'Py': Pyf, 'Pz': Pzf,
                    'q': qs})
        return out
    if with_q:
        return np.column_stack((xf, yf, Pxf, Pyf, Pzf, qs))
    return np.column_stack((xf, yf, Pxf, Pyf, Pzf))


# ============================================================================
# DEMO (runs only when this file is executed directly, never on import)
# ============================================================================
if __name__ == '__main__':
    # Small Gaussian test beam: 1000 muons at 500 GeV/c
    N = 1000
    sigma_x = 1e-4          # m
    sigma_Px = 1e7          # eV/c  (~20 urad at 500 GeV/c)

    rng_demo = np.random.default_rng(0)
    beam_demo = {
        'x':  rng_demo.normal(0.0, sigma_x, N),
        'y':  rng_demo.normal(0.0, sigma_x, N),
        'Px': rng_demo.normal(0.0, sigma_Px, N),
        'Py': rng_demo.normal(0.0, sigma_Px, N),
        'Pz': 500e9,                      # eV/c (scalar accepted)
    }

    t0 = time.time()
    out_demo = propagate_polycrystal_quartz(
        beam_demo,
        L_crystal=2e-2,        # 2 cm quartz micro-crystals
        n_crystals=500,        # 500 crystals -> 10 m of polycrystal
        Press=8.0,             # 8 kbar  -> 40 MV/m, El = 0.8 MV per crystal
        temp=20.0,
        seed=42,               # reproducible crystal orientations
        nproc=1,
    )
    t1 = time.time()

    stats_in = calculate_emittance(beam_demo['x'], beam_demo['Px'],
                                   beam_demo['y'], beam_demo['Py'])
    stats_out = calculate_emittance(out_demo['x'], out_demo['Px'],
                                    out_demo['y'], out_demo['Py'])

    print("=" * 60)
    print("Polycrystalline quartz propagation - demo")
    print("=" * 60)
    print("Particles:               {}".format(N))
    print("Micro-crystal length:    {} m".format(2e-2))
    print("Number of crystals:      {}".format(500))
    print("Total length:            {} m".format(500 * 2e-2))
    print("El per crystal:          {:.3e} V".format(
        PIEZO_FIELD_PER_KBAR * 8.0 * tcoeff(20.0) * 2e-2))
    print("Runtime:                 {:.2f} s".format(t1 - t0))
    print("-" * 60)
    print("sigma_x :  {:.4e} m  ->  {:.4e} m".format(stats_in[0], stats_out[0]))
    print("sigma_y :  {:.4e} m  ->  {:.4e} m".format(stats_in[2], stats_out[2]))
    print("sigma_Px:  {:.4e} eV/c  ->  {:.4e} eV/c".format(stats_in[4], stats_out[4]))
    print("sigma_Py:  {:.4e} eV/c  ->  {:.4e} eV/c".format(stats_in[6], stats_out[6]))
    print("emit_nx:   {:.4e}      ->  {:.4e}".format(stats_in[8], stats_out[8]))
    print("emit_ny:   {:.4e}      ->  {:.4e}".format(stats_in[9], stats_out[9]))
    print("=" * 60)