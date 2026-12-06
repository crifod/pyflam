# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (c) 2026 Cristiano Foderi <cristiano.foderi@gmail.com>

"""Transient LES of a fire plume in a stratified, sheared atmosphere (OpenFOAM).

Complements the steady terrain RANS of :mod:`pyflam.cfd.case` (fire-induced winds near
the ground) with a *plume-rise* case: how high a fire's convective column climbs in a
given sounding, to check the parameterised plume top (Briggs differential,
:func:`pyflam.atmosphere.plume_top_height_grid`) and the PFT margin.

Model
-----
* ``buoyantPimpleFoam`` (compressible, transient), LES ``kEqn``, dry perfect gas. The
  sounding's **virtual** temperature is used as T, so the ambient buoyancy includes
  its humidity; latent heating is not modelled (dry plume: a pyroCu/pyroCb is
  diagnosed, not simulated -- that is what the moist LES of MicroHH is for).
* Ambient state from the sounding: T_v(z), hydrostatic p(z) integrated from the
  surface pressure, wind (u, v)(z). The domain is rotated so that +x is the mean
  wind of the lowest ``align_depth`` metres; the inflow face (``west``) imposes the
  rotated profile, every other side face is open (``inletOutlet`` with the profile,
  ``prghPressure`` with the hydrostatic pressure); ground and top are slip walls.
* The fire is a volumetric enthalpy source (``scalarSemiImplicitSource`` on ``h``) of
  total power ``power_w`` in a box ``length`` (across the wind) x ``depth`` (along)
  x ``source_height`` placed at x = ``fire_x_frac`` · Lx, centred in y, ramped up over
  ``ramp_s``. A volume source rather than a wall heat flux: imposing O(100 kW/m²) on
  a wall face of a coarse LES mesh drives the wall temperature to non-physical values.
  A depth below one cell is widened to one cell, keeping the power.
* Mesh: :func:`pyflam.cfd.mesh.build_terrain_mesh` on flat ground (uniform dx,
  geometric vertical grading). Cells are ordered ``k*ny*nx + j*nx + i``.

Outputs (:func:`analyse`) are anomalies against the initial (t = 0) state, so any
spurious drift of the ambient is part of what is read: plume top versus time
(highest level where the potential-temperature excess exceeds ``theta_thresh`` or
the updraft exceeds ``w_thresh``), and -- the primary criterion -- from a passive smoke
tracer emitted by the fire (``scalarTransport``): the plume top is the highest level
whose horizontally integrated tracer is >= ``tracer_frac`` of the largest level's, the
injection height its tracer-weighted mean height. Plus max w and θ' per level and an x-z
section through the fire.
"""

from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field

import numpy as np

from . import dictwriter
from .mesh import EAST, GROUND, NORTH, SOUTH, TOP, WEST, build_terrain_mesh

RD = 287.05            # J/(kg K), dry air (molWeight 28.96 in the thermo dict)
CP = 1004.5
G = 9.81
KAPPA = RD / CP


@dataclass
class Sounding:
    """Ambient profile, levels ascending in height (z above ground, m).

    ``t_k`` is the temperature used by the solver (pass the virtual temperature);
    ``u``/``v`` are east/north wind components (m/s); ``ps_pa`` the surface pressure.
    """
    z: np.ndarray
    t_k: np.ndarray
    u: np.ndarray
    v: np.ndarray
    ps_pa: float

    def __post_init__(self):
        self.z = np.asarray(self.z, float)
        self.t_k = np.asarray(self.t_k, float)
        self.u = np.asarray(self.u, float)
        self.v = np.asarray(self.v, float)
        if not (np.all(np.diff(self.z) > 0) and len(self.z) >= 3):
            raise ValueError("sounding heights must be increasing, >= 3 levels")

    def at(self, zq):
        """Interpolated (T, u, v) at heights ``zq`` (held constant outside the range)."""
        zq = np.asarray(zq, float)
        return (np.interp(zq, self.z, self.t_k), np.interp(zq, self.z, self.u),
                np.interp(zq, self.z, self.v))

    def pressure(self, zq):
        """Hydrostatic pressure (Pa) at ``zq``: dp/dz = -p g / (R T), integrated on a
        fine 5 m grid from the surface."""
        zq = np.asarray(zq, float)
        top = max(float(np.max(zq)), float(self.z[-1])) + 10.0
        zf = np.arange(0.0, top + 5.0, 5.0)
        tf = np.interp(zf, self.z, self.t_k)
        lnp = np.log(self.ps_pa) - np.concatenate(
            [[0.0], np.cumsum(G / RD * np.diff(zf) * 0.5 * (1 / tf[1:] + 1 / tf[:-1]))])
        return np.exp(np.interp(zq, zf, lnp))


@dataclass
class PlumeConfig:
    power_w: float                        # convective fire power (W) = chi · I · L
    length: float = 700.0                 # fire front length across the wind (m)
    depth: float = 20.0                   # flaming depth along the wind (m)
    dx: float = 50.0                      # horizontal cell size (m)
    domain_x: float = 4000.0              # along-wind extent (m)
    domain_y: float = 2500.0              # cross-wind extent (m)
    domain_z: float = 5000.0              # height (m)
    nz: int = 60
    expansion: float = 1.04               # vertical grading (cell-to-cell ratio)
    fire_x_frac: float = 0.25             # fire position along x (fraction of Lx)
    source_height: float | None = None    # depth of the heated layer (default: lowest cell)
    ramp_s: float = 60.0                  # power ramp at ignition (s)
    end_time: float = 1200.0              # simulated time (s)
    write_interval: float = 60.0          # field output interval (s)
    max_co: float = 0.8
    max_dt: float = 2.0
    align_depth: float = 1500.0           # depth used for the mean-wind frame (m)
    n_processors: int = 4
    meta: dict = field(default_factory=dict)


@dataclass
class PlumeCase:
    case_dir: str
    cfg: PlumeConfig
    nx: int
    ny: int
    nz: int
    cell_z: np.ndarray                    # (nz,) cell-centre heights
    x: np.ndarray                         # (nx,) cell-centre x
    y: np.ndarray                         # (ny,) cell-centre y
    frame_deg: float                      # rotation: +x points this way (deg, math convention)
    t0: np.ndarray                        # (nz,) initial T profile at cell centres
    p0: np.ndarray                        # (nz,) initial hydrostatic p
    fire_box: tuple                       # ((x0, y0, z0), (x1, y1, z1))

    @property
    def theta0(self):
        return self.t0 * (1e5 / self.p0) ** KAPPA

    def to_json(self) -> dict:
        return {"case_dir": self.case_dir, "nx": self.nx, "ny": self.ny, "nz": self.nz,
                "cell_z": self.cell_z.tolist(), "x": self.x.tolist(), "y": self.y.tolist(),
                "frame_deg": self.frame_deg, "fire_box": self.fire_box}


def mean_wind_frame(s: Sounding, depth: float) -> float:
    """Angle (rad, from +east, counter-clockwise) of the mean wind below ``depth``."""
    m = s.z <= depth
    if m.sum() < 1:
        m = np.zeros_like(s.z, bool); m[0] = True
    um, vm = float(np.mean(s.u[m])), float(np.mean(s.v[m]))
    return math.atan2(vm, um) if math.hypot(um, vm) > 0.2 else 0.0


def _nonuniform(values, kind="scalar") -> str:
    vals = list(values)
    if kind == "scalar":
        body = "\n".join(f"{float(v):.6g}" for v in vals)
        return f"nonuniform List<scalar>\n{len(vals)}\n(\n{body}\n)"
    body = "\n".join(f"({a:.5g} {b:.5g} {c:.5g})" for a, b, c in vals)
    return f"nonuniform List<vector>\n{len(vals)}\n(\n{body}\n)"


def write_plume_case(case_dir: str, sounding: Sounding, cfg: PlumeConfig) -> PlumeCase:
    """Write mesh, 0/, constant/ and system/ of a plume-rise case. Returns its geometry."""
    nx = max(int(round(cfg.domain_x / cfg.dx)), 4)
    ny = max(int(round(cfg.domain_y / cfg.dx)), 4)
    nz = int(cfg.nz)
    # Pick the vertical grading so that the first cell is ~dx/3 but never finer than 5 m.
    mesh = build_terrain_mesh(np.zeros((ny, nx)), cfg.dx, nz=nz,
                              domain_height=cfg.domain_z, expansion_ratio=cfg.expansion)
    for sub in ("0", "constant", "system"):
        os.makedirs(os.path.join(case_dir, sub), exist_ok=True)
    mesh.write(case_dir)

    zc = mesh.cell_agl
    x = (np.arange(nx) + 0.5) * cfg.dx
    y = (np.arange(ny) + 0.5) * cfg.dx

    # Ambient profile in the mean-wind frame.
    phi = mean_wind_frame(sounding, cfg.align_depth)
    t_c, u_c, v_c = sounding.at(zc)
    a_c = u_c * math.cos(phi) + v_c * math.sin(phi)       # along +x
    c_c = -u_c * math.sin(phi) + v_c * math.cos(phi)      # along +y
    p_c = sounding.pressure(zc)
    p_top = float(sounding.pressure([cfg.domain_z])[0])

    k_of_cell = np.repeat(np.arange(nz), ny * nx)          # cidx = k*ny*nx + j*nx + i
    t_int = t_c[k_of_cell]
    p_int = p_c[k_of_cell]
    u_int = [(a_c[k], c_c[k], 0.0) for k in k_of_cell]

    # Face values on the lateral patches: west/east faces are (j outer, k inner);
    # south/north faces are (i outer, k inner) -- see build_terrain_mesh.
    def lateral(patch):
        n = ny if patch in (WEST, EAST) else nx
        ks = np.tile(np.arange(nz), n)
        return ks
    k_we, k_sn = lateral(WEST), lateral(SOUTH)

    def prof_vec(ks):
        return [(a_c[k], c_c[k], 0.0) for k in ks]

    k_init = 1e-4
    open_U = lambda ks: {"type": "inletOutlet", "inletValue": _nonuniform(prof_vec(ks), "vector"),
                         "value": _nonuniform(prof_vec(ks), "vector")}
    open_T = lambda ks: {"type": "inletOutlet", "inletValue": _nonuniform(t_c[ks]),
                         "value": _nonuniform(t_c[ks])}
    open_p = lambda ks: {"type": "prghPressure", "rho": "rho", "p": _nonuniform(p_c[ks]),
                         "value": _nonuniform(p_c[ks])}

    def w(sub, cls, obj, entries):
        dictwriter.write(os.path.join(case_dir, sub, obj), cls, obj, entries, location=sub)

    walls = {"type": "slip"}
    w("0", "volVectorField", "U", {
        "dimensions": "[0 1 -1 0 0 0 0]", "internalField": _nonuniform(u_int, "vector"),
        "boundaryField": {
            GROUND: walls, TOP: walls,
            WEST: {"type": "fixedValue", "value": _nonuniform(prof_vec(k_we), "vector")},
            EAST: open_U(k_we), SOUTH: open_U(k_sn), NORTH: open_U(k_sn)}})
    w("0", "volScalarField", "T", {
        "dimensions": "[0 0 0 1 0 0 0]", "internalField": _nonuniform(t_int),
        "boundaryField": {
            GROUND: {"type": "zeroGradient"}, TOP: {"type": "zeroGradient"},
            WEST: {"type": "fixedValue", "value": _nonuniform(t_c[k_we])},
            EAST: open_T(k_we), SOUTH: open_T(k_sn), NORTH: open_T(k_sn)}})
    w("0", "volScalarField", "p", {
        "dimensions": "[1 -1 -2 0 0 0 0]", "internalField": _nonuniform(p_int),
        "boundaryField": {pt: {"type": "calculated", "value": f"uniform {p_c[0]:.6g}"}
                          for pt in (GROUND, TOP, WEST, EAST, SOUTH, NORTH)}})
    w("0", "volScalarField", "p_rgh", {
        "dimensions": "[1 -1 -2 0 0 0 0]", "internalField": _nonuniform(p_int),
        "boundaryField": {
            GROUND: {"type": "fixedFluxPressure", "value": f"uniform {p_c[0]:.6g}"},
            TOP: {"type": "fixedFluxPressure", "value": f"uniform {p_top:.6g}"},
            WEST: {"type": "fixedFluxPressure", "value": _nonuniform(p_c[k_we])},
            EAST: open_p(k_we), SOUTH: open_p(k_sn), NORTH: open_p(k_sn)}})
    w("0", "volScalarField", "k", {
        "dimensions": "[0 2 -2 0 0 0 0]", "internalField": f"uniform {k_init}",
        "boundaryField": {
            GROUND: {"type": "zeroGradient"}, TOP: {"type": "zeroGradient"},
            WEST: {"type": "fixedValue", "value": f"uniform {k_init}"},
            **{pt: {"type": "inletOutlet", "inletValue": f"uniform {k_init}", "value": f"uniform {k_init}"}
               for pt in (EAST, SOUTH, NORTH)}}})
    w("0", "volScalarField", "smoke", {
        "dimensions": "[0 0 0 0 0 0 0]", "internalField": "uniform 0",
        "boundaryField": {
            GROUND: {"type": "zeroGradient"}, TOP: {"type": "zeroGradient"},
            WEST: {"type": "fixedValue", "value": "uniform 0"},
            **{pt: {"type": "inletOutlet", "inletValue": "uniform 0", "value": "uniform 0"}
               for pt in (EAST, SOUTH, NORTH)}}})
    for name, dims in (("nut", "[0 2 -1 0 0 0 0]"), ("alphat", "[1 -1 -1 0 0 0 0]")):
        w("0", "volScalarField", name, {
            "dimensions": dims, "internalField": "uniform 0",
            "boundaryField": {
                GROUND: {"type": "zeroGradient"}, TOP: {"type": "zeroGradient"},
                **{pt: {"type": "calculated", "value": "uniform 0"} for pt in (WEST, EAST, SOUTH, NORTH)}}})

    # constant/
    w("constant", "uniformDimensionedVectorField", "g",
      {"dimensions": "[0 1 -2 0 0 0 0]", "value": f"(0 0 -{G})"})
    w("constant", "dictionary", "thermophysicalProperties", {
        "thermoType": {"type": "heRhoThermo", "mixture": "pureMixture", "transport": "const",
                       "thermo": "hConst", "equationOfState": "perfectGas", "specie": "specie",
                       "energy": "sensibleEnthalpy"},
        "mixture": {"specie": {"molWeight": 28.96},
                    "thermodynamics": {"Cp": CP, "Hf": 0},
                    "transport": {"mu": 1.8e-05, "Pr": 0.7}}})
    w("constant", "dictionary", "turbulenceProperties", {
        "simulationType": "LES",
        "LES": {"LESModel": "kEqn", "turbulence": "on", "printCoeffs": "on",
                "delta": "cubeRootVol", "cubeRootVolCoeffs": {"deltaCoeff": 1}}})

    # Fire: a box at x = frac·Lx, centred in y, one (or more) cell(s) deep.
    depth = max(cfg.depth, cfg.dx)
    length = min(cfg.length, cfg.domain_y - 4 * cfg.dx)
    h_src = cfg.source_height or float(mesh.layer_heights[1])
    xf, yf = cfg.fire_x_frac * cfg.domain_x, 0.5 * cfg.domain_y
    box = ((xf - depth / 2, yf - length / 2, -1.0), (xf + depth / 2, yf + length / 2, h_src + 1e-3))
    lo = " ".join(f"{v:.3f}" for v in box[0])
    hi = " ".join(f"{v:.3f}" for v in box[1])
    with open(os.path.join(case_dir, "system", "topoSetDict"), "w") as fh:
        fh.write(dictwriter.header("dictionary", "topoSetDict", "system"))
        fh.write(f"""
actions
(
    {{ name fireCells; type cellSet; action new; source boxToCell; box ({lo}) ({hi}); }}
    {{ name fire; type cellZoneSet; action new; source setToCellZone; set fireCells; }}
);
""")
    P = float(cfg.power_w)
    w("constant", "dictionary", "fvOptions", {
        "fireSource": {"type": "scalarSemiImplicitSource", "active": "yes",
                       "selectionMode": "cellZone", "cellZone": "fire", "volumeMode": "absolute",
                       "sources": {"h": {"explicit": f"table ((0 0) ({cfg.ramp_s:g} {P:.6g}) (1e9 {P:.6g}))",
                                         "implicit": "none"}}}})

    # system/
    w("system", "dictionary", "controlDict", {
        "application": "buoyantPimpleFoam", "startFrom": "startTime", "startTime": 0,
        "stopAt": "endTime", "endTime": cfg.end_time, "deltaT": 0.2,
        "writeControl": "adjustableRunTime", "writeInterval": cfg.write_interval,
        "purgeWrite": 0, "writeFormat": "binary", "writePrecision": 7,
        "writeCompression": "off", "timeFormat": "general", "timePrecision": 6,
        "runTimeModifiable": "true", "adjustTimeStep": "yes", "maxCo": cfg.max_co,
        "maxDeltaT": cfg.max_dt,
        # Passive smoke tracer, held at 1 in the fire cells: defines the plume top.
        "functions": {"smoke": {
            "type": "scalarTransport", "libs": "(solverFunctionObjects)", "field": "smoke",
            "phi": "phi", "rho": "rho", "bounded01": "false",
            "alphaD": 1, "alphaDt": 1, "resetOnStartUp": "false",
            "fvOptions": {"smokeSource": {
                "type": "scalarFixedValueConstraint", "selectionMode": "cellZone", "cellZone": "fire",
                "fieldValues": {"smoke": 1}}}}}})
    w("system", "dictionary", "fvSchemes", {
        "ddtSchemes": {"default": "Euler"},
        "gradSchemes": {"default": "Gauss linear"},
        "divSchemes": {"default": "none",
                       "div(phi,U)": "Gauss LUST grad(U)",
                       "div(phi,h)": "Gauss limitedLinear 1",
                       "div(phi,K)": "Gauss linear",
                       "div(phi,k)": "Gauss limitedLinear 1",
                       "div(phi,smoke)": "Gauss limitedLinear 1",
                       "div(((rho*nuEff)*dev2(T(grad(U)))))": "Gauss linear"},
        "laplacianSchemes": {"default": "Gauss linear corrected"},
        "interpolationSchemes": {"default": "linear"},
        "snGradSchemes": {"default": "corrected"}})
    smooth = {"solver": "smoothSolver", "smoother": "symGaussSeidel", "tolerance": 1e-6, "relTol": 0.1}
    w("system", "dictionary", "fvSolution", {
        "solvers": {
            '"rho.*"': {"solver": "diagonal"},
            "p_rgh": {"solver": "GAMG", "smoother": "DIC", "tolerance": 1e-6, "relTol": 0.01},
            "p_rghFinal": {"solver": "GAMG", "smoother": "DIC", "tolerance": 1e-6, "relTol": 0},
            '"(U|h|k|smoke)"': smooth,
            '"(U|h|k|smoke)Final"': {**smooth, "relTol": 0}},
        "PIMPLE": {"momentumPredictor": "yes", "nOuterCorrectors": 1, "nCorrectors": 2,
                   "nNonOrthogonalCorrectors": 0}})
    if cfg.n_processors > 1:
        w("system", "dictionary", "decomposeParDict", {
            "numberOfSubdomains": cfg.n_processors, "method": "scotch"})

    case = PlumeCase(case_dir, cfg, nx, ny, nz, zc, x, y, math.degrees(phi), t_c, p_c,
                     tuple(tuple(round(v, 3) for v in c) for c in box))
    import json
    with open(os.path.join(case_dir, "pyflam_plume.json"), "w") as f:
        json.dump({"geometry": case.to_json(), "config": {k: v for k, v in vars(cfg).items()},
                   "t0": t_c.tolist(), "p0": p_c.tolist()}, f)
    return case


def load_case(case_dir: str) -> PlumeCase:
    import json
    with open(os.path.join(case_dir, "pyflam_plume.json")) as f:
        d = json.load(f)
    g = d["geometry"]
    cfg = PlumeConfig(**d["config"])
    return PlumeCase(case_dir, cfg, g["nx"], g["ny"], g["nz"], np.array(g["cell_z"]),
                     np.array(g["x"]), np.array(g["y"]), g["frame_deg"],
                     np.array(d["t0"]), np.array(d["p0"]), tuple(map(tuple, g["fire_box"])))


# --- reading results ---------------------------------------------------------------------

_TIME_RE = re.compile(r"^\d+(\.\d+)?(e[+-]?\d+)?$")


def time_dirs(case_dir: str) -> list[str]:
    """Numeric time directories (reconstructed), ascending, excluding 0."""
    out = [d for d in os.listdir(case_dir) if _TIME_RE.match(d) and float(d) > 0
           and os.path.isdir(os.path.join(case_dir, d))]
    return sorted(out, key=float)


def read_internal(path: str, n_cells: int, ncomp: int = 1) -> np.ndarray:
    """``internalField`` of a volScalar/VectorField written in ascii or binary format."""
    with open(path, "rb") as f:
        raw = f.read()
    i = raw.index(b"internalField")
    head = raw[i:i + 200]
    if b"uniform" in head.split(b";")[0] and b"nonuniform" not in head.split(b";")[0]:
        txt = head.split(b";")[0].decode()
        vals = [float(v) for v in re.findall(r"[-+0-9.eE]+", txt.split("uniform", 1)[1])]
        return np.tile(np.array(vals), (n_cells, 1)).squeeze()
    m = re.search(rb"nonuniform\s+List<\w+>\s*(\d+)\s*\(", raw[i:])
    if not m:
        raise ValueError(f"cannot parse internalField in {path}")
    n = int(m.group(1))
    start = i + m.end()
    binary = re.search(rb"format\s+binary", raw[:i]) is not None
    if binary:
        arr = np.frombuffer(raw[start:start + n * ncomp * 8], dtype="<f8")
    else:
        end = raw.index(b")", start) if ncomp == 1 else raw.index(b"\n)", start)
        arr = np.array(raw[start:end].replace(b"(", b" ").replace(b")", b" ").split(), dtype=float)
    arr = arr.reshape(n, ncomp) if ncomp > 1 else arr
    if n != n_cells:
        raise ValueError(f"{path}: {n} values, expected {n_cells}")
    return arr


def analyse(case: PlumeCase, *, theta_thresh: float = 0.5, w_thresh: float = 1.0,
            tracer_frac: float = 0.05, section_stride: int = 1) -> dict:
    """Plume metrics from every written time of a (reconstructed) case.

    Anomalies are against the initial ambient profile at the same height. Returns a
    JSON-ready dict: per-time plume top (θ' and w criteria), max w, max θ'; per-level
    maxima at the last time; an x-z section (through the fire centre, y = Ly/2) of w and
    θ' at the last time; and a 'drift' check (max |w| at the inflow edge) that flags a
    case whose ambient is not in balance.
    """
    nx, ny, nz = case.nx, case.ny, case.nz
    n = nx * ny * nz
    th0 = case.theta0
    times, top_th, top_w, wmax, thmax, drift = [], [], [], [], [], []
    top_s, inj_s = [], []
    last = None
    for t in time_dirs(case.case_dir):
        d = os.path.join(case.case_dir, t)
        if not (os.path.exists(os.path.join(d, "T")) and os.path.exists(os.path.join(d, "U"))):
            continue
        T = read_internal(os.path.join(d, "T"), n).reshape(nz, ny, nx)
        U = read_internal(os.path.join(d, "U"), n, 3).reshape(nz, ny, nx, 3)
        pf = os.path.join(d, "p")
        p = read_internal(pf, n).reshape(nz, ny, nx) if os.path.exists(pf) else case.p0[:, None, None]
        th = T * (1e5 / p) ** KAPPA
        dth = th - th0[:, None, None]
        wz = U[..., 2]
        lev_th = dth.reshape(nz, -1).max(axis=1)
        lev_w = wz.reshape(nz, -1).max(axis=1)
        hit_th = np.where(lev_th > theta_thresh)[0]
        hit_w = np.where(lev_w > w_thresh)[0]
        times.append(float(t))
        top_th.append(float(case.cell_z[hit_th.max()]) if len(hit_th) else 0.0)
        top_w.append(float(case.cell_z[hit_w.max()]) if len(hit_w) else 0.0)
        wmax.append(float(wz.max()))
        thmax.append(float(dth.max()))
        drift.append(float(np.abs(wz[:, :, :2]).max()))
        sf = os.path.join(d, "smoke")
        lev_s = None
        if os.path.exists(sf):
            sm = np.maximum(read_internal(sf, n).reshape(nz, ny, nx), 0.0)
            dz = np.diff(np.concatenate([[0.0], 0.5 * (case.cell_z[1:] + case.cell_z[:-1]),
                                         [2 * case.cell_z[-1] - case.cell_z[-2]]]))
            lev_s = sm.reshape(nz, -1).sum(axis=1) * dz        # tracer amount per level
            if lev_s.max() > 0:
                above = np.where(lev_s >= tracer_frac * lev_s.max())[0]
                top_s.append(float(case.cell_z[above.max()]))
                inj_s.append(float((lev_s * case.cell_z).sum() / lev_s.sum()))
            else:
                top_s.append(0.0); inj_s.append(0.0)
        last = (T, U, dth, wz, lev_th, lev_w, lev_s)
    out = {"times": times, "plumeTopTheta": top_th, "plumeTopW": top_w,
           "wMax": wmax, "thetaMax": thmax, "inflowDriftW": drift,
           "plumeTopTracer": top_s, "injectionHeight": inj_s,
           "cellZ": case.cell_z.tolist(), "x": case.x.tolist(),
           "frameDeg": case.frame_deg, "fireBox": case.fire_box,
           "thresholds": {"theta": theta_thresh, "w": w_thresh, "tracerFraction": tracer_frac}}
    if last is not None:
        _, _, dth, wz, lev_th, lev_w, lev_s = last
        j = ny // 2
        out["levelThetaMax"] = lev_th.tolist()
        out["levelWMax"] = lev_w.tolist()
        if lev_s is not None:
            out["levelTracer"] = (lev_s / max(lev_s.max(), 1e-30)).tolist()
        s = section_stride
        out["section"] = {"x": case.x[::s].tolist(), "z": case.cell_z.tolist(),
                          "w": np.round(wz[:, j, ::s], 3).tolist(),
                          "theta": np.round(dth[:, j, ::s], 3).tolist()}
        # quasi-steady values: mean over the last third of the run
        k = max(1, len(times) // 3)
        src = top_s if top_s else top_th
        out["plumeTopFinal"] = float(np.mean(src[-k:]))
        out["plumeTopCriterion"] = "tracer" if top_s else "theta"
        if inj_s:
            out["injectionHeightFinal"] = float(np.mean(inj_s[-k:]))
    return out
