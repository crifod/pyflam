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
* Mesh: :func:`pyflam.cfd.mesh.build_terrain_mesh` (uniform dx, geometric vertical
  grading), on flat ground or on a given terrain (``elevation``). Over terrain the
  levels follow the ground at the bottom and flatten to a horizontal top (Gal-Chen &
  Somerville), every cell and boundary face takes the ambient state of its own height,
  non-orthogonal corrections are on, and the fire sits on the local ground. Without a
  discrete hydrostatic initialisation, steep slopes (30-40°) leave weak spurious
  currents in still air (|U| p99 ~0.6 m/s, local peaks of a few m/s over Monte Amiata
  at 50 m): small against a plume, and the analysis only looks inside the tracer. Cells are ordered ``k*ny*nx + j*nx + i``.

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
    cell_z: np.ndarray                    # (nz,) heights above the fire ground, fire column
    x: np.ndarray                         # (nx,) cell-centre x
    y: np.ndarray                         # (ny,) cell-centre y
    frame_deg: float                      # rotation: +x points this way (deg, math convention)
    fire_box: tuple                       # ((x0, y0, z0), (x1, y1, z1))
    zc: np.ndarray                        # (nz, ny, nx) cell-centre heights (sounding datum)
    ground: np.ndarray                    # (ny, nx) ground height under each column
    fire_ground: float                    # ground height at the fire
    fire_ij: tuple                        # (i, j) of the fire centre cell
    sounding: "Sounding"

    @property
    def terrain(self) -> bool:
        return float(np.ptp(self.ground)) > 0.5

    def ambient(self, z=None):
        """Initial T, p and θ at heights ``z`` (default: every cell centre)."""
        z = self.zc if z is None else z
        t = np.interp(z, self.sounding.z, self.sounding.t_k)
        p = self.sounding.pressure(z.ravel()).reshape(np.shape(z))
        return t, p, t * (1e5 / p) ** KAPPA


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


def write_plume_case(case_dir: str, sounding: Sounding, cfg: PlumeConfig,
                     elevation: np.ndarray | None = None) -> PlumeCase:
    """Write mesh, 0/, constant/ and system/ of a plume-rise case. Returns its geometry.

    ``elevation`` (optional, shape ``(ny, nx)``, row j = increasing y of the wind frame)
    is the ground height under each cell column, in the **same vertical datum as the
    sounding's z** (so ``0`` is where the sounding starts; put the datum at the lowest
    ground of the domain). Without it the ground is flat at z = 0. With terrain the mesh
    follows the ground (pyflam.cfd.mesh.build_terrain_mesh), every cell and boundary face
    gets the ambient state of its own height, and the fire sits on the local ground.
    """
    nx = max(int(round(cfg.domain_x / cfg.dx)), 4)
    ny = max(int(round(cfg.domain_y / cfg.dx)), 4)
    nz = int(cfg.nz)
    elev = np.zeros((ny, nx)) if elevation is None else np.asarray(elevation, float)
    if elev.shape != (ny, nx):
        raise ValueError(f"elevation {elev.shape} != grid {(ny, nx)}")
    if elev.min() < sounding.z[0] - 1e-6:
        raise ValueError("terrain below the bottom of the sounding: shift the datum")
    # build_terrain_mesh wants row 0 = north (largest y) and flips it: hand it elev[::-1].
    mesh = build_terrain_mesh(elev[::-1], cfg.dx, nz=nz, domain_height=cfg.domain_z,
                              expansion_ratio=cfg.expansion)
    terrain = float(np.ptp(elev)) > 0.5
    if terrain:
        _flatten_top(mesh, nx, ny, nz, cfg.domain_z)
    for sub in ("0", "constant", "system"):
        os.makedirs(os.path.join(case_dir, sub), exist_ok=True)
    mesh.write(case_dir)

    x = (np.arange(nx) + 0.5) * cfg.dx
    y = (np.arange(ny) + 0.5) * cfg.dx
    pz = mesh.points[:, 2].reshape(nz + 1, ny + 1, nx + 1)
    zc = 0.125 * (pz[:-1, :-1, :-1] + pz[:-1, :-1, 1:] + pz[:-1, 1:, :-1] + pz[:-1, 1:, 1:]
                  + pz[1:, :-1, :-1] + pz[1:, :-1, 1:] + pz[1:, 1:, :-1] + pz[1:, 1:, 1:])
    ground = 0.25 * (pz[0, :-1, :-1] + pz[0, :-1, 1:] + pz[0, 1:, :-1] + pz[0, 1:, 1:])

    def face_z(patch):
        start, count = mesh.patches[patch]
        return mesh.points[mesh.faces[start:start + count]][:, :, 2].mean(axis=1)

    # Ambient profile in the mean-wind frame.
    phi = mean_wind_frame(sounding, cfg.align_depth)

    def state(z):
        t, u, v = sounding.at(z)
        a = u * math.cos(phi) + v * math.sin(phi)           # along +x
        c = -u * math.sin(phi) + v * math.cos(phi)          # along +y
        return t, a, c, sounding.pressure(np.ravel(z)).reshape(np.shape(z))

    t_i, a_i, c_i, p_i = state(zc.ravel())                  # cidx = k*ny*nx + j*nx + i
    w_i = np.zeros_like(a_i)
    if terrain:
        # Start the wind tangent to the ground: w = u dg/dx + v dg/dy at the surface, fading
        # linearly to 0 at the flat lid. A horizontal start blows into the slopes of a slip
        # wall and the pressure correction answers with a shock that can kill the run.
        gy, gx = np.gradient(ground, cfg.dx)
        frac = 1.0 - (zc - ground[None]) / np.maximum(zc[-1:] - ground[None], 1.0)
        w_i = (a_i.reshape(nz, ny, nx) * gx[None] + c_i.reshape(nz, ny, nx) * gy[None]) * np.clip(frac, 0, 1)
        w_i = w_i.ravel()
    u_int = list(zip(a_i, c_i, w_i))
    fz = {pt: face_z(pt) for pt in (WEST, EAST, SOUTH, NORTH, TOP)}
    fs = {pt: state(z) for pt, z in fz.items()}

    def vec(pt):
        t, a, c, _ = fs[pt]
        return _nonuniform(list(zip(a, c, np.zeros_like(a))), "vector")

    k_init = 1e-4
    open_U = lambda pt: {"type": "inletOutlet", "inletValue": vec(pt), "value": vec(pt)}
    open_T = lambda pt: {"type": "inletOutlet", "inletValue": _nonuniform(fs[pt][0]),
                         "value": _nonuniform(fs[pt][0])}
    open_p = lambda pt: {"type": "prghPressure", "rho": "rho", "p": _nonuniform(fs[pt][3]),
                         "value": _nonuniform(fs[pt][3])}
    p_c0 = float(p_i.max())
    t_int, p_int = t_i, p_i

    def w(sub, cls, obj, entries):
        dictwriter.write(os.path.join(case_dir, sub, obj), cls, obj, entries, location=sub)

    walls = {"type": "slip"}
    w("0", "volVectorField", "U", {
        "dimensions": "[0 1 -1 0 0 0 0]", "internalField": _nonuniform(u_int, "vector"),
        "boundaryField": {
            GROUND: walls, TOP: walls,
            WEST: {"type": "fixedValue", "value": vec(WEST)},
            EAST: open_U(EAST), SOUTH: open_U(SOUTH), NORTH: open_U(NORTH)}})
    w("0", "volScalarField", "T", {
        "dimensions": "[0 0 0 1 0 0 0]", "internalField": _nonuniform(t_int),
        "boundaryField": {
            GROUND: {"type": "zeroGradient"}, TOP: {"type": "zeroGradient"},
            WEST: {"type": "fixedValue", "value": _nonuniform(fs[WEST][0])},
            EAST: open_T(EAST), SOUTH: open_T(SOUTH), NORTH: open_T(NORTH)}})
    w("0", "volScalarField", "p", {
        "dimensions": "[1 -1 -2 0 0 0 0]", "internalField": _nonuniform(p_int),
        "boundaryField": {pt: {"type": "calculated", "value": f"uniform {p_c0:.6g}"}
                          for pt in (GROUND, TOP, WEST, EAST, SOUTH, NORTH)}})
    w("0", "volScalarField", "p_rgh", {
        "dimensions": "[1 -1 -2 0 0 0 0]", "internalField": _nonuniform(p_int),
        "boundaryField": {
            GROUND: {"type": "fixedFluxPressure", "value": f"uniform {p_c0:.6g}"},
            TOP: {"type": "fixedFluxPressure", "value": _nonuniform(fs[TOP][3])},
            WEST: {"type": "fixedFluxPressure", "value": _nonuniform(fs[WEST][3])},
            EAST: open_p(EAST), SOUTH: open_p(SOUTH), NORTH: open_p(NORTH)}})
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

    # Fire: footprint length (across) x depth (along) at x = frac·Lx, centred in y, in the
    # cell layers within source_height of the local ground (at least the first layer).
    depth = max(cfg.depth, cfg.dx)
    length = min(cfg.length, cfg.domain_y - 4 * cfg.dx)
    h_src = cfg.source_height or float(mesh.layer_heights[1])
    xf, yf = cfg.fire_x_frac * cfg.domain_x, 0.5 * cfg.domain_y
    ii = np.where(np.abs(x - xf) <= depth / 2 + 1e-6)[0]
    if not len(ii):
        ii = np.array([int(np.argmin(np.abs(x - xf)))])
    jj = np.where(np.abs(y - yf) <= length / 2 + 1e-6)[0]
    if not len(jj):
        jj = np.array([int(np.argmin(np.abs(y - yf)))])
    hag = zc - ground[None]                                  # height above the local ground
    labels = [k * ny * nx + j * nx + i for k in range(nz) for j in jj for i in ii
              if k == 0 or hag[k, j, i] <= h_src]
    _write_cell_zone(case_dir, "fire", sorted(labels))
    fire_ij = (int(ii[len(ii) // 2]), int(jj[len(jj) // 2]))
    fire_ground = float(ground[np.ix_(jj, ii)].mean())
    box = ((float(x[ii].min() - cfg.dx / 2), float(y[jj].min() - cfg.dx / 2), fire_ground),
           (float(x[ii].max() + cfg.dx / 2), float(y[jj].max() + cfg.dx / 2), fire_ground + h_src))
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
            "phi": "phi", "rho": "rho", "bounded01": "false", "writeControl": "writeTime",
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
        # over terrain the cells are non-orthogonal (up to ~30°): limited corrections
        "laplacianSchemes": {"default": "Gauss linear limited corrected 0.5" if terrain else "Gauss linear corrected"},
        "interpolationSchemes": {"default": "linear"},
        "snGradSchemes": {"default": "limited corrected 0.5" if terrain else "corrected"}})
    smooth = {"solver": "smoothSolver", "smoother": "symGaussSeidel", "tolerance": 1e-6, "relTol": 0.1}
    w("system", "dictionary", "fvSolution", {
        "solvers": {
            '"rho.*"': {"solver": "diagonal"},
            "p_rgh": {"solver": "GAMG", "smoother": "DIC", "tolerance": 1e-6, "relTol": 0.01},
            "p_rghFinal": {"solver": "GAMG", "smoother": "DIC", "tolerance": 1e-6, "relTol": 0},
            '"(U|h|k|smoke)"': smooth,
            '"(U|h|k|smoke)Final"': {**smooth, "relTol": 0}},
        # Over terrain the explicit momentum predictor does not hold the buoyancy coupling of
        # a fire on sloping, non-orthogonal cells (continuity errors ~1e-2 then blow-up, seen
        # on Monte Amiata); pressure-only PISO-style steps with 3 correctors stay at ~1e-6.
        "PIMPLE": {"momentumPredictor": "no" if terrain else "yes", "nOuterCorrectors": 1,
                   "nCorrectors": 3 if terrain else 2,
                   "nNonOrthogonalCorrectors": 1 if terrain else 0}})
    if cfg.n_processors > 1:
        w("system", "dictionary", "decomposeParDict", {
            "numberOfSubdomains": cfg.n_processors, "method": "scotch"})

    case = PlumeCase(case_dir, cfg, nx, ny, nz, zc[:, fire_ij[1], fire_ij[0]] - fire_ground, x, y,
                     math.degrees(phi), tuple(tuple(round(v, 3) for v in c) for c in box),
                     zc, ground, fire_ground, fire_ij, sounding)
    _save_case(case)
    return case


def _flatten_top(mesh, nx: int, ny: int, nz: int, depth: float) -> None:
    """Gal-Chen & Somerville terrain-following coordinate with a flat top.

    build_terrain_mesh lifts every layer by the local ground, so the domain lid copies the
    terrain slopes. In a stratified atmosphere every sloping cell then carries a
    discretisation error of the hydrostatic balance, which over steep relief (30-40°)
    drives spurious currents that blow the run up even in still air. Here the levels
    follow the ground at the bottom and relax to flat surfaces aloft:
    ``z = g + (Z_top - g) * eta``, ``eta = h / depth``, ``Z_top = max(g) + depth``,
    so the thinnest column is still ``depth`` deep and the top is horizontal.
    """
    pts = mesh.points.reshape(nz + 1, ny + 1, nx + 1, 3)
    g = pts[0, :, :, 2].copy()
    eta = mesh.layer_heights / mesh.layer_heights[-1]
    z_top = float(g.max()) + depth
    pts[:, :, :, 2] = g[None] + (z_top - g[None]) * eta[:, None, None]
    mesh.points = pts.reshape(-1, 3)


def _write_cell_zone(case_dir: str, name: str, labels) -> None:
    body = "\n".join(str(int(v)) for v in labels)
    with open(os.path.join(case_dir, "constant", "polyMesh", "cellZones"), "w") as fh:
        fh.write(dictwriter.header("regIOobject", "cellZones", "constant/polyMesh"))
        fh.write(f"\n1\n(\n{name}\n{{\n    type cellZone;\n"
                 f"cellLabels List<label> {len(labels)}\n(\n{body}\n)\n;\n}}\n)\n")


def _save_case(case: PlumeCase) -> None:
    import json
    s = case.sounding
    with open(os.path.join(case.case_dir, "pyflam_plume.json"), "w") as f:
        json.dump({"config": {k: v for k, v in vars(case.cfg).items()},
                   "geometry": {"nx": case.nx, "ny": case.ny, "nz": case.nz, "x": case.x.tolist(),
                                "y": case.y.tolist(), "frame_deg": case.frame_deg,
                                "fire_box": case.fire_box, "fire_ground": case.fire_ground,
                                "fire_ij": list(case.fire_ij)},
                   "sounding": {"z": s.z.tolist(), "t_k": s.t_k.tolist(), "u": s.u.tolist(),
                                "v": s.v.tolist(), "ps_pa": s.ps_pa}}, f)
    np.savez_compressed(os.path.join(case.case_dir, "pyflam_plume_geom.npz"), zc=case.zc, ground=case.ground)


def load_case(case_dir: str) -> PlumeCase:
    import json
    with open(os.path.join(case_dir, "pyflam_plume.json")) as f:
        d = json.load(f)
    g = d["geometry"]
    geo = np.load(os.path.join(case_dir, "pyflam_plume_geom.npz"))
    zc, ground = geo["zc"], geo["ground"]
    fi, fj = g["fire_ij"]
    s = Sounding(**d["sounding"])
    return PlumeCase(case_dir, PlumeConfig(**d["config"]), g["nx"], g["ny"], g["nz"],
                     zc[:, fj, fi] - g["fire_ground"], np.array(g["x"]), np.array(g["y"]),
                     g["frame_deg"], tuple(map(tuple, g["fire_box"])), zc, ground,
                     g["fire_ground"], (fi, fj), s)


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
            tracer_frac: float = 0.05, plume_frac: float = 1e-3, section_stride: int = 1) -> dict:
    """Plume metrics from every written time of a (reconstructed) case.

    Heights are **above the local ground** (as smoke injection heights are reported, and
    as a flat-ground parameterisation like Briggs' sees them): over terrain a plume that
    drifts down a lee slope keeps its height above the ground it is over. Level-wise
    quantities are accumulated in height-above-ground bins of the fire column. Anomalies
    are against the initial ambient state at each cell's own height. With the smoke tracer
    present, the θ' and w criteria only look at cells inside the plume (tracer above
    ``plume_frac`` of its maximum aloft): over terrain the flow lifted by the relief and
    the terrain-following top would otherwise pass for plume. Returns a JSON-ready dict: per-time plume top (tracer
    -- the primary criterion --, θ' and w), max w and θ'; per-level maxima and tracer
    profile at the last time; an x-z section through the fire (with its heights and the
    ground line); and the inflow drift check.
    """
    nx, ny, nz = case.nx, case.ny, case.nz
    n = nx * ny * nz
    _, _, th0 = case.ambient()
    hz = case.zc - case.ground[None]                      # height above the local ground
    # bin edges from the fire column (its layer interfaces), heights above ground
    zf = case.zc[:, case.fire_ij[1], case.fire_ij[0]] - case.ground[case.fire_ij[1], case.fire_ij[0]]
    edges = np.concatenate([[-1e9], 0.5 * (zf[1:] + zf[:-1]), [1e9]])
    dz_cell = np.diff(np.concatenate([case.ground[None], 0.5 * (case.zc[1:] + case.zc[:-1]),
                                      (2 * case.zc[-1] - case.zc[-2])[None]]), axis=0)
    bins = np.clip(np.searchsorted(edges, hz, side="right") - 1, 0, nz - 1)

    def per_level_max(a):
        out = np.full(nz, -np.inf)
        np.maximum.at(out, bins.ravel(), a.ravel())
        return out

    times, top_th, top_w, wmax, thmax, drift, top_s, inj_s = [], [], [], [], [], [], [], []
    last = None
    for t in time_dirs(case.case_dir):
        d = os.path.join(case.case_dir, t)
        if not (os.path.exists(os.path.join(d, "T")) and os.path.exists(os.path.join(d, "U"))):
            continue
        T = read_internal(os.path.join(d, "T"), n).reshape(nz, ny, nx)
        U = read_internal(os.path.join(d, "U"), n, 3).reshape(nz, ny, nx, 3)
        pf = os.path.join(d, "p")
        p = read_internal(pf, n).reshape(nz, ny, nx) if os.path.exists(pf) else case.ambient()[1]
        dth = T * (1e5 / p) ** KAPPA - th0
        wz = U[..., 2]
        sf = os.path.join(d, "smoke")
        sm = np.maximum(read_internal(sf, n).reshape(nz, ny, nx), 0.0) if os.path.exists(sf) else None
        if sm is not None:
            inside = sm > plume_frac * max(float(sm[1:].max()), 1e-30)
            lev_th, lev_w = per_level_max(np.where(inside, dth, -np.inf)), per_level_max(np.where(inside, wz, -np.inf))
        else:
            lev_th, lev_w = per_level_max(dth), per_level_max(wz)
        hit_th, hit_w = np.where(lev_th > theta_thresh)[0], np.where(lev_w > w_thresh)[0]
        times.append(float(t))
        top_th.append(float(zf[hit_th.max()]) if len(hit_th) else 0.0)
        top_w.append(float(zf[hit_w.max()]) if len(hit_w) else 0.0)
        wmax.append(float(wz.max()))
        thmax.append(float(dth.max()))
        drift.append(float(np.abs(wz[:, :, :2]).max()))
        lev_s = None
        if sm is not None:
            lev_s = np.bincount(bins.ravel(), weights=(sm * dz_cell).ravel(), minlength=nz)[:nz]
            if lev_s.max() > 0:
                above = np.where(lev_s >= tracer_frac * lev_s.max())[0]
                top_s.append(float(zf[above.max()]))
                inj_s.append(float((lev_s * zf).sum() / lev_s.sum()))
            else:
                top_s.append(0.0); inj_s.append(0.0)
        last = (dth, wz, lev_th, lev_w, lev_s)
    out = {"times": times, "plumeTopTheta": top_th, "plumeTopW": top_w,
           "wMax": wmax, "thetaMax": thmax, "inflowDriftW": drift,
           "plumeTopTracer": top_s, "injectionHeight": inj_s,
           "cellZ": zf.tolist(), "x": case.x.tolist(), "frameDeg": case.frame_deg,
           "fireBox": case.fire_box, "terrain": case.terrain,
           "terrainRelief": float(np.ptp(case.ground)),
           "thresholds": {"theta": theta_thresh, "w": w_thresh, "tracerFraction": tracer_frac}}
    if last is not None:
        dth, wz, lev_th, lev_w, lev_s = last
        j = case.fire_ij[1]
        out["levelThetaMax"] = np.where(np.isfinite(lev_th), lev_th, 0).tolist()
        out["levelWMax"] = np.where(np.isfinite(lev_w), lev_w, 0).tolist()
        if lev_s is not None:
            out["levelTracer"] = (lev_s / max(lev_s.max(), 1e-30)).tolist()
        sl = slice(None, None, section_stride)
        out["section"] = {"x": case.x[sl].tolist(), "z": zf.tolist(),
                          "zGrid": np.round(case.zc[:, j, sl] - case.fire_ground, 1).tolist(),
                          "ground": np.round(case.ground[j, sl] - case.fire_ground, 1).tolist(),
                          "w": np.round(wz[:, j, sl], 3).tolist(),
                          "theta": np.round(dth[:, j, sl], 3).tolist()}
        k = max(1, len(times) // 3)
        src = top_s if top_s else top_th
        out["plumeTopFinal"] = float(np.mean(src[-k:]))
        out["plumeTopCriterion"] = "tracer" if top_s else "theta"
        if inj_s:
            out["injectionHeightFinal"] = float(np.mean(inj_s[-k:]))
    return out
