# SPDX-License-Identifier: AGPL-3.0-or-later

"""Moist LES of a fire plume with MicroHH: does this fire make a pyroCu or a pyroCb?

MicroHH (van Heerwaarden et al. 2017, GMD 10:3145; GPL-3.0) is run as an external binary:
this module only writes its input (``<name>.ini``, ``<name>_input.nc`` and the 2-D
surface-flux files) and reads its output, so no MicroHH code is linked into pyflam.

Set-up
------
* ``thermo = moist`` (prognostic liquid-water potential temperature θl and total water
  qt), deep **anelastic** base state, ice microphysics ``nsw6`` (Tomita 2008; a pyroCb
  needs ice) or ``2mom_warm``; Smagorinsky diffusion; a sponge layer in the top 25 %.
* Ambient state from the sounding (T, q, u, v), rotated into the frame of the mean wind
  of the lowest ``align_depth`` metres (+x downwind). RH is capped at ``rh_cap`` so the
  initial state is not saturated (an already-saturated layer would condense everywhere
  at t = 0, a cloud that has nothing to do with the fire).
* Advection ``2i5`` with monotone flux limiting of θl, qt and the tracer: next to a
  source this strong, centred 2nd-order advection overshoots qt upwind of the fire and
  condenses spurious 'cloud' in the flame layer.
* Stretched vertical grid (``dz0`` at the ground growing by ``stretch`` up to ``dz_max``),
  read by MicroHH from the input file.
* Doubly periodic domain (MicroHH's only option), long along the wind with the fire in
  the upwind fifth, so the plume does not wrap round within ``end_time``.
* The fire is a time-ramped 2-D surface flux (``swtimedep_sbot_2d``) on a patch
  ``length`` across x ``max(depth, dx)`` along the wind, for three fields:
    - θl: the convective power ``power_w`` / (ρ cp A);
    - qt: the water released, ``burn_rate_kg_s`` × ``water_per_kg`` / (ρ A), i.e. the
      combustion water (≈ 0.56 kg/kg of cellulose) plus the fuel moisture;
    - ``s``: a passive tracer (unit flux), which defines the plume.
  The θ'/q' ratio this gives (χ H / (cp (0.56 + M))) is ≈ 15-20 K per g/kg, the range of
  ``heat_to_moisture`` in :func:`pyflam.atmosphere.pyrocb_firepower_threshold_grid`.
  A positive ambient sensible heat flux, if given, is added uniformly (daytime CBL).

Output (:func:`analyse`) from the 3-D dumps of s, qlqi (cloud liquid + ice) and w: the
tracer plume top and injection height, the condensate **inside the plume** (cells whose
tracer exceeds ``plume_frac`` of the domain maximum aloft, so ambient clouds are
excluded), cloud base/top, the ambient temperature at cloud top, and the verdict:
``none`` (no plume condensate), ``pyrocu`` (condensate, top warmer than ``cb_top_c``),
``pyrocb`` (cloud top at or below ``cb_top_c`` = -20 °C, the electrification criterion
of Tory & Kepert 2021 used by the PFT).
"""
from __future__ import annotations

import json
import math
import os
import re
from dataclasses import asdict, dataclass, field

import numpy as np

CP, RD, RV, G, LV = 1005.0, 287.04, 461.5, 9.81, 2.501e6
EP = RD / RV
P0 = 1e5


def esat_liq(t_k):
    """MicroHH's saturation vapour pressure over water (thermo_moist_functions.h), Pa."""
    x = np.maximum(-80.0, np.asarray(t_k, float) - 273.15)
    c = (0.6105851e+03, 0.4440316e+02, 0.1430341e+01, 0.2641412e-01, 0.2995057e-03,
         0.2031998e-05, 0.6936113e-08, 0.2564861e-11, -.3704404e-13)
    r = c[8]
    for ci in reversed(c[:8]):
        r = ci + x * r
    return r


def qsat_liq(p, t_k):
    es = esat_liq(t_k)
    return EP * es / (p - (1.0 - EP) * es)


@dataclass
class MoistSounding:
    """Ambient profile, ascending heights above ground (m): T (K), specific humidity
    q (kg/kg), wind (m/s), and the surface pressure (Pa). The pressure at each level
    is recomputed hydrostatically (virtual temperature) from ``ps_pa``."""
    z: np.ndarray
    t_k: np.ndarray
    q: np.ndarray
    u: np.ndarray
    v: np.ndarray
    ps_pa: float

    def __post_init__(self):
        for k in ("z", "t_k", "q", "u", "v"):
            setattr(self, k, np.asarray(getattr(self, k), float))
        if not (len(self.z) >= 3 and np.all(np.diff(self.z) > 0)):
            raise ValueError("sounding heights must be increasing, >= 3 levels")

    def at(self, zq):
        """(T, q, u, v, p) at heights ``zq``; above the top: isothermal, q and wind held."""
        zq = np.asarray(zq, float)
        t = np.interp(zq, self.z, self.t_k)
        q = np.interp(zq, self.z, self.q)
        u = np.interp(zq, self.z, self.u)
        v = np.interp(zq, self.z, self.v)
        zf = np.arange(0.0, max(float(zq.max()), float(self.z[-1])) + 10.0, 5.0)
        tvf = np.interp(zf, self.z, self.t_k * (1 + 0.608 * self.q))
        lnp = np.log(self.ps_pa) - np.concatenate(
            [[0.0], np.cumsum(G / RD * np.diff(zf) * 0.5 * (1 / tvf[1:] + 1 / tvf[:-1]))])
        p = np.exp(np.interp(zq, zf, lnp))
        return t, q, u, v, p


@dataclass
class MicroHHConfig:
    power_w: float                    # convective fire power (W)
    burn_rate_kg_s: float             # fuel consumed (kg/s) = I · L / H
    water_per_kg: float = 0.66        # combustion water 0.56 + fuel moisture 0.10
    length: float = 700.0             # front length across the wind (m)
    depth: float = 20.0               # flaming depth along the wind (m)
    dx: float = 100.0
    itot: int = 192
    jtot: int = 64
    zsize: float = 14000.0
    dz0: float = 25.0
    stretch: float = 1.06
    dz_max: float = 250.0
    fire_x_frac: float = 0.2
    ramp_s: float = 120.0
    end_time: float = 1800.0
    dump_every: float = 120.0
    load_every: int = 60              # sbot_2d load interval (s)
    micro: str = "nsw6"               # nsw6 (ice) | 2mom_warm
    ambient_shf_w_m2: float = 0.0     # uniform ambient sensible heat flux (W/m²)
    rh_cap: float = 0.98
    align_depth: float = 1500.0
    npx: int = 2
    npy: int = 2
    single_precision: bool = True
    name: str = "pyroplume"
    meta: dict = field(default_factory=dict)


def stretched_levels(zsize, dz0, stretch, dz_max, multiple=1):
    """Full-level heights of a stretched grid filling ``zsize``; ktot a multiple of ``multiple``."""
    dz = []
    while sum(dz) < zsize:
        dz.append(min(dz0 * stretch ** len(dz), dz_max))
    while len(dz) % multiple:
        dz.append(dz[-1])
    dz = np.array(dz) * zsize / sum(dz)                 # fill zsize exactly
    zh = np.concatenate([[0.0], np.cumsum(dz)])
    return 0.5 * (zh[1:] + zh[:-1]), zh


def mean_wind_angle(s: MoistSounding, depth: float) -> float:
    m = s.z <= depth
    if not m.any():
        m = np.zeros_like(s.z, bool)
        m[0] = True
    um, vm = float(np.mean(s.u[m])), float(np.mean(s.v[m]))
    return math.atan2(vm, um) if math.hypot(um, vm) > 0.2 else 0.0


def write_case(case_dir: str, s: MoistSounding, cfg: MicroHHConfig) -> dict:
    """Write the MicroHH case; returns the geometry/ambient description (also saved as JSON)."""
    import netCDF4 as nc
    os.makedirs(case_dir, exist_ok=True)
    ft = "f4" if cfg.single_precision else "f8"
    npft = np.float32 if cfg.single_precision else np.float64
    z, zh = stretched_levels(cfg.zsize, cfg.dz0, cfg.stretch, cfg.dz_max, multiple=cfg.npx)
    ktot = len(z)
    for n, name in ((cfg.itot, "itot"), (cfg.jtot, "jtot")):
        if n % cfg.npx or n % cfg.npy:
            raise ValueError(f"{name}={n} not divisible by npx={cfg.npx} and npy={cfg.npy}")

    phi = mean_wind_angle(s, cfg.align_depth)
    t, q, u, v, p = s.at(z)
    q = np.minimum(q, cfg.rh_cap * qsat_liq(p, t))       # no initial saturation
    exner = (p / P0) ** (RD / CP)
    thl = t / exner                                       # unsaturated: θl = θ
    ua = u * math.cos(phi) + v * math.sin(phi)
    va = -u * math.sin(phi) + v * math.cos(phi)
    t0, q0, _, _, p0s = s.at(np.array([0.0]))
    thv0 = float(t0[0] / (p0s[0] / P0) ** (RD / CP) * (1 + 0.608 * q0[0]))
    rho0 = float(s.ps_pa / (RD * t0[0] * (1 + 0.608 * q0[0])))

    with nc.Dataset(os.path.join(case_dir, f"{cfg.name}_input.nc"), "w", format="NETCDF4") as f:
        f.createDimension("z", ktot)
        f.createVariable("z", ft, ("z",))[:] = z
        g = f.createGroup("init")
        for name, arr in (("thl", thl), ("qt", q), ("u", ua), ("v", va), ("s", np.zeros(ktot))):
            g.createVariable(name, ft, ("z",))[:] = arr

    # Fire patch on the surface grid (x fastest), ramped in time.
    dx = cfg.dx
    xs = (np.arange(cfg.itot) + 0.5) * dx
    ys = (np.arange(cfg.jtot) + 0.5) * dx
    xf, yf = cfg.fire_x_frac * cfg.itot * dx, 0.5 * cfg.jtot * dx
    depth = max(cfg.depth, dx)
    length = min(cfg.length, cfg.jtot * dx - 2000.0)
    inx = np.abs(xs - xf) <= depth / 2 + 1e-6
    iny = np.abs(ys - yf) <= length / 2 + 1e-6
    if not inx.any():
        inx[np.argmin(np.abs(xs - xf))] = True
    if not iny.any():
        iny[np.argmin(np.abs(ys - yf))] = True
    patch = np.outer(iny, inx)                            # (jtot, itot)
    area = patch.sum() * dx * dx
    flux = {
        "thl": cfg.power_w / (rho0 * CP * area),          # K m/s
        "qt": cfg.burn_rate_kg_s * cfg.water_per_kg / (rho0 * area),   # kg/kg m/s
        "s": 1.0,
    }
    background = {"thl": max(cfg.ambient_shf_w_m2, 0.0) / (rho0 * CP), "qt": 0.0, "s": 0.0}
    t_load = np.arange(0, cfg.end_time + 2 * cfg.load_every, cfg.load_every)
    for tl in t_load:
        ramp = min(tl / cfg.ramp_s, 1.0) if cfg.ramp_s > 0 else 1.0
        for fld in ("thl", "qt", "s"):
            arr = np.full((cfg.jtot, cfg.itot), background[fld], dtype=npft)
            arr[patch] += npft(ramp * flux[fld])
            arr.tofile(os.path.join(case_dir, f"{fld}_bot_in.{int(tl):07d}"))

    buffer_start = float(zh[int(0.75 * ktot)])
    ini = f"""[master]
npx={cfg.npx}
npy={cfg.npy}

[grid]
itot={cfg.itot}
jtot={cfg.jtot}
ktot={ktot}
xsize={cfg.itot * dx}
ysize={cfg.jtot * dx}
zsize={zh[-1]}
swspatialorder=2

[advec]
swadvec=2i5
fluxlimit_list=thl,qt,s
cflmax=1.2

[diff]
swdiff=smag2
dnmax=0.3

[thermo]
swthermo=moist
swbasestate=anelastic
swupdatebasestate=1
pbot={s.ps_pa}

[micro]
swmicro={cfg.micro}
cflmax=1.2
Nc0=250e6

[force]
swlspres=0
swls=0
swwls=0

[boundary]
mbcbot=noslip
mbctop=freeslip
sbcbot=flux
sbctop=neumann
sbot=0
stop=0
swboundary=surface
z0m=0.1
z0h=0.1
swtimedep_sbot_2d=true
sbot_2d_list=thl,qt,s
sbot_2d_loadtime={cfg.load_every}

[fields]
slist=s
visc=1.e-5
svisc=1.e-5
rndseed=2
rndamp[thl]=0.1
rndz=500.
rndexp=2.

[buffer]
swbuffer=1
zstart={buffer_start}
sigma=0.00223
beta=2.

[time]
endtime={cfg.end_time}
dt=1.
dtmax=10.
savetime={cfg.end_time}
outputiter=20
adaptivestep=true
starttime=0
rkorder=3

[stats]
swstats=0

[cross]
swcross=0

[dump]
swdump=1
sampletime={cfg.dump_every}
dumplist=qlqi,s,w

[limiter]
limitlist=qt,qr,s
"""
    with open(os.path.join(case_dir, f"{cfg.name}.ini"), "w") as f:
        f.write(ini)

    geo = {"z": z.tolist(), "zh": zh.tolist(), "ktot": ktot, "itot": cfg.itot, "jtot": cfg.jtot,
           "dx": dx, "frameDeg": math.degrees(phi),
           "fireX": [float(xs[inx].min() - dx / 2), float(xs[inx].max() + dx / 2)],
           "fireJ": int(round(yf / dx - 0.5)), "patchAreaM2": float(area),
           "fluxes": flux, "background": background, "rho0": rho0, "thv0": thv0,
           "ambient": {"T": t.tolist(), "p": p.tolist(), "qt": q.tolist(), "qsat": qsat_liq(p, t).tolist()},
           "config": asdict(cfg)}
    with open(os.path.join(case_dir, "pyflam_microhh.json"), "w") as f:
        json.dump(geo, f)
    return geo


# --- output ------------------------------------------------------------------------------

def dump_times(case_dir: str, var: str = "s") -> list[int]:
    out = []
    for name in os.listdir(case_dir):
        m = re.fullmatch(rf"{re.escape(var)}\.(\d{{7}})", name)
        if m and int(m.group(1)) > 0:
            out.append(int(m.group(1)))
    return sorted(out)


def read_dump(case_dir: str, var: str, time: int, geo: dict) -> np.ndarray:
    ft = np.float32 if geo["config"]["single_precision"] else np.float64
    a = np.fromfile(os.path.join(case_dir, f"{var}.{time:07d}"), dtype=ft)
    return a.reshape(geo["ktot"], geo["jtot"], geo["itot"]).astype(float)


def analyse(case_dir: str, *, tracer_frac: float = 0.05, plume_frac: float = 1e-3,
            ql_min: float = 1e-5, cb_top_c: float = -20.0, cloud_min_z: float = 100.0) -> dict:
    with open(os.path.join(case_dir, "pyflam_microhh.json")) as f:
        geo = json.load(f)
    z = np.array(geo["z"])
    zh = np.array(geo["zh"])
    dz = np.diff(zh)
    T_amb = np.array(geo["ambient"]["T"])
    rho = np.array(geo["ambient"]["p"]) / (RD * T_amb)
    dx = geo["dx"]
    res = {"times": [], "plumeTop": [], "injectionHeight": [], "wMax": [], "cloudBase": [],
           "cloudTop": [], "cloudTopTempC": [], "condensateKg": [], "ambientCondensateKg": []}
    last = None
    for t in dump_times(case_dir, "s"):
        try:
            sm = np.maximum(read_dump(case_dir, "s", t, geo), 0.0)
            ql = np.maximum(read_dump(case_dir, "qlqi", t, geo), 0.0)
            w = read_dump(case_dir, "w", t, geo)
        except (FileNotFoundError, ValueError):
            continue
        lev = sm.reshape(len(z), -1).sum(axis=1) * dz
        top = inj = 0.0
        if lev.max() > 0:
            top = float(z[np.where(lev >= tracer_frac * lev.max())[0].max()])
            inj = float((lev * z).sum() / lev.sum())
        smax = sm[1:].max() if sm.shape[0] > 1 else sm.max()
        plume = sm > plume_frac * max(smax, 1e-30)
        qlp = np.where(plume, ql, 0.0)
        cell_mass = rho[:, None, None] * dz[:, None, None] * dx * dx
        mass_plume = float((qlp * cell_mass).sum())
        mass_amb = float((np.where(plume, 0.0, ql) * cell_mass).sum())
        levq = qlp.reshape(len(z), -1).max(axis=1)
        cl = np.where((levq > ql_min) & (z >= cloud_min_z))[0]      # no 'cloud' in the flame layer
        res["times"].append(float(t))
        res["plumeTop"].append(top)
        res["injectionHeight"].append(inj)
        res["wMax"].append(float(w.max()))
        res["cloudBase"].append(float(z[cl.min()]) if len(cl) else None)
        res["cloudTop"].append(float(z[cl.max()]) if len(cl) else None)
        res["cloudTopTempC"].append(float(T_amb[cl.max()] - 273.15) if len(cl) else None)
        res["condensateKg"].append(mass_plume)
        res["ambientCondensateKg"].append(mass_amb)
        last = (sm, ql, w, levq, lev)
    res["z"] = z.tolist()
    res["fireX"] = geo["fireX"]
    res["frameDeg"] = geo["frameDeg"]
    res["fluxes"] = geo["fluxes"]
    if last is not None:
        sm, ql, w, levq, lev = last
        j = geo["fireJ"]
        res["levelCondensateMax"] = levq.tolist()
        res["levelTracer"] = (lev / max(lev.max(), 1e-30)).tolist()
        res["section"] = {"x": ((np.arange(geo["itot"]) + 0.5) * dx).tolist(), "z": z.tolist(),
                          "w": np.round(w[:, j, :], 3).tolist(),
                          "qlqi": np.round(ql[:, j, :] * 1e3, 4).tolist(),       # g/kg
                          "s": np.round(sm[:, j, :] / max(sm.max(), 1e-30), 4).tolist()}
        tops = [c for c in res["cloudTop"] if c is not None]
        temps = [c for c in res["cloudTopTempC"] if c is not None]
        if not tops:
            verdict = "none"
        elif min(temps) <= cb_top_c:
            verdict = "pyrocb"
        else:
            verdict = "pyrocu"
        res["verdict"] = verdict
        res["maxCloudTop"] = max(tops) if tops else None
        res["minCloudTopTempC"] = min(temps) if temps else None
        k = max(1, len(res["times"]) // 3)
        res["plumeTopFinal"] = float(np.mean(res["plumeTop"][-k:]))
        res["injectionHeightFinal"] = float(np.mean(res["injectionHeight"][-k:]))
        res["criterion"] = {"tracerFraction": tracer_frac, "plumeFraction": plume_frac,
                            "qlMinKgKg": ql_min, "cbTopC": cb_top_c, "cloudMinZ": cloud_min_z}
    return res


def slim(case_dir: str, keep_times: int = 1) -> None:
    """Remove restart files and all but the last dump times (a run is ~0.3-1 GB)."""
    times = dump_times(case_dir, "s")
    drop = set(times[:-keep_times])
    for name in os.listdir(case_dir):
        m = re.fullmatch(r"(.+)\.(\d{7})", name)
        if not m:
            continue
        var, t = m.group(1), int(m.group(2))
        if t in drop or (not var.endswith("_bot_in") and var not in ("s", "qlqi", "w")):
            p = os.path.join(case_dir, name)
            if os.path.isfile(p):
                os.remove(p)
