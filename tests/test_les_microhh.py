"""MicroHH fire-plume LES (pyflam.les.microhh): case writer, analysis, and a short real run."""
import json
import os
import shutil
import subprocess

import numpy as np
import pytest

from pyflam.les import microhh as M

MICROHH = os.environ.get("PYFLAM_MICROHH")


def sounding(rh_bl=0.4):
    z = np.arange(0, 16001, 100.0)
    th = np.where(z < 2000, 303.0, 303.0 + 0.004 * (z - 2000))
    p = 101000 * np.exp(-z / 8400)
    t = th * (p / 1e5) ** (M.RD / M.CP)
    rh = np.where(z < 2000, rh_bl, np.where(z < 6000, 0.7, 0.3))
    return M.MoistSounding(z, t, rh * M.qsat_liq(p, t), 3 + 0 * z, 4 + 0 * z, 101000.0)


def cfg(**kw):
    base = dict(power_w=10e9, burn_rate_kg_s=10e9 / 0.7 / 18e6, length=1500, depth=20,
                itot=64, jtot=32, zsize=10000, end_time=600, dump_every=120)
    return M.MicroHHConfig(**{**base, **kw})


def test_stretched_levels_fill_the_domain():
    z, zh = M.stretched_levels(14000, 25, 1.06, 250, multiple=4)
    assert zh[0] == 0 and zh[-1] == pytest.approx(14000)
    assert len(z) % 4 == 0 and np.all(np.diff(z) > 0)
    dz = np.diff(zh)
    assert dz[0] < 30 and dz.max() <= 251 and dz[0] < dz[-1]


def test_saturation_matches_microhh_polynomial():
    # 20 °C: es ≈ 2339 Pa (Magnus ~2337)
    assert float(M.esat_liq(293.15)) == pytest.approx(2339, rel=2e-3)


def test_case_files_fluxes_and_frame(tmp_path):
    g = M.write_case(str(tmp_path), sounding(), cfg(length=1000))
    ini = (tmp_path / "pyroplume.ini").read_text()
    for key in ("swthermo=moist", "swbasestate=anelastic", "swmicro=nsw6", "sbot_2d_list=thl,qt,s",
                "slist=s", "swadvec=2i5", "fluxlimit_list=thl,qt,s", f"ktot={g['ktot']}", "dumplist=qlqi,s,w"):
        assert key in ini, key
    # wind 3 east + 4 north: rotated frame at atan2(4,3)
    assert g["frameDeg"] == pytest.approx(np.degrees(np.arctan2(4, 3)))
    # fluxes: power / (rho cp A), water / (rho A), with A = 1000 m x one 100 m cell
    assert g["patchAreaM2"] == pytest.approx(1000 * 100)
    assert g["fluxes"]["thl"] == pytest.approx(10e9 / (g["rho0"] * M.CP * 100000))
    w = cfg().burn_rate_kg_s * 0.66
    assert g["fluxes"]["qt"] == pytest.approx(w / (g["rho0"] * 100000))
    # theta'/q' of the source: chi H / (cp (0.56 + M)) ~ 15-20 K per g/kg
    ratio = g["fluxes"]["thl"] / g["fluxes"]["qt"] / 1000
    assert 15 < ratio < 25
    # ramp: zero at t=0, full after ramp_s, fire only on the patch
    f0 = np.fromfile(tmp_path / "thl_bot_in.0000000", dtype=np.float32).reshape(32, 64)
    f2 = np.fromfile(tmp_path / "thl_bot_in.0000120", dtype=np.float32).reshape(32, 64)
    assert f0.max() == 0 and f2.max() == pytest.approx(g["fluxes"]["thl"], rel=1e-6)
    assert (f2 > 0).sum() == 10                        # 10 cells across x 1 cell along
    assert (tmp_path / "qt_bot_in.0000660").exists()   # one load interval beyond end_time
    # the initial state is not saturated anywhere
    a = g["ambient"]
    assert max(np.array(a["qt"]) / np.array(a["qsat"])) <= 0.98 + 1e-9


def test_front_is_clipped_to_leave_1_km_each_side(tmp_path):
    g = M.write_case(str(tmp_path), sounding(), cfg(length=5000))    # domain is 3.2 km wide
    assert g["patchAreaM2"] == pytest.approx(1200 * 100)


def test_cloud_inside_the_plume_is_counted_and_ambient_cloud_is_not(tmp_path):
    g = M.write_case(str(tmp_path), sounding(), cfg())
    k, j, i = g["ktot"], g["jtot"], g["itot"]
    z = np.array(g["z"])
    s = np.zeros((k, j, i), np.float32)
    ql = np.zeros_like(s)
    w = np.zeros_like(s)
    kc = int(np.argmin(np.abs(z - 3000)))
    s[: kc + 3, 14:18, 12:30] = 1.0                    # plume column
    ql[kc - 2:kc + 1, 15, 20] = 1e-3                  # pyro cloud 2.8-3 km
    ql[kc + 10, 2, 50] = 5e-4                          # an ambient cloud far from the plume
    w[5, 15, 20] = 9.0
    for name, a in (("s", s), ("qlqi", ql), ("w", w)):
        a.tofile(tmp_path / f"{name}.0000600")
    r = M.analyse(str(tmp_path))
    assert r["times"] == [600.0] and r["wMax"] == [9.0]
    assert r["cloudTop"][0] == pytest.approx(z[kc]) and r["cloudBase"][0] == pytest.approx(z[kc - 2])
    assert r["ambientCondensateKg"][0] > 0 and r["condensateKg"][0] > 0
    assert r["verdict"] in ("pyrocu", "pyrocb")
    expected = "pyrocb" if g["ambient"]["T"][kc] - 273.15 <= -20 else "pyrocu"
    assert r["verdict"] == expected
    assert len(r["section"]["qlqi"]) == k and len(r["section"]["qlqi"][0]) == i


@pytest.mark.skipif(not (MICROHH and os.path.exists(MICROHH) and shutil.which("mpirun")),
                    reason="set PYFLAM_MICROHH to a MicroHH binary (and have mpirun) to run")
def test_short_real_run_makes_a_plume_without_spurious_cloud(tmp_path):
    M.write_case(str(tmp_path), sounding(), cfg(end_time=480))
    for mode in ("init", "run"):
        subprocess.run(["mpirun", "-n", "4", MICROHH, mode, "pyroplume"], cwd=tmp_path, check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    r = M.analyse(str(tmp_path))
    assert r["plumeTop"][-1] > 800 and max(r["wMax"]) > 5
    assert max(r["ambientCondensateKg"]) == 0.0         # flux limiting: no spurious condensate
