"""Plume-rise LES case (pyflam.cfd.plume): writer, ambient state, reader, and a tiny run."""
import math
import os

import numpy as np
import pytest

from pyflam.cfd import plume as P
from pyflam.cfd.run import find_openfoam, foam_run


def stable_sounding(u=5.0, v=0.0, gamma=0.004):
    z = np.arange(0, 6001, 100.0)
    th = 290 + gamma * z
    p = 101325 * np.exp(-z / 8000)
    t = th * (p / 1e5) ** P.KAPPA
    return P.Sounding(z, t, u + 0 * z, v + 0 * z, 101325.0)


def small_cfg(**kw):
    base = dict(power_w=1e9, length=400, depth=20, dx=100, domain_x=3000, domain_y=2000,
                domain_z=4000, nz=30, expansion=1.06, end_time=120, write_interval=60, n_processors=1)
    return P.PlumeConfig(**{**base, **kw})


def test_hydrostatic_pressure_matches_the_analytic_isothermal_column():
    z = np.array([0.0, 1000.0, 5000.0])
    s = P.Sounding(z, np.full(3, 280.0), np.zeros(3), np.zeros(3), 100000.0)
    p = s.pressure([0.0, 2000.0, 5000.0])
    H = P.RD * 280.0 / P.G
    np.testing.assert_allclose(p, 1e5 * np.exp(-np.array([0, 2000, 5000]) / H), rtol=1e-6)


def test_mean_wind_frame():
    assert P.mean_wind_frame(stable_sounding(5, 0), 1500) == pytest.approx(0.0)
    assert P.mean_wind_frame(stable_sounding(0, 5), 1500) == pytest.approx(math.pi / 2)
    assert P.mean_wind_frame(stable_sounding(0.05, 0.05), 1500) == 0.0     # calm -> no rotation
    with pytest.raises(ValueError):
        P.Sounding([0, 0, 1], [1, 1, 1], [0] * 3, [0] * 3, 1e5)


def test_case_files_geometry_and_profiles(tmp_path):
    s = stable_sounding(3.0, 4.0)                       # 5 m/s from the south-west
    c = P.write_plume_case(str(tmp_path), s, small_cfg())
    for f in ("0/U", "0/T", "0/p", "0/p_rgh", "0/k", "0/nut", "0/alphat", "0/smoke",
              "constant/polyMesh/points", "constant/thermophysicalProperties",
              "constant/turbulenceProperties", "constant/fvOptions", "constant/g",
              "system/controlDict", "system/fvSchemes", "system/fvSolution", "system/topoSetDict"):
        assert (tmp_path / f).exists(), f
    assert (c.nx, c.ny, c.nz) == (30, 20, 30)
    assert c.frame_deg == pytest.approx(math.degrees(math.atan2(4, 3)))
    # the internal T field is the sounding at cell centres, level by level
    T = P.read_internal(str(tmp_path / "0" / "T"), c.nx * c.ny * c.nz).reshape(c.nz, c.ny, c.nx)
    np.testing.assert_allclose(T[:, 3, 7], s.at(c.cell_z)[0], rtol=1e-5)
    # in the rotated frame the whole wind is along +x
    U = P.read_internal(str(tmp_path / "0" / "U"), c.nx * c.ny * c.nz, 3).reshape(c.nz, c.ny, c.nx, 3)
    np.testing.assert_allclose(U[:, 0, 0, 0], 5.0, rtol=1e-4)
    np.testing.assert_allclose(U[:, 0, 0, 1], 0.0, atol=1e-4)
    # the fire power and ramp are in the source; the fire box sits at x = 0.25 Lx
    fv = (tmp_path / "constant" / "fvOptions").read_text()
    assert "table ((0 0) (60 1e+09) (1e9 1e+09))" in fv and "cellZone        fire" in fv
    (x0, y0, _), (x1, y1, _) = c.fire_box
    assert (x0 + x1) / 2 == pytest.approx(750) and y1 - y0 == pytest.approx(400)
    assert x1 - x0 == pytest.approx(100)              # 20 m depth widened to one cell


def test_reader_handles_ascii_lists(tmp_path):
    f = tmp_path / "T"
    f.write_text('FoamFile\n{\n    format      ascii;\n}\ninternalField   nonuniform List<scalar>\n3\n(\n1.5\n2\n3e2\n)\n;\n')
    np.testing.assert_allclose(P.read_internal(str(f), 3), [1.5, 2, 300])
    g = tmp_path / "U"
    g.write_text('FoamFile\n{\n    format      ascii;\n}\ninternalField   uniform (1 2 3);\n')
    assert P.read_internal(str(g), 2, 3).shape == (2, 3)


@pytest.mark.skipif(find_openfoam() is None, reason="OpenFOAM not installed")
def test_tiny_run_balanced_ambient_and_a_rising_plume(tmp_path):
    """No fire: the ambient stays (nearly) at rest. 1 GW: smoke rises to several hundred metres."""
    of = find_openfoam()
    quiet = P.write_plume_case(str(tmp_path / "quiet"), stable_sounding(), small_cfg(power_w=0.0))
    fire = P.write_plume_case(str(tmp_path / "fire"), stable_sounding(), small_cfg(end_time=360))
    for c in (quiet, fire):
        foam_run(c.case_dir, "topoSet > log.topoSet 2>&1 && buoyantPimpleFoam > log.solver 2>&1", openfoam=of)
    q = P.analyse(quiet)
    assert max(q["wMax"]) < 1.0 and max(q["thetaMax"]) < 0.3
    f = P.analyse(fire)
    assert max(f["wMax"]) > 2.0
    assert 150 < f["plumeTopTracer"][-1] < 2000
    assert f["plumeTopCriterion"] == "tracer" and "section" in f
    assert len(f["section"]["w"]) == fire.nz and len(f["section"]["w"][0]) == fire.nx
