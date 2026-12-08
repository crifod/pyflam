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
              "system/controlDict", "system/fvSchemes", "system/fvSolution", "constant/polyMesh/cellZones"):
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
    zones = (tmp_path / "constant" / "polyMesh" / "cellZones").read_text()
    assert "cellLabels List<label> 4" in zones and not c.terrain      # 1 x 4 cells, first layer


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
        foam_run(c.case_dir, "buoyantPimpleFoam > log.solver 2>&1", openfoam=of)
    q = P.analyse(quiet)
    assert max(q["wMax"]) < 1.0 and max(q["thetaMax"]) < 0.3
    f = P.analyse(fire)
    assert max(f["wMax"]) > 2.0
    assert 150 < f["plumeTopTracer"][-1] < 2000
    assert f["plumeTopCriterion"] == "tracer" and "section" in f
    assert len(f["section"]["w"]) == fire.nz and len(f["section"]["w"][0]) == fire.nx


def hill(ny=20, nx=30, dx=100.0, height=300.0, x0=750.0):
    """A Gaussian ridge across the domain, peaking under the fire at x = x0."""
    x = (np.arange(nx) + 0.5) * dx
    return np.tile(height * np.exp(-((x - x0) / 400.0) ** 2), (ny, 1))


def test_terrain_case_uses_each_cell_height_and_puts_the_fire_on_the_ground(tmp_path):
    s = stable_sounding()
    elev = hill()
    c = P.write_plume_case(str(tmp_path), s, small_cfg(), elevation=elev)
    assert c.terrain and c.fire_ground > 250                     # fire on the ridge top
    n = c.nx * c.ny * c.nz
    T = P.read_internal(str(tmp_path / "0" / "T"), n).reshape(c.nz, c.ny, c.nx)
    # a cell on the ridge and one in the plain at the same layer index: different heights,
    # each with the sounding's temperature at its own height
    for i in (7, 0):
        np.testing.assert_allclose(T[0, 5, i], s.at([c.zc[0, 5, i]])[0], rtol=1e-5)
    assert c.zc[0, 5, 7] - c.zc[0, 5, 0] > 200
    # heights of the fire column are measured from the fire ground
    assert 0 < c.cell_z[0] < 60
    # the mesh's ground follows the given elevation (node-averaged, so smoothed a bit)
    assert np.ptp(c.ground) > 200
    with pytest.raises(ValueError):
        P.write_plume_case(str(tmp_path / "bad"), s, small_cfg(), elevation=elev - 500)   # below datum
    with pytest.raises(ValueError):
        P.write_plume_case(str(tmp_path / "bad2"), s, small_cfg(), elevation=np.zeros((3, 3)))


def test_load_case_round_trip(tmp_path):
    c = P.write_plume_case(str(tmp_path), stable_sounding(), small_cfg(), elevation=hill())
    d = P.load_case(str(tmp_path))
    np.testing.assert_allclose(d.zc, c.zc)
    assert d.fire_ij == c.fire_ij and d.fire_ground == pytest.approx(c.fire_ground)
    np.testing.assert_allclose(d.ambient()[0], c.ambient()[0])


@pytest.mark.skipif(find_openfoam() is None, reason="OpenFOAM not installed")
def test_tiny_run_over_a_ridge(tmp_path):
    """Fire on a ridge: the ambient stays quiet without fire, the plume rises with one."""
    of = find_openfoam()
    quiet = P.write_plume_case(str(tmp_path / "q"), stable_sounding(), small_cfg(power_w=0.0), elevation=hill())
    fire = P.write_plume_case(str(tmp_path / "f"), stable_sounding(), small_cfg(end_time=360), elevation=hill())
    for c in (quiet, fire):
        foam_run(c.case_dir, "buoyantPimpleFoam > log.solver 2>&1", openfoam=of)
    q = P.analyse(quiet)
    # no fire: the only vertical motion is the flow lifted by the ridge, w ~ U * slope
    slope = np.abs(np.diff(hill()[0])).max() / 100.0
    assert max(q["wMax"]) < 1.5 * 5.0 * slope
    f = P.analyse(fire)
    assert f["terrain"] and f["terrainRelief"] > 200
    assert 150 < f["plumeTopTracer"][-1] < 2000
    assert len(f["section"]["zGrid"]) == fire.nz and len(f["section"]["ground"]) == fire.nx


def test_terrain_mesh_has_a_flat_top_and_flat_cases_are_unchanged(tmp_path):
    c = P.write_plume_case(str(tmp_path / "t"), stable_sounding(), small_cfg(), elevation=hill())
    from pyflam.cfd.plume import read_internal  # noqa: F401  (module import check)
    pts = open(tmp_path / "t" / "constant" / "polyMesh" / "points").read()
    z = np.array([float(l.strip("()").split()[2]) for l in pts.splitlines() if l.startswith("(") and l.count(" ") == 2])
    nzp = c.nz + 1
    top = z.reshape(nzp, c.ny + 1, c.nx + 1)[-1]
    assert np.ptp(top) < 1e-3                          # horizontal lid
    assert top.max() == pytest.approx(c.ground.max() + small_cfg().domain_z, abs=50)
    fv = (tmp_path / "t" / "system" / "fvSolution").read_text()
    assert "nNonOrthogonalCorrectors 1" in fv and "momentumPredictor no" in fv and "nCorrectors     3" in fv
    flat = P.write_plume_case(str(tmp_path / "f"), stable_sounding(), small_cfg())
    assert "nNonOrthogonalCorrectors 0" in (tmp_path / "f" / "system" / "fvSolution").read_text()
    assert "writeControl    writeTime" in (tmp_path / "f" / "system" / "controlDict").read_text()
