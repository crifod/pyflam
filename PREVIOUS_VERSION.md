# pyflam 0.1.x: previous version

This branch keeps pyflam **as it was on `main` before 8 December 2026**: release
[v0.1.3](https://github.com/crifod/pyflam/releases/tag/v0.1.3) (2 July 2026), with the
version set to `0.1.4.dev0` (the code is that of `main` at commit `f3fd8f0`, which had
already opened the 0.2.0 development cycle and identified itself as `0.2.0.dev0`).

On 8 December 2026 `main` moved to the 0.2 line by merging
[PR #20](https://github.com/crifod/pyflam/pull/20) (`feat/fire-weather-fwi-pipeline`,
merge commit `25b7db5`). Compared with this branch, `main` adds:

- fire-weather memory and FWI-driven fuel conditioning (the FWI pipeline);
- dry-pyrocloud fire-induced ABL and the 0.2.0 pyroconvection classifier changes
  (pre-release [v0.2.0](https://github.com/crifod/pyflam/releases/tag/v0.2.0));
- ICON-EU download on the DWD open-data v1 layout (the old layout used here no longer
  exists on the DWD server, so **ICON-EU downloads fail on this branch**);
- OpenFOAM plume LES (`pyflam.cfd.plume`), also on real terrain;
- MicroHH moist plume LES (`pyflam.les.microhh`).

See `CHANGELOG.md` on `main` for the full list.

## Use

- Use this branch only to reproduce results obtained with 0.1.x.
- Install it with `pip install "git+https://github.com/crifod/pyflam@release/0.1.x"`,
  or install the tagged release, `@v0.1.3`.
- Fixes may be applied here when they are needed for reproducibility. New features go to `main` only.
