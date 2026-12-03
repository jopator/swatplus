# CLAUDE.md

## What this repo is
A modified SWAT+ (Fortran, `src/`, ~640 files) used by pycoswat / CoSWAT 2.1, on branch `coswat_nc`
(upstream: swat-model/swatplus, `main`). Additions over upstream: netCDF climate input
(see `NetCDF_Climate_Input.md`), netCDF recall and atmospheric deposition readers, lake evaporation
(Air2Water + modified McMahon et al. 2013), and a series of bug fixes (see `git log`).

- pycoswat, the Python driver, lives in `/data/brussel/vo/000/bvo00033/vsc10883/Projects/pycoswat`. It has its own
  `CLAUDE.md` and `TO-DO.md`. Its water-balance checks (H1, H2/H2b/H2c, E2) are in `coswat2/code/pipeline/checks.py`,
  and the world-wide results in `evaluation/checks.csv` / `post_process/checks_world.py`.
- `../coswat_nc_tropfix` is an older copy without git. Everything in it is already in this tree: do not port from it.
- `test/` holds Python verification scripts (recall, atmospheric deposition, output to CSV), not a unit-test suite.

## Build
- The user builds the executable. Ask before building.
- HPC (VSC) build: the `ifx_release_linux_nc_hpc` preset in `CMakePresets.json` (output in `build/release_nc`);
  modules in `hpc_vsc_modules.txt`.
- Executable: `build/release_nc/swatplus-unknown-ifx-lin_x86_64-Rel-nc`.

## Testing a change
There is no automated test for model results. Rerun one region through pycoswat's `run` and `evaluate` steps, or run
SWAT+ directly in a TxtInOut, and compare outputs (e.g. `basin_wb_yr.txt`, `hwb_*`) and the pycoswat checks before and
after. Congo-s02 is the reference region for wetland cases.

## Conventions
- Mark new or changed code comments with `|Jose T 2026` (or `! Jose T 2026: ...`), as existing changes do.
- Commit by topic, one fix per commit when possible. Messages follow the existing style:
  `Fix: <what was wrong and its effect>` or `New features: ...`.
- Ask the user before pushing.
- Fixes that also apply to upstream SWAT+ are tracked in pycoswat's `TO-DO.md` ("Upstream fixes to send to
  swat-model/swatplus"). After a fix, update that file and the "SWAT+ (custom build) and its pitfalls" section of
  pycoswat's `CLAUDE.md`.

## Known pitfalls in the source
- In `et_act.f90`, wetland (ponded) evaporation is taken from `esleft`, so it is already in `es_day` and in `etday`
  (`hru_control.f90`). `hru(j)%water_evap` must not be added to `hwb_d(j)%et` / `esoil` again; `wet_evap` is a
  diagnostic only. (As of 2026-12-03 the code still adds it; see "Current work" below.)
- Variables set only inside a conditional (e.g. `hru(j)%water_evap` under `if (wet(j)%flo > 0.)`) keep their last
  value on later days unless reset explicitly. Check for this when a daily output looks stuck.

## Current work (2026-12)
Remove each item when it is done.

### 1. Wetland ET fix
**Problem.** In `et_act.f90` the evaporation of ponded wetland water is taken from `esleft` (lines ~182-198). Then
`es_day = es_max - esleft` (line ~263), so the wetland evaporation is already inside `es_day`, and inside
`etday = ep_day + es_day + canev` (`hru_control.f90:523`). `hru_control.f90:762-767` adds it a second time:
```fortran
        hwb_d(j)%et = etday + hru(j)%water_evap
        hwb_d(j)%esoil = es_day + hru(j)%water_evap
        hwb_d(j)%wet_evap = hru(j)%water_evap
```
Also, `hru(j)%water_evap` is set only inside `if (wet(j)%flo > 0.)` (`et_act.f90:197`) and is never reset. After a
wetland dries up, the last day's value keeps being added every day.

Only the reported ET and soil evaporation are wrong: the water is removed from the wetland storage once. This affects
the `hwb`/`basin_wb` ET outputs of the world runs and the pycoswat checks H1, H2/H2b/H2c and E2. Congo-s02: ET ~10 mm/yr
too high; the H1 soil-column residual went from -14.7 to -5.3 mm/yr when the extra term was removed.

**Fix.**
- `hru_control.f90`: `hwb_d(j)%et = etday` and `hwb_d(j)%esoil = es_day`. Keep `hwb_d(j)%wet_evap = hru(j)%water_evap`
  as a diagnostic, and update the comment above them.
- `et_act.f90`: add `hru(j)%water_evap = 0.` next to `wet_wat_d(j)%evap = 0.` (line ~183).
- Check with grep that nothing else reads `water_evap` or `wet_evap` and expects them in ET (on 2026-12-03 the only
  uses were `et_act.f90:197` and `hru_control.f90:763-767`). Check also the HRU-level and landscape-unit aggregations
  (`hwb_m/y`, `ls_*`), which should simply sum the corrected daily values.
- Do not change the H1 formula in pycoswat `coswat2/code/pipeline/checks.py`: it is correct once ET is.

**Build and test.** Ask the user to build. Then rerun Congo-s02 through pycoswat's `run` and `evaluate` steps, or
SWAT+ directly in its TxtInOut. Compare `basin_wb_yr.txt` ET/esoil and the H1 residual before and after: ET should drop
by about `wet_evap` and H1 should get close to zero.

**When done.**
- Commit the fix on its own, e.g. "Fix: wetland evaporation counted twice in hwb et/esoil; reset hru%water_evap".
- In pycoswat: remove the item from the "Next" list of `TO-DO.md`, and add a line under "SWAT+ (custom build) and its
  pitfalls" in its `CLAUDE.md`. Leave it in the "Upstream fixes to send to swat-model/swatplus" list.
- Update "Known pitfalls in the source" above (the fix is no longer pending).

### 2. (Optional, after 1) H1 residual in subregions without wetlands
africa-congo-u04 (H1 = 0.025, fail) and u05 (0.020) have no wetland evaporation, so the double count is not the cause.
Suspects: storages that the H1 formula in `checks.py` leaves out, i.e. the surface-runoff lag storage (`surf_stor` /
`bss`, `surlag`) and canopy storage (`canstor`). In the source, see whether these are printed in `hwb` (and could be
added to the H1 formula on the pycoswat side) or whether a term is missing in SWAT+ itself. First check in the world
checks (`evaluation/checks.csv`, `post_process/checks_world.py` in pycoswat) how many regions show it, before looking
into one region.
