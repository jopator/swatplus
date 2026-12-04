# CLAUDE.md

## What this repo is
A modified SWAT+ (Fortran, `src/`, ~640 files) used by pycoswat / CoSWAT 2.1, on branch `coswat_nc`
(upstream: swat-model/swatplus, `main`). Additions over upstream: netCDF climate input
(see `NetCDF_Climate_Input.md`), netCDF recall and atmospheric deposition readers, lake evaporation
(Air2Water + modified McMahon et al. 2013), a stream temperature model (methods 1-2) with thermal power plant heat in
channels and lakes (merged from `coswat_strm_temp` on 2026-12-03), and a series of bug fixes (see `git log`).

- pycoswat, the Python driver, lives in `/data/brussel/vo/000/bvo00033/vsc10883/Projects/pycoswat`. It has its own
  `CLAUDE.md` and `TO-DO.md`. Its water-balance checks (H1, H2/H2b/H2c, E2) are in `coswat2/code/pipeline/checks.py`,
  and the world-wide results in `evaluation/checks.csv` / `post_process/checks_world.py`.
- `../coswat_nc_tropfix` is an older copy without git. Everything in it is already in this tree: do not port from it.
- `test/` holds Python verification scripts (recall, atmospheric deposition, output to CSV), not a unit-test suite.

## How we work on the Fortran
- **The user writes the code.** Claude guides and reviews. Edit source only when the user explicitly asks.
- **Never commit, push or merge.** Say what is ready to review; the user commits.
- **The user builds and runs the model.** Give the command or the check, then wait for their output.
- **Catch up before proposing anything.** Read the routine and its callers first.
- **One routine at a time.** Each guide has:
  - where: `file:line`, between which existing lines;
  - numbered steps;
  - a check to run after building.

  Don't raise pitfalls of later steps or other files until that step comes.
- **Tag every name** in a step:
  - **[local]**: declare it; give type and units;
  - **[module]**: comes from a `use`; don't declare it; say which module;
  - **[component]**: a field after `%`.

  Keep names the same across messages. When a dummy argument and the caller's variable differ, say so.
- **No paste-ready code** unless the user asks. A one-line formula or the exact term to add is fine. Explain Fortran
  basics with a short concrete example when asked.
- **When reviewing a chunk the user pastes:**
  - review only that chunk, briefly;
  - separate compile errors, logic bugs and cosmetics;
  - skip grammar.

## Build
- The user builds the executable (see above).
- HPC (VSC) build: the `ifx_release_linux_nc_hpc` preset in `CMakePresets.json` (output in `build/release_nc`);
  modules in `hpc_vsc_modules.txt`.
- Executable: `build/release_nc/swatplus-unknown-ifx-lin_x86_64-Rel-nc`.

## Testing a change
There is no automated test for model results. Rerun one region through pycoswat's `run` and `evaluate` steps, or run
SWAT+ directly in a TxtInOut, and compare outputs (e.g. `basin_wb_yr.txt`, `hwb_*`) and the pycoswat checks before and
after. Congo-s02 is the reference region for wetland cases.

## Conventions
- Mark new or changed code comments with `|Jose T 2026` (or `! Jose T 2026: ...`), as existing changes do. Not needed
  in the reservoir release methods the user wrote (`res_hydro.f90`: natlake, h06, hydrop, flood).
- The user commits. When asked for a commit message: one fix or topic per commit when possible, in the existing style
  `Fix: <what was wrong and its effect>` or `New features: ...`.
- Fixes that also apply to upstream SWAT+ are tracked in pycoswat's `TO-DO.md` ("Upstream fixes to send to
  swat-model/swatplus"). After a fix, update that file and the "SWAT+ (custom build) and its pitfalls" section of
  pycoswat's `CLAUDE.md`.

## Known pitfalls in the source
- In `et_act.f90`, wetland (ponded) evaporation is taken from `esleft`, so it is already in `es_day` and in `etday`
  (`hru_control.f90`). `hru(j)%water_evap` must not be added to `hwb_d(j)%et` / `esoil` again; `wet_evap` is a
  diagnostic only. (Fixed in the working tree on 2026-12-03, not yet verified/committed; see "Current work" below.)
- Variables set only inside a conditional (e.g. `hru(j)%water_evap` under `if (wet(j)%flo > 0.)`) keep their last
  value on later days unless reset explicitly. Check for this when a daily output looks stuck.
- In `res_hydro.f90`, `vol = wbody%flo` already includes the day's inflow (`res(jres) = res(jres) + ht1`,
  `res_control.f90:99`). A release rule that drives `vol` towards a target makes storage settle at target - inflow; use
  the storage after the base release (as `flood` does with `vol - q_base`).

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

**Status (2026-12-03).** Both code changes are in the working tree (`et_act.f90:98-99`, `hru_control.f90:762-769`),
reviewed and built (22:05 build). Being verified: Congo-s02 run in `Scenarios/coswat2_cal` (1999-2005, yearly output
from 2001; `time.sim`/`print.prt` backed up as `.bak`), to compare with `Scenarios/coswat2` (old build); and the Elbe
run (406 wetland HRUs).

**Build and test.** Ask the user to build. Then rerun Congo-s02 through pycoswat's `run` and `evaluate` steps, or
SWAT+ directly in its TxtInOut. Compare `basin_wb_yr.txt` ET/esoil and the H1 residual before and after: ET should drop
by about `wet_evap` and H1 should get close to zero.

**When done.**
- The user commits the fix on its own; suggested message: "Fix: wetland evaporation counted twice in hwb et/esoil;
  reset hru%water_evap".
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

### 3. Stream temperature (from `coswat_strm_temp`)
References: `stream_temperature/PLAN.md` (plan) and `stream_temperature/swatplus_strm_temp_inputs_outputs.md` (input
files and outputs). These are not in this repo; ask the user where they are.

1. **Bug.** In `sd_channel_control3.f90`, no-inflow branch (~line 385–410), the plant heat loop runs after
   `ch_temp_exchange`. Its warming of `twi` never reaches `tw_ch`, so channel plants have no effect on days without
   inflow. Move the loop before the exchange call, as in `ch_watqual4.f90`.
2. **`powerplant_day.txt`.** One daily line per active plant:
   - columns: `year day id name obj_typ obj_id t_in h_full h_eff curtail usable dt`;
   - values are already stored in `pp(ipp)` by `powerp_heat`;
   - write after all objects are routed, not inside `powerp_heat`;
   - open the file in `powerp_read` when `pp_num > 0`.

   Then `code/powerplants/pp_06_curtailment.py` should read it instead of estimating curtailment offline.
3. **Test `lk_mix` and lake plants on short-residence lakes** (HPC, `europe-elbe-s01`). Candidates: res10003267 and
   res10003221 (~2 d), res00013603 (~13 d). Lake Constance (group_1243) is too large: ≤ 0.04 °C effect. Runs:
   - `lk_mix` 0 vs 1, with plants;
   - a test lake plant on one of these reservoirs.
4. **Lake plants in preprocessing.** `pp_04_scenarios.py` drops lake/reservoir plants (line ~117) and sets all to
   `sdc` (line ~164). Rule from the plan:
   - plant within ~2 km of a modelled lake, or with a lake/reservoir water source → `res` + reservoir id;
   - lake not in the model → nearest suitable channel.
5. **Docs.**
   - `swat_src_changes.md`: add `lk_mix` (14th field of `temperature.cha`), `powerplant.dat`, lake plant heat.
   - `PLAN.md` and the vault plan: update the status line. Also correct "inside the 1/δ bracket": the inflow and
     plant terms are outside it (multiplied by `2·dd`).
6. **Phase 5: calibration.**
   - Daily NetCDF dump per channel and lake: inflows by component, storage, travel time, air temperature, plant heat,
     lake inflow/volume/outflow temperature.
   - Python emulator of method 1/2 that reproduces the Fortran `water_temp`.
   - Global calibration and regionalisation.

### 4. Reservoirs: pycoswat side, then calibration
The SWAT+ side of the release rework (`res_hydro.f90`, `res_initial.f90`) is done and verified on Elbe-s01, and
committed by the user on 2026-12-04:
- monthly memory over the months stored so far (`n_mem_mon`); capacity = evol in `nonirr-h06`, `irr-h06` (`smax`) and
  `hydrop` (`s_min_hype`/`s_lim_hype`); h06 "S_ini = vol when vol > pvol" removed; `F_sin` sine fix in `hydrop`;
- new `flood` option (last action; `const` = drawdown days T, `const2` = share k, fp `quad` for `w^2`). It works on the
  storage left after the base release, `vol - q_base` (in `w_fl` and in the drawdown term), because `vol` already
  includes the day's inflow; the limits `Q >= vol - evol`, `Q <= vol` use the full `vol`.
- New volume layout for regulated reservoirs: evol = capacity, pvol = alpha x evol (top of the normal pool).
- The user decided not to guard `natlake` against `so >= smax` (a wrong table crashes with a negative power).

Verification (Elbe-s01 `coswat2_cal`, hand-edited `hydrology.res` / `res_rel.dtl`, job of 2026-12-04, output
`reservoir_day.txt.flood3`, plot `res_storage_anomaly_test4.png` in that TxtInOut): storage <= evol everywhere, no
dam drains below pvol any more (Vrane was 0 all run, Kriebstein/Hnevkovice dropped in steps after the 2002 floods).
No known bugs left. Model performance is not investigated further here: the small run-of-river dams (Kriebstein,
Hnevkovice, Vrane) now sit flat at pvol (std ratio vs GRS ~0.1), Straussfurt and Kelbra swing too much (std ratio
4-5), and correlations with GRS are weak; this is for calibration. `print.prt` skips 1999-2000 (nyskip 2).

Next:
1. pycoswat side (volumes, `res_rel.dtl` layout, method per dam, hydrop start values, Doell k, GRS relative
   anomalies): pycoswat `REMINDER_reservoir_release.md`. The pycoswat code is edited in that repo, not here.
2. Calibrate the reservoir release (pycoswat side). Evaluate storage as relative anomalies `S/mean(S) - 1` against
   GRS (correlation and std ratio), not the level (GRS level is biased low).
