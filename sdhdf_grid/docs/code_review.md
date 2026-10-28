# sdhdf_grid critical code review

*2026-08-06. Reviewed against the original: `livedata/code/atnf/apps/pksgridzilla/{MBGridder.h,MBGridder.cc,pksgridzilla.cc,gridzilla.g}` (~12,000 lines C++/Glish). sdhdf_grid at time of review: ~1,700 source lines, 81 passing tests, validated on two real sources (0407-658, 1934-638).*

Line references are to the code as it stood at review time; items marked **FIXED** were corrected in the same session, so current line numbers may differ.

## Verdict

The port is architecturally sound and much smaller than the original for good reasons: calibration/Tsys handling moved upstream into INSPECTA, survey-specific legacy (HIPASS/ZOA) dropped, and the memory design (channel chunking) is equivalent to the original's plane-at-a-time streaming. The WCS, kernel, and statistics math checks out against `MBGridder.cc` line by line, including several places where the Python looks wrong but is actually a faithful port (see "Faithful-port confirmations").

One genuine correctness bug affects every cube produced so far (C1, polarization combination), one safety check is dimensionally wrong (C2), and a handful of code paths are reachable from config but broken or silently misleading (C3–C9). The configuration surface is far larger than the useful surface — 34 fields across 6 YAML sections when ~4 matter to a user — and both shipped example configs present all of it as if required. None of the real-data *position* validations are invalidated by any finding here; the *flux scale* of all existing cubes is affected by C1.

## Critical findings

### C1 — `_combine_pols` averages ALL polarization products, including cross terms — **FIXED**

`grid/gridder.py:58`: `pol_mode="A&B"` did `np.nanmean(masked, axis=0)` over the entire pol axis. Real INSPECTA products carry **npol=4**: AA, BB, Re(AB), Im(AB) — verified on real calibrated 0407-658 data, where the four per-pol means for one dump are `[16.65, 18.29, -0.47, -0.03]` Jy, and the 4-pol structure survives every downstream stage (`extractBand`, `lsr_regrid`, `fitBaseline`). Averaging the near-zero cross terms into "intensity" dilutes flux by ~2x for unpolarized sources.

The original never did this: `A&B` stacked A and B as separate entries in the same pixel stack (`MBGridder.cc:3535-3560`), and `A+B` computed `(A+B)/2` at read time over exactly two pols (`pksgridzilla.cc:1264-1271`). Cross-products were never gridded.

Every existing test used npol=2, where mean-over-all-pols happens to equal mean-over-first-two — so nothing caught it. Position/σ validations were unaffected (near-uniform flux scaling), which is why both sources still validated to ~1".

**Consequence: all previously generated cubes have flux low by ~2x. Regeneration required.**

Fix: A&B/A+B combine `masked[:2]` only; unknown `pol_mode` now raises instead of silently falling through to the mean; `"B"` on 1-pol data gets a clear error.

### C2 — the one hard preflight check (disk) was dimensionally wrong — **FIXED**

`cli/preflight.py:217`: `estimated_cube_bytes = total_dumps * nchan * 4` used the dump count as a stand-in for output pixel count. These are unrelated quantities: a dense small raster wildly overestimates, a sparse wide raster underestimates and passes the disk check when it should not. This was the only non-bypassable check in preflight.

Fix: the real cube size (`naxis1 * naxis2 * nchan * 4`) is now checked in `cli/grid.py` right after `build_wcs`, where the true grid dimensions are known and before any gridding work starts. The preflight-time proxy remains only as an early heads-up.

### C3 — candidate window ignored `pixel_height_arcmin` — **FIXED**

`grid/gridder.py:71,95`: the cutoff-radius search window used `cdelt[0]` (pixel width) as the pixel scale in *both* axes. With `pixel_height_arcmin != pixel_width_arcmin` (a supported config — the original supported it too, and its AUDS preset used 1'×5.2' pixels), a finer y-pixel silently truncated contributions at the top/bottom of the window. Fix: per-axis radii from `cdelt[0]` and `cdelt[1]`.

### C4 — autosize clamped NAXIS at 16384 silently, without adjusting CRPIX — **FIXED**

`grid/wcs_setup.py:178-182`: `np.clip(..., 3, 16384)` on the autosized dimensions, but `crpix = -imin + 1` was computed from the *unclamped* bounding box — a clamped map had its reference pixel inconsistent with its size, i.e. wrong world coordinates over the whole image. The original also clamps (`MBGridder.cc:686-700`) but recomputes CRPIX consistently and logs the truncation. Fix: matching behavior — recentre the clamped window and warn.

### C5 — `len(None)` crash when inputs have no frequency dataset — **FIXED**

`io/records.py:137` can yield `frequency=None` (dataset absent); `cli/grid.py:141` then did `nchan = len(frequency_mhz)` → raw `TypeError`. Now a clear error naming the file and the missing dataset.

### C6 — no `pol_mode` validation — **FIXED** (folded into C1)

`gridder.py:52-60`: any unrecognized `pol_mode` string silently fell through to the all-pol mean; the documented `"A+B"` alias existed only by virtue of this fallthrough. Now an explicit allowed set.

### C7 — BOX kernel configurable but unusable — **FIXED**

`kernel.py`'s BOX branch requires `dlat_rad`/`dlng_coslat_rad`; `gridder.py:132` never passed them, so `kernel_type: BOX` — documented in the example config — raised `ValueError` at runtime on the first record. `test_kernel.py` tested the raise but nothing tested BOX end-to-end. Fix: `Gridder.add_record` now computes and passes the tangent-plane offsets (the original's own definition, `MBGridder.cc:3526-3533`: half-open square in Δlat and cos(lat)·Δlng).

### C8 — disk check crashed if the output directory didn't exist — **FIXED**

`cli/preflight.py:247-248`: `shutil.disk_usage` on a nonexistent parent → unhandled `FileNotFoundError` (long-known as open item; hit in practice regenerating cubes). Fix: create the directory first.

### C9 — two `cutoff_radius_arcmin` fields for one parameter, synced only when both auto — **FIXED**

`WCSConfig.cutoff_radius_arcmin` (autosize padding) and `GridderConfig.cutoff_radius_arcmin` (the actual gridding cutoff) both port the single Glish `gCutoffRadius`. `resolve_beam_params` synced them only when both were `None`; a user setting the one visible in the example YAML (`wcs:`) got padding without any change to the actual gridding footprint — the intended change silently did not take effect. Fix: an explicit value on either side now fills the other; the example config exposes the parameter once, under `kernel:` where it conceptually belongs.

## Minor findings

- `cli/preflight.py:110,194` hardcode `astronomy_data/frequency` / `astronomy_data/data` paths, bypassing the version-aware SDHDF definition JSON that `io/records.py` deliberately resolves. Two sources of truth for file layout; a future SDHDF version bump breaks preflight silently while `iter_records` keeps working. Not fixed — worth unifying when preflight next changes.
- `cli/preflight.py:236`: the chunk-size model counts only raw float64 payload (`BYTES_PER_SAMPLE`); the real accumulator is a dict of per-contribution small ndarrays, each with ~100+ bytes of object overhead that dominates at small chunk sizes — the estimate is least accurate exactly when memory is tightest. The 0.8 safety margin absorbs some of this. Not fixed; acceptable while the safety margin holds, worth revisiting if OOMs recur.
- `grid/cube_writer.py:123-126`: `CDELT3 = 0.0` written for single-channel cubes — an invalid WCS. Edge case (nobody grids one channel), unfixed.
- `grid/cube_writer.py:190,205`: `overwrite=True` unconditionally clobbers existing outputs; no `--overwrite` flag or prompt. Matches the original's behavior, but worth an explicit decision at some point.
- `grid/cube_writer.py:53-59`: `_SPECSYS` is an identity mapping consumed as `.get(x, x)` — dead code. **FIXED** (removed).
- `grid/wcs_setup.py:86-87`: the RA-wraparound fallback assigns ±999.0 sentinels when one cluster is empty, producing a nonsense centre rather than an error. (Faithful to the original's structure, but the original couldn't reach the empty-cluster case the same way.) Unfixed; unreachable for real rasters.
- `grid/statistics.py:86`: clip count uses the total contribution count, not the per-channel valid count, so effective clip fraction shrinks as flagging rises. Matches the original (`nGood` from `nStack`, `MBGridder.cc:3283`), so kept — noted as a shared quirk, not a port error.
- `grid/statistics.py:135-140`: FLAGRATE here is `100·flagged/total`; the original divides by the *unflagged* count (`MBGridder.cc:3221` — `specCount` counts weight>0 entries only, no zero guard). Deliberate deviation; ours is better-defined. Documented here rather than "fixed."
- `cli/grid.py:174`: output stem via `rsplit(".fits", 1)` misbehaves for paths containing `.fits` mid-name or `.fits.gz`. Cosmetic, unfixed.
- `grid/statistics.py:171-172`: unreachable `AssertionError` tail after an exhaustive validated if-chain. Harmless.
- `io/records.py:158`: `flags.shape[0] == ndump` heuristic to distinguish per-dump from shared flags misfires if a file ever has `npol == ndump`. Latent; real files so far have npol=4, ndump∈{99,403,...}.
- `config/beam_tables.py:70`: `dict.get(i) or fallback` — falsy-`or` on a float; breaks if a measured FWHM of 0.0 is ever entered. Latent.
- Tests: `test_cli.py` loads `docs/config_example.yaml` by relative path — suite silently requires running pytest from the repo root; no `conftest.py`/pytest config pins this.

## Faithful-port confirmations (look wrong, are right)

Checked against the original specifically because they look like bugs:

- **MEDIAN as `median(w·v)/median(w)`** — a ratio of two independently taken medians, not a median of anything. Exactly what the original computes (`MBGridder.cc:3305-3308`). WGTMED is the true weighted median in both.
- **NaN as the flag sentinel** — `buildStack` treats NaN data as flagged and excludes it from the stack (`MBGridder.cc:3536`); `grid_statistic`'s `weights = where(isnan(values), 0, weights)` is equivalent.
- **TOP-HAT kernel radius = kernelFWHM/2 applied in addition to the separate cutoff radius** — matches `cTW = (kFWHM/2)²` (`MBGridder.cc:1749-1752`) plus the independent `cXYZCutoffSqr` test (`:3486`).
- **Channel chunking** — not a deviation but a restoration: the original built one output plane at a time and streamed it to FITS (`formPlane` → `formRow` → `buildStack`), never holding more than one channel's stack. The first Python version (vectorized across all channels) abandoned that bound; chunking got it back.
- **beam_norm applied to the datum, not the weight** — `gridder.py` multiplies flux by `1/beamFct`, matching `MBGridder.cc:3551-3552`.
- **Clip skipped for WGTMED/MEDIAN** — matches `MBGridder.cc:3270-3272` (also skipped for MEANSN there; MEANSN isn't ported).

One dead guard: `gridder.py:141`'s `beam_fct > 0` test — `exp()` is strictly positive, so the `beam_normal` division can never hit the zero branch. Harmless; the original had the same structure.

## Functionality not ported (scope decisions, ranked by likely future relevance)

Mostly documented in `docs/comparison_with_mbgridder.md`; ranked here with review commentary:

1. **HISTORY provenance block** (`MBGridder.cc:2767-2970`): the original wrote its full parameter set, input file list, and post-grid residual statistics into the FITS header. Cheap to add, high value for reproducibility — the strongest candidate for promotion out of "deferred."
2. **Statistics vector**: `gStatistic` accepted up to 11 statistics per run, looping the whole grid per statistic. sdhdf_grid grids one. With channel chunking, re-running is cheap, so low urgency — but the accumulator could compute several statistics per pass nearly free.
3. **Missing statistics**: MEANSN, RMS, QUARTILE, WGTSUM, WGTRSS, BEAMSUM (`MBGridder.cc:3314-3368`). RMS/QUARTILE are genuinely useful QA maps. MEANSN needs Rousseeuw & Croux's Sn estimator (`atnf/pks/snqn.h`).
4. **Tsys weighting** (`tsys_weight`, `1/Tsys` data weights): the one *gridding-side* weighting feature INSPECTA's upstream calibration does not replace. Relevant if data quality varies across a session.
5. **nIter multi-pass refinement** (`MBGridder.cc:2984-3172`) — including an undocumented, empirically tuned residual-censoring step (3×3 neighbourhood sum threshold `lSum < 150`, `:3106-3123`) that any future port must not omit. Original default was a no-op; fine to defer.
6. **Projections**: the original passed 30 projection codes through to WCSLIB; astropy WCS wraps the same WCSLIB, so most codes likely work here untested — but only the NCP→SIN translation is explicitly handled (`wcs_setup.py:104-109`), and nothing tests beyond SIN. `boundchk` (HPX/XPH) and per-projection PV counts are not ported.
7. **`A-B` pol difference mode, day/night selection, checkpoint/restart, elongation/ORTHO/CYLINDRIC metrics, blank_level, short-int output, multi-file output splitting, Tsys/continuum/baseline map products, simulation-source injection beyond the test harness** — all fine to leave.

Also: `docs/comparison_with_mbgridder.md` item 2 ("AIPS-convention CTYPE3 rewriting not ported") is stale — `cube_writer.py` has written exactly those legacy strings since the kvis-compatibility fix. Corrected in this pass.

## Configuration

The stated goal is *a simple configuration file to edit and process data*. At review time the config story was the opposite:

- 34 fields across 6 YAML sections (backed by 5 dataclasses; `kernel:` and `statistic:` silently merge into one), when a typical run needs ~4: output path, band, statistic, spectral axis type.
- `docs/config_example.yaml` presented all 30 keys as though required, and did not mention `selection.bands` — yet the CLI hard-requires resolving to exactly one band on real multi-subband data, so the copy-the-example path failed on first contact with real UWL files.
- `docs/config_hi.yaml` duplicated the entire example verbatim except one line (`axis_type: VRAD`) — a copy-paste fork requiring every future change twice. The loader has always supported partial configs (sections merge onto defaults), so the duplication was never necessary.
- The dual cutoff (C9) meant the example's only visible cutoff knob didn't do what it said.
- No validation of values (`schema.py` rejects unknown *keys* but accepts `statistic: 5`), and no documentation that running with **no config file at all** works (it does — auto-detection covers everything).

Addressed in this session: minimal `config_example.yaml` (the ~5 useful fields), full reference in `config_reference.yaml`, `config_hi.yaml` reduced to its 2-line diff, single user-facing cutoff, `selection.bands` documented, README quickstart showing the no-config invocation.

## Test coverage gaps

- **`io/records.py` has no direct tests** — the entire ingest path is exercised only via `test_cli.py`'s one happy-path synthetic file. Untested: sexagesimal RA/Dec fallback (the documented raw-archival case), all three flag-shape branches, the 2-D frequency squeeze, `frequency=None`.
- **`_combine_pols` had no tests at all and no test used npol≠2** — the direct cause of C1 surviving to real data. New tests now cover npol=4 and mode validation.
- MEDIAN/RSS/FLAGRATE statistics: never called by any test.
- `beam_weight != 1` and `autosize: false` never exercised through `Gridder`/CLI.
- No linter/mypy/CI config, no `conftest.py`, repo untracked by git at review time.

Recommended next test investments, in order: `io/records.py` unit tests against small synthetic HDF5 variants (raw-style sexagesimal, zoom-style 2-D freq, missing flags); a golden-file regression cube checked into the repo; pytest config pinning rootdir.
