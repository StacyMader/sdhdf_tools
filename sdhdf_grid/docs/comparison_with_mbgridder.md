# sdhdf_grid vs. MBGridder/pksgridzilla

Source of truth for the original: `livedata/code/atnf/apps/pksgridzilla/{MBGridder.h,MBGridder.cc,pksgridzilla.cc}`.

## Ported (MVP)

| MBGridder / pksgridzilla.cc | sdhdf_grid |
|---|---|
| `findMapCentre`, `findMapSize`, `mapCelCrd` | `grid/wcs_setup.py` (`find_map_centre`, `build_wcs`), on `astropy.wcs` instead of raw WCSLIB calls |
| `gProjection`, `gPV`, `gCoordSys`, `gRefPoint`/`gRefLng`/`gRefLat`, `gLonpole`/`gLatpole`, `gAutoSize`, `gIntRefPix`, `gCentreLng`/`gCentreLat`, `gImageWidth`/`gImageHeight`, `gPixelWidth`/`gPixelHeight`, `gCutoffRadius` | `WCSConfig` fields (same names, `pixel_*_arcmin` -- the original's `pixelWidth`/`pixelHeight` were also arcmin despite the generic-sounding name) |
| Beam response `exp(cBW*arcDist^2)`, `gBeamWeight` (1/2/3), `gBeamNormal` | `grid/kernel.py: beam_response` |
| Smoothing kernel TOP-HAT/GAUSSIAN/BOX, `gKernelType`/`gKernelFWHM` | `grid/kernel.py: smoothing_weight` (plus GAUSSBESSEL, a beyond-parity addition: the Mangum, Emerson & Greisen 2007 Gaussian-tapered Bessel from gbtgridder/cygrid, MEAN-statistic only) |
| `buildStack` (candidate-pixel accumulation, cutoff radius) | `Gridder.add_record`'s candidate-window + arc-distance filter |
| `formRow`: WGTMED/MEDIAN/MEAN/SUM/RSS/NSPECTRA/FLAGRATE, `gClipFraction` residual trimming | `grid/statistics.py: grid_statistic` |
| `gBlankLevel` (blank pixels below a beam-RSS threshold; averaging statistics only, MBGridder.cc:1735) | `GridderConfig.blank_level`, applied in `Gridder.form_cube` (ported later than the MVP -- needed once GAUSSBESSEL+MEAN existed, whose negative sidelobe weights blow up at poorly-covered map borders) |
| `setSpectra`, FREQ axis, `gRestFreq`, doppler frame -> SPECSYS | `grid/cube_writer.py: write_cube` |
| `FITSIO` (CFITSIO wrapper) | `astropy.io.fits` directly |
| `PKSreader`/`PKSrecord`, `getPKSreader()` auto-detect | `io/records.py: GridRecord`, `iter_records()` (SDHDF via pyINSPECTA's version-aware path definitions instead of MBFITS/SDFITS auto-detect) |

## MVP simplifications (deliberate, documented in code)

- **Polarization**: original default `pol_op="A&B"` grids A and B as two separate output planes. `sdhdf_grid` always combines to a single intensity (mean of unflagged pols) -- see `grid/gridder.py: _combine_pols`. Multi-plane pol output deferred.
- **Spectral axis**: FREQ and a simple non-relativistic radio-convention VRAD/VOPT are supported. The original's AIPS-convention `CTYPE3` strings (`VELO-HEL`/`-LSR`/`-OBS`, `FELO-xxx`) *are* written for velocity axes -- this was originally skipped as "not needed for modern FITS viewers", then restored once it turned out Karma/kvis (the actual viewer in use) reads only those legacy labels and `RESTFREQ`, never `VRAD`/`SPECSYS`/`RESTFRQ` (see `grid/cube_writer.py`'s module docstring for the full investigation). Modern keywords are written alongside. VOPT's `FELO-*` label is still backed by the radio-convention formula, not a true optical-convention computation.
- **Weighted median**: `_weighted_median` in `grid/statistics.py` uses a standard cumulative-weight definition. AIPS++'s internal `median()` source wasn't available to port bit-exactly; functionally equivalent, not guaranteed bit-identical.
- **Distance metric**: only the `SPHERIC` metric (true great-circle distance) is ported. `ORTHO`/`CYLINDRIC` (used for `elongation != 1` or `coordSys == "ZPA-EL"`) are dropped -- not needed for standard multibeam sky gridding.
- **`nIter`/`iterGain` multi-pass whole-cube refinement** (subtract previous pass's map, re-grid residuals): not ported. Note this is a *different* mechanism from `clipFraction` per-pixel residual trimming (which *is* ported) -- the original conflates both under "iterative" in the UI, but they're separate. `nIter=1` (the original's default) is a no-op for this feature anyway, so nothing is lost for the default case.
- **Multi-band/file frequency-axis mismatch**: the original didn't need to worry about this (MBFITS/SDFITS records already carry a fixed IF/frequency grid per input, and gridding by definition happens per-output-channel across whatever inputs are given). `sdhdf_grid`'s CLI actively checks for and refuses to silently mix inputs whose bands cover different frequency ranges (a real gap found while testing against real p798 UWL data, where one file contains 5 physically distinct sub-bands SB0-SB4 all with the same channel *count* but different frequency ranges).

## Dropped entirely

- HIPASS/ZOA continuum zone-level lookup tables (`chipass_levels`/`czoa_levels`, `hContLev`/`zContLev`) -- 1997-era HIPASS/ZOA-survey-specific legacy corrections, no plausible reuse for SDHDF multibeam spectral-line mapping.

## Deferred to v2 (real features, not needed for a first cube)

- Tsys map/weighting (`formTsys`, `gTsysWeight`) -- INSPECTA's `sdhdf_calibrate` already normalizes upstream.
- Continuum map (`formCont`, `ELGRAD`/`SPECIDX` aux modes) -- spectral-line use case doesn't need it.
- Baseline-polynomial-coefficient maps (`formBase`).
- Day/night selection (`gDayNight`).
- Checkpointing (`doChkpt`) and multi-pass channel chunking (`gStorage`/`chanPerPass`/`memCalc`) -- only relevant once cube size exceeds available RAM; the natural Python analogue when needed is `astropy.io.fits.Section`/streaming HDU writes, not a literal port of `memCalc`.
- Multi-file output splitting.
- `MEANSN`, `RMS`, `QUARTILE`, `WGTSUM`, `WGTRSS`, `BEAMSUM`, `BEAMRSS` statistics -- diagnostic/QA, not science products; cheap to add later since they reuse the same stack-building machinery already in place.
- Full `SourceParm`/`addCont` multi-source, multi-channel-range synthetic injection -- `tests/test_gridder_synthetic.py` ports a minimal single-Gaussian-source version, sufficient as the standing regression harness.
