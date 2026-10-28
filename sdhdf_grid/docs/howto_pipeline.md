# How-to: the SDHDF mapping pipeline with `sdhdf_grid`

A practical guide to going from raw Parkes/UWL SDHDF scan data to FITS image
cubes. Covers the full chain — calibration (INSPECTA), spectral preparation,
and gridding (`sdhdf_grid`) — with working example configurations for
continuum, HI, and OH products.

Everything here has been validated end-to-end on real archival cross-scan
rasters of PKS 0407-658 and PKS 1934-638 (catalog position recovery to
better than 3", physically sensible Galactic HI detections on both
sightlines).

---

## 1. The pieces

| layer | tool | role |
|---|---|---|
| calibration / flagging / spectral prep | INSPECTA C binaries (`sdhdf_autoFlag`, `sdhdf_calibrate`, `sdhdf_extractBand`, `sdhdf_modify`, `sdhdf_fitBaseline`) | everything up to gridding |
| gridding | `sdhdf_grid` (this package) | robust multibeam gridding into FITS cubes — the SDHDF-era successor to livedata's `pksgridzilla`/`MBGridder` |
| orchestration | `run_source.sh`, `run_oh.sh` + per-stage scripts | unattended per-source pipelines (live with the data, see §3) |

Broadband/SED analysis (e.g. gridding every subband and fitting a spectral
index across them) is deliberately **not** part of `sdhdf_grid` — grid each
band you need with the tool below, then do that analysis separately; a
naive flux-vs-frequency measurement from a single background-subtraction
pass is easy to get subtly wrong (e.g. a near-constant unsubtracted
system-power floor flattens an otherwise steep spectrum), and that's exactly
the kind of judgment call better made per-analysis than baked into one
default method here.

Install/paths assumed below:

- INSPECTA binaries: `~/Applications/sdhdf_tools/inspecta/bin/`
  (`SDHDF_RUNTIME` pointing at `inspecta/runtime`)
- `sdhdf_grid`: `~/Applications/sdhdf_tools/sdhdf_grid/`, venv at `.venv/`
  (`source .venv/bin/activate` puts `sdhdf_grid` on PATH)
- Data: `/Volumes/MURRIYANG_2/uwl_beam/<source>/` holding raw files named
  `uwl_YYMMDD_HHMMSS.hdf`, one file per scan row
- Orchestration scripts: `/Volumes/MURRIYANG_2/uwl_beam/scripts/`

Every derived product appends a suffix to the raw name, so one directory
holds the whole provenance chain, e.g.
`uwl_260621_201920.autoflag.calibrate.hi.lsr.remove.hdf`
(= flagged → calibrated → HI window → LSR frame → baseline-removed).

## 2. Pipeline at a glance

```
raw uwl_*.hdf
  │  sdhdf_autoFlag -persistent          (RFI flagging)
  │  sdhdf_calibrate                     (noise-diode + flux calibration)
  ▼
*.autoflag.calibrate.hdf                 4 pols: AA, BB, Re(AB), Im(AB)
  │
  ├── continuum ─────────► sdhdf_grid -B band_SBn        → cube (FREQ axis)
  │
  ├── spectral line:
  │     sdhdf_extractBand -zoom f0 f1    (narrow window around the line)
  │     sdhdf_modify -lsr_regrid         (topocentric → LSR frame)
  │     sdhdf_fitBaseline -excludeFreq   (bandpass removal; two modes:
  │                                       remove | keepcont)
  │     sdhdf_grid -c <line config>      → cube (VRAD axis, km/s)
  │
  └── (broadband SED across subbands: grid each band separately with
       -B band_SBn, analyze outside sdhdf_grid -- see note above)
```

Key facts the design rests on:

- **One band per cube.** `sdhdf_grid` refuses to mix subbands — one FITS
  cube has one spectral axis, and non-contiguous subbands can't share it.
  On multi-band files you must select a band (`-B band_SB3`).
- **One rest frequency per velocity cube.** Lines in the same subband
  (e.g. OH 1665/1667) share extraction/baselining but are gridded once per
  transition.
- **Memory is handled for you.** Gridding runs in channel chunks sized to
  available RAM (mathematically exact — every statistic is per-channel
  independent). Full 32768-channel bands grid safely on an 18 GB machine.
- **Beam parameters are auto-detected** from each file's real frequency
  content (never the band label, which is unreliable): measured UWL values
  where they exist, theoretical diffraction limit elsewhere. Kernel FWHM,
  cutoff radius, and pixel size derive from the beam. Any explicit config
  value overrides.

## 3. Unattended per-source runs

For the standard products, don't run stages by hand:

```bash
cd /Volumes/MURRIYANG_2/uwl_beam/scripts

./run_source.sh 1934-638      # calibrate → full-band SB3 continuum cube
                              # → HI line cubes (remove + keepcont)

./run_oh.sh 1934-638          # (after calibration) all four OH transitions:
                              # 8 cubes, one per transition per mode
```

Both stop at the first failing stage, log to `<source>/run_*.log`, and are
safe to re-run — every stage skips files it has already produced. Cubes land
in `<source>/cubes/`.

`run_source.sh` products: `<src>_SB3.fits` (full-subband continuum),
`<src>_SB0_lsr_remove.fits` (HI line, continuum-subtracted),
`<src>_SB0_lsr_keepcont.fits` (HI window with continuum level preserved).

`run_oh.sh` products: `<src>_OH{1612,1665,1667,1720}_{remove,keepcont}.fits`.

## 4. Stage-by-stage (manual)

All INSPECTA stages below are wrapped by the per-stage scripts
(`calibrate.sh`, `extract_band.sh`, `lsr_regrid.sh`, `fit_baseline.sh`) —
prefer those for batches (they're re-run-safe and derive filenames from the
canonical raw names, avoiding glob traps). The raw commands, for one file:

```bash
export SDHDF_RUNTIME=~/Applications/sdhdf_tools/inspecta/runtime
BIN=~/Applications/sdhdf_tools/inspecta/bin
F=uwl_260621_201920

# 1. flag + calibrate (no time-averaging, no ON/OFF: scan rows need every
#    dump's own position kept for gridding)
$BIN/sdhdf_autoFlag -persistent $F.hdf
$BIN/sdhdf_calibrate $F.autoflag.hdf

# 2. (line work) extract a window; -e names the output suffix
$BIN/sdhdf_extractBand -e hi -zoom 1415 1425 $F.autoflag.calibrate.hdf

# 3. (line work) shift to the LSR frame BEFORE baselining
$BIN/sdhdf_modify -lsr_regrid -e lsr $F.autoflag.calibrate.hi.hdf

# 4. (line work) fit/subtract the bandpass, excluding the line region.
#    -e remove          : subtract the whole fit (line-only product)
#    -e keepcont -preserveContinuum : leave the continuum level in
$BIN/sdhdf_fitBaseline -nfit 4 -excludeFreq 1418 1423 -e remove \
    $F.autoflag.calibrate.hi.lsr.hdf

# 5. grid (all files of the source together, not one!)
sdhdf_grid -c docs/config_hi.yaml -o cube.fits \
    uwl_??????_??????.autoflag.calibrate.hi.lsr.remove.hdf
```

`lsr_regrid.sh` and `fit_baseline.sh` accept env-var overrides so the same
scripts serve any window: `WINDOW_EXT` (which extracted window to process,
default `hi`) and `EXCLUDE_F0`/`EXCLUDE_F1` (baseline exclusion region,
default 1418/1423). `run_oh.sh` is just these calls with OH windows.

## 5. Gridding with `sdhdf_grid`

### The minimal invocation — no config file at all

```bash
sdhdf_grid -B band_SB3 -o cube.fits uwl_*.autoflag.calibrate.hdf
```

Everything is defaulted or auto-detected: WGTMED statistic, TOP-HAT kernel,
per-band beam/kernel/cutoff/pixel, map autosized from the data's sky
coverage. `-B` is required whenever files carry more than one band.

Three files are always written: the cube, `*.spectracounts.fits` (per-pixel
contributing-dump counts) and `*.beamRSS.fits` (beam sensitivity) — the
same companions gridzilla produced. Every output carries a HISTORY block
recording the full parameter set and input file list.

### Config files are partial

Set only what differs from the defaults; everything else keeps its
default/auto value. The full field reference is
[`config_reference.yaml`](config_reference.yaml).

### Example configurations

**Continuum (the defaults, spelled out)** — [`config_example.yaml`](config_example.yaml):

```yaml
output:
  path: cube.fits
  bunit: Jy/beam
selection:
  bands: all         # multi-band files need exactly one, e.g. [band_SB3]
statistic:
  statistic: WGTMED  # WGTMED | MEDIAN | MEAN | SUM | RSS | NSPECTRA | FLAGRATE
spectral:
  axis_type: FREQ
```

**HI line** — [`config_hi.yaml`](config_hi.yaml). Velocity axis (km/s,
radio convention, LSRK). Input must already be LSR-shifted:

```yaml
spectral:
  axis_type: VRAD    # rest_freq_mhz defaults to 1420.40575 (HI)
```

**OH transitions** — [`config_oh1612.yaml`](config_oh1612.yaml),
[`config_oh1665.yaml`](config_oh1665.yaml),
[`config_oh1667.yaml`](config_oh1667.yaml),
[`config_oh1720.yaml`](config_oh1720.yaml). One cube per transition — same
window/baseline products, gridded once per rest frequency:

```yaml
spectral:
  axis_type: VRAD
  rest_freq_mhz: 1665.40184   # (1612.2310 / 1667.35903 / 1720.52990)
```

**High-fidelity continuum (resolution-preserving kernel)** — the Mangum,
Emerson & Greisen (2007) Gaussian-tapered Bessel, as used by
gbtgridder/cygrid. Requires the MEAN statistic (its negative sidelobe
weights only make sense in a linear convolution); add clipping to restore
outlier robustness. On real 1934-638 data this beat the WGTMED default
(16.5σ vs 14.2σ, identical position) at ~3-4x the run time:

```yaml
kernel:
  kernel_type: GAUSSBESSEL
statistic:
  statistic: MEAN
  clip_fraction: 0.2
```

**Explicit geometry** (fixed map instead of autosize):

```yaml
wcs:
  autosize: false
  centre_lng: 294.854250     # deg
  centre_lat: -63.712667
  image_width: 120           # pixels
  image_height: 120
  pixel_width_arcmin: 3.0
```

**Explicit beam override** (e.g. a receiver the built-in tables don't
know, or real measured values ahead of the tables):

```yaml
kernel:
  beam_fwhm_arcmin: 10.5     # kernel/cutoff/pixel derive from this
```

### Useful flags

| flag | what |
|---|---|
| `-B band_SB0` | select the (single) band to grid |
| `-b beam_00` | restrict beams |
| `--chan-chunk-size N` | override the auto-chosen channel chunk size |
| `--force` | skip resource checks, grid in one chunk |

## 6. Reading the outputs

- Headers are written for **both** legacy and modern readers: kvis/Karma
  reads `VELO-LSR` + `RESTFREQ` (+ `VELREF`); astropy/DS9/CASA read
  `VRAD`-equivalent metadata via `SPECSYS`/`RESTFRQ`. Velocity axes run in
  increasing velocity (channel 0 = most negative v).
- `BMAJ`/`BMIN` = effective resolution `hypot(beam, kernel)` in degrees.
- Blank (never-hit) pixels are NaN.
- `HISTORY` cards record when/how the cube was made and every input file.

Quick position sanity check on a continuum cube (the method used for all
validations here): collapse over channels (`nanmedian`), subtract a
median-filtered (size ~15 px) background to remove the scan-turnaround
pedestal, exclude a ~8 px edge margin, and find the peak of the residual.

## 7. Troubleshooting

| symptom | meaning / fix |
|---|---|
| `band selection resolves to [...] not exactly one` | multi-band input: add `-B band_SBn` |
| `No built-in beam FWHM for ...` | frequency outside the known receiver tables: set `kernel: beam_fwhm_arcmin` explicitly |
| `Output cube (... GB) exceeds available disk space` | real cube size vs free disk at the output dir; `--force` to override |
| `Gridding channels a:b ... (chunk i/n)` | not an error — memory-safe channel chunking, result is identical to a single-chunk run |
| `kernel_type GAUSSBESSEL requires statistic MEAN` | by design — see §5 |
| velocity axis missing in kvis | grid with a VRAD config (`config_hi.yaml` etc.); FREQ-axis cubes show frequency |
| cube flux looks ~2x low vs expectation | cube predates the 2026-08-06 polarization fix (cross-products were being averaged in) — regrid with the current code |

## 8. Further reading

- [`comparison_with_mbgridder.md`](comparison_with_mbgridder.md) — mapping
  back to the original Glish `pksgridzilla` parameters, and what was
  deliberately simplified.
- [`code_review.md`](code_review.md) — critical review against the
  original: verified findings, faithful-port confirmations, known gaps.
- [`config_reference.yaml`](config_reference.yaml) — every config field.
