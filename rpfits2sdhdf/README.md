# rpfits2sdhdf

RPFITS -> SDHDF converter for P902 (Parkes OH/CH survey). Converts one
RPFITS file to one SDHDF file: applies the DFB Tsys/Av renormalization
fix, carries per-dump OBSTYPE and Tsys through as
`legacy_obstype`/`legacy_tsys` parallel datasets (SDHDF has no native
per-dump fields for either), and looks up the receiver in use from a CSV
log (see "Receiver lookup" below).

REFERENCED bandpass calibration (`(ON-OFF)/OFF * Tsys`, ported from
livedata's `pksbandpass.cc::refSpectrum()`, runs against a converted
file's `legacy_obstype` sequence) is `sdhdf_referenced` - it now lives in
INSPECTA proper (`~/Applications/sdhdf_tools/inspecta/src`), not here.
It has no RPFITS dependency, so it belongs with the rest of the
`sdhdf_*` tools; build it via INSPECTA's own `make` (`sdhdf_referenced`
is in `bin_PROGRAMS` in `inspecta/src/Makefile.am`).

RPFITS is vendored (`3rdParty/rpfits/` - header + prebuilt static lib);
it's not something this project modifies and isn't a Homebrew package.
INSPECTA is **not** vendored - this tree lives as a sibling of
`../inspecta` in the same `sdhdf_tools` checkout, and the Makefile builds
directly against `../inspecta/src`'s `sdhdfProc_maths.c`/
`sdhdfProc_fileManipulation.c`/`sdhdfProc_metadata.c`, so it always
tracks whatever's currently in that shared source - no separate copy to
fall out of sync. cfitsio/hdf5/gfortran are expected to already be on
the system (see Prerequisites).

## Prerequisites

- macOS, Apple Silicon (arm64). The vendored `librpfits.a` is an arm64
  build; there is no other-architecture support here.
- `../inspecta` present (sibling checkout) with its `src/` containing
  `sdhdfProc_maths.c`, `sdhdfProc_fileManipulation.c`,
  `sdhdfProc_metadata.c`, `inspecta.h`, `sdhdf_v1.9.h`.
- Homebrew `cfitsio` and `hdf5` (`brew install cfitsio hdf5`). Default
  paths assumed are `/opt/homebrew/opt/cfitsio` and `/opt/homebrew`;
  override with `make CFITSIO_PREFIX=... HDF5_PREFIX=...` if yours differ.
- `gcc`/`gfortran` (Xcode command line tools + `brew install gcc` for
  gfortran, if not already present). The final link step uses `gfortran`
  as the driver so `librpfits.a`'s Fortran object code pulls in
  `libgfortran` correctly.

## Build

```
make
```

Produces `bin/rpfits2sdhdf`. `make clean` removes this tree's own build
objects/binary only - it deliberately never touches `../inspecta`
(that's shared, external state; if its `.o`s need rebuilding, that's
`inspecta`'s own `make`, not this one's).

## Usage

```
bin/rpfits2sdhdf <infile.rpf> <outfile.hdf | outdir/>
```

If the 2nd argument is a directory, the output filename is
auto-generated as `<rcvr>_<yymmdd>_<hhmmss>.hdf` inside it (matching the
real ATNF product naming convention, e.g. `uwl_200508_034355.hdf`).
Otherwise it's used as a literal output file path.

Typical pipeline:

```
RECEIVER_CONFIG_CSV=data/pks_receiver_config_usage.csv \
  bin/rpfits2sdhdf raw/some_scan.rpf converted/
~/Applications/sdhdf_tools/inspecta/src/sdhdf_referenced \
  converted/<rcvr>_<...>.hdf calibrated/
```

### Receiver lookup

RPFITS carries no receiver-identity field at all (checked exhaustively -
no header card, no common block). `rpfits2sdhdf` instead looks up the
receiver from a CSV log of receiver/backend-config change events pointed
to by `$RECEIVER_CONFIG_CSV` - "most recent entry at or before the
observation time" is taken as the receiver in use. The same CSV and env
var also drive the DFB backend-config lookup used for renormalization
detection (see `isDfbInstrument()`/`cutoffMonth()` in
`rpfits2sdhdf.c`) - one file serves both purposes. If the variable is
unset, or the CSV has no matching entry, `rcvr` is left as `"unknown"`
rather than failing the conversion - receiver identity is enrichment,
not something a conversion should hard-block on.

`data/pks_receiver_config_usage.csv` is a real Parkes antenna-control-log
export, bundled here as the working copy for this project - fixed
5-field `date,start_time,end_time,receiver,config` rows, one per change
event. Supersedes the older `pks_receiver_usage.csv` (point-events only,
no config column, inconsistent field count across its history) - that
file has been removed; this one's `receiver` column is a strict superset
of what it ever had.

Receiver names are normalized for filesystem use: lowercased,
non-alphanumeric characters (including hyphens, e.g. `H-OH` -> `hoh`)
dropped.

`sdhdf_referenced` does not re-derive the receiver - it copies `rcvr`
straight through from the input SDHDF file's primary header, to avoid
disagreeing with the source file near a receiver-change boundary. It
still uses this tree's `receiver_lookup.c`'s `resolveOutputPath()` for
the `<rcvr>_<...>.hdf` output naming convention (compiled into INSPECTA
now, not called from here).

## What's vendored, and why

| Path | From | Why |
|---|---|---|
| `3rdParty/rpfits/RPFITS.h`, `lib/darwin_arm64/librpfits.a` | ATNF RPFITS (`~/Applications/rpfits`) | RPFITS reader - not a standard Homebrew package, and not something this project modifies. |

Redistributed under its own license (CSIRO Open Source Software License
/ GPLv3-based, see `3rdParty/rpfits/COPYING`) - license header in the
vendored `RPFITS.h` is kept intact.

INSPECTA is *not* vendored (see top of this file) - `../inspecta` is
built from directly, not copied.
