#!/bin/bash
# Example 7 (RPFITS): on-the-fly map of the H2O maser in MMS13, as an image cube
#
# P706, 2010-04-03: three OTF rasters (two in Dec, one in RA) at 13mm. Every dump keeps
# its own position: sdhdf_referenced calibrates each dump against the raster's reference
# dumps, and sdhdf_grid grids them into FITS cubes in equatorial and Galactic coordinates.
set -e
source "$(dirname "$0")/env.sh"
mkdir -p $WORK/ex07 && cd $WORK/ex07
GRID=${GRID:-$HOME/Applications/sdhdf_tools/sdhdf_grid/.venv/bin/sdhdf_grid}
# sdhdf_referenced blanks any channel above 50 K by default (a guard against bad dumps);
# the maser is brighter than that, so turn the guard off
export SDHDF_REFERENCED_SANITY_MAX=0

for f in $RPF13/mms13_otf/*_MMS13_*.rpf; do
  b=$(basename $f .rpf)
  rpfits2sdhdf $f $b.hdf > /dev/null
  sdhdf_referenced $b.hdf $b.ref.hdf > /dev/null
  sdhdf_modify -lsr_regrid_sinc -e lsr $b.ref.hdf > /dev/null
  # band_SB1 is the H2O IF; zoom to +/-50 km/s around 22235.080 MHz
  sdhdf_extractBand -b band_SB1 -e sb1 $b.ref.lsr.hdf > /dev/null
  sdhdf_extractBand -zoom 22231.37 22238.79 -e h2o $b.ref.lsr.sb1.hdf > /dev/null
done

cat > galactic.yaml <<'EOF'
wcs:
  coord_sys: GALACTIC
spectral:
  rest_freq_mhz: 22235.080
EOF
cat > equatorial.yaml <<'EOF'
spectral:
  rest_freq_mhz: 22235.080
EOF
$GRID -c equatorial.yaml -B band_zoom000 --force -o mms13_h2o_eq.fits  *.sb1.h2o.hdf 2>&1 | grep -E "BUNIT|WARNING|Wrote"
$GRID -c galactic.yaml   -B band_zoom000 --force -o mms13_h2o_gal.fits *.sb1.h2o.hdf 2>&1 | grep -E "BUNIT|WARNING|Wrote"
$PY $EX/peak_position.py mms13_h2o_eq.fits mms13_h2o_gal.fits
