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

# Flux-density scale at this tuning (22162-22418 MHz): Jupiter cross scans of the same setup, as
# in Example 4. -csv gives Jy per K (masers are given in Jy); -csvTmb gives 1/eta_MB for a
# main-beam temperature scale (extended emission). With only
# ~18 points across Jupiter the per-epoch beam widths are noisy, so one main beam is used for all
# epochs (-beamLD 1.41: FWHM = 1.41 lambda/D, the median of the fitted widths)
mkdir -p jupiter && for f in $RPF13/n*/*_C_Jupiter*.rpf; do rpfits2sdhdf $f jupiter/ > /dev/null; done
sdhdf_beamFit -beamLD 1.41 -csv jupiter_C_jy.csv -csvTmb jupiter_C_tmb.csv jupiter/13mm_*.hdf > /dev/null

for f in $RPF13/mms13_otf/*_MMS13_*.rpf; do
  b=$(basename $f .rpf)
  rpfits2sdhdf $f $b.hdf > /dev/null
  sdhdf_referenced $b.hdf $b.ref.hdf > /dev/null
  # T_A -> Jy with the nearest Jupiter epoch (-unit K with jupiter_C_tmb.csv gives T_MB)
  sdhdf_fluxScale jupiter_C_jy.csv $b.ref.hdf $b.jy.hdf | grep -o "band_SB0.*"
  sdhdf_modify -lsr_regrid_sinc -e lsr $b.jy.hdf > /dev/null
  # band_SB0 holds H2O (band_SB1, the narrow H2O IF, has no Jupiter scan at its tuning, so no
  # flux scale); zoom to +/-50 km/s around 22235.080 MHz
  sdhdf_extractBand -b band_SB0 -e sb0 $b.jy.lsr.hdf > /dev/null
  sdhdf_extractBand -zoom 22231.37 22238.79 -e h2o $b.jy.lsr.sb0.hdf > /dev/null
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
$GRID -c equatorial.yaml -B band_zoom000 --force -o mms13_h2o_eq.fits  *.sb0.h2o.hdf 2>&1 | grep -E "BUNIT|WARNING|Wrote"
$GRID -c galactic.yaml   -B band_zoom000 --force -o mms13_h2o_gal.fits *.sb0.h2o.hdf 2>&1 | grep -E "BUNIT|WARNING|Wrote"
$PY $EX/peak_position.py mms13_h2o_eq.fits mms13_h2o_gal.fits
