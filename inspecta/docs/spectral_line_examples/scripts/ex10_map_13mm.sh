#!/bin/bash
# Example 10 (SDHDF): an on-the-fly 13mm map of the Orion KL water masers (P737, 2025-11-15, Apollo)
# 41 rows along RA, 10' x 10', rows 0.25' apart, 1 s dumps; band 21787-22811 MHz in 8 sub-bands.
source "$(dirname "$0")/env.sh"
GRID=${GRID:-$HOME/Applications/sdhdf_tools/sdhdf_grid/.venv/bin/sdhdf_grid}
mkdir -p $WORK/ex10 && cd $WORK/ex10

# Per row: cut +-200 km/s about H2O 22235.08 MHz, flag persistent RFI, calibrate to Jy with the
# same-day 13mm table and the atmospheric opacity from the weather recorded in the file, LSRK
# sinc regrid, and subtract the median of the first and last 15 dumps (off source) scaled to each
# dump: the 13mm bandpass ripple (several periods, 3-8 MHz) is stable along a row
for f in $ORIONKL/13mm_*.hdf; do
  b=$(basename $f .hdf)
  [ -f $b.bl.hdf ] && continue
  ln -sf $f $b.hdf
  sdhdf_extractBand -zoom 22220 22250 -e h2o $b.hdf > /dev/null 2>&1
  sdhdf_autoFlag -persistent -e af $b.h2o.hdf > /dev/null 2>&1
  sdhdf_calibrate -opacity -e cal $b.h2o.af.hdf 2>&1 | grep "^Opacity" >> opacity.log
  sdhdf_modify -lsr_regrid_sinc -e lsr $b.h2o.af.cal.hdf > /dev/null 2>&1
  sdhdf_fitBaseline -method template -edgeavg 15 -templateScale -excludeFreq 22232 22236.5 \
    -e bl $b.h2o.af.cal.lsr.hdf > /dev/null 2>&1
  mv $b.h2o.af.cal.lsr.bl.hdf $b.bl.hdf
  rm -f $b.h2o.hdf $b.h2o.af.hdf $b.h2o.af.cal.hdf $b.h2o.af.cal.lsr.hdf $b.hdf
done
ls *.bl.hdf | wc -l
sed -n '1p;20p;$p' opacity.log

# Rows with a broadband power jump (none expected), then an equatorial cube in radio velocity
rm -f *.bl.cj.hdf
sdhdf_autoFlag -calJump 3 -e cj *.bl.hdf | grep WARNING
cat > grid.yaml <<EOT
statistic:
  statistic: MEAN
spectral:
  axis_type: VRAD
  rest_freq_mhz: 22235.08
EOT
$GRID -c grid.yaml -B band_zoom000 --force -o orionkl_h2o.fits *.bl.cj.hdf 2>&1 | grep "Wrote orionkl_h2o.fits"

# The brightest maser feature: peak, velocity, and position from a 2-D Gaussian fit
$PY $EX/maser_peak.py orionkl_h2o.fits
