#!/bin/bash
# Example 9 (SDHDF): an on-the-fly UWL map of PKS 1934-638 (P960, 2026-06-23, Apollo)
# 212 rows (106 along RA, 106 along Dec; a basket-weave covered twice), 3.1 x 3.0 deg,
# rows 3.4' apart, 0.25 s dumps. Two sub-bands: 1344-1472 and 2240-2368 MHz.
source "$(dirname "$0")/env.sh"
GRID=${GRID:-$HOME/Applications/sdhdf_tools/sdhdf_grid/.venv/bin/sdhdf_grid}
mkdir -p $WORK/ex09 && cd $WORK/ex09

# Per row and band: cut the sub-band out of the 1.7 GB file, flag persistent RFI, calibrate
# to Jy (published table for the date), average to 1 MHz channels, and subtract the
# median of the first and last 40 dumps (10 s, >1 deg from the source) from every dump
for f in $MAP1934/uwl_*.hdf; do
  b=$(basename $f .hdf)
  for sb in SB0 SB7; do
    [ -f $b.$sb.bl.hdf ] && continue
    ln -sf $f $b.hdf
    sdhdf_extractBand -b band_$sb -e $sb $b.hdf > /dev/null 2>&1
    sdhdf_autoFlag -persistent -e af $b.$sb.hdf > /dev/null 2>&1
    sdhdf_calibrate -e cal $b.$sb.af.hdf > /dev/null 2>&1
    sdhdf_modify -fav 256 -e f $b.$sb.af.cal.hdf > /dev/null 2>&1
    sdhdf_fitBaseline -method template -edgeavg 40 -e bl $b.$sb.af.cal.f.hdf > /dev/null 2>&1
    mv $b.$sb.af.cal.f.bl.hdf $b.$sb.bl.hdf
    rm -f $b.$sb.hdf $b.$sb.af.hdf $b.$sb.af.cal.hdf $b.$sb.af.cal.f.hdf $b.hdf
  done
done
ls *.SB0.bl.hdf | wc -l

# Two rows (13:56:29, 13:58:55) have a broadband power jump of 20-75x in every sub-band while the
# noise-source step stays normal; calibrated, they reach thousands of Jy. Dump flagging by total
# power (sdhdf_autoFlag -autoFlagDump) would also remove the source, so whole rows are rejected
# when their noise-source OFF level exceeds 3x the session median
$PY $EX/row_check.py SB0 3 $MAP1934/uwl_*.hdf | xargs -n1 basename | sed 's/.hdf$//' > bad_rows.txt
cat bad_rows.txt

# Grid in offsets from the J2000 source position, in the Az/El frame (each dump rotated by
# its parallactic angle): the beam stays fixed while the sky rotates. MEAN of the dumps
# within the kernel; beam and cell size from the band's beam table
for sb in SB0 SB7; do
  cat > grid_$sb.yaml <<EOF
wcs:
  coord_sys: AZ-EL
  offset_centre: ["19:39:25.026", "-63:42:45.63"]
statistic:
  statistic: MEAN
spectral:
  axis_type: FREQ
EOF
  $GRID -c grid_$sb.yaml -B band_$sb --force -o map1934_$sb.fits \
    $(ls *.$sb.bl.hdf | grep -v -f bad_rows.txt) 2>&1 | grep -E "Wrote map1934_$sb.fits"
done

# Peak and 2-D Gaussian fit of the band-averaged image
$PY $EX/map_beam.py map1934_SB0.fits map1934_SB7.fits
