#!/bin/bash
# Example 11 (SDHDF): PKS 1934-638 from rise to set with the UWL (2021-06-16, 12:09-21:57 UT)
# Cycle R1, ON, R2, ON, ... every 5.5 min: 270 s scans of nine 30 s dumps on the source and on two
# reference positions chosen from an ASKAP map (R1 62', R2 46' from the source).
source "$(dirname "$0")/env.sh"
mkdir -p $WORK/ex11 && cd $WORK/ex11
BANDS="SB5 SB8 SB11 SB14 SB17 SB20 SB24"      # 1344-1472, 1728-1856, ..., 3776-3904 MHz

# Per file and band: extract, flag persistent RFI, calibrate to Jy, average to 1 MHz channels and
# over the scan.
# The data predate MJD 59416, when the UWL began normalising by the number of hits: -norm scales the
# noise-source calibration to the astronomy data ((262144/128)(1/32)(10/29.95) = 21.369)
for f in $RISESET/uwl_*.hdf; do
  b=$(basename $f .hdf)
  ln -sf $f $b.hdf
  for sb in $BANDS; do
    [ -f $b.$sb.jy.hdf ] && continue
    sdhdf_extractBand -b band_$sb -e $sb $b.hdf > /dev/null 2>&1
    sdhdf_autoFlag -persistent -e af $b.$sb.hdf > /dev/null 2>&1
    sdhdf_calibrate -norm -e cal $b.$sb.af.hdf > /dev/null 2>&1
    sdhdf_modify -fav 2048 -e f $b.$sb.af.cal.hdf > /dev/null 2>&1
    sdhdf_modify -Tav -e t $b.$sb.af.cal.f.hdf > /dev/null 2>&1       # scan mean (dump counts differ)
    mv $b.$sb.af.cal.f.t.hdf $b.$sb.jy.hdf
    rm -f $b.$sb.hdf $b.$sb.af.hdf $b.$sb.af.cal.hdf $b.$sb.af.cal.f.hdf
  done
  rm -f $b.hdf
done

# Each ON scan minus the reference scan before it and the one after it (R1 and R2 alternate)
(cd $RISESET && sdhdf_describe uwl_*.hdf 2>/dev/null) | awk '/^uwl_/{print $1, $7}' | sed 's/\.hdf//' > scans.txt
awk '{print NR, $0}' scans.txt | while read n b src; do
  [ "$src" = "1934-638" ] || continue
  for k in $((n-1)) $((n+1)); do
    read rb rsrc < <(sed -n "${k}p" scans.txt)
    [ -n "$rb" ] || continue
    for sb in $BANDS; do
      [ -f $b.$sb.jy.hdf ] && [ -f $rb.$sb.jy.hdf ] || continue
      sdhdf_onoff -on $b.$sb.jy.hdf -off $rb.$sb.jy.hdf -subtract -o $b.$sb.${rsrc##*_}.hdf > /dev/null 2>&1
    done
  done
done
ls *.R1.hdf | wc -l; ls *.R2.hdf | wc -l

# Flux / model against elevation, R1 vs R2, the sky dip, and the polarisation against parallactic angle
$PY $EX/riseset_summary.py scans.txt $BANDS
