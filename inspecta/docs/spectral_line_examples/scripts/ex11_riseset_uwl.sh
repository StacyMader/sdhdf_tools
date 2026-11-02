#!/bin/bash
# Example 11 (SDHDF): PKS 1934-638 from rise to set with the UWL (2021-06-16, 12:09-21:57 UT)
# Cycle R1, ON, R2, ON, ... every 5.5 min: 270 s scans of nine 30 s dumps on the source and on two
# reference positions chosen from an ASKAP map (R1 62', R2 46' from the source).
source "$(dirname "$0")/env.sh"
OUT=${OUT:-ex11}                               # output directory under $WORK
CALOPTS=${CALOPTS:-}                           # extra sdhdf_calibrate options (e.g. -perPolFlux)
mkdir -p $WORK/$OUT && cd $WORK/$OUT
BANDS=${BANDS:-"SB5 SB8 SB11 SB14 SB17 SB20 SB24"}      # 1344-1472, 1728-1856, ..., 3776-3904 MHz

# Per file and band: extract, flag persistent RFI and average over the scan (raw counts, shared by
# every calibration variant)
RAWDIR=${RAWDIR:-$WORK/ex11_raw}
mkdir -p $RAWDIR
for f in $RISESET/uwl_*.hdf; do
  b=$(basename $f .hdf)
  for sb in $BANDS; do
    [ -f $RAWDIR/$b.$sb.hdf ] && continue
    ln -sf $f $RAWDIR/$b.hdf
    sdhdf_extractBand -b band_$sb -e $sb $RAWDIR/$b.hdf > /dev/null 2>&1
    sdhdf_autoFlag -persistent -e af $RAWDIR/$b.$sb.hdf > /dev/null 2>&1
    sdhdf_modify -Tav -e t $RAWDIR/$b.$sb.af.hdf > /dev/null 2>&1      # scan mean (dump counts differ)
    mv $RAWDIR/$b.$sb.af.t.hdf $RAWDIR/$b.$sb.hdf.tmp
    rm -f $RAWDIR/$b.$sb.hdf $RAWDIR/$b.$sb.af.hdf $RAWDIR/$b.hdf
    mv $RAWDIR/$b.$sb.hdf.tmp $RAWDIR/$b.$sb.hdf
  done
done

# Calibrate to Jy and average to 1 MHz channels. The data predate MJD 59416, when the UWL began
# normalising by the number of hits: -norm scales the noise-source calibration to the astronomy data,
# (262144/128)(1/32)(10/29.95) = 21.369; -tdumpAstro 29.95 gives the original dump time, as the files
# are now scan means
cal() { sdhdf_calibrate -norm -tdumpAstro 29.95 $CALOPTS -e cal $1 > /dev/null 2>&1 &&
        sdhdf_modify -fav 2048 -e f ${1%.hdf}.cal.hdf > /dev/null 2>&1 &&
        mv ${1%.hdf}.cal.f.hdf $2 && rm -f ${1%.hdf}.cal.hdf; }

# Each ON scan minus the reference scan before it and the one after it (R1 and R2 alternate), formed on
# the raw counts and then calibrated with the ON scan's noise source: the parallactic-angle rotation is
# applied once, to the difference (calibrating ON and OFF separately would rotate the reference's large
# system-noise term by its own angle). The reference scans are also calibrated alone (sky level)
(cd $RISESET && sdhdf_describe -q uwl_*.hdf) | awk '/^uwl_/{print $1, $7}' | sed 's/\.hdf//' > scans.txt
awk '{print NR, $0}' scans.txt | while read n b src; do
  for sb in $BANDS; do
    if [ "$src" != "1934-638" ]; then
      [ -f $b.$sb.jy.hdf ] || { cp $RAWDIR/$b.$sb.hdf r.hdf && cal r.hdf $b.$sb.jy.hdf; rm -f r.hdf; }
      continue
    fi
    for k in $((n-1)) $((n+1)); do
      read rb rsrc < <(sed -n "${k}p" scans.txt)
      [ -n "$rb" ] || continue
      o=$b.$sb.${rsrc##*_}.hdf
      [ -f $o ] && continue
      sdhdf_onoff -on $RAWDIR/$b.$sb.hdf -off $RAWDIR/$rb.$sb.hdf -subtract -o d.hdf > /dev/null 2>&1 &&
        cal d.hdf $o
      rm -f d.hdf
    done
  done
done
ls *.R1.hdf | wc -l; ls *.R2.hdf | wc -l

# Flux / model against elevation, R1 vs R2, the sky dip, and the polarisation against parallactic angle
$PY $EX/riseset_summary.py scans.txt $BANDS
