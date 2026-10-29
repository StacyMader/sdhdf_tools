#!/bin/bash
# Example 3 (SDHDF): position-switched OH and CH spectra of a translucent cloud, in Jy
#
# P798, 2022-10-18: g300.85-8.89 (10 ON scans of 3 min) against reference positions
# g302.13-8.33_R, observed in between. The noise source is switching throughout, so
# every file is flux calibrated with the 1934-638 solution from Example 2.
set -e
source "$(dirname "$0")/env.sh"
mkdir -p $WORK/ex03 && cd $WORK/ex03

# ON  OFF pairs (the OFF nearest in time)
cat > pairs.txt <<'EOF'
uwl_221018_001021 uwl_221018_000641
uwl_221018_001350 uwl_221018_000641
uwl_221018_001719 uwl_221018_000641
uwl_221018_002047 uwl_221018_002757
uwl_221018_002417 uwl_221018_002757
uwl_221018_003137 uwl_221018_002757
uwl_221018_003507 uwl_221018_002757
uwl_221018_003836 uwl_221018_004909
uwl_221018_004200 uwl_221018_004909
uwl_221018_004528 uwl_221018_004909
EOF
FLUXCAL=$WORK/ex02/uwl_221018_033825.fluxcal

# 1. Average each file in time, flag known persistent RFI, calibrate to Jy.
#    (Output files are written next to their input: link the raw files here first.)
for f in $(awk '{print $1; print $2}' pairs.txt | sort -u); do
  [ -f $f.T.autoflag.cal.hdf ] && continue
  ln -sf $UWL/$f.hdf .
  sdhdf_modify -T -e T $f.hdf > /dev/null
  sdhdf_autoFlag -persistent -e autoflag $f.T.hdf > /dev/null
  sdhdf_calibrate -fluxcal $FLUXCAL -e cal $f.T.autoflag.hdf | awk '/Flux calibration file/ && !n++'
  rm -f $f.T.autoflag.hdf
done

# 2. ON - OFF for each pair (Jy), then Doppler-correct onto a fixed LSR grid
for p in $(awk '{print $1":"$2}' pairs.txt); do
  on=${p%:*}; off=${p#*:}
  sdhdf_onoff -on $on.T.autoflag.cal.hdf -off $off.T.autoflag.cal.hdf -subtract -o $on.diff.hdf > /dev/null
  sdhdf_modify -lsr_regrid_sinc -e lsr $on.diff.hdf > /dev/null
done

# 3. Weighted mean of the 10 epochs (1/rms^2 from line-free channels near each line)
sdhdf_sum -divN -weight rms -rmsRange 1666.0 1666.8 -rmsRange 1667.6 1668.4 \
          -rmsRange 3334.0 3334.8 -rmsRange 3335.8 3336.6 -o g300.85.sum.hdf *.diff.lsr.hdf > /dev/null

# 4. Zoom bands around OH 1667 and CH 3335, polynomial baseline with the line excluded
sdhdf_extractBand -zoom 1666.5 1668.2 -e oh g300.85.sum.hdf > /dev/null
sdhdf_extractBand -zoom 3334.4 3336.4 -e ch g300.85.sum.hdf > /dev/null
sdhdf_fitBaseline -method polynomial -nfit 3 -excludeFreq 1667.30 1667.40 -e bl g300.85.sum.oh.hdf > /dev/null
sdhdf_fitBaseline -method polynomial -nfit 3 -excludeFreq 3335.40 3335.55 -e bl g300.85.sum.ch.hdf > /dev/null

# 5. Gaussian fits in LSR velocity
sdhdf_listLines 1667 1668 | grep OH
sdhdf_lineFit -rest 1667.3590 -vr -10 15 -model oh.model -o oh.fit g300.85.sum.oh.bl.hdf | grep -v -E "^(No |Reading|Number of)"
sdhdf_lineFit -rest 3335.4810 -vr -10 15 -model ch.model -o ch.fit g300.85.sum.ch.bl.hdf | grep -v -E "^(No |Reading|Number of)"
