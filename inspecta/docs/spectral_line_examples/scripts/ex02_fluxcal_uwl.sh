#!/bin/bash
# Example 2 (SDHDF): flux-density scale from ON/OFF pointings on PKS 1934-638
#
# P798, 2022-10-18: 1934-638 ON (uwl_221018_033825) and OFF (uwl_221018_033244).
# Writes a .fluxcal file (noise source S_cal per channel, mJy) that sdhdf_calibrate
# can use instead of the published Parkes tables, and compares it with the nearest
# published table.
set -e
source "$(dirname "$0")/env.sh"
mkdir -p $WORK/ex02 && cd $WORK/ex02

sdhdf_primaryFluxCal -on $UWL/uwl_221018_033825.hdf -off $UWL/uwl_221018_033244.hdf \
                     -o uwl_221018_033825.fluxcal | grep -E "^Wrote|WARNING"

# The published table nearest in time (downloaded with sdhdf_fetchFluxcal), for comparison
$PY $EX/compare_fluxcal.py uwl_221018_033825.fluxcal 59870.14 > compare.txt
cat compare.txt
