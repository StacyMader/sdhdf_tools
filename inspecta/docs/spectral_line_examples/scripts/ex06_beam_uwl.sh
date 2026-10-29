#!/bin/bash
# Example 6 (SDHDF): EW and NS cross scans of PKS 1934-638 with the UWL
#
# P798, 2022-10-18: one NS scan (uwl_221018_032717_[0-4]) and one EW scan
# (uwl_221018_033001_[0-4]); Medusa writes one file per sub-band for these fast scans.
# sdhdf_beamFit averages the central 90% of each band, converts to K with the noise
# source, fits a Gaussian to each scan, and pairs EW with NS per band for the beam
# widths, pointing offsets, gain, efficiencies and SEFD (flux from the 1934-638 model).
set -e
source "$(dirname "$0")/env.sh"
mkdir -p $WORK/ex06 && cd $WORK/ex06

sdhdf_beamFit -csv 1934_jy.csv $UWL/uwl_221018_033001_?.hdf $UWL/uwl_221018_032717_?.hdf > beamfit.txt
sed -n '/^# Summary/,$p' beamfit.txt
