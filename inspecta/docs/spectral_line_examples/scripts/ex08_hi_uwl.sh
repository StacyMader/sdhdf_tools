#!/bin/bash
# Example 8 (SDHDF): Galactic HI in emission, in K, from a single total-power spectrum
#
# Position switching removes the extended Galactic HI (it is in the reference position
# too), so HI is measured here from one calibrated spectrum of the reference position
# g302.13-8.33 (uwl_221018_000641, from Example 3): the noise source gives antenna
# temperature directly (sdhdf_calibrate -tcal), and a low-order polynomial over +/-2 MHz
# removes the system temperature and bandpass, with the HI excluded from the fit.
set -e
source "$(dirname "$0")/env.sh"
mkdir -p $WORK/ex08 && cd $WORK/ex08
f=uwl_221018_000641

ln -sf $WORK/ex03/$f.T.hdf .
sdhdf_autoFlag -persistent -e autoflag $f.T.hdf > /dev/null
sdhdf_calibrate -tcal -e tcal $f.T.autoflag.hdf > /dev/null                 # K (antenna temperature)
sdhdf_extractBand -zoom 1418.5 1422.5 -e hi $f.T.autoflag.tcal.hdf > /dev/null
sdhdf_fitBaseline -method polynomial -nfit 4 -excludeFreq 1420.1 1420.75 -e bl $f.T.autoflag.tcal.hi.hdf > /dev/null
sdhdf_modify -lsr_regrid_sinc -e lsr $f.T.autoflag.tcal.hi.bl.hdf > /dev/null

# Two Gaussian components in LSR velocity
sdhdf_lineFit -rest 1420.40575 -vr -60 60 -ngauss 2 -model hi.model $f.T.autoflag.tcal.hi.bl.lsr.hdf \
  | grep -v -E "^(No |Reading|Number of|WARNING)"
