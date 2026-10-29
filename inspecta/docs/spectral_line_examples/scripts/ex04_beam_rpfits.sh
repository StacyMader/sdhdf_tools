#!/bin/bash
# Example 4 (RPFITS): cross scans of Jupiter at 13mm -> beam width, efficiencies, Jy/K
#
# P706 (2010 March-April), 13mm receiver with DFB3: 8 EW/NS cross-scan sets on Jupiter.
# Each RPFITS file is converted to SDHDF, then sdhdf_beamFit splits it into its scans,
# fits a Gaussian to each, corrects the planet for its disk size (Baars et al.) and writes
# per-epoch Jy/K (-csv) and 1/eta_MB (-csvTmb) tables for sdhdf_fluxScale.
set -e
source "$(dirname "$0")/env.sh"
mkdir -p $WORK/ex04 && cd $WORK/ex04

for f in $RPF13/n*/*_N_Jupiter*.rpf; do
  rpfits2sdhdf "$f" . > /dev/null
done
ls 13mm_*.hdf

sdhdf_beamFit -csv jupiter_jy.csv -csvTmb jupiter_tmb.csv 13mm_*.hdf > beamfit.txt
grep -E "^#|SB0" beamfit.txt | head -40
cat jupiter_jy.csv
