#!/bin/bash
# Example 5 (RPFITS): NH3 (1,1) and (2,2) towards the dense core MMS10 in R CrA, in Jy
#
# P706, 13mm/DFB3: three _N_ (NH3 setup) files; each holds its own signal and reference
# dumps (OBSTYPE), so sdhdf_referenced forms (S-R)/R x Tsys per pair. The spectra are put
# on the Jy scale with the Jupiter table from Example 4, Doppler corrected, averaged and
# fitted with the hyperfine pattern of each line, jointly for Trot and Tkin.
set -e
source "$(dirname "$0")/env.sh"
mkdir -p $WORK/ex05 && cd $WORK/ex05
JY=$WORK/ex04/jupiter_jy.csv      # Jy per K of antenna temperature
TMB=$WORK/ex04/jupiter_tmb.csv    # 1/eta_MB: main-beam brightness temperature
fit() { sdhdf_lineFit "$@" | grep -v -E "^(No |Reading|Number of)"; }

for f in $RPF13/n*/*_N_MMS10.rpf; do
  rpfits2sdhdf "$f" . > /dev/null
done
for f in 13mm_*.hdf; do
  case $f in *.*.hdf) continue;; esac
  b=${f%.hdf}
  sdhdf_referenced $f $b.ref.hdf > /dev/null                            # antenna temperature (K)
  sdhdf_fluxScale $JY $b.ref.hdf $b.jy.hdf | grep -E "matched|WARNING"   # nearest Jupiter epoch, per band
  sdhdf_fluxScale -unit K $TMB $b.ref.hdf $b.tmb.hdf > /dev/null
  for s in jy tmb; do
    sdhdf_modify -Tav -e Tav $b.$s.hdf > /dev/null                       # average the dumps
    sdhdf_modify -lsr_regrid_sinc -e lsr $b.$s.Tav.hdf > /dev/null
  done
done

# Weighted mean, zoom on the NH3 (1,1) and (2,2) lines and a baseline with both excluded
for s in jy tmb; do
  sdhdf_sum -divN -weight rms -rmsRange 23650 23688 -rmsRange 23730 23760 -o mms10.$s.hdf *.$s.Tav.lsr.hdf > /dev/null
  sdhdf_extractBand -zoom 23655 23760 -e z mms10.$s.hdf > /dev/null
  sdhdf_fitBaseline -method polynomial -nfit 3 -excludeFreq 23690 23699 -excludeFreq 23719 23727 -e bl mms10.$s.z.hdf > /dev/null
done

# A Gaussian on the main group, the (1,1) hyperfine pattern, and (1,1)+(2,2) jointly (Jy).
# Tex is only meaningful on the main-beam temperature scale: repeat the joint fit there
fit -rest 23694.4955 -vr 3 8 mms10.jy.z.bl.hdf
fit -hfs NH3_11 -vr -25 35 mms10.jy.z.bl.hdf
fit -hfs NH3_11 -hfs2 NH3_22 -vr -30 40 -model nh3_jy.model mms10.jy.z.bl.hdf
fit -hfs NH3_11 -hfs2 NH3_22 -vr -30 40 -model nh3_tmb.model mms10.tmb.z.bl.hdf
