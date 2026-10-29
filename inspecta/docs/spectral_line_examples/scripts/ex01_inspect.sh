#!/bin/bash
# Example 1: inspecting SDHDF files, and converting RPFITS to SDHDF
#
# The same tools read UWL SDHDF files and RPFITS data converted with rpfits2sdhdf.
set -e
source "$(dirname "$0")/env.sh"
mkdir -p $WORK/ex01 && cd $WORK/ex01
quiet() { grep -v -E "weather data|HDF5-DIAG|^ *(#|major|minor)"; }

# UWL (Medusa) file: primary header, the sub-bands, the first spectral dumps, the history
sdhdf_describe -band $UWL/uwl_221018_001021.hdf | quiet
sdhdf_describe -dump $UWL/uwl_221018_001021.hdf | quiet | grep -m4 -E "SDUMP|Dump|dump"
sdhdf_describe -history $UWL/uwl_221018_001021.hdf | quiet | tail -3

# RPFITS (2010, 13mm receiver, DFB3): convert, then the same description
rpfits2sdhdf $RPF13/n4/2010-04-02_2342_P706_N_MMS10.rpf . | tail -4
sdhdf_describe -band 13mm_100402_234228.hdf | quiet

# Rest frequencies in a range
sdhdf_listLines 23690 23725
