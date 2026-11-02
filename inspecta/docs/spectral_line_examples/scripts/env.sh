# Settings shared by the worked examples. Source this first:  source env.sh
# Edit the data paths for your system; WORK is where every output is written.

# Directory holding these scripts
export EX=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

export INSPECTA=${INSPECTA:-$HOME/Applications/sdhdf_tools/inspecta}
export SDHDF_RUNTIME=${SDHDF_RUNTIME:-$INSPECTA/runtime}
export PATH=$INSPECTA/bin:$HOME/Applications/sdhdf_tools/rpfits2sdhdf/bin:$PATH
# rpfits2sdhdf needs the receiver table to renormalise legacy spectra by Tsys
export RECEIVER_CONFIG_CSV=${RECEIVER_CONFIG_CSV:-$HOME/Applications/sdhdf_tools/rpfits2sdhdf/data/pks_receiver_config_usage.csv}
# Python with h5py, numpy, scipy, astropy and matplotlib (sdhdf_grid and the plots)
export PY=${PY:-$HOME/Home/git/atnf-pkspoint/.venv/bin/python}

# Data used in the examples
export UWL=${UWL:-/Volumes/MURRIYANG_1/p798/uwl/2022}           # P798 UWL session 2022-10-18 (Medusa, SDHDF v2.8)
export VENUS=${VENUS:-$HOME/Home/git/atnf-pkspoint/data}        # P960 UWL Venus scans 2026-10-16 (Apollo, SDHDF v4.0)
export RPF13=${RPF13:-/Volumes/MURRIYANG_1/RCrA/Parkes/13mm}    # P706 13mm RPFITS, 2010 (DFB3)
export MAP1934=${MAP1934:-/Volumes/TEST_1/beammodel/1934-638/uwl}  # P960 UWL map of 1934-638 2026-06-23 (Apollo, SDHDF v4.0)
export ORIONKL=${ORIONKL:-/Volumes/TEST_1/beammodel/orionKL}       # P737 13mm map of Orion KL 2025-11-15 (Apollo, SDHDF v3.0)
export RISESET=${RISESET:-/Volumes/TEST_1/rise_set/1934-638/atnf_downloads}  # 1934-638 rise-to-set 2021-06-16 (Medusa, SDHDF v2.0, before MJD 59416)

export WORK=${WORK:-$HOME/sdhdf_examples}
mkdir -p $WORK
