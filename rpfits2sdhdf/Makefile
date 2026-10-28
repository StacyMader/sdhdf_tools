#
# rpfits2sdhdf - standalone build.
#
# Builds bin/rpfits2sdhdf (RPFITS -> SDHDF converter). REFERENCED
# bandpass calibration (sdhdf_referenced) now lives in INSPECTA proper
# (~/Applications/sdhdf_tools/inspecta/src) - it has no RPFITS
# dependency, so it belongs with the rest of the sdhdf_* tools rather
# than staying here.
#
# RPFITS (static lib + header) is vendored under 3rdParty/ - see
# README.md. INSPECTA is built against directly (../inspecta/src, not
# vendored). System deps (cfitsio, hdf5, gfortran) are expected to be
# installed already (Homebrew paths assumed by default, override with
# CFITSIO_PREFIX / HDF5_PREFIX if yours differ).
#
CC  = gcc
FC  = gfortran
ARCH = arm64

CFITSIO_PREFIX ?= /opt/homebrew/opt/cfitsio
HDF5_PREFIX    ?= /opt/homebrew

SRC       = src
INSPECTA  = /Users/mad134/Applications/sdhdf_tools/inspecta/src
RPFITS    = 3rdParty/rpfits
BINDIR    = bin

CFLAGS = -arch $(ARCH) -std=gnu23 -O -Wall \
  -I$(INSPECTA) -I$(RPFITS) \
  -I$(CFITSIO_PREFIX)/include -I$(HDF5_PREFIX)/include \
  -I/usr/local/include

# erfa: real per-dump apparent-of-date -> ICRS RA/Dec correction (see
# rpfits2sdhdf.c's eraAtic13 usage) - at /usr/local/lib on this machine,
# not under either Homebrew prefix.
LDLIBS  = -L$(CFITSIO_PREFIX)/lib -L$(HDF5_PREFIX)/lib -L/usr/local/lib -lcfitsio -lhdf5 -lerfa

INSPECTA_OBJS = $(INSPECTA)/sdhdfProc_maths.o \
  $(INSPECTA)/sdhdfProc_fileManipulation.o \
  $(INSPECTA)/sdhdfProc_metadata.o

.PHONY: all clean

all: $(BINDIR)/rpfits2sdhdf

$(BINDIR):
	mkdir -p $(BINDIR)

$(INSPECTA)/%.o: $(INSPECTA)/%.c
	$(CC) $(CFLAGS) -c $< -o $@

$(SRC)/%.o: $(SRC)/%.c
	$(CC) $(CFLAGS) -c $< -o $@

$(BINDIR)/rpfits2sdhdf: $(SRC)/rpfits2sdhdf.o $(SRC)/receiver_lookup.o $(INSPECTA_OBJS) | $(BINDIR)
	$(FC) -o $@ $^ -L$(RPFITS)/lib/darwin_$(ARCH) -lrpfits $(LDLIBS)

clean:
	rm -f $(SRC)/*.o
	rm -rf $(BINDIR)
