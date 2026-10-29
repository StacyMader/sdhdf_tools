#ifndef SDHDF_BEAMFIT_PLOT_H
#define SDHDF_BEAMFIT_PLOT_H

// Per-scan fit results (sdhdf_beamFit.c uses this as its scanFitStruct)
typedef struct {
  char fname[512];         // MAX_STRLEN
  char source[512];
  char band[64];
  double freq;
  int ns;
  double cross;
  double el;
  int haveCal;
  int npts;
  int ok[2];
  double par[2][5];
  double err[2][5];
  double rms[2];
  double mjd;
  char rcvr[64];
  float *x,*y[2];          // the scan for the plots: offset (arcmin), level of AA and BB
} beamFit_scanStruct;

// Display all beam fit results in PGPLOT windows
void beamFit_displayResults(beamFit_scanStruct *scan, int nScan, int interactive);

// Individual plot functions
void beamFit_plotScans(beamFit_scanStruct *scan, int nScan);
void beamFit_plotBeamWidths(beamFit_scanStruct *scan, int nScan, int interactive);
void beamFit_plotPointingOffsets(beamFit_scanStruct *scan, int nScan, int interactive);
void beamFit_plotTemperatures(beamFit_scanStruct *scan, int nScan, int interactive);

#endif
