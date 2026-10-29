//  Copyright (C) 2019, 2020, 2021, 2022 George Hobbs

/*
 *    This file is part of INSPECTA.
 *
 *    INSPECTA is free software: you can redistribute it and/or modify
 *    it under the terms of the GNU General Public License as published by
 *    the Free Software Foundation, either version 3 of the License, or
 *    (at your option) any later version.
 *    INSPECTA is distributed in the hope that it will be useful,
 *    but WITHOUT ANY WARRANTY; without even the implied warranty of
 *    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *    GNU General Public License for more details.
 *    You should have received a copy of the GNU General Public License
 *    along with INSPECTA.  If not, see <http://www.gnu.org/licenses/>.
 */

//
// PGPLOT display functions for sdhdf_beamFit results
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <cpgplot.h>

#define MAX_SCANS 1024

#include "sdhdf_beamFit_plot.h"

typedef beamFit_scanStruct scanFitStruct;

void beamFit_plotBeamWidths(scanFitStruct *scan, int nScan, int interactive)
{
  int i, j, p, nFreq = 0;
  float *freq = NULL, *fwhm_ew = NULL, *fwhm_ns = NULL;
  double xmin, xmax, ymin, ymax;
  char text[256];

  // Count unique frequencies and polarizations
  double *freqList = (double *)malloc(sizeof(double) * nScan);
  int nFreqList = 0;

  for (i = 0; i < nScan; i++) {
    int found = 0;
    for (j = 0; j < nFreqList; j++) {
      if (fabs(scan[i].freq - freqList[j]) < 0.1) {
        found = 1;
        break;
      }
    }
    if (!found) freqList[nFreqList++] = scan[i].freq;
  }

  if (nFreqList == 0) {
    free(freqList);
    return;
  }

  // Allocate arrays for EW and NS beam widths
  freq = (float *)malloc(sizeof(float) * nFreqList);
  fwhm_ew = (float *)malloc(sizeof(float) * nFreqList);
  fwhm_ns = (float *)malloc(sizeof(float) * nFreqList);

  // Extract EW (RA) and NS (Dec) beam widths
  for (i = 0; i < nFreqList; i++) {
    freq[i] = freqList[i];
    fwhm_ew[i] = fwhm_ns[i] = -1;

    // Find matching scans
    for (j = 0; j < nScan; j++) {
      if (fabs(scan[j].freq - freq[i]) < 0.1) {
        if (!scan[j].ns && scan[j].ok[0])  // EW scan, AA polarization
          fwhm_ew[i] = scan[j].par[0][2];
        if (scan[j].ns && scan[j].ok[0])  // NS scan, AA polarization
          fwhm_ns[i] = scan[j].par[0][2];
      }
    }
  }

  // Find plot limits
  xmin = freq[0];
  xmax = freq[nFreqList - 1];
  ymin = 1e30;
  ymax = -1e30;

  for (i = 0; i < nFreqList; i++) {
    if (fwhm_ew[i] > 0) {
      if (fwhm_ew[i] < ymin) ymin = fwhm_ew[i];
      if (fwhm_ew[i] > ymax) ymax = fwhm_ew[i];
    }
    if (fwhm_ns[i] > 0) {
      if (fwhm_ns[i] < ymin) ymin = fwhm_ns[i];
      if (fwhm_ns[i] > ymax) ymax = fwhm_ns[i];
    }
  }

  // Add some padding (handle single-frequency case)
  double xpad = (xmax > xmin) ? 0.1 * (xmax - xmin) : 50.0;
  double ypad = (ymax > ymin) ? 0.1 * (ymax - ymin) : 1.0;
  xmin -= xpad;
  xmax += xpad;
  ymin -= ypad;
  ymax += ypad;

  // Plot
  cpgpage();

  cpgsvp(0.15, 0.95, 0.15, 0.95);
  cpgswin(xmin, xmax, ymin, ymax);
  cpgbox("BCNST", 0, 0, "BCNST", 0, 0);
  cpglab("Frequency (MHz)", "FWHM (arcmin)", "Beam Widths");

  // Plot EW (RA) FWHM
  cpgsci(2);  // Red
  for (i = 0; i < nFreqList; i++) { float x = freq[i], y = fwhm_ew[i]; if (y > 0) cpgpt(1, &x, &y, 17); }
  for (i = 0; i < nFreqList - 1; i++) 
    if (fwhm_ew[i] > 0 && fwhm_ew[i+1] > 0) { float x1 = freq[i], y1 = fwhm_ew[i], x2 = freq[i+1], y2 = fwhm_ew[i+1]; cpgmove(x1, y1); cpgdraw(x2, y2); }

  // Plot NS (Dec) FWHM
  cpgsci(3);  // Green
  for (i = 0; i < nFreqList; i++) { float x = freq[i], y = fwhm_ns[i]; if (y > 0) cpgpt(1, &x, &y, 18); }
  for (i = 0; i < nFreqList - 1; i++) 
    if (fwhm_ns[i] > 0 && fwhm_ns[i+1] > 0) { float x1 = freq[i], y1 = fwhm_ns[i], x2 = freq[i+1], y2 = fwhm_ns[i+1]; cpgmove(x1, y1); cpgdraw(x2, y2); }

  // Legend
  cpgsch(0.8);
  cpgsci(2); cpgmtxt("T", 0.5, 0.0, 0.0, "RA (EW scans)");
  cpgsci(3); cpgmtxt("T", 0.5, 1.0, 1.0, "Dec (NS scans)");
  cpgsci(1); cpgsch(1.2);

  free(freq);
  free(fwhm_ew);
  free(fwhm_ns);
  free(freqList);
}

void beamFit_plotPointingOffsets(scanFitStruct *scan, int nScan, int interactive)
{
  int i, j, nFreq = 0;
  float *freq = NULL, *dRA = NULL, *dDec = NULL;
  double xmin, xmax, ymin, ymax;
  char text[256];

  // Count unique frequencies
  double *freqList = (double *)malloc(sizeof(double) * nScan);
  int nFreqList = 0;

  for (i = 0; i < nScan; i++) {
    int found = 0;
    for (j = 0; j < nFreqList; j++) {
      if (fabs(scan[i].freq - freqList[j]) < 0.1) {
        found = 1;
        break;
      }
    }
    if (!found) freqList[nFreqList++] = scan[i].freq;
  }

  if (nFreqList == 0) {
    free(freqList);
    return;
  }

  freq = (float *)malloc(sizeof(float) * nFreqList);
  dRA = (float *)malloc(sizeof(float) * nFreqList);
  dDec = (float *)malloc(sizeof(float) * nFreqList);

  // Extract pointing offsets from EW and NS scans
  for (i = 0; i < nFreqList; i++) {
    freq[i] = freqList[i];
    dRA[i] = dDec[i] = 0;
    int countEW = 0, countNS = 0;

    for (j = 0; j < nScan; j++) {
      if (fabs(scan[j].freq - freq[i]) < 0.1) {
        if (!scan[j].ns && scan[j].ok[0]) {
          dRA[i] += scan[j].par[0][1] * 60.0;  // Convert arcmin to arcsec
          countEW++;
        }
        if (scan[j].ns && scan[j].ok[0]) {
          dDec[i] += scan[j].par[0][1] * 60.0;
          countNS++;
        }
      }
    }

    if (countEW > 0) dRA[i] /= countEW;
    if (countNS > 0) dDec[i] /= countNS;
  }

  // Find plot limits (for two subplots)
  ymin = ymax = 0;
  for (i = 0; i < nFreqList; i++) {
    if (fabs(dRA[i]) > ymax) ymax = fabs(dRA[i]);
    if (fabs(dDec[i]) > ymax) ymax = fabs(dDec[i]);
  }
  
  // Ensure non-zero y range
  if (ymax < 1e-6) ymax = 1.0;
  ymax *= 1.2;
  ymin = -ymax;

  // Handle single frequency case
  double xpad = (freq[nFreqList - 1] > freq[0]) ? 0.1 * (freq[nFreqList - 1] - freq[0]) : 50.0;
  xmin = freq[0] - xpad;
  xmax = freq[nFreqList - 1] + xpad;

  // Plot two subplots
  cpgpage();

  // RA offsets
  cpgsvp(0.15, 0.95, 0.55, 0.95);
  cpgswin(xmin, xmax, ymin, ymax);
  cpgbox("BCST", 0, 0, "BCNST", 0, 0);
  cpglab("", "\\gDRA (arcsec)", "Pointing Offsets - RA");
  cpgmove(xmin, 0);
  cpgdraw(xmax, 0);
  cpgsci(2);
  cpgpt(nFreqList, freq, dRA, 17);
  cpgline(nFreqList, freq, dRA);

  // Dec offsets
  cpgsvp(0.15, 0.95, 0.15, 0.55);
  cpgswin(xmin, xmax, ymin, ymax);
  cpgbox("BCNST", 0, 0, "BCNST", 0, 0);
  cpglab("Frequency (MHz)", "\\gDDec (arcsec)", "Pointing Offsets - Dec");
  cpgmove(xmin, 0);
  cpgdraw(xmax, 0);
  cpgsci(3);
  cpgpt(nFreqList, freq, dDec, 18);
  cpgline(nFreqList, freq, dDec);

  cpgsci(1);

  free(freq);
  free(dRA);
  free(dDec);
  free(freqList);
}

void beamFit_plotTemperatures(scanFitStruct *scan, int nScan, int interactive)
{
  int i, j;
  float *freq = NULL, *tPeak = NULL, *tsys = NULL;
  double xmin, xmax, ymin, ymax;
  char text[256];

  // Count unique frequencies
  double *freqList = (double *)malloc(sizeof(double) * nScan);
  int nFreqList = 0;

  for (i = 0; i < nScan; i++) {
    int found = 0;
    for (j = 0; j < nFreqList; j++) {
      if (fabs(scan[i].freq - freqList[j]) < 0.1) {
        found = 1;
        break;
      }
    }
    if (!found) freqList[nFreqList++] = scan[i].freq;
  }

  if (nFreqList == 0) {
    free(freqList);
    return;
  }

  freq = (float *)malloc(sizeof(float) * nFreqList);
  tPeak = (float *)malloc(sizeof(float) * nFreqList);
  tsys = (float *)malloc(sizeof(float) * nFreqList);

  // Extract temperatures (average from available data)
  for (i = 0; i < nFreqList; i++) {
    freq[i] = freqList[i];
    tPeak[i] = tsys[i] = 0;
    int count = 0;

    for (j = 0; j < nScan; j++) {
      if (fabs(scan[j].freq - freq[i]) < 0.1 && scan[j].ok[0]) {
        tPeak[i] += scan[j].par[0][0];
        tsys[i] += scan[j].par[0][3];
        count++;
      }
    }

    if (count > 0) {
      tPeak[i] /= count;
      tsys[i] /= count;
    }
  }

  // Find plot limits
  double xpad = (freq[nFreqList - 1] > freq[0]) ? 0.1 * (freq[nFreqList - 1] - freq[0]) : 50.0;
  xmin = freq[0] - xpad;
  xmax = freq[nFreqList - 1] + xpad;
  ymin = 1e30;
  ymax = -1e30;

  for (i = 0; i < nFreqList; i++) {
    if (tPeak[i] > 0) {
      if (tPeak[i] < ymin) ymin = tPeak[i];
      if (tPeak[i] > ymax) ymax = tPeak[i];
    }
    if (tsys[i] > 0) {
      if (tsys[i] < ymin) ymin = tsys[i];
      if (tsys[i] > ymax) ymax = tsys[i];
    }
  }

  double ypad = (ymax > ymin) ? 0.1 * (ymax - ymin) : 10.0;
  ymin -= ypad;
  ymax += ypad;

  // Plot
  cpgpage();

  cpgsvp(0.15, 0.95, 0.15, 0.95);
  cpgswin(xmin, xmax, ymin, ymax);
  cpgbox("BCNST", 0, 0, "BCNST", 0, 0);
  cpglab("Frequency (MHz)", "Temperature (K)", "Temperatures");

  // T_peak
  cpgsci(2);  // Red
  cpgpt(nFreqList, freq, tPeak, 17);
  cpgline(nFreqList, freq, tPeak);

  // Tsys
  cpgsci(3);  // Green
  cpgpt(nFreqList, freq, tsys, 18);
  cpgline(nFreqList, freq, tsys);

  // Legend
  cpgsch(0.8);
  cpgsci(2); cpgmtxt("T", 0.5, 0.0, 0.0, "T_peak");
  cpgsci(3); cpgmtxt("T", 0.5, 1.0, 1.0, "baseline (T_sys)");
  cpgsci(1); cpgsch(1.2);

  free(freq);
  free(tPeak);
  free(tsys);
  free(freqList);
}

// One panel per scan: the data of AA (red) and BB (green) against the offset along the
// scan, with the fitted model T(x) = A exp(-4 ln2 (x-x0)^2/FWHM^2) + b0 + b1 (x-x0)
void beamFit_plotScans(scanFitStruct *scan, int nScan)
{
  int i, k, p;
  char title[1024], label[256];

  for (i = 0; i < nScan; i++) {
    scanFitStruct *s = &scan[i];
    float xmin = 1e30, xmax = -1e30, ymin = 1e30, ymax = -1e30, xm[200], ym[200];
    const char *base = strrchr(s->fname, '/');

    if (!s->x || s->npts < 2) continue;
    for (k = 0; k < s->npts; k++) {
      if (s->x[k] < xmin) xmin = s->x[k];
      if (s->x[k] > xmax) xmax = s->x[k];
      for (p = 0; p < 2; p++)
        if (isfinite(s->y[p][k])) {
          if (s->y[p][k] < ymin) ymin = s->y[p][k];
          if (s->y[p][k] > ymax) ymax = s->y[p][k];
        }
    }
    if (ymax <= ymin) {ymin -= 1; ymax += 1;}
    ymax += 0.08 * (ymax - ymin); ymin -= 0.05 * (ymax - ymin);

    cpgpage();
    cpgsvp(0.15, 0.95, 0.15, 0.85);
    cpgswin(xmin, xmax, ymin, ymax);
    cpgbox("BCNST", 0, 0, "BCNST", 0, 0);
    sprintf(title, "%s %s %.0f MHz %s", base ? base + 1 : s->fname, s->band, s->freq, s->ns ? "NS" : "EW");
    sprintf(label, "T (%s)", s->haveCal ? "K" : "counts");
    cpglab(s->ns ? "Dec offset (arcmin)" : "RA offset (arcmin)", label, title);

    for (p = 0; p < 2; p++) {
      cpgsci(p == 0 ? 2 : 3);
      cpgpt(s->npts, s->x, s->y[p], -1);
      if (s->ok[p]) {
        double *par = s->par[p];
        for (k = 0; k < 200; k++) {
          double x = xmin + (xmax - xmin) * k / 199.0, u = x - par[1];
          xm[k] = x;
          ym[k] = par[0] * exp(-4.0 * M_LN2 * u * u / (par[2] * par[2])) + par[3] + par[4] * u;
        }
        cpgline(200, xm, ym);
        sprintf(label, "%s: FWHM %.2f', x0 %.2f'", p == 0 ? "AA" : "BB", par[2], par[1]);
      } else
        sprintf(label, "%s: fit failed", p == 0 ? "AA" : "BB");
      cpgsch(0.8);
      cpgmtxt("T", 0.5, p == 0 ? 0.0 : 1.0, p == 0 ? 0.0 : 1.0, label);
      cpgsch(1.2);
    }
    cpgsci(1);
  }
}

void beamFit_displayResults(scanFitStruct *scan, int nScan, int interactive)
{
  char device[256];

  // Open PGPLOT device
  if (interactive)
    strcpy(device, "/xs");
  else
    strcpy(device, "sdhdf_beamFit.ps/cps");

  int i, j, nFreq = 0;
  double freqList[MAX_SCANS];

  for (i = 0; i < nScan; i++) {
    for (j = 0; j < nFreq; j++) if (fabs(scan[i].freq - freqList[j]) < 0.1) break;
    if (j == nFreq) freqList[nFreq++] = scan[i].freq;
  }

  // The scans (one or two stacked vertically, otherwise four to a page), then (with more
  // than one band) the results against frequency. On the screen PGPLOT asks for RETURN
  // before each new page
  if (cpgbeg(0, device, (nScan <= 2) ? 1 : 2, (nScan == 1) ? 1 : 2) != 1) return;
  cpgask(interactive);
  cpgsch(1.2);
  cpgslw(2);
  cpgscf(2);
  if (interactive) printf("Displaying beam fit results: press RETURN in this terminal for each new page\n");

  beamFit_plotScans(scan, nScan);

  if (nFreq > 1) {
    cpgsubp(1, 1);
    beamFit_plotBeamWidths(scan, nScan, interactive);
    beamFit_plotPointingOffsets(scan, nScan, interactive);
    beamFit_plotTemperatures(scan, nScan, interactive);
  }

  cpgend();

  if (!interactive) {
    printf("PostScript plot saved to: sdhdf_beamFit.ps\n");
  }
}
