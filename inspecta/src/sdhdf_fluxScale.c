/*----------------------------------------------------------------------------
 * sdhdf_fluxScale.c: apply pyspot-derived Jy/K flux scaling factors to an
 * already Tsys-calibrated SDHDF file (post sdhdf_referenced, typically also
 * post sdhdf_fitBaseline). Sits between sdhdf_fitBaseline and sdhdf_grid in
 * the P902 OTF pipeline (reduce_cmaOB1.sh / reduce_sh2292e.sh) - sdhdf_grid
 * itself does no flux scaling (confirmed: cube_writer.py's BUNIT/BSCALE are
 * cosmetic FITS header labels only, gridder.py combines whatever units are
 * already present).
 *
 * NOT a substitute for sdhdf_calibrate's -fluxcal/-tcal path. UWL/13MM/MARS
 * all have a real ATNF FLUX_CAL database (runtime/observatory/parkes/
 * calibration/<rcvr>/, .fluxcal files, confirmed present on this machine) -
 * receivers with one of those should go through sdhdf_calibrate, not this
 * tool. This tool exists specifically for P902's own OH(1666)/CH(3335)
 * narrowband setup (receivers "hoh"/"1050cm"), which has no official
 * FLUX_CAL database - pyspot's own calibrator-drift-scan-derived Jy/K
 * factors are the stand-in. (Note: the 3335 MHz CSV does span a real
 * receiver changeover onto "uwl" from ~Nov 2018 - those P902 CH epochs
 * still use this pyspot path by deliberate choice, not because no FLUX_CAL
 * alternative exists for that receiver in general.)
 *
 * Factors come from atnf-pkspoint's flux_calibrate_rpf.py, one CSV per line
 * frequency (e.g. 1666MHz_cal_factors.csv), columns:
 *   epoch,source,freq_mhz,receiver,factor_A_jy_per_k,factor_B_jy_per_k,factor_avg_jy_per_k
 * epoch is a calibrator drift-scan timestamp, not this file's own epoch -
 * for each input file this tool picks the CSV row with the SAME receiver
 * (this file's own inherited primary[0].rcvr, written by rpfits2sdhdf.c's
 * receiverLookup() at conversion time - real receiver identity isn't in
 * RPFITS at all, see that tool's own header comment) and the nearest epoch
 * in time. Real data confirms this matters: the 3335 MHz (CH) CSV spans a
 * receiver changeover (1050cm -> uwl, ~Nov 2018) - matching nearest-epoch
 * WITHOUT the receiver filter risks pairing a science file with the wrong
 * receiver's SEFD, a large, silent, wrong-shaped error (see MEMORY.md's
 * P902 project notes for the same "receiver" disambiguation problem
 * rpfits2sdhdf and flux_calibrate_rpf.py both had to solve).
 *
 * Only pol1 (A/AA) and pol2 (B/BB) are scaled, by factor_A/factor_B
 * respectively. Any cross-pol product (pol3/pol4, e.g. Re(AB)/Im(AB) for
 * npol==3/4) is copied through unscaled - confirmed via sdhdf_grid's own
 * gridder.py that only pol1/pol2 ever reach the final cube, so there is no
 * well-defined "correct" scale for a cross term here worth solving.
 *---------------------------------------------------------------------------*/

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "inspecta.h"
#include "receiver_lookup.h"

#define VNUM "v1.0"
#define DEFAULT_MAX_GAP_DAYS 60.0
#define FREQ_SANITY_TOL_MHZ 5.0

typedef struct {
  double days;
  char   rcvr[32];
  double factorA, factorB;
  double freqMhz;
} CalRow;

static void normalizeRcvr(char *dst, size_t dstsize, const char *src)
{
  size_t i, j = 0;
  for (i = 0; src[i] != '\0' && j + 1 < dstsize; i++)
    if (isalnum((unsigned char)src[i]))
      dst[j++] = (char)tolower((unsigned char)src[i]);
  dst[j] = '\0';
}

/* Fliegel & Van Flandern proleptic-Gregorian day number, plus fractional
 * day from the time-of-day fields - exact for any real date in this
 * project's range (2015-2020), no external date library needed. */
static double daysSinceEpoch(int y, int mo, int d, int hh, int mi, int ss)
{
  long a = (14 - mo) / 12;
  long yy = y + 4800 - a;
  long mm = mo + 12 * a - 3;
  long jdn = d + (153 * mm + 2) / 5 + 365 * yy + yy / 4 - yy / 100 + yy / 400 - 32045;
  return (double)jdn + (hh * 3600.0 + mi * 60.0 + ss) / 86400.0;
}

/* Parse an SDHDF primary utc0/UTC_START string into calendar fields. Real
 * files disagree on the date/time separator - rpfits2sdhdf.c writes
 * "YYYY-MM-DDTHH:MM:SS" (matches flux_calibrate_rpf.py's CSV epoch format
 * exactly), but real archival SDHDF (e.g. a raw/uwl/ .hdf file, v1.9.1
 * schema) writes "YYYY-MM-DD-HH:MM:SS" - confirmed via h5dump on a real file.
 * Normalize whichever separator is present (index 10, right after the
 * fixed-width date) to 'T' before parsing, rather than requiring one. */
static int parseUtc0(const char *utc0, int *y, int *mo, int *d, int *hh, int *mi, int *ss)
{
  char buf[32];
  strncpy(buf, utc0, sizeof(buf) - 1);
  buf[sizeof(buf) - 1] = '\0';
  if (strlen(buf) > 10 && (buf[10] == '-' || buf[10] == 'T'))
    buf[10] = 'T';
  return sscanf(buf, "%d-%d-%dT%d:%d:%d", y, mo, d, hh, mi, ss) == 6;
}

static float *polArr(sdhdf_spectralDumpsStruct *dd, int p)
{
  switch (p) {
    case 0: return dd->pol1;
    case 1: return dd->pol2;
    case 2: return dd->pol3;
    default: return dd->pol4;
  }
}

static CalRow *loadCsv(const char *path, int *nRows)
{
  FILE *fp;
  char line[512];
  CalRow *rows = NULL;
  int n = 0, cap = 0;

  fp = fopen(path, "r");
  if (!fp) {
    fprintf(stderr, "ERROR: can't open cal factors CSV %s\n", path);
    exit(1);
  }
  if (!fgets(line, sizeof(line), fp)) { fclose(fp); *nRows = 0; return rows; } /* header */

  while (fgets(line, sizeof(line), fp)) {
    /* epoch,source,freq_mhz,receiver,factor_A_jy_per_k,factor_B_jy_per_k,factor_avg_jy_per_k */
    char epoch[32], source[64], freqStr[32], rcvrRaw[32], aStr[32], bStr[32];
    int y, mo, d, hh, mi, ss;
    char *tok, *save = NULL;
    char buf[512];
    int col = 0;

    strncpy(buf, line, sizeof(buf) - 1);
    buf[sizeof(buf) - 1] = '\0';

    epoch[0] = source[0] = freqStr[0] = rcvrRaw[0] = aStr[0] = bStr[0] = '\0';
    for (tok = strtok_r(buf, ",\n", &save); tok != NULL; tok = strtok_r(NULL, ",\n", &save), col++) {
      switch (col) {
        case 0: strncpy(epoch, tok, sizeof(epoch) - 1); break;
        case 1: strncpy(source, tok, sizeof(source) - 1); break;
        case 2: strncpy(freqStr, tok, sizeof(freqStr) - 1); break;
        case 3: strncpy(rcvrRaw, tok, sizeof(rcvrRaw) - 1); break;
        case 4: strncpy(aStr, tok, sizeof(aStr) - 1); break;
        case 5: strncpy(bStr, tok, sizeof(bStr) - 1); break;
        default: break;
      }
    }
    /* Both factors required - a row with either blank is skipped entirely
     * (rather than mixing a real A from one epoch with a real B from
     * another) so A/B always come from the same physical scan. */
    if (aStr[0] == '\0' || bStr[0] == '\0') continue;
    if (sscanf(epoch, "%d-%d-%dT%d:%d:%d", &y, &mo, &d, &hh, &mi, &ss) != 6) continue;

    if (n == cap) {
      cap = (cap == 0) ? 64 : cap * 2;
      rows = (CalRow *)realloc(rows, (size_t)cap * sizeof(CalRow));
    }
    rows[n].days = daysSinceEpoch(y, mo, d, hh, mi, ss);
    normalizeRcvr(rows[n].rcvr, sizeof(rows[n].rcvr), rcvrRaw);
    rows[n].factorA = atof(aStr);
    rows[n].factorB = atof(bStr);
    rows[n].freqMhz = atof(freqStr);
    n++;
  }
  fclose(fp);
  *nRows = n;
  return rows;
}

/* Nearest-epoch row among those matching targetRcvr exactly. Returns 1 and
 * fills *outIdx if found, 0 if this receiver has no row in the CSV at all -
 * caller treats that as fatal (fails safe: no output rather than a wrong-
 * receiver factor silently applied). */
static int findMatch(CalRow *rows, int n, double targetDays, const char *targetRcvr, double fc, int *outIdx)
{
  int i, best = -1;
  double bestGap = 0.0;
  for (i = 0; i < n; i++) {
    if (strcmp(rows[i].rcvr, targetRcvr) != 0) continue;
    if (fc > 0 && fabs(rows[i].freqMhz - fc) > FREQ_SANITY_TOL_MHZ) continue;
    double gap = fabs(rows[i].days - targetDays);
    if (best < 0 || gap < bestGap) { best = i; bestGap = gap; }
  }
  if (best < 0) return 0;
  *outIdx = best;
  return 1;
}

int main(int argc, char **argv)
{
  sdhdf_fileStruct *inFile, *outFile;
  sdhdf_primaryHeaderStruct *primaryHeader;
  sdhdf_beamHeaderStruct *beamHeader;
  sdhdf_bandHeaderStruct *bandHeader;
  sdhdf_softwareVersionsStruct *softwareVersions;
  sdhdf_historyStruct *history;
  sdhdf_attributes_struct dataAttributes[MAX_ATTRIBUTES];
  sdhdf_attributes_struct freqAttributes[MAX_ATTRIBUTES];
  int nDataAttributes = 0, nFreqAttributes = 0;
  char resolvedOutPath[1024];
  char csvPath[1024] = "", inPath[1024] = "", outPathArg[1024] = "";
  double maxGapDays = DEFAULT_MAX_GAP_DAYS;
  int i, nPos = 0, b, nBandOut;
  CalRow *rows;
  int nRows;
  int y, mo, d, hh, mi, ss;
  double targetDays;
  char targetRcvr[32];
  int matchIdx;
  double factorA, factorB;
  char unitOut[64] = "Jy";
  char bandFactors[MAX_ARGLEN] = "";
  char args[MAX_ARGLEN] = "";

  sdhdf_storeArguments(args, MAX_ARGLEN, argc, argv);

  for (i = 1; i < argc; i++) {
    if (strcmp(argv[i], "-maxGapDays") == 0) {
      maxGapDays = atof(argv[++i]);
    } else if (strcmp(argv[i], "-unit") == 0 && i + 1 < argc) {
      strncpy(unitOut, argv[++i], sizeof(unitOut) - 1);
    } else if (nPos == 0) {
      strncpy(csvPath, argv[i], sizeof(csvPath) - 1); nPos++;
    } else if (nPos == 1) {
      strncpy(inPath, argv[i], sizeof(inPath) - 1); nPos++;
    } else if (nPos == 2) {
      strncpy(outPathArg, argv[i], sizeof(outPathArg) - 1); nPos++;
    }
  }
  if (nPos != 3) {
    fprintf(stderr, "sdhdf_fluxScale %s\n", VNUM);
    fprintf(stderr, "Usage: %s <cal_factors.csv> <in.hdf> <out.hdf | outdir/> [-maxGapDays N] [-unit U]\n", argv[0]);
    fprintf(stderr, "  Scales pol1 by factor_A_jy_per_k, pol2 by factor_B_jy_per_k. Each band uses the\n"
                     "  row with this file's own receiver (exact), a frequency within %.0f MHz of the\n"
                     "  band centre, and the nearest epoch (default warn if >%.0f days away); bands\n"
                     "  with no such row are copied unscaled. Scaled bands get UNIT U (default Jy; e.g.\n"
                     "  K with sdhdf_beamFit -csvTmb factors for T_MB). If the 3rd argument is a\n"
                     "  directory, the output filename is <rcvr>_<yymmdd>_<hhmmss>.hdf inside it.\n",
                     FREQ_SANITY_TOL_MHZ, DEFAULT_MAX_GAP_DAYS);
    return 1;
  }

  rows = loadCsv(csvPath, &nRows);
  if (nRows == 0) {
    fprintf(stderr, "ERROR: no usable rows (both factor_A and factor_B present) in %s\n", csvPath);
    return 1;
  }

  if (!(inFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct)))) { fprintf(stderr, "ERROR: malloc inFile\n"); return 1; }
  if (!(outFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct)))) { fprintf(stderr, "ERROR: malloc outFile\n"); return 1; }
  sdhdf_initialiseFile(inFile);
  sdhdf_initialiseFile(outFile);

  if (sdhdf_openFile(inPath, inFile, 1) < 0) { fprintf(stderr, "ERROR: can't open %s\n", inPath); return 1; }
  sdhdf_loadMetaData(inFile);

  if (inFile->nBeam != 1) {
    fprintf(stderr, "ERROR: nBeam=%d - this tool only handles single-beam files (matches rpfits2sdhdf.c/sdhdf_referenced)\n", inFile->nBeam);
    return 1;
  }

  if (!parseUtc0(inFile->primary[0].utc0, &y, &mo, &d, &hh, &mi, &ss)) {
    fprintf(stderr, "ERROR: can't parse primary utc0 '%s'\n", inFile->primary[0].utc0);
    return 1;
  }
  targetDays = daysSinceEpoch(y, mo, d, hh, mi, ss);
  normalizeRcvr(targetRcvr, sizeof(targetRcvr), inFile->primary[0].rcvr);

  if (!findMatch(rows, nRows, targetDays, targetRcvr, -1, &matchIdx)) {
    fprintf(stderr, "ERROR: no CSV row for receiver '%s' (file rcvr='%s') - refusing to apply a "
                     "different receiver's factor. No output written.\n", targetRcvr, inFile->primary[0].rcvr);
    return 1;
  }

  primaryHeader    = (sdhdf_primaryHeaderStruct *)malloc(sizeof(sdhdf_primaryHeaderStruct));
  beamHeader       = (sdhdf_beamHeaderStruct *)malloc(sizeof(sdhdf_beamHeaderStruct));
  bandHeader       = (sdhdf_bandHeaderStruct *)malloc(sizeof(sdhdf_bandHeaderStruct) * inFile->beam[0].nBand);
  softwareVersions = (sdhdf_softwareVersionsStruct *)malloc(sizeof(sdhdf_softwareVersionsStruct));
  history          = (sdhdf_historyStruct *)malloc(sizeof(sdhdf_historyStruct));
  sdhdf_setMetadataDefaults(primaryHeader, beamHeader, bandHeader, softwareVersions, history, 1, inFile->beam[0].nBand);

  strcpy(beamHeader[0].label, inFile->beamHeader[0].label);
  strcpy(beamHeader[0].source, inFile->beamHeader[0].source);

  strcpy(primaryHeader->instrument, inFile->primary[0].instrument);
  strcpy(primaryHeader->observer, inFile->primary[0].observer);
  strcpy(primaryHeader->pid, inFile->primary[0].pid);
  strcpy(primaryHeader->rcvr, inFile->primary[0].rcvr);
  strcpy(primaryHeader->telescope, inFile->primary[0].telescope);
  strcpy(primaryHeader->utc0, inFile->primary[0].utc0);
  primaryHeader->nbeam = 1;
  strcpy(primaryHeader->hdr_defn_version, "4.0");
  strcpy(primaryHeader->file_format_version, "4.0");

  resolveOutputPath(resolvedOutPath, sizeof(resolvedOutPath), outPathArg,
                     primaryHeader->rcvr, y, mo, d, hh, mi, ss);
  sdhdf_openFile(resolvedOutPath, outFile, 3);

  b = 0; /* single beam */
  nBandOut = 0;

  for (i = 0; i < inFile->beam[b].nBand; i++) {
    int nchan = inFile->beam[b].bandHeader[i].nchan;
    int npol  = inFile->beam[b].bandHeader[i].npol;
    int ndump = inFile->beam[b].bandHeader[i].ndump;
    float *out_data;
    double *freqAxis;
    int p, k, dd;

    int bandMatchesFreq = findMatch(rows, nRows, targetDays, targetRcvr, inFile->beam[b].bandHeader[i].fc, &matchIdx);
    if (!bandMatchesFreq)
      printf("  WARNING: band %s fc=%.3f MHz: no CSV row for receiver '%s' within %.0f MHz - "
             "copying through UNSCALED rather than applying a different frequency's factor\n",
             inFile->beam[b].bandHeader[i].label, inFile->beam[b].bandHeader[i].fc, targetRcvr, FREQ_SANITY_TOL_MHZ);
    else {
      double gap = fabs(rows[matchIdx].days - targetDays);
      factorA = rows[matchIdx].factorA;
      factorB = rows[matchIdx].factorB;
      snprintf(bandFactors + strlen(bandFactors), sizeof(bandFactors) - strlen(bandFactors), " %s=%.4f/%.4f",
               inFile->beam[b].bandHeader[i].label, factorA, factorB);
      printf("%s %s: matched receiver='%s' freq=%.3f MHz epoch gap=%.1f days, factor_A=%.4f factor_B=%.4f\n",
             inPath, inFile->beam[b].bandHeader[i].label, targetRcvr, rows[matchIdx].freqMhz, gap, factorA, factorB);
      if (gap > maxGapDays)
        printf("  WARNING: matched epoch is %.1f days away (> %.0f) - nearest calibrator scan "
               "for this receiver may be stale for this file\n", gap, maxGapDays);
    }
    /* Keep the input's attributes; a scaled band is in the new unit */
    sdhdf_loadDataFreqAttributes(inFile, b, i, dataAttributes, &nDataAttributes, freqAttributes, &nFreqAttributes);
    if (bandMatchesFreq)
      sdhdf_setAttributeString(dataAttributes, &nDataAttributes, (char *)"UNIT", unitOut);

    sdhdf_loadBandData(inFile, b, i, 1);

    out_data = (float *)malloc((size_t)nchan * npol * ndump * sizeof(float));
    for (dd = 0; dd < ndump; dd++) {
      for (p = 0; p < npol; p++) {
        float *pa = polArr(&inFile->beam[b].bandData[i].astro_data, p);
        double scale = !bandMatchesFreq ? 1.0 : (p == 0) ? factorA : (p == 1) ? factorB : 1.0;
        for (k = 0; k < nchan; k++)
          out_data[(size_t)k + (size_t)nchan * ((size_t)dd * npol + p)] =
            (float)(pa[(size_t)dd * nchan + k] * scale);
      }
    }

    freqAxis = (double *)malloc(sizeof(double) * nchan);
    for (k = 0; k < nchan; k++)
      freqAxis[k] = inFile->beam[b].bandData[i].astro_data.freq[k];

    strcpy(bandHeader[nBandOut].label, inFile->beam[b].bandHeader[i].label);
    bandHeader[nBandOut].fc = inFile->beam[b].bandHeader[i].fc;
    bandHeader[nBandOut].f0 = inFile->beam[b].bandHeader[i].f0;
    bandHeader[nBandOut].f1 = inFile->beam[b].bandHeader[i].f1;
    bandHeader[nBandOut].nchan = nchan;
    bandHeader[nBandOut].npol  = npol;
    strcpy(bandHeader[nBandOut].pol_type, inFile->beam[b].bandHeader[i].pol_type);
    bandHeader[nBandOut].dtime = inFile->beam[b].bandHeader[i].dtime;
    bandHeader[nBandOut].ndump = ndump;

    sdhdf_writeObsParams(outFile, bandHeader[nBandOut].label, beamHeader[0].label, 0,
                          inFile->beam[b].bandData[i].astro_obsHeader, ndump, 1, (char *)"4.0");
    sdhdf_writeSpectrumData(outFile, beamHeader[0].label, bandHeader[nBandOut].label, 0, nBandOut,
                             out_data, freqAxis, 1, nchan, 1, npol, ndump, 0,
                             dataAttributes, nDataAttributes, freqAttributes, nFreqAttributes);
    free(out_data);
    free(freqAxis);
    sdhdf_releaseBandData(inFile, b, i, 1);
    nBandOut++;
  }

  if (nBandOut == 0) {
    fprintf(stderr, "ERROR: no bands in input - nothing to write\n");
    sdhdf_closeFile(inFile);
    sdhdf_closeFile(outFile);
    return 1;
  }

  beamHeader[0].nBand = nBandOut;
  sdhdf_writeBeamHeader(outFile, beamHeader, 1, (char *)"4.0");
  sdhdf_writePrimaryHeader(outFile, primaryHeader);
  sdhdf_writeBandHeader(outFile, bandHeader, beamHeader[0].label, nBandOut, 1, (char *)"4.0");
  sdhdf_writeSoftwareVersions(outFile, softwareVersions);
  /* Append to the input's own inherited history chain (loaded automatically
   * by sdhdf_loadMetaData() above) rather than writing the disconnected
   * single default entry from sdhdf_setMetadataDefaults() - matches
   * sdhdf_modify.c/sdhdf_extractBand.c/sdhdf_calibrate.c's own pattern.
   * proc_descr is a fixed 64-byte struct field and sdhdf_addHistory()'s
   * strcpy has no bounds check (the same class of overflow rpfits2sdhdf.c's
   * own rpfitsStrCopy comment warns about) - keep descr short/static and
   * put the actual matched receiver/factors in proc_args instead, which at
   * 1024 bytes has real headroom. */
  {
    char argsWithMatch[MAX_ARGLEN];
    snprintf(argsWithMatch, sizeof(argsWithMatch),
             "%s [matched receiver=%s factors A/B (%s):%s]",
             args, targetRcvr, unitOut, strlen(bandFactors) ? bandFactors : " none");
    sdhdf_addHistory(inFile->history, inFile->nHistory, "sdhdf_fluxScale",
                      "INSPECTA software for pyspot Jy/K flux scaling", argsWithMatch);
  }
  inFile->nHistory++;
  sdhdf_writeHistory(outFile, inFile->history, inFile->nHistory);

  sdhdf_closeFile(inFile);
  sdhdf_closeFile(outFile);

  free(inFile); free(outFile); free(primaryHeader); free(beamHeader); free(bandHeader);
  free(softwareVersions); free(history); free(rows);

  printf("Done: %s\n", resolvedOutPath);
  return 0;
}
