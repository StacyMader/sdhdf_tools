/*----------------------------------------------------------------------------
 * sdhdf_referenced.c: REFERENCED bandpass calibration for SDHDF files
 * produced by rpfits2sdhdf.c.
 *
 * Implements the same algorithm as livedata's pksbandpass.cc::refSpectrum()
 * (~/Applications/livedata/Jun2018/livedata/code/atnf/apps/pksbandpass/
 * pksbandpass.cc, lines ~2004-2161), the authoritative REFERENCED method
 * used by P902's original processing chain:
 *
 *   1. Each dump's OBSTYPE decides its role (checked in this order):
 *        contains "PA" or "SL" -> paddle/signal-level scan, skip entirely.
 *        contains "RF"         -> reference integration, accumulate.
 *        otherwise              -> signal integration.
 *   2. A reference block is a contiguous run of RF dumps. When it ends
 *      (first non-RF, non-paddle/slevel dump seen), finalize it as a plain
 *      arithmetic mean spectrum + mean Tsys (per pol) - no other estimator,
 *      matching pksbandpass.g's documented "only MEAN is provided" note.
 *   3. Every signal dump following a finalized reference block, up to the
 *      next RF block, is calibrated against that fixed reference (no
 *      recomputation/lookahead):
 *        spec_cal(chan) = (spec_on(chan)-refMean(chan))/refMean(chan) * refTsysMean
 *   4. Signal dumps seen before ANY reference block exists are buffered
 *      (not dropped) and retroactively calibrated against the first
 *      reference block once it finalizes - a deliberate extension beyond
 *      pksbandpass.cc's own "if (gRefCount(gIF) < 1) return false;" (which
 *      just drops them), added 2026-08-10 for files where the physical
 *      first block on disk is signal, not reference (confirmed real on
 *      several P902/legacy files via README.CH's task #4 list - the
 *      pattern is a regular periodic ref cycle, chronologically ordered,
 *      just not ref-first; not a genuinely scrambled file, which this
 *      does NOT attempt to fix). If a band has zero reference blocks at
 *      all, the buffered dumps are still never flushed - same fail-safe
 *      "no output for this band" behaviour as before.
 *
 * This depends on rpfits2sdhdf.c's per-dump "legacy_obstype" and
 * "legacy_tsys" parallel datasets (SDHDF's own schema has no per-dump
 * reference/signal role field and no per-dump Tsys field) and requires the
 * source RPFITS scan to already have its reference block physically before
 * the signal block it calibrates - which is the normal OTF acquisition
 * order for P902 and needs no separate reorder step.
 *
 * Cross-beam Tsys correction (pksbandpass.cc lines ~2122-2144) is not
 * implemented - it's for multibeam continuum work, out of scope for OH/CH
 * single-beam line data (matches PLAN_rpfits_to_sdhdf.md's own scoping).
 *---------------------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "inspecta.h"
#include "hdf5.h"
#include "receiver_lookup.h"

#define VNUM "v1.0"
#define OBSTYPE_LEN 16

typedef struct {
  int    ndump, cap;
  sdhdf_obsParamsStruct *obsParams;
  float  *spec;   /* [ndump][npol][nchan], same on-disk layout as rpfits2sdhdf.c writes */
} outbuf_t;

static void outEnsureCapacity(outbuf_t *o, int nchan, int npol)
{
  if (o->ndump < o->cap) return;
  o->cap = (o->cap == 0) ? 256 : o->cap * 2;
  o->obsParams = (sdhdf_obsParamsStruct *)realloc(o->obsParams, o->cap * sizeof(sdhdf_obsParamsStruct));
  o->spec = (float *)realloc(o->spec, (size_t)o->cap * nchan * npol * sizeof(float));
  if (!o->obsParams || !o->spec) {
    fprintf(stderr, "ERROR: out of memory growing output dump buffer to %d\n", o->cap);
    exit(1);
  }
}

/* No INSPECTA reader exists for these non-standard datasets (same reason
 * rpfits2sdhdf.c had to hand-roll the writers) - mirror the writers here. */
static char *readLegacyObstype(sdhdf_fileStruct *inFile, char *beamLabel, char *bandLabel, int ndump)
{
  char path[1024];
  hid_t dset, dtype;
  char *buf = (char *)malloc((size_t)ndump * OBSTYPE_LEN);

  snprintf(path, sizeof(path), "%s/%s/metadata/legacy_obstype", beamLabel, bandLabel);
  dset = H5Dopen2(inFile->fileID, path, H5P_DEFAULT);
  if (dset < 0) {
    fprintf(stderr, "ERROR: %s has no legacy_obstype dataset - not produced by rpfits2sdhdf.c?\n", path);
    exit(1);
  }
  dtype = H5Tcopy(H5T_C_S1);
  H5Tset_size(dtype, OBSTYPE_LEN);
  H5Dread(dset, dtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
  H5Tclose(dtype);
  H5Dclose(dset);
  return buf;
}

static float *readLegacyTsys(sdhdf_fileStruct *inFile, char *beamLabel, char *bandLabel, int ndump)
{
  char path[1024];
  hid_t dset;
  float *buf = (float *)malloc((size_t)ndump * 2 * sizeof(float));

  snprintf(path, sizeof(path), "%s/%s/metadata/legacy_tsys", beamLabel, bandLabel);
  dset = H5Dopen2(inFile->fileID, path, H5P_DEFAULT);
  if (dset < 0) {
    fprintf(stderr, "ERROR: %s has no legacy_tsys dataset - not produced by rpfits2sdhdf.c?\n", path);
    exit(1);
  }
  H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
  H5Dclose(dset);
  return buf;
}

static float *polArr(sdhdf_spectralDumpsStruct *d, int p)
{
  switch (p) {
    case 0: return d->pol1;
    case 1: return d->pol2;
    case 2: return d->pol3;
    default: return d->pol4;
  }
}

/* Effective Tsys for a given polarisation product, from the per-dump
 * sqrt(Tsys) X/Y pair: pol0=X, pol1=Y, any cross-pol product (pol2/pol3)
 * uses sqrt(TsysX*TsysY) - the standard ATNF convention for a
 * representative system temperature on a cross term (same X*Y combination
 * rprenorm.f/rpfits2sdhdf.c already use for the DFB renorm scale factor,
 * here used as the calibration Tsys instead of a power-normalisation
 * factor - two different uses of the same underlying quantity). */
static float tsysForPol(int p, float sqrtTsysX, float sqrtTsysY)
{
  if (p == 0) return sqrtTsysX * sqrtTsysX;
  if (p == 1) return sqrtTsysY * sqrtTsysY;
  return sqrtTsysX * sqrtTsysY;
}

/* Calibrates dump d against the given (already-finalized) reference block
 * and appends it to out. Shared by the normal in-order path and the
 * leading-signal-dump buffer (see file header comment, point 4) - same
 * math either way, only which reference block gets used differs. */
static void calibrateAndAppendDump(sdhdf_fileStruct *inFile, int b, int i, int d,
                                    int nchan, int npol, double *refMean,
                                    float refTsysMeanX, float refTsysMeanY,
                                    double *refRms, outbuf_t *out)
{
  int p, k;

  outEnsureCapacity(out, nchan, npol);
  for (p = 0; p < npol; p++) {
    float *pa = polArr(&inFile->beam[b].bandData[i].astro_data, p);
    float tsysP = tsysForPol(p, refTsysMeanX, refTsysMeanY);
    static double refFloorFrac = -1.0;
    double refFloor;
    if (refFloorFrac < 0.0) {
      const char *e = getenv("SDHDF_REFERENCED_REFFLOOR_FRAC");
      refFloorFrac = e ? atof(e) : 0.01;
    }
    refFloor = refFloorFrac * refRms[p];
    for (k = 0; k < nchan; k++) {
      double refVal = refMean[(size_t)p*nchan + k];
      double sig = pa[(size_t)d*nchan + k];
      if (fabs(refVal) < refFloor) {
        out->spec[(size_t)out->ndump*nchan*npol + p*nchan + k] = NAN;
        continue;
      }
      {
        static double sanityMax = -1.0;
        double result = (sig - refVal) / refVal * tsysP;
        if (sanityMax < 0.0) {
          const char *e = getenv("SDHDF_REFERENCED_SANITY_MAX");
          sanityMax = e ? atof(e) : 50.0;
        }
        if (sanityMax > 0.0 && fabs(result) > sanityMax) {
          out->spec[(size_t)out->ndump*nchan*npol + p*nchan + k] = NAN;
          continue;
        }
        out->spec[(size_t)out->ndump*nchan*npol + p*nchan + k] = (float)result;
      }
    }
  }
  out->obsParams[out->ndump] = inFile->beam[b].bandData[i].astro_obsHeader[d];
  out->ndump++;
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
  int b, i, nBandOut;
  char resolvedOutPath[1024];
  char args[MAX_ARGLEN] = "";

  sdhdf_storeArguments(args, MAX_ARGLEN, argc, argv);

  if (argc != 3) {
    fprintf(stderr, "sdhdf_referenced %s\n", VNUM);
    fprintf(stderr, "Usage: %s <in.hdf> <out.hdf | outdir/>\n", argv[0]);
    fprintf(stderr, "  If the 2nd argument is a directory, the output filename is\n"
                     "  auto-generated as <rcvr>_<yymmdd>_<hhmmss>.hdf inside it,\n"
                     "  using the rcvr/utc0 inherited from the input file.\n");
    return 1;
  }

  if (!(inFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct)))) { fprintf(stderr, "ERROR: malloc inFile\n"); return 1; }
  if (!(outFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct)))) { fprintf(stderr, "ERROR: malloc outFile\n"); return 1; }
  sdhdf_initialiseFile(inFile);
  sdhdf_initialiseFile(outFile);

  if (sdhdf_openFile(argv[1], inFile, 1) < 0) { fprintf(stderr, "ERROR: can't open %s\n", argv[1]); return 1; }
  sdhdf_loadMetaData(inFile);
  sdhdf_loadObsHeader(inFile, 1);

  if (inFile->nBeam != 1) {
    fprintf(stderr, "ERROR: nBeam=%d - this tool only handles single-beam"
                     " files for now (matches rpfits2sdhdf.c)\n", inFile->nBeam);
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
  /* rcvr/utc0 are inherited verbatim from the input file rather than
   * re-derived via receiverLookup() here - rpfits2sdhdf.c already resolved
   * them correctly from the raw observation's own start time, and
   * recomputing from this file's (possibly different, post-calibration)
   * first dump could subtly disagree near a receiver-change boundary. */
  strcpy(primaryHeader->rcvr, inFile->primary[0].rcvr);
  strcpy(primaryHeader->telescope, inFile->primary[0].telescope);
  strcpy(primaryHeader->utc0, inFile->primary[0].utc0);
  primaryHeader->nbeam = 1;
  strcpy(primaryHeader->hdr_defn_version, "4.0");
  strcpy(primaryHeader->file_format_version, "4.0");

  {
    int y, mo, d, hh, mi, ss;
    if (sscanf(primaryHeader->utc0, "%d-%d-%dT%d:%d:%d", &y, &mo, &d, &hh, &mi, &ss) == 6) {
      resolveOutputPath(resolvedOutPath, sizeof(resolvedOutPath), argv[2],
                         primaryHeader->rcvr, y, mo, d, hh, mi, ss);
    } else {
      strncpy(resolvedOutPath, argv[2], sizeof(resolvedOutPath)-1);
      resolvedOutPath[sizeof(resolvedOutPath)-1] = '\0';
    }
  }
  sdhdf_openFile(resolvedOutPath, outFile, 3);

  b = 0;  /* single beam */
  nBandOut = 0;
  /* (sig - ref)/ref x Tsys: antenna temperature */
  sdhdf_setAttributeString(dataAttributes, &nDataAttributes, (char *)"UNIT", (char *)"K");
  sdhdf_setAttributeString(freqAttributes, &nFreqAttributes, (char *)"UNIT", (char *)"MHz");

  for (i = 0; i < inFile->beam[b].nBand; i++) {
    int nchan = inFile->beam[b].bandHeader[i].nchan;
    int npol  = inFile->beam[b].bandHeader[i].npol;
    int ndumpIn = inFile->beam[b].bandHeader[i].ndump;
    char *obstype;
    float *tsys;
    double *refSum;      /* [npol][nchan] */
    double refTsysSumX, refTsysSumY;
    long refCount;
    int haveValidRef, inRefBlock;
    double *refMean = NULL;      /* [npol][nchan], valid once haveValidRef */
    double *refRms = NULL;       /* [npol], RMS of refMean[p,:] over channels -
                                   * see near-zero-refVal guard below */
    float refTsysMeanX = 0, refTsysMeanY = 0;
    outbuf_t out;
    int d, p, k, nRefBlocks = 0;
    int *pendingIdx = NULL, pendingCount = 0, pendingCap = 0;

    memset(&out, 0, sizeof(out));

    sdhdf_loadBandData(inFile, b, i, 1);
    obstype = readLegacyObstype(inFile, beamHeader[0].label, inFile->beam[b].bandHeader[i].label, ndumpIn);
    tsys    = readLegacyTsys(inFile, beamHeader[0].label, inFile->beam[b].bandHeader[i].label, ndumpIn);

    refSum = (double *)calloc((size_t)npol * nchan, sizeof(double));
    refMean = (double *)malloc((size_t)npol * nchan * sizeof(double));
    refRms  = (double *)calloc((size_t)npol, sizeof(double));
    refTsysSumX = refTsysSumY = 0.0;
    refCount = 0;
    haveValidRef = 0;
    inRefBlock = 0;

    for (d = 0; d < ndumpIn; d++) {
      char *ot = &obstype[(size_t)d * OBSTYPE_LEN];
      int isPaddle = (strstr(ot, "PA") != NULL) || (strstr(ot, "SL") != NULL);
      int isRef    = !isPaddle && (strstr(ot, "RF") != NULL);

      if (isPaddle) continue;   /* invisible to the block state machine, per pksbandpass.cc */

      /* Real hardware quality flag (rpfits2sdhdf.c's rpflag - off-source/
       * loss-of-sync, matches livedata's own MBFITSreader.cc mechanism),
       * written into SDHDF's real astronomy_data/flags dataset and loaded
       * automatically by sdhdf_loadBandData() above. A flagged dump is
       * dropped entirely - neither contributes to the reference average
       * nor gets calibrated/output - matching livedata's own "Cycle N was
       * completely flagged - dropped" behaviour (pksreader.cc). Only
       * meaningful for files converted after 2026-08-09; older converted
       * files have an all-zero flags dataset (nothing dropped here, same
       * as before this check existed). */
      if (inFile->beam[b].bandData[i].astro_data.flag[(size_t)d*nchan] != 0) continue;

      if (isRef) {
        for (p = 0; p < npol; p++) {
          float *pa = polArr(&inFile->beam[b].bandData[i].astro_data, p);
          for (k = 0; k < nchan; k++)
            refSum[(size_t)p*nchan + k] += pa[(size_t)d*nchan + k];
        }
        refTsysSumX += tsys[(size_t)d*2];
        refTsysSumY += tsys[(size_t)d*2 + 1];
        refCount++;
        inRefBlock = 1;
        continue;
      }

      /* Signal dump - finalize a just-ended reference block first. */
      if (inRefBlock && refCount > 0) {
        for (p = 0; p < npol; p++)
          for (k = 0; k < nchan; k++)
            refMean[(size_t)p*nchan + k] = refSum[(size_t)p*nchan + k] / (double)refCount;
        refTsysMeanX = (float)(refTsysSumX / (double)refCount);
        refTsysMeanY = (float)(refTsysSumY / (double)refCount);
        /* RMS of refMean[p,:] over channels, per pol - used below to guard
         * against a near-zero refVal blowing up (sig-refVal)/refVal.
         * Auto-correlation pols (0/1) are real power, always well clear of
         * zero in practice, so this never fires for them; cross-pol
         * products (p>=2, e.g. Re(AB) for npol==3) are noise-like and
         * genuinely cross zero channel-by-channel, and a channel landing
         * within ~1% of refRms[p] of exact zero turns a normal-sized
         * (sig-refVal) numerator into a huge, physically meaningless
         * spike. Found 2026-08-09 on real P902 SH2-292E CH data: one
         * such channel read -470998 (should be order-unity) after
         * REFERENCED calibration, confirmed via direct inspection of
         * refMean at that exact (dump,pol,chan). */
        for (p = 0; p < npol; p++) {
          double ss = 0.0;
          /* Exclude channel 0 and the last channel - a real, fixed-position
           * DC/edge-channel artifact (confirmed 2026-08-09 on real P902
           * SH2-292E CH data: channel 0's raw cross-pol value reads ~14200
           * against a normal ~1-2 scale everywhere else). RMS is not robust
           * to even one such outlier (squaring amplifies it - one bad
           * channel out of 8193 can still dominate the whole sum), which
           * defeated the very outlier guard this refRms feeds into. Same
           * exclusion already used elsewhere in this codebase for the same
           * reason (rpfits2sdhdf.c's renorm mean, rprenorm.f). */
          for (k = 1; k < nchan - 1; k++) {
            double v = refMean[(size_t)p*nchan + k];
            ss += v*v;
          }
          refRms[p] = sqrt(ss / (double)(nchan - 2));
        }
        haveValidRef = 1;
        nRefBlocks++;
        memset(refSum, 0, (size_t)npol * nchan * sizeof(double));
        refTsysSumX = refTsysSumY = 0.0;
        refCount = 0;
        inRefBlock = 0;
      }

      if (!haveValidRef) {
        /* No reference block finalized yet - buffer this dump's index
         * instead of dropping it (point 4, file header comment). Flushed
         * retroactively against the first reference block once one
         * appears; if none ever does, pendingIdx is simply never flushed -
         * same net effect as the old drop-on-sight behaviour. */
        if (pendingCount >= pendingCap) {
          pendingCap = (pendingCap == 0) ? 32 : pendingCap * 2;
          pendingIdx = (int *)realloc(pendingIdx, pendingCap * sizeof(int));
          if (!pendingIdx) { fprintf(stderr, "ERROR: out of memory growing pending-dump buffer\n"); exit(1); }
        }
        pendingIdx[pendingCount++] = d;
        continue;
      }

      if (pendingCount > 0) {
        int j;
        printf("  %s: recovering %d leading signal dump(s) seen before the first "
               "reference block, calibrated against that first block\n",
               inFile->beam[b].bandHeader[i].label, pendingCount);
        for (j = 0; j < pendingCount; j++)
          calibrateAndAppendDump(inFile, b, i, pendingIdx[j], nchan, npol,
                                  refMean, refTsysMeanX, refTsysMeanY, refRms, &out);
        free(pendingIdx);
        pendingIdx = NULL;
        pendingCount = pendingCap = 0;
      }

      calibrateAndAppendDump(inFile, b, i, d, nchan, npol,
                              refMean, refTsysMeanX, refTsysMeanY, refRms, &out);
    }
    free(pendingIdx);   /* non-NULL only if the band had zero reference blocks */

    printf("%s: %d dumps in, %d reference blocks, %d calibrated dumps out\n",
           inFile->beam[b].bandHeader[i].label, ndumpIn, nRefBlocks, out.ndump);

    if (out.ndump > 0) {
      double *freqAxis = (double *)malloc(sizeof(double) * nchan);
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
      bandHeader[nBandOut].ndump = out.ndump;

      sdhdf_writeObsParams(outFile, bandHeader[nBandOut].label, beamHeader[0].label, 0,
                            out.obsParams, out.ndump, 1, (char *)"4.0");
      sdhdf_writeSpectrumData(outFile, beamHeader[0].label, bandHeader[nBandOut].label, 0, nBandOut,
                               out.spec, freqAxis, 1, nchan, 1, npol, out.ndump, 0,
                               dataAttributes, nDataAttributes, freqAttributes, nFreqAttributes);
      free(freqAxis);
      nBandOut++;
    } else {
      printf("  (skipping %s in output - no calibrated dumps, e.g. a pure calibrator/reference-only scan)\n",
             inFile->beam[b].bandHeader[i].label);
    }

    free(refSum); free(refMean); free(refRms);
    free(obstype); free(tsys);
    free(out.obsParams); free(out.spec);
    sdhdf_releaseBandData(inFile, b, i, 1);
  }

  if (nBandOut == 0) {
    fprintf(stderr, "ERROR: no band produced any calibrated output - nothing to write\n");
    sdhdf_closeFile(inFile);
    sdhdf_closeFile(outFile);
    return 1;
  }

  beamHeader[0].nBand = nBandOut;
  sdhdf_writeBeamHeader(outFile, beamHeader, 1, (char *)"4.0");
  sdhdf_writePrimaryHeader(outFile, primaryHeader);
  /* One call for all bands - sdhdf_writeBandHeader writes a single
   * beam-level table sized at creation time, calling it per-band would
   * overwrite row 0 every time (same bug rpfits2sdhdf.c hit and fixed). */
  sdhdf_writeBandHeader(outFile, bandHeader, beamHeader[0].label, nBandOut, 1, (char *)"4.0");
  sdhdf_writeSoftwareVersions(outFile, softwareVersions);
  /* Append to the input's own inherited history chain (loaded automatically
   * by sdhdf_loadMetaData() above) rather than writing the disconnected
   * single default entry from sdhdf_setMetadataDefaults() - matches
   * sdhdf_modify.c/sdhdf_extractBand.c/sdhdf_calibrate.c's own pattern.
   * Previously this tool silently discarded whatever history came in. */
  sdhdf_addHistory(inFile->history, inFile->nHistory, "sdhdf_referenced",
                    "INSPECTA software for REFERENCED bandpass calibration", args);
  inFile->nHistory++;
  sdhdf_writeHistory(outFile, inFile->history, inFile->nHistory);

  sdhdf_closeFile(inFile);
  sdhdf_closeFile(outFile);

  free(inFile); free(outFile); free(primaryHeader); free(beamHeader); free(bandHeader);
  free(softwareVersions); free(history);

  printf("Done.\n");
  return 0;
}
