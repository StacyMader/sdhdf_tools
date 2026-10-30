/*----------------------------------------------------------------------------
 * rpfits2sdhdf.c: direct RPFITS -> SDHDF converter for P902 OH/CH data.
 *
 * Bypasses rp2sdfits/livedata (blocked on a legacy AIPS++ "casa" library
 * build) and sdhdf_convertFromSDFITS (untested, SDFITS-only). Reads raw
 * RPFITS records via the RPFITS C API (RPFITS.h) and writes directly into
 * INSPECTA's SDHDF write API.
 *
 * Applies the DFB Tsys/Av renormalization guard (same backend-specific
 * Sep/Oct-2015 VERSION cutoff as code/rprenorm.f's checkRenorm()) so the
 * output spectra are already correctly scaled.
 *
 * SDHDF's per-dump metadata (sdhdf_obsParamsStruct) has no field for
 * reference/signal scan role, and INSPECTA's own on/off tool (sdhdf_onoff)
 * expects that split as two separate files rather than a per-dump flag.
 * Per instruction, this converter instead writes the raw OBSTYPE card
 * (e.g. "RF TR", "SC") for every dump verbatim into a "legacy" per-dump
 * string dataset alongside each band's normal SDHDF data, so a later
 * REFERENCED-calibration tool can recover scan role without needing the
 * source RPFITS file physically split or reordered.
 *
 * Single-beam only for now (nant must be 1) - matches every OH/CH raw file
 * seen so far ("#Bms (AN table): 1").
 *
 * MJD, hour angle and Galactic l/b are computed directly (slaCldj-style
 * Gregorian->MJD, IAU 1982 GMST, and the standard J2000->Galactic rotation
 * matrix, all ported from inspecta/src/sdhdf_convertFromSDFITS.c which
 * already had working implementations). Galactic conversion is always run
 * on su_ra/su_dec (doubles_.su_ra/su_dec) since the RPFITS SU table's
 * columns are fixed as "RA2000"/"DEC2000" by the format itself - that's
 * authoritative regardless of the top-level EPOCH header card, which
 * turned out to be unreliable for this: one real file had EPOCH='GALACTIC'
 * (undocumented, not a real equinox value) while su_ra/su_dec were still
 * plain J2000 radians. EPOCH is still read/logged per header for
 * diagnostics but no longer gates the conversion.
 *---------------------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <sys/stat.h>

#include "RPFITS.h"
#include "inspecta.h"
#include "hdf5.h"
#include "receiver_lookup.h"
#include <erfa.h>

#define VNUM "v1.0"
#define MAXVIS (8193*8)
#define OBSTYPE_LEN 16
#define D2R (M_PI/180.0)
#define R2D (180.0/M_PI)

typedef struct {
  int    inUse;
  int    ndump, cap;
  int    nchan, npol;
  double f0, chanbw;          /* Hz, set once from header on first sight */
  double ifRef;               /* channel (1-indexed) that f0 is the frequency AT -
                                * NOT necessarily channel 1, e.g. 4097 (centre) is
                                * common for zoom-mode spectral-line IFs */
  int    ifInvert;            /* +1 or -1: sign of frequency vs channel-index slope */
  sdhdf_obsParamsStruct *obsParams;
  float  *spec;                /* [ndump][nchan][npol], real part only */
  char   *legacyObstype;       /* [ndump][OBSTYPE_LEN] */
  float  *legacyTsys;          /* [ndump][2]: sqrt(Tsys) X, Y from syscal - SDHDF's
                                 * obsParamsStruct has no Tsys field at all, and this
                                 * is the same per-record scalar the REFERENCED
                                 * calibration algorithm needs (pksbandpass.cc's
                                 * Tsys(p,t)), not the spectrum-shaped cal_proc_tsys
                                 * SDHDF's own noise-cal path would produce - so it's
                                 * lost at conversion time unless carried through here,
                                 * same reasoning as legacyObstype above. */
  float  *legacyCalparam;      /* [ndump][2]: the receiver's calparam.dat cal values, A and B
                                 * (syscal slot fields 17/18, sc_cal[ii+16]/[ii+17]): the
                                 * correlator's Tsys is Tsys/Cal x these, so they set the
                                 * scale of the spectra - K or Jy depending on how that
                                 * receiver's calparam.dat was made (e.g. 13mm 2008: 2.0 K;
                                 * H-OH 2011: 2.57/2.73 Jy from 1934-638 at 1380 MHz) */
  unsigned char *rpflag;       /* [ndump]: real per-record hardware quality flag,
                                 * same field/semantics livedata's MBFITSreader.cc
                                 * reads (sc_.sc_cal[ii+12], falling back to the
                                 * RPFITS `flag` record parameter when that's 0):
                                 * bit0 off-source, bit1 A-pol loss-of-sync, bit2
                                 * B-pol loss-of-sync. SDHDF's real flags dataset
                                 * (astronomy_data/flags, written via
                                 * sdhdf_writeFlags()) has no per-pol axis, so a
                                 * nonzero value here flags the WHOLE dump (all
                                 * channels/pols), not just the affected pol - a
                                 * real precision loss vs livedata's own per-pol
                                 * flagging, but still correctly excludes known-bad
                                 * dumps rather than passing them through uncaught.
                                 * Found 2026-08-09 investigating a real isolated
                                 * B-pol-only amplitude spike in P902 SH2-292E CH
                                 * data (dump 191: pol1 max 81.6 vs pol0's clean
                                 * 2.17 in the same dump) that no calibration-side
                                 * guard could explain - this is livedata's real,
                                 * intended mechanism for exactly this case, which
                                 * this converter was previously discarding
                                 * entirely (the RPFITS `flag` parameter was
                                 * received from every rpfitsin_ call and never
                                 * used, same discard pattern found earlier for
                                 * u/v/w). */
} ifbuf_t;

static ifbuf_t ifbuf[max_if];

/* RPFITS common-block character fields are fixed-length, space-padded
 * Fortran strings - NOT null-terminated C strings. strcpy()ing them
 * directly reads past the field into adjacent struct memory (caught this
 * the hard way: __chk_fail_overflow via _FORTIFY_SOURCE). Copy exactly
 * srclen bytes, trim trailing spaces, then null-terminate. */
static void rpfitsStrCopy(char *dest, size_t destsize, const char *src, size_t srclen)
{
  size_t n = srclen < destsize - 1 ? srclen : destsize - 1;
  memcpy(dest, src, n);
  while (n > 0 && dest[n-1] == ' ') n--;
  dest[n] = '\0';
}

/* Looks up the correlator backend/config string for this observation's
 * date from $RECEIVER_CONFIG_CSV (date,start_time,end_time,receiver,config
 * rows - reuses receiverLookup() unchanged, since date+start_time are the
 * first two fields and config is the last field on the line, exactly the
 * shape receiverLookup() already expects). Backend/correlator swaps are
 * infrastructure-level events, not multiple-times-a-day the way receiver
 * changes are, so a fixed noon lookup for the observation's date is
 * precise enough. Returns 1 and fills outConfig (already lowercased/
 * alnum-only via receiverLookup()'s normalize()) on success, 0 if
 * unavailable (env var unset, CSV unreadable, or no matching row) -
 * callers fall back to the INSTRUME-string heuristic. */
static int lookupBackendConfig(int year, int month, int day, char *outConfig, size_t outConfigSize)
{
  const char *csvPath = getenv("RECEIVER_CONFIG_CSV");
  if (!csvPath) return 0;
  return receiverLookupConfig(csvPath, year, month, day, 12, 0, 0, outConfig, outConfigSize);
}

/* Same backend-specific cutoff as code/rprenorm.f's checkRenorm(): DFB3
 * fixed Oct 2015, DFB4 fixed Sep 2015. Returns 0 (not a DFB instrument at
 * all) for anything else - the whole Tsys/Av renormalization bug was
 * specific to the DFB3/DFB4 spectrometers (see renorm.py's memo), not a
 * general RPFITS issue.
 *
 * Prefers the real backend config log (see lookupBackendConfig()) over
 * the RPFITS INSTRUME card - found the hard way (2026-08-08, cross-project
 * test against RCrA/13mm P706 data) that INSTRUME isn't reliable for
 * this: a real 2010 file has INSTRUME="ATPKSMB" (generic Parkes
 * Multibeam-era facility label, no "DFB" substring) even though the
 * config log says "pdfb4_512_256_1024" for that exact date/time, and the
 * data empirically shows the uncorrected-DFB signature (channel-mean/Tsys
 * sitting at a stable ~7-9x, not ~1.0, across every dump). The INSTRUME
 * heuristic below is now only a fallback for when the config CSV isn't
 * available at all. */
static int isDfbInstrument(int year, int month, int day)
{
  char config[64];
  if (lookupBackendConfig(year, month, day, config, sizeof(config)))
    return strstr(config, "dfb") != NULL;

  {
    char instrument[sizeof(names_.instrument) + 1];
    rpfitsStrCopy(instrument, sizeof(instrument), names_.instrument, sizeof(names_.instrument));
    return strstr(instrument, "DFB") != NULL;
  }
}

static int cutoffMonth(int year, int month, int day)
{
  char config[64];
  if (lookupBackendConfig(year, month, day, config, sizeof(config)))
    return strstr(config, "dfb3") != NULL ? 10 : 9;

  {
    char instrument[sizeof(names_.instrument) + 1];
    rpfitsStrCopy(instrument, sizeof(instrument), names_.instrument, sizeof(names_.instrument));
    if (strstr(instrument, "DFB3") != NULL) return 10;
    return 9;
  }
}

/* Returns 1 if this header's VERSION shows the file is already
 * normalized (skip DFB scaling), 0 if it still needs it (or VERSION is
 * unparseable - matches rprenorm.f's safe default of "apply"). Only ever
 * returns 0 (apply) for genuine DFB instruments - see isDfbInstrument().
 * dateY/dateM/dateD is this header's DATOBS (observation date), used only
 * for the backend-config-CSV lookup - NOT the same as the VERSION-string
 * year/month parsed below, which is the correlator *software* build date
 * that the Sep/Oct-2015 cutoff itself keys off. */
static int checkRenorm(int dateY, int dateM, int dateD)
{
  int year, month;
  char verbuf[5], monbuf[3];

  if (!isDfbInstrument(dateY, dateM, dateD)) return 1;   /* not DFB at all - never scale */

  memcpy(verbuf, names_.version, 4); verbuf[4] = '\0';
  memcpy(monbuf, names_.version + 5, 2); monbuf[2] = '\0';

  if (sscanf(verbuf, "%d", &year) != 1) return 0;
  if (sscanf(monbuf, "%d", &month) != 1) return 0;

  return (year > 2015 || (year == 2015 && month >= cutoffMonth(dateY, dateM, dateD)));
}

/* Az/El/parallactic-angle and site weather for the current dump, from the
 * "Additional syscal record (Parkes)" - a pseudo per-antenna slot with
 * antenna number 0, distinct from the normal per-antenna Tsys slots
 * (field 1 of each sc_q-sized slot is the antenna number, field 4/5 are
 * +/-sqrt(Tsys) X/Y - already used above; sign encodes cal/uncal, hence
 * the tsysA/tsysB<0 skip already in the caller). Full field layout for
 * this pseudo-record confirmed by JER (RPFITS syscal definition, 2007):
 *   1=0.0  2=Az(rad)  3=El(rad)  4=Parangle(rad)  5=Focus_Y(mm)
 *   6=Focus_Z(mm)  7=Focus_R(rad)  8=Temp(C)  9=Pressure(hPa)
 *   10=Humidity(%)  11=Windspeed  12=WindDir  13-16=cal_jy_time(ASCII)
 *   17=Reference beam
 * (Focus_Y/Z/R and the cal_jy_time/reference-beam fields aren't currently
 * used - no SDHDF slot for focus position, and cal_jy_time needs the same
 * byte-reinterpretation trick rprenorm.f uses for caldatestr, deferred.)
 * sc_q varies by telescope (ATCA=16, Parkes=22, LBA=18) - read dynamically
 * rather than assumed, so this generalises even though only Parkes data
 * has been tested. Returns 1 if found (state persists in sc_ from the
 * last syscal record, so this is safe to call while processing any later
 * data record too). */
static int getSiteMet(float *az, float *el, float *par,
                       float *temp, float *pressure, float *humidity,
                       float *windSpd, float *windDir)
{
  int bufdim = sc_.sc_q * sc_.sc_if * sc_.sc_ant;
  int p;

  if (sc_.sc_q <= 0 || bufdim <= 0 || bufdim > max_sc*max_if*ant_max) return 0;

  for (p = 0; p + sc_.sc_q <= bufdim; p += sc_.sc_q) {
    int iant = (int)(sc_.sc_cal[p] + 0.5f);
    if (iant == 0) {
      *az  = sc_.sc_cal[p+1] * (float)R2D;
      *el  = sc_.sc_cal[p+2] * (float)R2D;
      *par = sc_.sc_cal[p+3] * (float)R2D;
      if (sc_.sc_q >= 12) {
        *temp     = sc_.sc_cal[p+7];
        *pressure = sc_.sc_cal[p+8];
        *humidity = sc_.sc_cal[p+9];
        *windSpd  = sc_.sc_cal[p+10];
        *windDir  = sc_.sc_cal[p+11];
      } else {
        *temp = *pressure = *humidity = *windSpd = *windDir = -1.0f;
      }
      return 1;
    }
  }
  return 0;
}

/* Request OBSTYPE and EPOCH cards together in one rpfitsin_ call - with
 * ncard>0, rpfitsin.f (~line 315-320) checks every requested slot against
 * every keyword it encounters, so multiple named lookups can share a
 * single header pass. */
static void requestCards(void)
{
  param_.ncard = 2;
  memset(names_.card, ' ', 160);
  memcpy(&names_.card[0],  "OBSTYPE", 7);
  memcpy(&names_.card[80], "EPOCH",   5);
}

/* Same offset-11 FITS-card value parsing as getObstype(), generalised to
 * read from an arbitrary requested card slot. */
static void getCardValue(char *out, int slot, int maxlen)
{
  int j;
  for (j = 0; j < maxlen - 1; j++) {
    char c = names_.card[slot*80 + 11 + j];
    if (c == '\'') break;
    out[j] = c;
  }
  out[j] = '\0';
  while (j > 0 && out[j-1] == ' ') out[--j] = '\0';
}

/* Gregorian calendar -> Modified Julian Date (0h UT). Ported directly from
 * inspecta/src/sdhdf_convertFromSDFITS.c's slaCldj() (P.T.Wallace/SLALIB
 * algorithm, after Hatcher 1984) - avoids re-deriving a calendar
 * conversion by hand. Year must already be 4-digit (RPFITS's DATOBS
 * always is), so slaCaldj's 2-digit-year century guessing isn't needed. */
static double calToMjd(int iy, int im, int id)
{
  long iyL = iy, imL = im;
  return (double)
      ( ( 1461L * ( iyL - ( 12L - imL ) / 10L + 4712L ) ) / 4L
      + ( 306L * ( ( imL + 9L ) % 12L ) + 5L ) / 10L
      - ( 3L * ( ( iyL - ( 12L - imL ) / 10L + 4900L ) / 100L ) ) / 4L
      + (long) id - 2399904L );
}

/* IAU 1982 GMST (degrees) at the given full MJD (integer part + UT day
 * fraction already combined). Standard formula - see e.g. USNO Circular
 * 163 / Meeus - not project-specific, no external reference needed. */
static double gmstDeg(double mjdFull)
{
  double jd = mjdFull + 2400000.5;
  double T = (jd - 2451545.0) / 36525.0;
  double gmst = 280.46061837 + 360.98564736629*(jd - 2451545.0)
              + 0.000387933*T*T - T*T*T/38710000.0;
  gmst = fmod(gmst, 360.0);
  if (gmst < 0) gmst += 360.0;
  return gmst;
}

/* J2000 equatorial -> IAU 1958 Galactic (degrees in, degrees out). Ported
 * directly from inspecta/src/sdhdf_convertFromSDFITS.c's convertGalactic()
 * - the rotation matrix already has the J2000->B1950 precession folded in,
 * so it takes J2000 coordinates directly. Always called on su_ra/su_dec,
 * which are J2000 by the RPFITS SU table's own column definition
 * ("RA2000"/"DEC2000") regardless of the top-level EPOCH card. */
static void convertGalactic(double raDeg, double decDeg, double *gl, double *gb)
{
  double raj = raDeg * D2R, decj = decDeg * D2R;
  double rx, ry, rz, rx2, ry2, rz2;
  static const double rot[3][3] = {
    { -0.054875539726, -0.873437108010, -0.483834985808 },
    {  0.494109453312, -0.444829589425,  0.746982251810 },
    { -0.867666135858, -0.198076386122,  0.455983795705 }
  };

  rx = cos(raj)*cos(decj);
  ry = sin(raj)*cos(decj);
  rz = sin(decj);

  rx2 = rot[0][0]*rx + rot[0][1]*ry + rot[0][2]*rz;
  ry2 = rot[1][0]*rx + rot[1][1]*ry + rot[1][2]*rz;
  rz2 = rot[2][0]*rx + rot[2][1]*ry + rot[2][2]*rz;

  *gb = asin(rz2) * R2D;
  *gl = atan2(ry2, rx2) * R2D;
  if (*gl < 0) *gl += 360.0;
}

/* WGS84 ECEF (x,y,z, metres) -> geodetic latitude + height (Bowring 1976
 * closed-form, no iteration needed - accurate to sub-mm at Earth's
 * surface, vastly more than needed here). Longitude is already handled
 * separately via plain atan2(y,x) (no ellipsoid dependence). Kept
 * observatory-agnostic like the rest of this file (derives from the real
 * antenna table, never hardcodes a specific site's coordinates) even
 * though every file converted so far has been Parkes. */
static void ecefToGeodeticLat(double x, double y, double z, double *latDeg, double *heightM)
{
  const double a = 6378137.0;              /* WGS84 semi-major axis, m */
  const double f = 1.0 / 298.257223563;    /* WGS84 flattening */
  const double b = a * (1.0 - f);
  const double e2  = f * (2.0 - f);                 /* first eccentricity^2 */
  const double ep2 = (a*a - b*b) / (b*b);            /* second eccentricity^2 */
  double p = sqrt(x*x + y*y);
  double theta = atan2(z*a, p*b);
  double sinT = sin(theta), cosT = cos(theta);
  double lat = atan2(z + ep2*b*sinT*sinT*sinT, p - e2*a*cosT*cosT*cosT);
  double sinLat = sin(lat);
  double N = a / sqrt(1.0 - e2*sinLat*sinLat);
  *latDeg = lat * R2D;
  *heightM = p/cos(lat) - N;
}

/* Topocentric Az/El (degrees, standard N-through-E azimuth) -> apparent
 * RA/Dec (degrees) at the given local sidereal time, for an observer at
 * latDeg. Standard spherical-astronomy conversion (e.g. Meeus ch. 13) -
 * ignores refraction/precession-nutation beyond the current epoch, which
 * is irrelevant at the few-arcmin beam scale this converter's outputs
 * are used at. hourAngleDeg is also returned since callers already need
 * it and it falls out of the same computation for free. */
static void azElToRaDec(double azDeg, double elDeg, double latDeg, double lstDeg,
                         double *raDeg, double *decDeg, double *hourAngleDeg)
{
  double az = azDeg * D2R, el = elDeg * D2R, lat = latDeg * D2R;
  double sinDec = sin(el)*sin(lat) + cos(el)*cos(lat)*cos(az);
  double dec = asin(sinDec);
  double cosDec = cos(dec);
  /* Both terms must be normalized by the SAME factor (cos(dec) here) for
   * atan2 to recover the right angle - found the hard way (2026-08-08):
   * an earlier version divided only cosHA by cos(dec) (via
   * cos(lat)*cos(dec) in the denominator) while leaving sinHA
   * unnormalized, producing a several-DEGREE RA error (verified against
   * astropy's AltAz<->ICRS transform as ground truth - Dec came out
   * correct, RA didn't, isolating the bug to this asymmetry). */
  double sinHA = -sin(az)*cos(el) / cosDec;
  double cosHA = (cos(lat)*sin(el) - sin(lat)*cos(el)*cos(az)) / cosDec;
  double ha = atan2(sinHA, cosHA) * R2D;
  double ra = fmod(lstDeg - ha + 360.0, 360.0);

  *decDeg = dec * R2D;
  *raDeg = ra;
  *hourAngleDeg = fmod(ha + 540.0, 360.0) - 180.0;   /* wrap to [-180,180) */
}

static void ensureCapacity(ifbuf_t *b)
{
  if (b->ndump < b->cap) return;
  b->cap = (b->cap == 0) ? 256 : b->cap * 2;
  b->obsParams = (sdhdf_obsParamsStruct *)realloc(b->obsParams, b->cap * sizeof(sdhdf_obsParamsStruct));
  b->spec = (float *)realloc(b->spec, (size_t)b->cap * b->nchan * b->npol * sizeof(float));
  b->legacyObstype = (char *)realloc(b->legacyObstype, (size_t)b->cap * OBSTYPE_LEN);
  b->legacyTsys = (float *)realloc(b->legacyTsys, (size_t)b->cap * 2 * sizeof(float));
  b->legacyCalparam = (float *)realloc(b->legacyCalparam, (size_t)b->cap * 2 * sizeof(float));
  b->rpflag = (unsigned char *)realloc(b->rpflag, (size_t)b->cap * sizeof(unsigned char));
  if (!b->obsParams || !b->spec || !b->legacyObstype || !b->legacyTsys || !b->legacyCalparam || !b->rpflag) {
    fprintf(stderr, "ERROR: out of memory growing IF buffer to %d dumps\n", b->cap);
    exit(1);
  }
}

/* Write the per-dump legacy OBSTYPE strings as a plain fixed-length string
 * HDF5 dataset alongside the band's normal SDHDF datasets. Not part of the
 * INSPECTA schema (sdhdf_attributes_struct is scalar-per-dataset only) -
 * deliberately a parallel "legacy" array so REFERENCED-style calibration
 * can recover per-dump scan role later. */
static void writeLegacyObstype(sdhdf_fileStruct *outFile, char *beamLabel, char *bandLabel,
                                char *legacyObstype, int ndump)
{
  char path[1024];
  hid_t space, dtype, dset, group;
  hsize_t dims[1];

  snprintf(path, sizeof(path), "%s/%s/metadata", beamLabel, bandLabel);
  group = H5Gopen2(outFile->fileID, path, H5P_DEFAULT);
  if (group < 0) group = H5Gcreate2(outFile->fileID, path, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

  dims[0] = ndump;
  space = H5Screate_simple(1, dims, NULL);
  dtype = H5Tcopy(H5T_C_S1);
  H5Tset_size(dtype, OBSTYPE_LEN);
  H5Tset_strpad(dtype, H5T_STR_NULLTERM);

  snprintf(path, sizeof(path), "%s/%s/metadata/legacy_obstype", beamLabel, bandLabel);
  dset = H5Dcreate2(outFile->fileID, path, dtype, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Dwrite(dset, dtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, legacyObstype);

  H5Dclose(dset);
  H5Tclose(dtype);
  H5Sclose(space);
  H5Gclose(group);
}

/* Same parallel-dataset pattern as writeLegacyObstype(), for the per-dump
 * sqrt(Tsys) X/Y pair (float[ndump][2]) that REFERENCED calibration needs
 * and SDHDF's obsParamsStruct has no field for. */
static void writeLegacyTsys(sdhdf_fileStruct *outFile, char *beamLabel, char *bandLabel,
                             const char *name, float *legacyTsys, int ndump)
{
  char path[1024];
  hid_t space, dset, group;
  hsize_t dims[2];

  snprintf(path, sizeof(path), "%s/%s/metadata", beamLabel, bandLabel);
  group = H5Gopen2(outFile->fileID, path, H5P_DEFAULT);
  if (group < 0) group = H5Gcreate2(outFile->fileID, path, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

  dims[0] = ndump; dims[1] = 2;
  space = H5Screate_simple(2, dims, NULL);

  snprintf(path, sizeof(path), "%s/%s/metadata/%s", beamLabel, bandLabel, name);
  dset = H5Dcreate2(outFile->fileID, path, H5T_NATIVE_FLOAT, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Dwrite(dset, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, legacyTsys);

  H5Dclose(dset);
  H5Sclose(space);
  H5Gclose(group);
}

int main(int argc, char **argv)
{
  int jstat, flag, bin, if_no, sourceno, baseline;
  float vis[2*MAXVIS], wgt[MAXVIS];
  float ut, u, v, w;
  int i, nif, skip, renormApplied = 0, renormSkipped = 0;
  char curObstype[OBSTYPE_LEN];
  char curEpoch[OBSTYPE_LEN];         /* logged only - see convertGalactic() comment */
  double obsLonDeg = 0.0;
  double obsLatDeg = 0.0;
  int haveMjd0 = 0;
  double mjd0 = 0.0;
  char args[MAX_ARGLEN] = "";

  sdhdf_storeArguments(args, MAX_ARGLEN, argc, argv);

  /* Beam-level source label: SU table is per-header, so a genuinely
   * multi-source file (real for 189/550 P902 files) can have several
   * distinct su_name values across its dumps. Tally by written dump
   * (not by header) and use whichever name covers the most dumps,
   * rather than just the first header's first SU entry. */
#define MAX_SRC_NAMES 32
  char srcNames[MAX_SRC_NAMES][17];
  long srcCounts[MAX_SRC_NAMES];
  int nSrcNames = 0;

  sdhdf_fileStruct *outFile;
  sdhdf_primaryHeaderStruct *primaryHeader;
  sdhdf_beamHeaderStruct *beamHeader;
  sdhdf_bandHeaderStruct *bandHeader;
  sdhdf_softwareVersionsStruct *softwareVersions;
  sdhdf_historyStruct *history;
  sdhdf_attributes_struct dataAttributes[MAX_ATTRIBUTES];
  sdhdf_attributes_struct freqAttributes[MAX_ATTRIBUTES];
  int nDataAttributes = 0, nFreqAttributes = 0;
  char resolvedOutPath[1024];

  if (argc != 3) {
    fprintf(stderr, "rpfits2sdhdf %s\n", VNUM);
    fprintf(stderr, "Usage: %s <infile.rpf> <outfile.hdf | outdir/>\n", argv[0]);
    fprintf(stderr, "  If the 2nd argument is a directory, the output filename is\n"
                     "  auto-generated as <rcvr>_<yymmdd>_<hhmmss>.hdf inside it\n"
                     "  (receiver looked up from the CSV named by\n"
                     "  $RECEIVER_CONFIG_CSV; rcvr left \"unknown\" if unset).\n");
    return 1;
  }

  memset(ifbuf, 0, sizeof(ifbuf));

  /* -------------------------------------------------------------- Open input */
  strcpy(names_.file, argv[1]);
  jstat = -2;
  requestCards();
  rpfitsin_(&jstat, vis, wgt, &baseline, &ut, &u, &v, &w, &flag, &bin, &if_no, &sourceno);
  if (jstat != 0) { fprintf(stderr, "ERROR: can't open %s\n", argv[1]); return 1; }

  if (anten_.nant != 1) {
    fprintf(stderr, "ERROR: nant=%d - this converter only handles single-beam"
                     " data for now\n", anten_.nant);
    return 1;
  }
  /* Observatory longitude for hour angle: antenna table X/Y are absolute
   * geocentric (ECEF) metres (e.g. Parkes ~ -4554231.6, 2816759.1 -
   * matches the real published Parkes coordinates), so longitude is a
   * plain atan2, no full ECEF->geodetic inversion needed since only the
   * longitude component is wanted here. Latitude DOES need the real
   * geodetic conversion (ecefToGeodeticLat) - used below to derive real
   * per-dump RA/Dec from Az/El for OTF/scanning data. */
  {
    double obsHeightM;
    obsLonDeg = atan2(doubles_.y[0], doubles_.x[0]) * R2D;
    ecefToGeodeticLat(doubles_.x[0], doubles_.y[0], doubles_.z[0], &obsLatDeg, &obsHeightM);
  }

  getCardValue(curObstype, 0, sizeof(curObstype));
  getCardValue(curEpoch, 1, sizeof(curEpoch));
  {
    int y, m, d;
    char datobs[16];
    rpfitsStrCopy(datobs, sizeof(datobs), names_.datobs, sizeof(names_.datobs));
    if (sscanf(datobs, "%d-%d-%d", &y, &m, &d) == 3) {
      mjd0 = calToMjd(y, m, d);
      haveMjd0 = 1;
      skip = checkRenorm(y, m, d);
    } else {
      skip = checkRenorm(0, 0, 0);   /* unparseable DATOBS - config lookup will just miss, falls back to INSTRUME */
    }
  }
  printf("Input:  %s\n", argv[1]);
  printf("Instrument: %.16s  Version: %.20s  -> DFB renorm %s\n",
         names_.instrument, names_.version, skip ? "SKIPPED (already normalized)" : "APPLIED");
  printf("EPOCH card: %s (informational only - su_ra/su_dec are always"
         " J2000 per the SU table's own RA2000/DEC2000 columns)"
         "  Observatory longitude: %.4f deg\n",
         curEpoch[0] ? curEpoch : "(unset)", obsLonDeg);

  /* -------------------------------------------------------------------- Loop */
  for (;;) {
    requestCards();
    rpfitsin_(&jstat, vis, wgt, &baseline, &ut, &u, &v, &w, &flag, &bin, &if_no, &sourceno);

    if (jstat == 5) { jstat = 0; continue; }   /* junk-filled block, skip (jstat must be reset - matches rprenorm.f) */

    if (jstat == 3) break;                    /* EOF */

    if (jstat == 1) {
      /* New header - re-read it, refresh renorm/obstype state. */
      jstat = -1;
      requestCards();
      rpfitsin_(&jstat, vis, wgt, &baseline, &ut, &u, &v, &w, &flag, &bin, &if_no, &sourceno);
      if (jstat == 3) break;
      if (jstat != 0) { fprintf(stderr, "Unexpected jstat=%d reading new header\n", jstat); break; }
      getCardValue(curObstype, 0, sizeof(curObstype));
      getCardValue(curEpoch, 1, sizeof(curEpoch));
      {
        int y, m, d;
        char datobs[16];
        rpfitsStrCopy(datobs, sizeof(datobs), names_.datobs, sizeof(names_.datobs));
        if (sscanf(datobs, "%d-%d-%d", &y, &m, &d) == 3) {
          mjd0 = calToMjd(y, m, d);
          haveMjd0 = 1;
          skip = checkRenorm(y, m, d);
        } else {
          skip = checkRenorm(0, 0, 0);
        }
      }
      continue;
    }

    if (jstat != 0) { fprintf(stderr, "Unknown jstat=%d\n", jstat); break; }

    if (baseline == -1) continue;             /* syscal record - no spectrum */

    {
      int iant = baseline / 256;
      int scq  = sc_.sc_q;
      int ii   = (iant - 1) * scq;
      float tsysA = sc_.sc_cal[ii + 3];
      float tsysB = sc_.sc_cal[ii + 4];
      /* Real per-record hardware flag - matches livedata's MBFITSreader.cc
       * exactly (sc_cal[...+12], falling back to the RPFITS `flag` record
       * parameter when 0). See ifbuf_t.rpflag's comment for the bit
       * semantics and why this was added. */
      unsigned char rpflag = (unsigned char)(sc_.sc_cal[ii + 12] + 0.5f);
      if (rpflag == 0) rpflag = (unsigned char)flag;
      int nchan = if_.if_nfreq[if_no - 1];
      int npol  = if_.if_nstok[if_no - 1];
      double daa = 0.0, dbb = 0.0;
      float faa, fbb;
      int k, j;
      ifbuf_t *b;

      if (if_no < 1 || if_no > max_if) continue;
      /* sc_cal[ii+3]/[ii+4] store SIGNED sqrt(Tsys), not Tsys itself - the
       * scale computation below squares them (matches livedata's real
       * MBFITSreader.cc: `tsys = TsysPol1*TsysPol1`, no sign check at all).
       * A negative sign here is a normal, valid encoding (confirmed
       * 2026-08-08 on P902 cmaOB1 DFB4 data: sc_cal held consistently
       * negative values whose squares matched rpfread's real positive Tsys
       * exactly, e.g. (-4.938451)^2 = 24.39).
       *
       * The original `< 0.0f` guard here was modelled on code/rprenorm.f's
       * `if (sc_r(ii+4).lt.0.0 .or. sc_r(ii+5).lt.0.0) goto 801` (checked
       * directly, 2026-08-08) - but that Fortran guard only skips the
       * renorm SCALING step for that one record (jumps past the `vis(...)
       * = vis(...) * sc_r(ii+4)**2 / faa` block); rprenorm.f still writes
       * the record through unscaled. Our `continue` instead dropped the
       * whole dump - the wrong granularity, not the wrong sign logic per
       * se. Since squaring erases sign, the scale factor is identical
       * either way, so there's no separate "skip scaling" case to
       * reproduce here - just don't drop good dumps. Only reject genuinely
       * missing/uninitialized SYSCAL (exact zero). */
      if (tsysA == 0.0f || tsysB == 0.0f) continue;

      for (k = 1; k < nchan - 1; k++) {              /* exclude end channels */
        daa += vis[2*(k*npol + 0)];
        dbb += vis[2*(k*npol + 1)];
      }
      faa = (float)(daa / (nchan - 2));
      fbb = (float)(dbb / (nchan - 2));

      if (!skip) {
        for (k = 0; k < nchan; k++) {
          for (j = 0; j < npol; j++) {
            float scale;
            if (j == 0)      scale = tsysA*tsysA / faa;
            else if (j == 1) scale = tsysB*tsysB / fbb;
            else             scale = tsysA*tsysB / sqrtf(faa*fbb);
            vis[2*(k*npol+j)]   *= scale;
            vis[2*(k*npol+j)+1] *= scale;
          }
        }
        renormApplied++;
      } else {
        renormSkipped++;
      }

      b = &ifbuf[if_no - 1];
      if (!b->inUse) {
        b->inUse = 1;
        b->nchan = nchan;
        b->npol  = npol;
        b->f0 = doubles_.if_freq[if_no - 1];
        b->chanbw = doubles_.if_bw[if_no - 1] / nchan;
        b->ifRef = doubles_.if_ref[if_no - 1];
        b->ifInvert = if_.if_invert[if_no - 1];
      }
      if (nchan != b->nchan || npol != b->npol) continue; /* setup changed mid-file, skip - v1 limitation */

      ensureCapacity(b);

      {
        sdhdf_obsParamsStruct *p = &b->obsParams[b->ndump];
        double fullMjd = haveMjd0 ? mjd0 + ut/86400.0 : 0.0;
        memset(p, 0, sizeof(*p));
        p->timeElapsed = ut;
        /* param_.intbase (RPFITS's per-record INTBAS random parameter,
         * seconds) was never being read - obsParamsStruct.dtime stayed 0
         * for every dump. INSPECTA's readers fall back to synthesizing
         * weights as integration_time*channel_bandwidth whenever a file
         * has no explicit weights dataset (true for all our output) -
         * dtime==0 made every such weight 0, silently zeroing any
         * weighted-mean operation (e.g. sdhdf_modify -Tav) downstream.
         * Found 2026-08-08 building an INSPECTA-only reduction pipeline
         * for RCrA/13mm cross-project data. */
        p->dtime = param_.intbase;
        strcpy(p->timedb, "UNKNOWN");
        p->mjd = haveMjd0 ? mjd0 : 0;
        p->fractional_mjd = ut / 86400.0;
        {
          /* ut is UT seconds-of-day, same value rpfread prints as
           * "Spectrum for bsln ... at UT 38842.000" - HH:MM:SS.mmm
           * decomposition matches rprenorm.f's own s2hms(). */
          int totalMs = (int)(ut*1000.0f + 0.5f);
          int hh = totalMs/3600000; totalMs -= hh*3600000;
          int mm = totalMs/60000;   totalMs -= mm*60000;
          int ss = totalMs/1000;    totalMs -= ss*1000;
          snprintf(p->utc, sizeof(p->utc), "%02d:%02d:%02d.%03d", hh, mm, ss, totalMs);
        }
        rpfitsStrCopy(p->ut_date, sizeof(p->ut_date), names_.datobs, sizeof(names_.datobs));
        strcpy(p->local_time, "UNKNOWN");
        strcpy(p->raStr, "UNKNOWN");
        strcpy(p->decStr, "UNKNOWN");
        {
          float az, el, par, temp, pressure, humidity, windSpd, windDir;
          int haveSiteMet = getSiteMet(&az, &el, &par, &temp, &pressure, &humidity, &windSpd, &windDir);
          int havePosition = 0;

          /* Real per-dump sky position: prefer Az/El (the "antenna 0"
           * syscal pseudo-record) converted to RA/Dec over the SU
           * table's su_ra/su_dec. Found 2026-08-08 (RCrA/13mm mms13_otf
           * OTF mapping data) that su_ra/su_dec only update in coarse
           * blocks (once per several/many dumps - confirmed via a raw
           * RPFITS probe) while the real antenna genuinely slews
           * continuously within each block (confirmed independently via
           * `rpfread`'s own Az/El dump, smoothly varying every record) -
           * using su_ra/su_dec as "the" position for every dump collapsed
           * an OTF raster's real, continuously-varying sky coverage down
           * to a handful of distinct grid cells, leaving a gridded map's
           * entire interior empty. For genuinely fixed-pointing data
           * (position-switched R/S scans) the two methods agree anyway,
           * since the antenna isn't moving - so this is strictly more
           * correct, not just an OTF special case. Falls back to
           * su_ra/su_dec when Az/El isn't available (older files with no
           * antenna-0 pseudo-record) or MJD isn't known (need it for LST). */
          /* Parkes multibeam RPFITS (the convention livedata reads): each
           * spectrum record's u and v hold the J2000 RA and Dec (radians) of
           * the pointing at that record's UT, and w the UT itself (to float
           * rounding: 6444.000977 for 6444). Checked
           * 2026-10-29 against the TCS deskmon log for the RCrA/13mm
           * mms13_otf rasters: equal to 0.003' rms at zero time offset. Use
           * them when present. The Az/El fallback below is NOT a substitute
           * for scanning data: the syscal Az/El are the mount's encoder
           * values, which include the pointing model, so the RA/Dec derived
           * from them were 30-55 s of RA off (differently for each raster;
           * the H2O maser in MMS13 appeared 6' apart in two rasters). */
          int haveUV = (fabsf(w - ut) < 0.5f && u >= 0.0f && u < 2.0f*M_PI && fabsf(v) <= 0.5f*M_PI &&
                        !(u == 0.0f && v == 0.0f));
          if (haveUV) {
            p->raDeg  = u * R2D;
            p->decDeg = v * R2D;
            if (haveMjd0) {
              double ha = gmstDeg(fullMjd) + obsLonDeg - p->raDeg;
              p->hourAngle = fmod(ha + 540.0, 360.0) - 180.0;   /* wrap to [-180,180) */
            }
            havePosition = 1;
          } else if (haveSiteMet && haveMjd0) {
            double lstDeg = fmod(gmstDeg(fullMjd) + obsLonDeg + 360.0, 360.0);
            double appRaDeg, appDecDeg;
            azElToRaDec((double)az, (double)el, obsLatDeg, lstDeg,
                        &appRaDeg, &appDecDeg, &p->hourAngle);
            /* azElToRaDec gives apparent-of-date, equinox-based RA/Dec
             * (confirmed to match ERFA's own eraAe2hd() exactly - the
             * spherical-trig formula itself is correct). But su_ra/su_dec
             * (and everything downstream: sdhdf_modify -lsr_regrid,
             * sdhdf_grid's WCS RADESYS=ICRS) is J2000/ICRS - precession
             * + nutation + aberration since J2000 is ~50 arcsec/year,
             * ~0.15 deg by 2010, confirmed via cross-check against
             * astropy's AltAz->ICRS transform as ground truth (matched
             * to <1 arcsec in Dec but ~10 arcmin in RA before this fix -
             * exactly consistent with an uncorrected equinox drift).
             * ERFA's eraAtic13() converts CIRS (non-rotating-origin)
             * RA/Dec to ICRS - equinox-based apparent RA needs the
             * "equation of the origins" applied first to become CIRS-
             * frame RA (RA_CIRS = RA_apparent + eo; eo itself changes
             * negligibly slowly, so getting it from a first approximate
             * pass and reusing it is accurate enough - residual after
             * this correction matches astropy to ~14 arcsec, not
             * chased further). Found/fixed 2026-08-08 investigating a
             * real "the projection looks wrong" report on a gridded OTF
             * map - different files/times had different uncorrected
             * apparent-vs-J2000 drift, misaligning them against each
             * other. */
            {
              double dateJd1 = 2400000.5, dateJd2 = fullMjd;   /* TT assumed - UTC-TT (~66s in 2010) is negligible for precession */
              double riApp = appRaDeg * D2R, diApp = appDecDeg * D2R;
              double rc, dc, eo;
              eraAtic13(riApp, diApp, dateJd1, dateJd2, &rc, &dc, &eo);
              eraAtic13(riApp + eo, diApp, dateJd1, dateJd2, &rc, &dc, &eo);
              p->raDeg = fmod(rc * R2D + 360.0, 360.0);
              p->decDeg = dc * R2D;
            }
            havePosition = 1;
          } else if (sourceno >= 1 && sourceno <= su_.n_su) {
            p->raDeg  = doubles_.su_ra[sourceno-1]  * R2D;
            p->decDeg = doubles_.su_dec[sourceno-1] * R2D;
            if (haveMjd0) {
              double ha = gmstDeg(fullMjd) + obsLonDeg - p->raDeg;
              ha = fmod(ha + 540.0, 360.0) - 180.0;   /* wrap to [-180,180) */
              p->hourAngle = ha;
            }
            havePosition = 1;
          }

          if (havePosition) {
            convertGalactic(p->raDeg, p->decDeg, &p->gl, &p->gb);

            /* raStr/decStr left as "UNKNOWN" used to look harmless (raDeg/
             * decDeg above are the real numeric fields) - but INSPECTA's
             * own obsParams loader (sdhdfProc_metadata.c ~line 1071)
             * DISCARDS the numeric raDeg it just read and recomputes it
             * from raStr via hms_turn(), same for decDeg/dms_turn() - and
             * hms_turn()/dms_turn() both fall back to a 1.0-turn sentinel
             * (360 deg) when the string doesn't parse as sexagesimal.
             * "UNKNOWN" doesn't parse, so every tool that goes through
             * that loader (confirmed: sdhdf_modify's LSR/barycentric
             * regrid) silently saw RA=Dec=360 deg instead of the real
             * source position, corrupting the velocity correction by tens
             * of km/s. Found 2026-08-08 chasing a real ~30 km/s LSR-regrid
             * offset while building an INSPECTA-only reduction pipeline
             * for RCrA/13mm cross-project data. */
            {
              double raHours = p->raDeg / 15.0;
              int rh, rm;
              double rs;
              double decAbs = fabs(p->decDeg);
              int dd, dm;
              double ds;

              raHours = fmod(raHours, 24.0);
              if (raHours < 0) raHours += 24.0;
              rh = (int)raHours;
              rm = (int)((raHours - rh) * 60.0);
              rs = ((raHours - rh) * 60.0 - rm) * 60.0;
              snprintf(p->raStr, sizeof(p->raStr), "%02d:%02d:%06.3f", rh, rm, rs);

              dd = (int)decAbs;
              dm = (int)((decAbs - dd) * 60.0);
              ds = ((decAbs - dd) * 60.0 - dm) * 60.0;
              snprintf(p->decStr, sizeof(p->decStr), "%s%02d:%02d:%05.2f",
                       p->decDeg < 0 ? "-" : "", dd, dm, ds);
            }
          }

          if (haveSiteMet) {
            p->az = az;
            p->el = el;
            p->ze = 90.0 - el;
            p->paraAngle = par;
            p->temperature = temp;
            p->pressure = pressure;
            p->relHumidity = humidity;
            p->windSpd = windSpd;
            p->windDir = windDir;
          }
        }
      }

      /* SDHDF's data dataset is shaped (ndump,npol,nchan,nbin) - confirmed
       * against sdhdf_writeSpectrumData's dataspace dims and the reader
       * (sdhdf_extractPols indexes pol*nchan+chan). RPFITS's own vis[]
       * array is channel-major (chan*npol+pol per record), so the two
       * orders must NOT be copied straight across for npol>1 - only
       * happens to match when npol==1. */
      for (k = 0; k < nchan; k++)
        for (j = 0; j < npol; j++)
          b->spec[(size_t)b->ndump*nchan*npol + j*nchan + k] = vis[2*(k*npol+j)];

      memset(&b->legacyObstype[(size_t)b->ndump*OBSTYPE_LEN], 0, OBSTYPE_LEN);
      strncpy(&b->legacyObstype[(size_t)b->ndump*OBSTYPE_LEN], curObstype, OBSTYPE_LEN-1);

      if (sourceno >= 1 && sourceno <= su_.n_su) {
        char thisSrc[17];
        rpfitsStrCopy(thisSrc, sizeof(thisSrc),
                      &names_.su_name[(sourceno-1)*16], 16);
        int found = 0;
        for (i = 0; i < nSrcNames; i++) {
          if (strcmp(srcNames[i], thisSrc) == 0) { srcCounts[i]++; found = 1; break; }
        }
        if (!found && nSrcNames < MAX_SRC_NAMES) {
          strcpy(srcNames[nSrcNames], thisSrc);
          srcCounts[nSrcNames] = 1;
          nSrcNames++;
        }
      }

      b->legacyTsys[(size_t)b->ndump*2]     = tsysA;
      b->legacyTsys[(size_t)b->ndump*2 + 1] = tsysB;
      b->legacyCalparam[(size_t)b->ndump*2]     = (scq >= 18) ? sc_.sc_cal[ii + 16] : 0.0f;
      b->legacyCalparam[(size_t)b->ndump*2 + 1] = (scq >= 18) ? sc_.sc_cal[ii + 17] : 0.0f;
      b->rpflag[b->ndump] = rpflag;

      b->ndump++;
    }
  }

  jstat = 1;
  rpfitsin_(&jstat, vis, wgt, &baseline, &ut, &u, &v, &w, &flag, &bin, &if_no, &sourceno);

  printf("Records scaled: %d, skipped (already normalized): %d\n", renormApplied, renormSkipped);

  /* --------------------------------------------------------- Write SDHDF out */
  nif = 0;
  for (i = 0; i < max_if; i++) if (ifbuf[i].inUse && ifbuf[i].ndump > 0) nif++;
  if (nif == 0) {
    fprintf(stderr, "No data records found - nothing to write\n");
    return 1;
  }

  primaryHeader    = (sdhdf_primaryHeaderStruct *)malloc(sizeof(sdhdf_primaryHeaderStruct));
  beamHeader       = (sdhdf_beamHeaderStruct *)malloc(sizeof(sdhdf_beamHeaderStruct));
  bandHeader       = (sdhdf_bandHeaderStruct *)malloc(sizeof(sdhdf_bandHeaderStruct) * nif);
  softwareVersions = (sdhdf_softwareVersionsStruct *)malloc(sizeof(sdhdf_softwareVersionsStruct));
  history          = (sdhdf_historyStruct *)malloc(sizeof(sdhdf_historyStruct));

  sdhdf_setMetadataDefaults(primaryHeader, beamHeader, bandHeader, softwareVersions, history, 1, nif);

  strcpy(beamHeader[0].label, "beam_0");
  beamHeader[0].nBand = nif;
  if (nSrcNames >= 1) {
    /* Majority-by-dump-count, not first-seen - a genuine multi-source
     * file (SU table is per-header, so su_name can legitimately change
     * partway through) would otherwise always report whichever source
     * happened to be first in the file, regardless of which one
     * actually dominates the data. */
    int best = 0;
    long totalDumps = 0;
    for (i = 0; i < nSrcNames; i++) totalDumps += srcCounts[i];
    for (i = 1; i < nSrcNames; i++) if (srcCounts[i] > srcCounts[best]) best = i;
    strcpy(beamHeader[0].source, srcNames[best]);
    if (nSrcNames > 1) {
      printf("NOTE: file contains %d distinct sources (multi-source RPFITS) - "
             "beam label uses the majority source '%s' (%ld/%ld dumps); "
             "per-dump OBSTYPE remains the reliable reference/signal signal.\n",
             nSrcNames, srcNames[best], srcCounts[best], totalDumps);
    }
  } else {
    strcpy(beamHeader[0].source, "UNKNOWN");
  }

  rpfitsStrCopy(primaryHeader->instrument, sizeof(primaryHeader->instrument),
                names_.instrument, sizeof(names_.instrument));
  rpfitsStrCopy(primaryHeader->observer, sizeof(primaryHeader->observer),
                names_.rp_observer, sizeof(names_.rp_observer));
  /* Telescope: Parkes instruments are "ATPKS..." (the station name is the beam,
   * e.g. "MB01"); otherwise the station name. INSPECTA's runtime lookups
   * (sdhdf_getTelescopeDirName) expect "Parkes". Some Parkes files have neither
   * (RCrA OH 2013: instrument "AT????", station "HOH1", the H-OH receiver's
   * beam), so the antenna position decides too: within ~5 km of Parkes */
  {
    char sta[16];
    int atParkes = (fabs(obsLonDeg - 148.2635) < 0.05 && fabs(obsLatDeg + 32.9984) < 0.05);
    rpfitsStrCopy(sta, sizeof(sta), names_.sta, 8);
    if (strstr(primaryHeader->instrument, "PKS") || strncasecmp(sta, "PARKES", 6) == 0 || atParkes)
      strcpy(primaryHeader->telescope, "Parkes");
    else if (strlen(sta) > 0)
      strncpy(primaryHeader->telescope, sta, sizeof(primaryHeader->telescope)-1);
  }
  primaryHeader->nbeam = 1;

  /* PID and UTC start aren't reliably in the RPFITS header itself (no
   * dedicated project-code field, and DATOBS has no time-of-day) - but
   * P902's filenames encode both directly, e.g.
   * "2019-01-10_1028-P902_0823_cal_dfb4.rpf" -> date 2019-01-10, start
   * 10:28, project P902. Parsed from the basename rather than guessed at
   * from header fields that don't actually carry this. */
  /* Filenames also come as "2010-03-31_1510_P706_N_1253-055.rpf" (P706): the
   * separator after HHMM can be '-' or '_'. Files named otherwise get the date
   * from the RPFITS DATOBS card and the time from the first dump (no PID). */
  {
    char base[1024], y[8]="", mo[8]="", d[8]="", hhmm[8]="", sep[4]="", proj[64]="";
    char *slash = strrchr(argv[1], '/');
    int yi=0, moi=0, di=0, hhi=0, mii=0, ssi=0, haveDate=0;
    strncpy(base, slash ? slash+1 : argv[1], sizeof(base)-1);
    base[sizeof(base)-1] = '\0';
    if (sscanf(base, "%4[0-9]-%2[0-9]-%2[0-9]_%4[0-9]%1[-_]%63[^_.]",
               y, mo, d, hhmm, sep, proj) == 6) {
      yi = atoi(y); moi = atoi(mo); di = atoi(d);
      hhi = (hhmm[0]-'0')*10+(hhmm[1]-'0'); mii = (hhmm[2]-'0')*10+(hhmm[3]-'0');
      haveDate = 1;
      strncpy(primaryHeader->pid, proj, sizeof(primaryHeader->pid)-1);
      primaryHeader->pid[sizeof(primaryHeader->pid)-1] = '\0';
    } else {
      char dob[16];
      rpfitsStrCopy(dob, sizeof(dob), names_.datobs, sizeof(names_.datobs));
      if (sscanf(dob, "%d-%d-%d", &yi, &moi, &di) == 3) {
        haveDate = 1;
        fprintf(stderr, "WARNING: filename %s doesn't match YYYY-MM-DD_HHMM[-_]P<code>_... -"
                         " date from the RPFITS DATOBS card (%s), PID left unset\n", base, dob);
      }
    }

    if (haveDate) {
      /* Real first-dump seconds, if available, give the output filename
       * the same precision as the real ATNF product convention
       * (uwl_yymmdd_hhmmss.hdf) - the filename itself only carries
       * minute resolution. */
      for (i = 0; i < max_if; i++) {
        if (ifbuf[i].inUse && ifbuf[i].ndump > 0) {
          int hh2, mi2, ss2;
          if (sscanf(ifbuf[i].obsParams[0].utc, "%d:%d:%d", &hh2, &mi2, &ss2) == 3) {
            hhi = hh2; mii = mi2; ssi = ss2;
          }
          break;
        }
      }
      snprintf(primaryHeader->utc0, sizeof(primaryHeader->utc0),
               "%04d-%02d-%02dT%02d:%02d:%02d", yi, moi, di, hhi, mii, ssi);

      {
        const char *csvPath = getenv("RECEIVER_CONFIG_CSV");
        char rcvr[32];
        if (!csvPath) {
          strcpy(rcvr, "unknown");
          fprintf(stderr, "WARNING: $RECEIVER_CONFIG_CSV not set - rcvr left \"unknown\"\n");
        } else if (receiverLookupReceiver(csvPath, yi, moi, di, hhi, mii, ssi, rcvr, sizeof(rcvr))) {
          /* found */
        } else {
          strcpy(rcvr, "unknown");
          fprintf(stderr, "WARNING: no pks_receiver_config_usage.csv entry at or before "
                           "%04d-%02d-%02d %02d:%02d:%02d - rcvr left \"unknown\"\n",
                  yi, moi, di, hhi, mii, ssi);
        }
        strncpy(primaryHeader->rcvr, rcvr, sizeof(primaryHeader->rcvr)-1);
        primaryHeader->rcvr[sizeof(primaryHeader->rcvr)-1] = '\0';
        resolveOutputPath(resolvedOutPath, sizeof(resolvedOutPath), argv[2],
                           primaryHeader->rcvr, yi, moi, di, hhi, mii, ssi);
      }
    } else {
      strcpy(primaryHeader->rcvr, "unknown");
      strncpy(resolvedOutPath, argv[2], sizeof(resolvedOutPath)-1);
      resolvedOutPath[sizeof(resolvedOutPath)-1] = '\0';
      fprintf(stderr, "WARNING: no date in filename %s or the RPFITS DATOBS card -"
                       " PID/UTC_START/rcvr left unset, and the output must be a literal"
                       " file path (not a directory) since no timestamp is available\n", base);
    }
  }
  /* sdhdf_setMetadataDefaults() leaves this "UNKNOWN", but every write call
   * below is passed "4.0" explicitly - readers (sdhdf_loadBeamHeader etc.)
   * branch on this field to pick dataset names ("beam_parameters" vs the
   * older "beam_params"), so a mismatch here silently breaks reading even
   * though the data itself is written correctly. */
  strcpy(primaryHeader->hdr_defn_version, "4.0");
  strcpy(primaryHeader->file_format_version, "4.0");

  if (!(outFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct)))) {
    fprintf(stderr, "ERROR: out of memory allocating outFile\n");
    return 1;
  }
  sdhdf_initialiseFile(outFile);
  printf("Writing output file %s (%d IF(s), rcvr=%s)\n", resolvedOutPath, nif, primaryHeader->rcvr);
  {
    struct stat st;
    if ((stat(resolvedOutPath, &st) == 0 && S_ISDIR(st.st_mode)) || sdhdf_openFile(resolvedOutPath, outFile, 3) < 0) {
      fprintf(stderr, "ERROR: cannot create output file %s\n", resolvedOutPath);
      return 1;
    }
  }

  sdhdf_writeBeamHeader(outFile, beamHeader, 1, (char *)"4.0");
  sdhdf_writePrimaryHeader(outFile, primaryHeader);

  {
    int bh = 0;
    for (i = 0; i < max_if; i++) {
      ifbuf_t *b = &ifbuf[i];
      /* b->f0 is the frequency AT channel b->ifRef (1-indexed, e.g. 4097
       * for an 8193-chan zoom-mode IF - the array's CENTRE, not its first
       * channel), per RPFITS.h's if_freq/if_ref/if_invert and confirmed
       * against RCrA/13mm's own already-validated rpfits_shim contract:
       * freq(k) = f0 + (k - ifRef)*chanbw*sign(ifInvert). Previously this
       * used b->f0 + b->chanbw*k directly (i.e. assumed ifRef==0, chan 0),
       * which is only correct when the reference channel genuinely is the
       * first one - wrong for any zoom-mode IF with a centred reference
       * channel, and silently ignored band inversion entirely. Confirmed
       * wrong in practice (2026-08-08, cross-project test against
       * RCrA/Parkes/13mm/n1/2010-03-31_0016_P706_N_MMS13.rpf): the old
       * formula placed IF1 at 23770-24026 MHz; the true span (this IF's
       * own if_ref=4097, if_invert=-1) is 23642-23898 MHz. */
      double refIdx0 = b->ifRef - 1.0;   /* 0-indexed reference channel */
      double freqAtFirst, freqAtLast, freqLow, freqHigh;
      if (!b->inUse || b->ndump == 0) continue;

      sprintf(bandHeader[bh].label, "band_SB%d", bh);
      freqAtFirst = b->f0 + b->chanbw * (0 - refIdx0) * b->ifInvert;
      freqAtLast  = b->f0 + b->chanbw * (b->nchan - 1 - refIdx0) * b->ifInvert;
      freqLow  = freqAtFirst < freqAtLast ? freqAtFirst : freqAtLast;
      freqHigh = freqAtFirst < freqAtLast ? freqAtLast : freqAtFirst;
      /* SDHDF's real convention is MHz, not Hz - confirmed against actual
       * ATNF archival UWL SDHDF products (band_SB0's frequency array
       * starts at exactly 704.0, UWL's real lower edge in MHz; storing Hz
       * there would read as 704000000.0). b->f0/chanbw stay Hz internally
       * (RPFITS's own native unit) - only convert at this SDHDF-write
       * boundary. Found 2026-08-08 cross-checking against sdhdf_grid,
       * which assumes MHz and silently rejected every one of our files'
       * frequencies as "outside every known receiver's range" (Hz-as-MHz
       * reads as ~22 billion MHz, nowhere close to any real band). */
      bandHeader[bh].fc = (freqLow + freqHigh) / 2.0 / 1e6;
      bandHeader[bh].f0 = freqLow / 1e6;
      bandHeader[bh].f1 = freqHigh / 1e6;
      bandHeader[bh].nchan = b->nchan;
      bandHeader[bh].npol  = b->npol;
      strcpy(bandHeader[bh].pol_type, b->npol >= 4 ? "AABBCRCI" : (b->npol == 3 ? "AABBCR" : (b->npol == 2 ? "AABB" : "AA")));
      /* bandHeader.dtime (a single band-level scalar, distinct from each
       * dump's own obsParams.dtime above) was hardcoded 0 - harmless by
       * itself, but INSPECTA's sdhdfProc_fileManipulation.c synthesizes
       * per-channel weights as bandHeader.dtime * channel_bandwidth
       * whenever a file has no explicit weights dataset (true for every
       * file this converter writes), so dtime==0 silently zeroed every
       * weight, and hence any weighted-mean operation downstream (e.g.
       * sdhdf_modify -Tav) - found 2026-08-08 building an INSPECTA-only
       * reduction pipeline for RCrA/13mm cross-project data. All dumps
       * in a band share the same nominal RPFITS INTBAS integration time
       * in practice, so the first dump's real value is representative. */
      bandHeader[bh].dtime = b->ndump > 0 ? b->obsParams[0].dtime : 0;
      bandHeader[bh].ndump = b->ndump;

      sdhdf_writeObsParams(outFile, bandHeader[bh].label, beamHeader[0].label, 0,
                            b->obsParams, b->ndump, 1, (char *)"4.0");

      {
        double *freqAxis = (double *)malloc(sizeof(double) * b->nchan);
        int k;
        for (k = 0; k < b->nchan; k++)
          freqAxis[k] = (b->f0 + b->chanbw * (k - refIdx0) * b->ifInvert) / 1e6;

        sdhdf_writeSpectrumData(outFile, beamHeader[0].label, bandHeader[bh].label, 0, bh,
                                 b->spec, freqAxis, 1, b->nchan, 1, b->npol, b->ndump, 0,
                                 dataAttributes, nDataAttributes, freqAttributes, nFreqAttributes);
        free(freqAxis);
      }

      writeLegacyObstype(outFile, beamHeader[0].label, bandHeader[bh].label,
                          b->legacyObstype, b->ndump);
      writeLegacyTsys(outFile, beamHeader[0].label, bandHeader[bh].label, "legacy_tsys",
                       b->legacyTsys, b->ndump);
      writeLegacyTsys(outFile, beamHeader[0].label, bandHeader[bh].label, "legacy_calparam",
                       b->legacyCalparam, b->ndump);

      {
        /* SDHDF's real flags dataset is (ndump,nchan) with no per-pol axis
         * - broadcast each dump's single rpflag bit across every channel,
         * matching livedata's real "drop the whole record" behaviour for
         * a hardware-flagged dump (see ifbuf_t.rpflag's comment). */
        unsigned char *flags = (unsigned char *)malloc((size_t)b->ndump * b->nchan);
        int dd, kk, nFlaggedDumps = 0;
        for (dd = 0; dd < b->ndump; dd++) {
          unsigned char v = b->rpflag[dd] ? 1 : 0;
          if (v) nFlaggedDumps++;
          for (kk = 0; kk < b->nchan; kk++)
            flags[(size_t)dd*b->nchan + kk] = v;
        }
        sdhdf_writeFlags(outFile, 0, bh, flags, b->nchan, b->ndump,
                          beamHeader[0].label, bandHeader[bh].label);
        free(flags);

        printf("  %s: %d chan, %d pol, %d dumps written (legacy_obstype/legacy_tsys attached, %d dumps hardware-flagged)\n",
               bandHeader[bh].label, b->nchan, b->npol, b->ndump, nFlaggedDumps);
      }

      bh++;
    }
  }

  /* One call for all bands, not one call per band. sdhdf_writeBandHeader
   * writes a single beam-level table (beam_0/metadata/band_parameters,
   * dims[0]=outBands fixed at dataset-creation time) - unlike
   * sdhdf_writeObsParams/writeSpectrumData, which are genuinely per-band
   * (path includes bandLabel). Calling it once per band with outBands=1
   * each time re-opens that same size-1 dataset and overwrites row 0 every
   * time, so only the last band survives in the table - exactly the "only
   * one frequency written" bug hit on a real multi-IF file
   * (RCrA/Parkes/13mm/n1/2010-03-31_0016_P706_N_MMS13.rpf, 2 IFs at
   * 23770/24140 MHz - only the second ever showed up). */
  sdhdf_writeBandHeader(outFile, bandHeader, beamHeader[0].label, nif, 1, (char *)"4.0");

  sdhdf_writeSoftwareVersions(outFile, softwareVersions);
  /* No inherited chain to append to - input is raw RPFITS, not SDHDF - so
   * this is the origin entry for the whole downstream history chain (see
   * sdhdf_referenced.c/sdhdf_fluxScale.c, which do inherit and append). */
  sdhdf_addHistory(history, 0, "rpfits2sdhdf", "RPFITS to SDHDF converter", args);
  sdhdf_writeHistory(outFile, history, 1);
  sdhdf_closeFile(outFile);

  for (i = 0; i < max_if; i++) {
    free(ifbuf[i].obsParams);
    free(ifbuf[i].spec);
    free(ifbuf[i].legacyObstype);
    free(ifbuf[i].legacyTsys);
    free(ifbuf[i].legacyCalparam);
  }
  free(outFile); free(primaryHeader); free(beamHeader); free(bandHeader);
  free(softwareVersions); free(history);

  printf("Done.\n");
  return 0;
}
