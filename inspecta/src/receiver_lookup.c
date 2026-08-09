/*----------------------------------------------------------------------------
 * receiver_lookup.c: map a UTC date/time to the receiver in use, from an
 * antenna control log CSV (user-parsed from real TCS logs -
 * "date,time,source,receiver" rows with a header line, one row per
 * receiver-change event, chronological; the "source" column - who/what
 * triggered the change, e.g. "Usr"/"Sch"/"E" - is read but unused here).
 * RPFITS itself has no receiver field anywhere (checked exhaustively -
 * full common block declaration, a real header-card dump, and even
 * ATNF's own archive-ingest wrapper code) so this is the only source of
 * truth for it.
 *
 * All CSV timestamp fields are fixed-width zero-padded ISO-ish
 * (YYYY-MM-DD, HH:MM:SS), so "latest row at or before the target" can be
 * found with plain string comparison - no epoch/MJD conversion needed.
 *---------------------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <sys/stat.h>

#include "receiver_lookup.h"

#define MAX_RCVR_LEN 32

typedef struct {
  char stamp[20];   /* "YYYY-MM-DD HH:MM:SS\0" */
  char rcvr[MAX_RCVR_LEN];
} rcvr_row_t;

static void normalize(char *dst, size_t dstsize, const char *src)
{
  size_t i, j = 0;
  for (i = 0; src[i] != '\0' && j + 1 < dstsize; i++) {
    if (isalnum((unsigned char)src[i]))
      dst[j++] = (char)tolower((unsigned char)src[i]);
  }
  dst[j] = '\0';
}

int receiverLookup(const char *csvPath, int year, int month, int day,
                    int hour, int min, int sec,
                    char *outName, size_t outNameSize)
{
  FILE *fp;
  char line[256];
  char target[20];
  rcvr_row_t *rows = NULL;
  int nrows = 0, cap = 0;
  int i, best = -1;

  fp = fopen(csvPath, "r");
  if (!fp) return 0;

  snprintf(target, sizeof(target), "%04d-%02d-%02d %02d:%02d:%02d",
           year, month, day, hour, min, sec);

  if (!fgets(line, sizeof(line), fp)) { fclose(fp); return 0; }  /* header row */

  while (fgets(line, sizeof(line), fp)) {
    /* Row shape isn't consistent across the log's history - most rows are
     * "date,time,receiver" (no source column), some are
     * "date,time,source,receiver". Rather than assume a fixed column
     * count (which silently drops whichever shape doesn't match),
     * take date/time from the front and the receiver from whatever's
     * after the LAST comma - correct for either shape, and for any
     * number of columns in between. */
    char date[16], time[16], rcvrRaw[MAX_RCVR_LEN];
    char *lastComma;
    int commaCount = 0;
    const char *p;

    for (p = line; *p; p++) if (*p == ',') commaCount++;
    if (commaCount < 2) continue;   /* need at least date,time,receiver */

    if (sscanf(line, "%15[^,],%15[^,],", date, time) != 2)
      continue;

    lastComma = strrchr(line, ',');
    strncpy(rcvrRaw, lastComma + 1, sizeof(rcvrRaw) - 1);
    rcvrRaw[sizeof(rcvrRaw) - 1] = '\0';

    if (nrows == cap) {
      cap = (cap == 0) ? 4096 : cap * 2;
      rows = (rcvr_row_t *)realloc(rows, (size_t)cap * sizeof(rcvr_row_t));
      if (!rows) { fclose(fp); return 0; }
    }
    normalize(rows[nrows].rcvr, sizeof(rows[nrows].rcvr), rcvrRaw);
    if (rows[nrows].rcvr[0] == '\0') continue;  /* blank trailing field - skip */
    snprintf(rows[nrows].stamp, sizeof(rows[nrows].stamp), "%s %s", date, time);
    nrows++;
  }
  fclose(fp);

  /* Find the latest row at or before target - full scan rather than
   * trusting file order, cheap either way at this size (one lookup per
   * program run, not per-dump). */
  for (i = 0; i < nrows; i++) {
    if (strcmp(rows[i].stamp, target) <= 0 &&
        (best < 0 || strcmp(rows[i].stamp, rows[best].stamp) > 0))
      best = i;
  }

  if (best < 0) { free(rows); return 0; }

  strncpy(outName, rows[best].rcvr, outNameSize - 1);
  outName[outNameSize - 1] = '\0';
  free(rows);
  return 1;
}

void resolveOutputPath(char *outPath, size_t outPathSize, const char *outPathArg,
                        const char *rcvr, int year, int month, int day,
                        int hour, int min, int sec)
{
  struct stat st;
  if (stat(outPathArg, &st) == 0 && S_ISDIR(st.st_mode)) {
    snprintf(outPath, outPathSize, "%s/%s_%02d%02d%02d_%02d%02d%02d.hdf",
             outPathArg, rcvr, year % 100, month, day, hour, min, sec);
  } else {
    strncpy(outPath, outPathArg, outPathSize - 1);
    outPath[outPathSize - 1] = '\0';
  }
}
