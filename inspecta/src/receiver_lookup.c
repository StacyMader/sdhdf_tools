/*----------------------------------------------------------------------------
 * receiver_lookup.c: map a UTC date/time to the receiver, or the backend/
 * correlator config, in use at that time - both from the same antenna
 * control log CSV (pks_receiver_config_usage.csv: fixed 5-field
 * "date,start_time,end_time,receiver,config" rows with a header line, one
 * row per change event, chronological). RPFITS itself has no receiver
 * field anywhere (checked exhaustively - full common block declaration, a
 * real header-card dump, and even ATNF's own archive-ingest wrapper code)
 * so this log is the only source of truth for it.
 *
 * Supersedes the older pks_receiver_usage.csv (point-events only, no
 * config column, inconsistent field count across its history) - removed
 * 2026-08-09, this file's "receiver" column is a strict superset of what
 * that one ever had.
 *
 * All CSV timestamp fields are fixed-width zero-padded ISO-ish
 * (YYYY-MM-DD, HH:MM:SS), so "latest row at or before the target" can be
 * found with plain string comparison - no epoch/MJD conversion needed.
 * end_time itself is read but not checked against the target - a row is
 * considered in effect until the next one starts, matching the log's own
 * change-event semantics (intentional, not an oversight).
 *
 * Parsed once per distinct csvPath and cached for the lifetime of the
 * process (a static-lifetime cache, not a handle the caller manages) -
 * rpfits2sdhdf.c calls the config lookup twice per file (isDfbInstrument/
 * cutoffMonth) and the receiver lookup once; only the first call actually
 * reads the file.
 *---------------------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <sys/stat.h>

#include "receiver_lookup.h"

#define MAX_FIELD_LEN 64

typedef struct {
  char stamp[20];   /* "YYYY-MM-DD HH:MM:SS\0", from date+start_time */
  char receiver[MAX_FIELD_LEN];
  char config[MAX_FIELD_LEN];
} log_row_t;

typedef struct {
  char path[1024];
  log_row_t *rows;
  int nrows;
} log_cache_t;

/* One cached parse at a time is all rpfits2sdhdf.c ever needs (single CSV
 * path for the whole process) - if a caller looks up a second, different
 * csvPath, the cache just reloads for it. */
static log_cache_t g_cache = { .path = "", .rows = NULL, .nrows = 0 };

static void normalize(char *dst, size_t dstsize, const char *src)
{
  size_t i, j = 0;
  for (i = 0; src[i] != '\0' && j + 1 < dstsize; i++) {
    if (isalnum((unsigned char)src[i]))
      dst[j++] = (char)tolower((unsigned char)src[i]);
  }
  dst[j] = '\0';
}

static log_cache_t *loadLog(const char *csvPath)
{
  FILE *fp;
  char line[512];
  int cap = 0;

  if (strcmp(g_cache.path, csvPath) == 0)
    return g_cache.nrows > 0 ? &g_cache : NULL;  /* already tried, failed */

  free(g_cache.rows);
  g_cache.rows = NULL;
  g_cache.nrows = 0;
  strncpy(g_cache.path, csvPath, sizeof(g_cache.path) - 1);
  g_cache.path[sizeof(g_cache.path) - 1] = '\0';

  fp = fopen(csvPath, "r");
  if (!fp) return NULL;

  if (!fgets(line, sizeof(line), fp)) { fclose(fp); return NULL; }  /* header row */

  while (fgets(line, sizeof(line), fp)) {
    /* date,start_time,end_time,receiver,config - fixed shape, always 5
     * fields (confirmed across the whole file's real history, unlike the
     * old point-event log this replaces). */
    char date[16], startTime[16], endTime[16], rcvrRaw[MAX_FIELD_LEN], cfgRaw[MAX_FIELD_LEN];
    if (sscanf(line, "%15[^,],%15[^,],%15[^,],%63[^,],%63[^,\n]",
               date, startTime, endTime, rcvrRaw, cfgRaw) != 5)
      continue;

    if (g_cache.nrows == cap) {
      cap = (cap == 0) ? 4096 : cap * 2;
      g_cache.rows = (log_row_t *)realloc(g_cache.rows, (size_t)cap * sizeof(log_row_t));
      if (!g_cache.rows) { fclose(fp); g_cache.nrows = 0; return NULL; }
    }
    snprintf(g_cache.rows[g_cache.nrows].stamp, sizeof(g_cache.rows[0].stamp),
             "%s %s", date, startTime);
    normalize(g_cache.rows[g_cache.nrows].receiver, sizeof(g_cache.rows[0].receiver), rcvrRaw);
    normalize(g_cache.rows[g_cache.nrows].config, sizeof(g_cache.rows[0].config), cfgRaw);
    g_cache.nrows++;
  }
  fclose(fp);

  return g_cache.nrows > 0 ? &g_cache : NULL;
}

/* Latest row at or before target - full scan rather than trusting file
 * order, cheap at this size (20k rows, done once per process thanks to
 * the cache above). */
static const log_row_t *findRow(const log_cache_t *log, int year, int month, int day,
                                 int hour, int min, int sec)
{
  char target[20];
  int i, best = -1;

  snprintf(target, sizeof(target), "%04d-%02d-%02d %02d:%02d:%02d",
           year, month, day, hour, min, sec);

  for (i = 0; i < log->nrows; i++) {
    if (strcmp(log->rows[i].stamp, target) <= 0 &&
        (best < 0 || strcmp(log->rows[i].stamp, log->rows[best].stamp) > 0))
      best = i;
  }
  return best < 0 ? NULL : &log->rows[best];
}

int receiverLookupReceiver(const char *csvPath, int year, int month, int day,
                            int hour, int min, int sec,
                            char *outName, size_t outNameSize)
{
  log_cache_t *log = loadLog(csvPath);
  const log_row_t *row;
  if (!log) return 0;
  row = findRow(log, year, month, day, hour, min, sec);
  if (!row || row->receiver[0] == '\0') return 0;
  strncpy(outName, row->receiver, outNameSize - 1);
  outName[outNameSize - 1] = '\0';
  return 1;
}

int receiverLookupConfig(const char *csvPath, int year, int month, int day,
                          int hour, int min, int sec,
                          char *outConfig, size_t outConfigSize)
{
  log_cache_t *log = loadLog(csvPath);
  const log_row_t *row;
  if (!log) return 0;
  row = findRow(log, year, month, day, hour, min, sec);
  if (!row || row->config[0] == '\0') return 0;
  strncpy(outConfig, row->config, outConfigSize - 1);
  outConfig[outConfigSize - 1] = '\0';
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
