#ifndef RECEIVER_LOOKUP_H
#define RECEIVER_LOOKUP_H

#include <stddef.h>

/* Looks up which receiver (or backend/correlator config) was in use at a
 * given UTC date/time, from the antenna control log CSV -
 * pks_receiver_config_usage.csv: fixed 5-field
 * "date,start_time,end_time,receiver,config" rows, chronological. Finds the
 * latest row whose start_time is at or before the given time - a row is
 * considered in effect until superseded by the next one (end_time itself
 * isn't checked, matching the log's own change-event semantics - this is
 * intentional, not an oversight).
 *
 * Supersedes the older pks_receiver_usage.csv (date,time,receiver only,
 * point-events, inconsistent field count across its history) - that file's
 * information is a strict subset of this one's "receiver" column, plus this
 * file also carries the correlator config string the old one never had.
 * Removed 2026-08-09.
 *
 * Both lookups share one cached parse per csvPath (see receiver_lookup.c) -
 * rpfits2sdhdf.c calls the config lookup twice per file (isDfbInstrument/
 * cutoffMonth) and the receiver lookup once; only the first call per
 * process actually reads/parses the file.
 *
 * Field values are normalized for filesystem use: lowercase, letters/
 * digits only (drops hyphens per convention - "H-OH" -> "hoh" - and
 * anything else that isn't alnum, since the raw log has stray characters
 * too, e.g. "MULTI/").
 *
 * Both return 1 and fill the output buffer on success, 0 if the CSV can't
 * be read or has no entry at or before the given time (e.g. before the
 * log's coverage starts) - caller should fall back to "unknown".
 */
int receiverLookupReceiver(const char *csvPath, int year, int month, int day,
                            int hour, int min, int sec,
                            char *outName, size_t outNameSize);
int receiverLookupConfig(const char *csvPath, int year, int month, int day,
                          int hour, int min, int sec,
                          char *outConfig, size_t outConfigSize);

/* If outPathArg names an existing directory, builds a
 * receiver_yymmdd_hhmmss.hdf filename inside it (matching the real ATNF
 * product convention, e.g. raw/uwl/uwl_200508_034355.hdf). Otherwise
 * outPathArg is copied through verbatim (backward compatible - existing
 * scripted callers passing a literal output file path still work
 * unchanged). Shared by rpfits2sdhdf.c and sdhdf_referenced.c so both
 * tools' output follows the same naming convention. */
void resolveOutputPath(char *outPath, size_t outPathSize, const char *outPathArg,
                        const char *rcvr, int year, int month, int day,
                        int hour, int min, int sec);

#endif
