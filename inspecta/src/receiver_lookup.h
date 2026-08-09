#ifndef RECEIVER_LOOKUP_H
#define RECEIVER_LOOKUP_H

#include <stddef.h>

/* Looks up which receiver was in use at a given UTC date/time, from the
 * antenna control log CSV (date,time,source,receiver rows, chronological,
 * "source" column unused). Finds
 * the latest row at or before the given time - the log records receiver
 * *change* events, so "most recent entry <= observation time" is the
 * receiver that was actually in use.
 *
 * Normalizes the name for filesystem use: lowercase, letters/digits only
 * (drops hyphens per convention - "H-OH" -> "hoh" - and anything else
 * that isn't alnum, since the raw log has stray characters too, e.g.
 * "MULTI/").
 *
 * Returns 1 and fills outName on success, 0 if the CSV can't be read or
 * has no entry at or before the given time (e.g. before the log's
 * coverage starts) - caller should fall back to "unknown".
 */
int receiverLookup(const char *csvPath, int year, int month, int day,
                    int hour, int min, int sec,
                    char *outName, size_t outNameSize);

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
