/**
 * @file    logger.h
 * @brief   Two-level logger: INFO prints to console + log file,
 *          DEBUG prints to log file only.
 *
 * Usage:
 *   log_init("gnss_engine.log");   // call once at startup
 *   LOG_INFO("Epochs parsed: %zu", count);   // console + file
 *   LOG_DEBUG("sat G%02d  Ek=%.10f", prn, Ek); // file only
 *   log_close();                   // call once at shutdown
 */

#ifndef LOGGER_H
#define LOGGER_H

#include <stdio.h>

/* -------------------------------------------------------------------------
 * Log levels
 * ---------------------------------------------------------------------- */
typedef enum
{
    LOG_LEVEL_DEBUG = 0, /**< Verbose detail — log file only.    */
    LOG_LEVEL_INFO  = 1  /**< High-level status — console + file.*/
} LogLevel;

/* -------------------------------------------------------------------------
 * Lifecycle
 * ---------------------------------------------------------------------- */

/**
 * @brief Open the log file and set the console threshold.
 *
 * Messages at or above @p console_level are mirrored to stdout.
 * All messages (DEBUG and above) always go to the file.
 *
 * @param filepath      Path to the log file (created/overwritten).
 * @param console_level Minimum level printed to the console.
 * @return 0 on success, -1 if the file could not be opened.
 */
int  log_init(const char *filepath, LogLevel console_level);

/** @brief Flush and close the log file. */
void log_close(void);

/* -------------------------------------------------------------------------
 * Internal write function — use the macros below instead
 * ---------------------------------------------------------------------- */
void log_write(LogLevel level, const char *tag,
               const char *file, int line,
               const char *fmt, ...)
    __attribute__((format(printf, 5, 6)));

/* -------------------------------------------------------------------------
 * Public macros
 * ---------------------------------------------------------------------- */

/** Console + log file. Use for stage headings and key results. */
#define LOG_INFO(...)  log_write(LOG_LEVEL_INFO,  "INFO ", \
                                 __FILE__, __LINE__, __VA_ARGS__)

/** Log file only. Use for per-satellite detail, iteration counts, etc. */
#define LOG_DEBUG(...) log_write(LOG_LEVEL_DEBUG, "DEBUG", \
                                 __FILE__, __LINE__, __VA_ARGS__)

#endif /* LOGGER_H */
