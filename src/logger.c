#include "logger.h"

#include <stdarg.h>
#include <time.h>
#include <string.h>

/* =========================================================================
 * Module state
 * ====================================================================== */

static FILE    *s_log_fp        = NULL;
static LogLevel s_console_level = LOG_LEVEL_INFO;

/* =========================================================================
 * Lifecycle
 * ====================================================================== */

int log_init(const char *filepath, LogLevel console_level)
{
    s_log_fp = fopen(filepath, "w");
    if (!s_log_fp)
    {
        fprintf(stderr, "[logger] could not open log file: %s\n", filepath);
        return -1;
    }

    s_console_level = console_level;

    /* Write a header so the log file is self-describing */
    time_t now = time(NULL);
    char   ts[64];
    strftime(ts, sizeof(ts), "%Y-%m-%d %H:%M:%S", localtime(&now));

    fprintf(s_log_fp,
            "# ============================================================\n"
            "# L1 GNSS Engine — debug log\n"
            "# Started : %s\n"
            "# Levels  : DEBUG (file only)  |  INFO (file + console)\n"
            "# ============================================================\n\n",
            ts);
    fflush(s_log_fp);

    return 0;
}

void log_close(void)
{
    if (s_log_fp)
    {
        time_t now = time(NULL);
        char   ts[64];
        strftime(ts, sizeof(ts), "%Y-%m-%d %H:%M:%S", localtime(&now));
        fprintf(s_log_fp, "\n# Log closed: %s\n", ts);
        fclose(s_log_fp);
        s_log_fp = NULL;
    }
}

/* =========================================================================
 * log_write  (called via LOG_INFO / LOG_DEBUG macros)
 * ====================================================================== */

void log_write(LogLevel level, const char *tag,
               const char *filepath, int line,
               const char *fmt, ...)
{
    /* Strip directory prefix from __FILE__ for compact output */
    const char *filename = strrchr(filepath, '/');
    filename = filename ? filename + 1 : filepath;

    va_list args;

    /* Always write to the log file */
    if (s_log_fp)
    {
        fprintf(s_log_fp, "[%s] %s:%d  ", tag, filename, line);
        va_start(args, fmt);
        vfprintf(s_log_fp, fmt, args);
        va_end(args);
        fprintf(s_log_fp, "\n");
        fflush(s_log_fp);
    }

    /* Mirror to console only if level meets the threshold */
    if (level >= s_console_level)
    {
        va_start(args, fmt);
        vprintf(fmt, args);
        va_end(args);
        printf("\n");
    }
}
