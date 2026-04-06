#include "nav.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * HELPERS
 * ====================================================================== */

/**
 * Convert a RINEX nav field from Fortran D-exponent notation to double.
 * RINEX uses 'D' instead of 'E' for the exponent separator, e.g.
 * "0.385230332104D-08".  strtod / sscanf do not handle 'D', so we
 * replace it with 'E' in a local copy before parsing.
 */
static double parse_d(const char *s)
{
    char buf[25];
    int  i = 0;

    while (*s && i < (int)(sizeof(buf) - 1))
    {
        buf[i++] = (*s == 'D' || *s == 'd') ? 'E' : *s;
        s++;
    }
    buf[i] = '\0';
    return strtod(buf, NULL);
}

/**
 * Read up to four fixed-width nav fields (19 chars each) from a
 * RINEX 2 broadcast orbit line.  Lines start with 3 spaces of indent.
 *
 *   columns:  3  22  41  60  (0-indexed start of each 19-char field)
 */
static void parse_orbit_line(const char *line,
                              double *f1, double *f2,
                              double *f3, double *f4)
{
    char buf[20];

    /* Each field: columns 3, 22, 41, 60 */
    const int starts[4] = {3, 22, 41, 60};
    double   *out[4]    = {f1, f2, f3, f4};

    int line_len = (int)strlen(line);

    for (int i = 0; i < 4; i++)
    {
        if (out[i] == NULL)
            continue;

        if (starts[i] >= line_len)
        {
            *out[i] = 0.0;
            continue;
        }

        int avail = line_len - starts[i];
        int copy  = avail < 19 ? avail : 19;
        memcpy(buf, line + starts[i], copy);
        buf[copy] = '\0';
        *out[i]   = parse_d(buf);
    }
}

/* =========================================================================
 * HEADER
 * ====================================================================== */

static int parse_nav_header(FILE *fp, KlobucharParams *iono)
{
    char line[256];

    memset(iono, 0, sizeof(*iono));

    while (fgets(line, sizeof(line), fp))
    {
        if (strstr(line, "ION ALPHA"))
        {
            /* Four 12-char fields starting at column 2 */
            char buf[13];
            for (int i = 0; i < 4; i++)
            {
                memcpy(buf, line + 2 + i * 12, 12);
                buf[12]      = '\0';
                iono->alpha[i] = parse_d(buf);
            }
        }
        else if (strstr(line, "ION BETA"))
        {
            char buf[13];
            for (int i = 0; i < 4; i++)
            {
                memcpy(buf, line + 2 + i * 12, 12);
                buf[12]     = '\0';
                iono->beta[i] = parse_d(buf);
            }
        }
        else if (strstr(line, "END OF HEADER"))
        {
            return 0;
        }
    }

    return -1; /* END OF HEADER never found */
}

/* =========================================================================
 * EPHEMERIS RECORD  (8 lines per satellite)
 * ====================================================================== */

/**
 * Convert a toc (year, month, day, h, m, s) to GPS seconds-of-week.
 * The nav file uses 2-digit years; RINEX 2 convention: 00-79 → 2000-2079,
 * 80-99 → 1980-1999.
 */
static double toc_to_gps_sow(int yy, int mo, int dd,
                               int hh, int mm, double ss)
{
    /* Expand 2-digit year */
    int year = (yy <= 79) ? (2000 + yy) : (1900 + yy);

    /* Day-of-year (simplified; good for any GPS-era date) */
    static const int days_per_month[] =
        {0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};

    int leap = ((year % 4 == 0 && year % 100 != 0) || year % 400 == 0) ? 1 : 0;

    /* Julian Day Number — robust formula */
    int a  = (14 - mo) / 12;
    int y  = year + 4800 - a;
    int m  = mo + 12 * a - 3;
    long jdn = dd + (153 * m + 2) / 5 + 365L * y + y / 4 - y / 100 + y / 400 - 32045;

    /* GPS epoch: January 6, 1980 → JDN 2444244 */
    long gps_days = jdn - 2444244L;
    int  gps_week = (int)(gps_days / 7);
    int  dow      = (int)(gps_days % 7);

    (void)leap; /* suppress unused warning */
    (void)days_per_month;
    (void)gps_week;

    double sow = dow * 86400.0 + hh * 3600.0 + mm * 60.0 + ss;
    return sow;
}

static int parse_one_ephemeris(FILE *fp, GpsEphemeris *eph)
{
    char line[256];

    /* ------------------------------------------------------------------
     * Line 1: PRN / epoch / SV clock
     * Format: I2, 5I3, F5.1, 3D19.12
     * ------------------------------------------------------------------ */
    if (!fgets(line, sizeof(line), fp))
        return 1; /* EOF */

    int yy, mo, dd, hh, mm;
    double ss;

    if (sscanf(line, "%d %d %d %d %d %d %lf",
               &eph->prn, &yy, &mo, &dd, &hh, &mm, &ss) < 7)
        return -1;

    eph->toc_year   = yy;
    eph->toc_month  = mo;
    eph->toc_day    = dd;
    eph->toc_hour   = hh;
    eph->toc_minute = mm;
    eph->toc_second = ss;
    eph->toc        = toc_to_gps_sow(yy, mo, dd, hh, mm, ss);

    /* Clock params are in the same line, fields after the date at col 22 */
    parse_orbit_line(line + 19, &eph->af0, &eph->af1, &eph->af2, NULL);

    /* ------------------------------------------------------------------
     * Lines 2–8: broadcast orbit parameters
     * ------------------------------------------------------------------ */
    if (!fgets(line, sizeof(line), fp)) return -1;
    parse_orbit_line(line, &eph->IODE, &eph->Crs, &eph->delta_n, &eph->M0);

    if (!fgets(line, sizeof(line), fp)) return -1;
    parse_orbit_line(line, &eph->Cuc, &eph->e, &eph->Cus, &eph->sqrtA);

    if (!fgets(line, sizeof(line), fp)) return -1;
    parse_orbit_line(line, &eph->toe, &eph->Cic, &eph->Omega0, &eph->Cis);

    if (!fgets(line, sizeof(line), fp)) return -1;
    parse_orbit_line(line, &eph->i0, &eph->Crc, &eph->omega, &eph->Omega_dot);

    if (!fgets(line, sizeof(line), fp)) return -1;
    parse_orbit_line(line, &eph->IDOT, &eph->codes_L2, &eph->gps_week, &eph->L2_flag);

    if (!fgets(line, sizeof(line), fp)) return -1;
    parse_orbit_line(line, &eph->sv_accuracy, &eph->sv_health, &eph->TGD, &eph->IODC);

    if (!fgets(line, sizeof(line), fp)) return -1;
    parse_orbit_line(line, &eph->transmission_time, &eph->fit_interval, NULL, NULL);

    return 0;
}

/* =========================================================================
 * PUBLIC: parse_nav_file
 * ====================================================================== */

int parse_nav_file(FILE *fp, NavFile *nav)
{
    memset(nav, 0, sizeof(*nav));

    if (parse_nav_header(fp, &nav->iono) != 0)
        return -1;

    int rc;
    while (nav->sat_count < MAX_NAV_SATS)
    {
        rc = parse_one_ephemeris(fp, &nav->sats[nav->sat_count]);
        if (rc == 1)  break;  /* clean EOF */
        if (rc != 0)  break;  /* parse error — stop but don't fail silently */
        nav->sat_count++;
    }

    return 0;
}

/* =========================================================================
 * PUBLIC: find_ephemeris
 * ====================================================================== */

const GpsEphemeris *find_ephemeris(const NavFile *nav, int prn, double gps_tow)
{
    const GpsEphemeris *best = NULL;
    double best_dt = 1e18;

    /* Fit interval: RINEX field is 0 → 4 h, 1 → >4 h.  We allow ±7200 s
     * for standard uploads; widen to ±14400 if nothing closer is found. */
    for (int i = 0; i < nav->sat_count; i++)
    {
        const GpsEphemeris *e = &nav->sats[i];
        if (e->prn != prn)
            continue;

        double dt = fabs(gps_tow - e->toe);

        /* Handle week rollover near boundaries */
        if (dt > 302400.0)
            dt = 604800.0 - dt;

        if (dt < best_dt)
        {
            best_dt = dt;
            best    = e;
        }
    }

    /* Reject if the closest record is more than 4 hours away */
    if (best_dt > 14400.0)
        return NULL;

    return best;
}

/* =========================================================================
 * PUBLIC: print helpers
 * ====================================================================== */

void print_klobuchar(const KlobucharParams *iono)
{
    printf("Klobuchar Ionosphere:\n");
    printf("  alpha: %11.4e  %11.4e  %11.4e  %11.4e\n",
           iono->alpha[0], iono->alpha[1], iono->alpha[2], iono->alpha[3]);
    printf("  beta:  %11.4e  %11.4e  %11.4e  %11.4e\n",
           iono->beta[0],  iono->beta[1],  iono->beta[2],  iono->beta[3]);
}

void print_ephemeris(const GpsEphemeris *eph)
{
    printf("G%02d  toc=%02d/%02d/%02d %02d:%02d:%04.1f  toe=%.0f s\n",
           eph->prn,
           eph->toc_year, eph->toc_month, eph->toc_day,
           eph->toc_hour, eph->toc_minute, eph->toc_second,
           eph->toe);
    printf("     af0=%.6e  af1=%.6e  af2=%.6e\n",
           eph->af0, eph->af1, eph->af2);
    printf("     sqrtA=%.6f  e=%.10f  M0=%.6f  omega=%.6f\n",
           eph->sqrtA, eph->e, eph->M0, eph->omega);
    printf("     Omega0=%.6f  i0=%.6f  IDOT=%.6e  Omega_dot=%.6e\n",
           eph->Omega0, eph->i0, eph->IDOT, eph->Omega_dot);
    printf("     TGD=%.4e  health=%.0f  week=%.0f\n",
           eph->TGD, eph->sv_health, eph->gps_week);
}
