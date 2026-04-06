/**
 * @file    nav.h
 * @brief   GPS RINEX 2 navigation file parser — structures and interface.
 *
 * Parses broadcast ephemeris from a RINEX 2 navigation file (.YYn).
 * Each satellite record provides the 28 Keplerian + perturbation parameters
 * needed to compute satellite ECEF position at any time within the fit interval.
 *
 * Reference: IS-GPS-200 Table 20-III (signal-in-space parameters)
 *            RINEX 2.11 specification, Section 4
 */

#ifndef NAV_H
#define NAV_H

#include <stdio.h>

/* -------------------------------------------------------------------------
 * Limits
 * ---------------------------------------------------------------------- */

/** Maximum ephemeris records stored from one navigation file. */
#define MAX_NAV_SATS 512

/* -------------------------------------------------------------------------
 * Klobuchar ionosphere model coefficients
 * Broadcast in the navigation file header; used for L1 single-frequency
 * ionospheric delay correction (IS-GPS-200 Section 20.3.3.5.2.5).
 * ---------------------------------------------------------------------- */

typedef struct
{
    double alpha[4]; /**< ION ALPHA: a0–a3 (s, s/sc, s/sc^2, s/sc^3)  */
    double beta[4];  /**< ION BETA:  b0–b3 (s, s/sc, s/sc^2, s/sc^3)  */
} KlobucharParams;

/* -------------------------------------------------------------------------
 * GPS broadcast ephemeris — one record per satellite per upload
 * Field names follow IS-GPS-200 Table 20-III naming conventions.
 * ---------------------------------------------------------------------- */

typedef struct
{
    /* --- Satellite ID --------------------------------------------------- */
    int prn; /**< GPS PRN number (1–32).                               */

    /* --- Clock reference epoch (toc) ------------------------------------ */
    int    toc_year;   /**< Year   of clock reference epoch.           */
    int    toc_month;  /**< Month  of clock reference epoch.           */
    int    toc_day;    /**< Day    of clock reference epoch.           */
    int    toc_hour;   /**< Hour   of clock reference epoch.           */
    int    toc_minute; /**< Minute of clock reference epoch.           */
    double toc_second; /**< Second of clock reference epoch.           */
    double toc;        /**< toc as GPS seconds-of-week (computed).     */

    /* --- Satellite clock parameters (IS-GPS-200 §20.3.3.3.3.1) --------- */
    double af0; /**< Clock bias           (s)                          */
    double af1; /**< Clock drift          (s/s)                        */
    double af2; /**< Clock drift rate     (s/s^2)                      */

    /* --- Broadcast orbit 1 ---------------------------------------------- */
    double IODE;    /**< Issue of data, ephemeris                      */
    double Crs;     /**< Amplitude of sine   harmonic correction to r  (m)   */
    double delta_n; /**< Mean motion difference from computed value (rad/s)   */
    double M0;      /**< Mean anomaly at reference time               (rad)   */

    /* --- Broadcast orbit 2 ---------------------------------------------- */
    double Cuc;   /**< Amplitude of cosine harmonic correction to u  (rad)  */
    double e;     /**< Eccentricity                                  (-)    */
    double Cus;   /**< Amplitude of sine   harmonic correction to u  (rad)  */
    double sqrtA; /**< Square root of semi-major axis                (m^0.5)*/

    /* --- Broadcast orbit 3 ---------------------------------------------- */
    double toe;    /**< Reference time of ephemeris (GPS sec-of-week) (s)   */
    double Cic;    /**< Amplitude of cosine harmonic correction to i  (rad) */
    double Omega0; /**< Longitude of ascending node at weekly epoch   (rad) */
    double Cis;    /**< Amplitude of sine   harmonic correction to i  (rad) */

    /* --- Broadcast orbit 4 ---------------------------------------------- */
    double i0;        /**< Inclination angle at reference time         (rad) */
    double Crc;       /**< Amplitude of cosine harmonic correction to r (m)  */
    double omega;     /**< Argument of perigee                         (rad) */
    double Omega_dot; /**< Rate of right ascension                  (rad/s)  */

    /* --- Broadcast orbit 5 ---------------------------------------------- */
    double IDOT;      /**< Rate of inclination angle               (rad/s)   */
    double codes_L2;  /**< Codes on L2 channel                              */
    double gps_week;  /**< GPS week number (continuous, not mod 1024)       */
    double L2_flag;   /**< L2 P-code flag                                   */

    /* --- Broadcast orbit 6 ---------------------------------------------- */
    double sv_accuracy; /**< SV accuracy                              (m)    */
    double sv_health;   /**< SV health (0 = healthy)                        */
    double TGD;         /**< Group delay differential L1-L2           (s)    */
    double IODC;        /**< Issue of data, clock                           */

    /* --- Broadcast orbit 7 ---------------------------------------------- */
    double transmission_time; /**< Message transmission time (GPS sow) (s)  */
    double fit_interval;      /**< Fit interval (0 = 4 h, 1 = >4 h)        */
} GpsEphemeris;

/* -------------------------------------------------------------------------
 * Navigation file container
 * ---------------------------------------------------------------------- */

typedef struct
{
    KlobucharParams iono;           /**< Klobuchar coefficients from header. */
    GpsEphemeris    sats[MAX_NAV_SATS]; /**< All parsed ephemeris records.  */
    int             sat_count;      /**< Number of records loaded.          */
} NavFile;

/* -------------------------------------------------------------------------
 * Public API
 * ---------------------------------------------------------------------- */

/**
 * @brief Parse an entire RINEX 2 GPS navigation file.
 *
 * Reads the header (Klobuchar coefficients) then all satellite records.
 * @param fp      Open FILE* positioned at the start of the file.
 * @param nav     Output: populated on success.
 * @return 0 on success, -1 on error.
 */
int parse_nav_file(FILE *fp, NavFile *nav);

/**
 * @brief Find the best-fit ephemeris for a given PRN at a given GPS time.
 *
 * Selects the record whose toe is closest to @p gps_tow and within the
 * fit interval.
 *
 * @param nav     Populated NavFile.
 * @param prn     GPS PRN (1–32).
 * @param gps_tow GPS time of week (seconds).
 * @return Pointer to the best GpsEphemeris, or NULL if none found.
 */
const GpsEphemeris *find_ephemeris(const NavFile *nav, int prn, double gps_tow);

/**
 * @brief Print a summary of one ephemeris record to stdout.
 * @param eph  Pointer to the GpsEphemeris to print.
 */
void print_ephemeris(const GpsEphemeris *eph);

/**
 * @brief Print the Klobuchar ionosphere parameters to stdout.
 * @param iono  Pointer to the KlobucharParams to print.
 */
void print_klobuchar(const KlobucharParams *iono);

#endif /* NAV_H */
