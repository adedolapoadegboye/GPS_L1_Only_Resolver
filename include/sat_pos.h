/**
 * @file    sat_pos.h
 * @brief   GPS satellite ECEF position and clock bias computation.
 *
 * Implements the IS-GPS-200 Table 20-IV algorithm:
 *   ephemeris parameters → satellite ECEF XYZ + clock bias at transmit time.
 *
 * Reference: IS-GPS-200 rev. M, Section 20.3.3.4.3 and Table 20-IV.
 */

#ifndef SAT_POS_H
#define SAT_POS_H

#include "nav.h"

/* -------------------------------------------------------------------------
 * Physical / WGS-84 constants
 * ---------------------------------------------------------------------- */

/** WGS-84 gravitational parameter μ = GM  (m^3/s^2) */
#define GPS_MU          3.986005e14

/** WGS-84 Earth rotation rate  (rad/s) */
#define GPS_OMEGA_E_DOT 7.2921151467e-5

/** Speed of light  (m/s) */
#define GPS_C           2.99792458e8

/** L1 carrier frequency  (Hz) */
#define GPS_F_L1        1.575420e9

/** Relativistic clock correction constant F = -2√μ / c²  (s/m^0.5) */
#define GPS_F_REL       (-4.442807633e-10)

/* -------------------------------------------------------------------------
 * Output structure
 * ---------------------------------------------------------------------- */

typedef struct
{
    double x;          /**< Satellite ECEF X  (m)                          */
    double y;          /**< Satellite ECEF Y  (m)                          */
    double z;          /**< Satellite ECEF Z  (m)                          */
    double clk_bias;   /**< Satellite clock bias  (s)                      */
    double clk_drift;  /**< Satellite clock drift (s/s)  — for future use  */
} SatState;

/* -------------------------------------------------------------------------
 * Public API
 * ---------------------------------------------------------------------- */

/**
 * @brief Compute satellite ECEF position and clock bias at transmit time.
 *
 * Follows IS-GPS-200 Table 20-IV step-by-step.  Iterates Kepler's equation
 * to convergence (< 1e-12 rad), applies orbital harmonic corrections, then
 * rotates into ECEF accounting for Earth rotation during signal travel.
 *
 * @param eph      Broadcast ephemeris for the satellite.
 * @param gps_tow  GPS time of week of signal transmission (seconds).
 * @param state    Output: ECEF position + clock terms.
 * @return 0 on success, -1 if ephemeris is flagged unhealthy.
 */
int compute_sat_state(const GpsEphemeris *eph, double gps_tow, SatState *state);

/**
 * @brief Compute satellite clock bias only (no position).
 *
 * Faster than compute_sat_state() when only the clock correction is needed.
 * Includes relativistic correction.
 *
 * @param eph      Broadcast ephemeris.
 * @param gps_tow  GPS time of signal transmission (seconds).
 * @return Clock bias in seconds.
 */
double compute_sat_clock(const GpsEphemeris *eph, double gps_tow);

/**
 * @brief Print a SatState to stdout for debugging.
 * @param prn    GPS PRN number.
 * @param state  Populated SatState.
 */
void print_sat_state(int prn, const SatState *state);

#endif /* SAT_POS_H */
