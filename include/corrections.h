/**
 * @file    corrections.h
 * @brief   L1 pseudorange error correction models.
 *
 * Applies three corrections to the raw C1 pseudorange before the
 * least-squares solver.  Each correction removes a known error source:
 *
 *   corrected_pr = C1
 *                - c * sat_clk_bias          (satellite clock error)
 *                + iono_delay_m              (ionospheric group delay)
 *                + tropo_delay_m             (tropospheric delay)
 *
 * References:
 *   Klobuchar model  — IS-GPS-200 rev. M, Section 20.3.3.5.2.5
 *   Saastamoinen     — Saastamoinen (1973), simplified standard-atmosphere form
 */

#ifndef CORRECTIONS_H
#define CORRECTIONS_H

#include "nav.h"      /* KlobucharParams */
#include "sat_pos.h"  /* SatState, GPS_C  */

/* -------------------------------------------------------------------------
 * Per-satellite correction breakdown
 * Filled by correct_pseudorange() for each satellite.
 * ---------------------------------------------------------------------- */

typedef struct
{
    double raw_pr;          /**< Raw C1 pseudorange from obs file      (m) */
    double sat_clk_corr;    /**< Satellite clock correction: -c*bias   (m) */
    double iono_delay;      /**< Klobuchar L1 ionospheric delay        (m) */
    double tropo_delay;     /**< Saastamoinen tropospheric delay       (m) */
    double corrected_pr;    /**< Final corrected pseudorange           (m) */
    double elevation_deg;   /**< Satellite elevation angle             (deg) */
    double azimuth_deg;     /**< Satellite azimuth angle (N=0, E=90)  (deg) */
} CorrectedObs;

/* -------------------------------------------------------------------------
 * Public API
 * ---------------------------------------------------------------------- */

/**
 * @brief Convert ECEF XYZ to geodetic latitude, longitude, height.
 *
 * Uses the Bowring iterative method (3 iterations are sufficient for
 * sub-millimetre accuracy at GPS altitudes).
 *
 * @param x, y, z   ECEF coordinates (m).
 * @param lat_rad   Output: geodetic latitude  (radians, +N).
 * @param lon_rad   Output: geodetic longitude (radians, +E).
 * @param height_m  Output: ellipsoidal height (m).
 */
void ecef_to_geodetic(double x, double y, double z,
                      double *lat_rad, double *lon_rad, double *height_m);

/**
 * @brief Compute satellite elevation and azimuth from receiver position.
 *
 * @param rx_x, rx_y, rx_z   Receiver ECEF position (m).
 * @param sat_x, sat_y, sat_z Satellite ECEF position (m).
 * @param elevation_rad  Output: elevation above horizon (radians).
 * @param azimuth_rad    Output: azimuth from North, clockwise (radians).
 */
void compute_elevation_azimuth(double rx_x,  double rx_y,  double rx_z,
                                double sat_x, double sat_y, double sat_z,
                                double *elevation_rad, double *azimuth_rad);

/**
 * @brief Compute L1 ionospheric delay using the Klobuchar model.
 *
 * Implements IS-GPS-200 Section 20.3.3.5.2.5 exactly.
 * Returns the one-way delay in metres (always positive — adds to range).
 *
 * @param iono          Klobuchar alpha/beta coefficients from nav header.
 * @param rx_lat_rad    Receiver geodetic latitude  (radians).
 * @param rx_lon_rad    Receiver geodetic longitude (radians).
 * @param elevation_rad Satellite elevation angle   (radians).
 * @param azimuth_rad   Satellite azimuth angle     (radians).
 * @param gps_tow       GPS time of week            (seconds).
 * @return Ionospheric delay in metres.
 */
double klobuchar_iono_delay(const KlobucharParams *iono,
                             double rx_lat_rad, double rx_lon_rad,
                             double elevation_rad, double azimuth_rad,
                             double gps_tow);

/**
 * @brief Estimate tropospheric delay using a simplified Saastamoinen model.
 *
 * Assumes standard atmosphere (P=1013.25 hPa, T=288.15 K, RH=50%).
 * Scales the zenith delay to the satellite elevation via a mapping function.
 * Accuracy: ~1–3 cm RMS for elevations > 10°.
 *
 * @param elevation_rad  Satellite elevation angle (radians).
 * @param height_m       Receiver height above ellipsoid (m).
 * @return Tropospheric delay in metres.
 */
double saastamoinen_tropo_delay(double elevation_rad, double height_m);

/**
 * @brief Apply all corrections to a raw C1 pseudorange.
 *
 * Combines satellite clock, ionospheric, and tropospheric corrections.
 * Elevation/azimuth are computed internally and stored in @p out.
 *
 * @param raw_pr         Raw C1 pseudorange (m).
 * @param state          Satellite ECEF state from compute_sat_state().
 * @param rx_x,rx_y,rx_z Approximate receiver ECEF position (m).
 * @param iono           Klobuchar coefficients.
 * @param gps_tow        GPS time of week (s).
 * @param out            Output: full correction breakdown.
 */
void correct_pseudorange(double raw_pr,
                          const SatState *state,
                          double rx_x, double rx_y, double rx_z,
                          const KlobucharParams *iono,
                          double gps_tow,
                          CorrectedObs *out);

#endif /* CORRECTIONS_H */
