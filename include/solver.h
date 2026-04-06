/**
 * @file    solver.h
 * @brief   Weighted Least-Squares GNSS position solver.
 *
 * Solves for the four unknowns [x, y, z, cdt] — receiver ECEF position and
 * receiver clock bias — from a set of corrected pseudoranges and known
 * satellite positions.
 *
 * Algorithm (IS-GPS-200 / standard geodetic method):
 *
 *   The pseudorange equation is non-linear:
 *     rho_i = sqrt((xs_i-x)^2 + (ys_i-y)^2 + (zs_i-z)^2) + cdt + eps_i
 *
 *   We linearise around an approximate position x0 = [x0,y0,z0,cdt0]:
 *     H * dx = dy
 *
 *   where:
 *     H  = geometry matrix  (n x 4), each row = [-ux, -uy, -uz, 1]
 *          (unit vector from receiver to satellite, negated)
 *     dy = residual vector  (n x 1) = measured - predicted range
 *     dx = correction       [dx, dy, dz, d(cdt)]
 *
 *   Weighting: each satellite is weighted by sin^2(elevation) to
 *   down-weight low-elevation satellites that carry more iono/tropo error.
 *
 *   WLS solution: dx = (H^T W H)^-1 H^T W dy
 *
 *   Iterate until |dx| < 1e-4 m (typically 4–6 iterations).
 *
 * Reference: Misra & Enge, "Global Positioning System", 2nd ed., Ch. 4.
 */

#ifndef SOLVER_H
#define SOLVER_H

#include "corrections.h"

/* -------------------------------------------------------------------------
 * Limits
 * ---------------------------------------------------------------------- */

/** Maximum satellites the solver will accept in one epoch. */
#define MAX_SOLVER_SATS 64

/* -------------------------------------------------------------------------
 * Input: one satellite's contribution to the solver
 * ---------------------------------------------------------------------- */

typedef struct
{
    double corrected_pr;   /**< Corrected pseudorange (m) from Stage 4.   */
    double sat_x;          /**< Satellite ECEF X (m).                     */
    double sat_y;          /**< Satellite ECEF Y (m).                     */
    double sat_z;          /**< Satellite ECEF Z (m).                     */
    double elevation_rad;  /**< Elevation angle (rad) — used for weighting.*/
    double snr_weight;     /**< SNR-derived weight multiplier (0.0–1.0).
                                Set to 1.0 if S1 is unavailable.          */
    int    prn;            /**< GPS PRN — for logging only.               */
} SolverSat;

/* -------------------------------------------------------------------------
 * Output: position solution
 * ---------------------------------------------------------------------- */

typedef struct
{
    /* --- Position & clock -------------------------------------------- */
    double x, y, z;       /**< Solved receiver ECEF position (m).         */
    double cdt;           /**< Receiver clock bias × c  (m).              */

    /* --- Geodetic coordinates (filled after solve) -------------------- */
    double lat_deg;       /**< Geodetic latitude  (degrees, +N).          */
    double lon_deg;       /**< Geodetic longitude (degrees, +E).          */
    double height_m;      /**< Ellipsoidal height (m).                    */

    /* --- DOP values (filled after solve) ------------------------------ */
    double gdop;  /**< Geometric DOP  — overall solution quality.         */
    double pdop;  /**< Position DOP   — 3D position quality.              */
    double hdop;  /**< Horizontal DOP — latitude/longitude quality.       */
    double vdop;  /**< Vertical DOP   — height quality.                   */
    double tdop;  /**< Time DOP       — clock bias quality.               */

    /* --- Diagnostics -------------------------------------------------- */
    int    iterations;    /**< Number of iterations to convergence.        */
    int    num_sats;      /**< Number of satellites used.                  */
    double rms_residual;  /**< RMS of post-fit pseudorange residuals (m). */
    int    converged;     /**< 1 if solution converged, 0 otherwise.      */
} SolverResult;

/* -------------------------------------------------------------------------
 * Public API
 * ---------------------------------------------------------------------- */

/**
 * @brief Solve for receiver ECEF position and clock bias.
 *
 * @param sats      Array of satellite inputs (at least 4 required).
 * @param n         Number of satellites.
 * @param x0,y0,z0  Initial position estimate (approx ECEF from obs header).
 * @param result    Output: solved position and diagnostics.
 * @return 0 on success, -1 if fewer than 4 satellites or no convergence.
 */
int wls_solve(const SolverSat *sats, int n,
              double x0, double y0, double z0,
              SolverResult *result);

/**
 * @brief Compute DOP values at a given ECEF position from a satellite set.
 *
 * Uses the unweighted H^T H to reflect pure geometry (not the weight scheme).
 * Called by the Kalman filter after each update to report geometry quality.
 *
 * @param sats   Satellite array (only sat_x/y/z and elevation_rad used).
 * @param n      Number of satellites.
 * @param x,y,z  Receiver ECEF position (m).
 * @param result DOP fields written into result->gdop/pdop/hdop/vdop/tdop.
 */
void solver_compute_dop(const SolverSat *sats, int n,
                        double x, double y, double z,
                        SolverResult *result);

/**
 * @brief Print a SolverResult summary to the logger at INFO level.
 */
void print_solver_result(const SolverResult *result);

#endif /* SOLVER_H */
