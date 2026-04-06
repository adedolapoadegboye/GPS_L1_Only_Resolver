/**
 * @file    kalman.h
 * @brief   Extended Kalman Filter for L1 GPS positioning.
 *
 * State vector (4 components):
 *   x[0..2] = receiver ECEF position  (metres)
 *   x[3]    = receiver clock bias × c (metres)
 *
 * Why 4 states and not 5?
 * -----------------------
 * Adding a 5th ZWD state requires ≥5 independent satellite measurements per
 * epoch after outlier rejection.  With a 15° elevation mask and typical urban
 * visibility of 6–8 satellites, only 4–6 survive the innovation gate.  With
 * exactly 4 measurements and 5 unknowns the system is rank-deficient: the
 * filter can fit 4 measurements perfectly by trading off ZWD against position,
 * then the RAIM gate rejects all remaining measurements as inconsistent.  The
 * 4-state formulation is the correct choice for robustness with sparse geometry.
 *
 * ZWD is instead handled by running the full Saastamoinen model (which already
 * absorbs dry + wet to ~0.5 m accuracy) and letting the clock state absorb
 * any small common-mode residual.
 *
 * Process model  (static receiver):
 *   position:  random walk, very low process noise (σ_pos = 0.01 m/√s)
 *   clock:     random walk, receiver oscillator (σ_clk = 100 m/√s)
 *
 * Measurement model  (per satellite i):
 *   z_i    = corrected pseudorange (code + sat_clk + iono + tropo already applied)
 *   h_i(x) = geometric_range(sat_i, x[0..2]) + x[3]
 *   v_i    = z_i - h_i(x)
 *
 * Outlier rejection (RAIM-style innovation gate):
 *   Warm-up phase (first KF_GATE_WARMUP epochs): gate = KF_GATE_WARMUP_SIGMA
 *   Running phase: gate = KF_GATE_SIGMA
 *   A measurement is rejected if |v_i| > gate × sqrt(S_i).
 *
 * Clock feedback:
 *   The estimated clock bias x[3] is carried epoch-to-epoch via the KF
 *   state, exploiting receiver oscillator continuity rather than re-estimating
 *   from scratch each second.
 */

#ifndef KALMAN_H
#define KALMAN_H

#include "solver.h"   /* SolverSat, SolverResult */

/* -------------------------------------------------------------------------
 * Process noise parameters (tuned for a static receiver at 1 Hz)
 * ---------------------------------------------------------------------- */
#define KF_SIGMA_POS        0.01    /**< Position process noise  (m/√s)     */
#define KF_SIGMA_CLK        100.0   /**< Clock process noise     (m/√s)     */

/** Initial uncertainty on the cold-start position (m, 1-sigma) */
#define KF_INIT_POS_STD     200.0
/** Initial clock uncertainty (m, 1-sigma) */
#define KF_INIT_CLK_STD     3000.0

/** RAIM gate (running): reject if |v| > this × σ_innovation */
#define KF_GATE_SIGMA       4.0
/** RAIM gate (warm-up): wider gate while filter is converging */
#define KF_GATE_WARMUP_SIGMA 10.0
/** Number of epochs to use the wider warm-up gate */
#define KF_GATE_WARMUP      20

/** Pseudorange measurement noise floor (m, 1-sigma) */
#define KF_SIGMA_PR         2.0

/* -------------------------------------------------------------------------
 * KF state
 * ---------------------------------------------------------------------- */

typedef struct
{
    double x[4];       /**< State vector [X, Y, Z, cdt]  (m)                */
    double P[16];      /**< 4×4 covariance matrix, row-major                */
    int    initialised;/**< 0 = cold start, 1 = running                     */
    int    epoch;      /**< Epoch counter                                    */
} KFState;

/* -------------------------------------------------------------------------
 * Public API
 * ---------------------------------------------------------------------- */

/** @brief Zero-initialise a KFState. */
void kf_init(KFState *kf);

/**
 * @brief Seed the KF with a WLS solution on the first epoch.
 *
 * Sets x[0..2] from the WLS ECEF position, x[3] from the WLS clock bias.
 * Initialises P with KF_INIT_*_STD diagonal values.
 */
void kf_seed(KFState *kf, const SolverResult *sol);

/**
 * @brief Run one complete KF cycle: predict + sequential measurement update.
 *
 * All satellite measurements are pre-computed at the state position before
 * any update.  Residuals are computed, the RAIM gate is applied, then each
 * accepted measurement is processed sequentially via the scalar Kalman update.
 *
 * @param kf        KF state (in/out).
 * @param sats      Corrected satellite inputs.
 * @param n         Number of satellites.
 * @param dt        Time since last update (seconds, typically 1.0).
 * @param result    Populated with position, DOP, residuals.
 * @return  Number of measurements accepted (≥0), or -1 if < 4 accepted.
 */
int kf_update(KFState *kf, const SolverSat *sats, int n,
              double dt, SolverResult *result);

#endif /* KALMAN_H */
