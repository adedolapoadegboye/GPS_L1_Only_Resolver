/*
 * kalman.c — 4-state Extended Kalman Filter for L1 GPS positioning
 *
 * State: x = [X, Y, Z, cdt]  (all metres)
 *
 * Key design choices:
 *
 *   1. RAIM gate is applied first using innovations at the PREDICTED state.
 *      This identifies and discards outliers before any update occurs.
 *
 *   2. Sequential updates recompute the predicted range at the CURRENT (post-
 *      previous-update) state.  This is the correct EKF formulation and
 *      prevents the "stale innovation" problem where a large first update
 *      invalidates the residuals computed for subsequent satellites.
 *
 *   3. P is seeded tightly from the WLS RMS rather than using a fixed large
 *      default.  This keeps Kalman gains proportional to actual uncertainty
 *      from the first epoch.
 *
 *   4. Process noise is asymmetric:
 *        σ_pos = 0.01 m/√s  — static receiver barely moves
 *        σ_clk = 100 m/√s   — TCXO oscillator drifts significantly
 */

#include "kalman.h"
#include "corrections.h"   /* ecef_to_geodetic */
#include "logger.h"

#include <math.h>
#include <string.h>

/* =========================================================================
 * 4×4 helpers
 * ====================================================================== */

static void m4_zero(double A[16]) { memset(A, 0, 16 * sizeof(double)); }

/* P * h  (4×4 × 4×1 → 4×1) */
static void m4_mul_h(const double P[16], const double h[4], double out[4])
{
    for (int r = 0; r < 4; r++) {
        double s = 0.0;
        for (int c = 0; c < 4; c++) s += P[r*4+c] * h[c];
        out[r] = s;
    }
}

/* =========================================================================
 * kf_init / kf_seed
 * ====================================================================== */
void kf_init(KFState *kf) { memset(kf, 0, sizeof(KFState)); }

void kf_seed(KFState *kf, const SolverResult *sol)
{
    kf->x[0] = sol->x;
    kf->x[1] = sol->y;
    kf->x[2] = sol->z;
    kf->x[3] = sol->cdt;

    m4_zero(kf->P);

    /* Seed P from WLS accuracy.  WLS RMS residual is a pseudorange metric;
     * the true position sigma after corrections is roughly rms / PDOP.
     * We use a floor of 30 m and cap at 150 m to keep gains reasonable.  */
    double pos_std = sol->rms_residual / (sol->pdop > 0.5 ? sol->pdop : 2.0);
    if (pos_std < 30.0)  pos_std = 30.0;
    if (pos_std > 150.0) pos_std = 150.0;

    /* Clock sigma scales with TDOP */
    double clk_std = sol->rms_residual * (sol->tdop > 0.5 ? sol->tdop : 1.5);
    if (clk_std < 50.0)  clk_std = 50.0;
    if (clk_std > 500.0) clk_std = 500.0;

    kf->P[0]  = pos_std * pos_std;
    kf->P[5]  = pos_std * pos_std;
    kf->P[10] = pos_std * pos_std;
    kf->P[15] = clk_std * clk_std;

    kf->initialised = 1;
    kf->epoch       = 0;

    LOG_DEBUG("KF seeded: X=%.3f Y=%.3f Z=%.3f cdt=%.3f  P_pos_std=%.1f m  P_clk_std=%.1f m",
              kf->x[0], kf->x[1], kf->x[2], kf->x[3], pos_std, clk_std);
}

/* =========================================================================
 * kf_update — predict + sequential measurement update
 * ====================================================================== */
int kf_update(KFState *kf, const SolverSat *sats, int n,
              double dt, SolverResult *result)
{
    memset(result, 0, sizeof(*result));

    /* ---- Predict: P += Q  (F = I for static receiver) ---- */
    kf->P[0]  += KF_SIGMA_POS * KF_SIGMA_POS * dt;
    kf->P[5]  += KF_SIGMA_POS * KF_SIGMA_POS * dt;
    kf->P[10] += KF_SIGMA_POS * KF_SIGMA_POS * dt;
    kf->P[15] += KF_SIGMA_CLK * KF_SIGMA_CLK * dt;

    /* RAIM gate: wide during warm-up */
    double gate = (kf->epoch < KF_GATE_WARMUP) ? KF_GATE_WARMUP_SIGMA : KF_GATE_SIGMA;

    /* ---- Pass 1: RAIM gate at the PREDICTED state ----
     * Compute all innovations and innovation variances before any update.
     * Outliers are flagged here.  This snapshot is not used for the actual
     * update (we recompute below) — it is purely for the acceptance decision.
     */
    int accept[MAX_SOLVER_SATS];
    int n_accepted = 0;

    for (int i = 0; i < n; i++)
    {
        accept[i] = 0;

        double dsx = sats[i].sat_x - kf->x[0];
        double dsy = sats[i].sat_y - kf->x[1];
        double dsz = sats[i].sat_z - kf->x[2];
        double rng = sqrt(dsx*dsx + dsy*dsy + dsz*dsz);
        if (rng < 1.0) continue;

        double h[4] = { -dsx/rng, -dsy/rng, -dsz/rng, 1.0 };
        double v    = sats[i].corrected_pr - (rng + kf->x[3]);

        /* Measurement noise: R = σ²_pr / w  where w = sin²(el)×snr_weight */
        double sin_el = sin(sats[i].elevation_rad);
        double w      = sin_el * sin_el * sats[i].snr_weight;
        if (w < 0.01) w = 0.01;
        double R = (KF_SIGMA_PR * KF_SIGMA_PR) / w;

        /* Innovation variance S = h P h^T + R */
        double Ph[4];
        m4_mul_h(kf->P, h, Ph);
        double S = R;
        for (int k = 0; k < 4; k++) S += h[k] * Ph[k];
        if (S <= 0.0) continue;

        /* RAIM gate */
        if (fabs(v) > gate * sqrt(S)) {
            LOG_DEBUG("KF ep%d  G%02d  GATE REJECT v=%.1f thresh=%.1f (%.0fσ)",
                      kf->epoch, sats[i].prn, v, gate * sqrt(S), gate);
            continue;
        }
        accept[i] = 1;
        n_accepted++;
    }

    if (n_accepted < 4) {
        LOG_DEBUG("KF ep%d: %d accepted < 4 — epoch skipped", kf->epoch, n_accepted);
        kf->epoch++;
        return -1;
    }

    /* ---- Pass 2: sequential update — recompute residual at CURRENT state ----
     * After each measurement update x changes, so the next measurement's
     * predicted range must be recomputed at the new x.  This is the correct
     * EKF sequential formulation.                                            */
    double rms_sum = 0.0;

    for (int i = 0; i < n; i++)
    {
        if (!accept[i]) continue;

        /* Recompute range at the current (updated) state */
        double dsx = sats[i].sat_x - kf->x[0];
        double dsy = sats[i].sat_y - kf->x[1];
        double dsz = sats[i].sat_z - kf->x[2];
        double rng = sqrt(dsx*dsx + dsy*dsy + dsz*dsz);
        if (rng < 1.0) continue;

        double h[4] = { -dsx/rng, -dsy/rng, -dsz/rng, 1.0 };
        double v    = sats[i].corrected_pr - (rng + kf->x[3]);

        double sin_el = sin(sats[i].elevation_rad);
        double w      = sin_el * sin_el * sats[i].snr_weight;
        if (w < 0.01) w = 0.01;
        double R = (KF_SIGMA_PR * KF_SIGMA_PR) / w;

        double Ph[4];
        m4_mul_h(kf->P, h, Ph);
        double S = R;
        for (int k = 0; k < 4; k++) S += h[k] * Ph[k];
        if (S <= 0.0) continue;

        /* Kalman gain */
        double K[4];
        for (int k = 0; k < 4; k++) K[k] = Ph[k] / S;

        /* State update */
        for (int k = 0; k < 4; k++) kf->x[k] += K[k] * v;

        /* Covariance update: P ← P - K (Ph)^T */
        for (int r = 0; r < 4; r++)
            for (int c = 0; c < 4; c++)
                kf->P[r*4+c] -= K[r] * Ph[c];

        rms_sum += v * v;

        LOG_DEBUG("KF ep%d  G%02d  v=%.2f m  S=%.2f  K3=%.5f  x3=%.2f",
                  kf->epoch, sats[i].prn, v, S, K[3], kf->x[3]);
    }

    kf->epoch++;

    /* ---- Fill result ---- */
    result->x            = kf->x[0];
    result->y            = kf->x[1];
    result->z            = kf->x[2];
    result->cdt          = kf->x[3];
    result->num_sats     = n_accepted;
    result->rms_residual = sqrt(rms_sum / n_accepted);
    result->converged    = 1;
    result->iterations   = 1;

    double lat, lon, h_ell;
    ecef_to_geodetic(kf->x[0], kf->x[1], kf->x[2], &lat, &lon, &h_ell);
    result->lat_deg  = lat * 180.0 / M_PI;
    result->lon_deg  = lon * 180.0 / M_PI;
    result->height_m = h_ell;

    solver_compute_dop(sats, n, kf->x[0], kf->x[1], kf->x[2], result);

    LOG_DEBUG("KF ep%d  lat=%.8f lon=%.8f h=%.4f  cdt=%.2f  rms=%.3f",
              kf->epoch - 1,
              result->lat_deg, result->lon_deg, result->height_m,
              kf->x[3], result->rms_residual);

    return n_accepted;
}
