#include "sat_pos.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

/* =========================================================================
 * Satellite clock bias  (IS-GPS-200 §20.3.3.3.3.1)
 * ====================================================================== */

double compute_sat_clock(const GpsEphemeris *eph, double gps_tow)
{
    /* Time from clock reference epoch */
    double dt = gps_tow - eph->toc;
    if (dt >  302400.0) dt -= 604800.0;
    if (dt < -302400.0) dt += 604800.0;

    /* Eccentric anomaly needed for relativistic term */
    double A  = eph->sqrtA * eph->sqrtA;
    double n0 = sqrt(GPS_MU / (A * A * A));
    double n  = n0 + eph->delta_n;

    double tk = gps_tow - eph->toe;
    if (tk >  302400.0) tk -= 604800.0;
    if (tk < -302400.0) tk += 604800.0;

    double Mk = eph->M0 + n * tk;

    /* Kepler iteration */
    double Ek = Mk;
    for (int i = 0; i < 12; i++)
        Ek = Mk + eph->e * sin(Ek);

    /* Relativistic correction  (IS-GPS-200 eq. 4) */
    double dtr = GPS_F_REL * eph->e * eph->sqrtA * sin(Ek);

    /* Polynomial clock model */
    double bias = eph->af0 + eph->af1 * dt + eph->af2 * dt * dt + dtr;

    /* Remove group delay for L1 single-frequency users */
    bias -= eph->TGD;

    return bias;
}

/* =========================================================================
 * Full satellite state  (IS-GPS-200 Table 20-IV)
 * ====================================================================== */

int compute_sat_state(const GpsEphemeris *eph, double gps_tow, SatState *state)
{
    memset(state, 0, sizeof(*state));

    /* Reject unhealthy satellites */
    if (eph->sv_health != 0.0)
        return -1;

    /* ------------------------------------------------------------------
     * Step 1 — Semi-major axis and mean motion
     * ------------------------------------------------------------------ */
    double A  = eph->sqrtA * eph->sqrtA;          /* semi-major axis (m)  */
    double n0 = sqrt(GPS_MU / (A * A * A));        /* computed mean motion */
    double n  = n0 + eph->delta_n;                 /* corrected mean motion */

    /* ------------------------------------------------------------------
     * Step 2 — Time from ephemeris reference epoch  tk
     * ------------------------------------------------------------------ */
    double tk = gps_tow - eph->toe;
    if (tk >  302400.0) tk -= 604800.0;
    if (tk < -302400.0) tk += 604800.0;

    /* ------------------------------------------------------------------
     * Step 3 — Mean anomaly
     * ------------------------------------------------------------------ */
    double Mk = eph->M0 + n * tk;

    /* ------------------------------------------------------------------
     * Step 4 — Kepler's equation: solve for eccentric anomaly Ek
     * Iterate until change < 1e-12 rad (typically 4–6 iterations)
     * ------------------------------------------------------------------ */
    double Ek   = Mk;
    double Ek_prev;
    do {
        Ek_prev = Ek;
        Ek = Mk + eph->e * sin(Ek);
    } while (fabs(Ek - Ek_prev) > 1e-12);

    /* ------------------------------------------------------------------
     * Step 5 — True anomaly vk
     * ------------------------------------------------------------------ */
    double sin_vk = sqrt(1.0 - eph->e * eph->e) * sin(Ek) / (1.0 - eph->e * cos(Ek));
    double cos_vk = (cos(Ek) - eph->e)          / (1.0 - eph->e * cos(Ek));
    double vk     = atan2(sin_vk, cos_vk);

    /* ------------------------------------------------------------------
     * Step 6 — Argument of latitude  φk = vk + ω
     * ------------------------------------------------------------------ */
    double phi_k = vk + eph->omega;

    /* ------------------------------------------------------------------
     * Step 7 — Second-order harmonic corrections
     * ------------------------------------------------------------------ */
    double sin2phi = sin(2.0 * phi_k);
    double cos2phi = cos(2.0 * phi_k);

    double du = eph->Cus * sin2phi + eph->Cuc * cos2phi;   /* arg latitude  */
    double dr = eph->Crs * sin2phi + eph->Crc * cos2phi;   /* radius        */
    double di = eph->Cis * sin2phi + eph->Cic * cos2phi;   /* inclination   */

    /* ------------------------------------------------------------------
     * Step 8 — Corrected argument of latitude, radius, inclination
     * ------------------------------------------------------------------ */
    double uk = phi_k + du;
    double rk = A * (1.0 - eph->e * cos(Ek)) + dr;
    double ik = eph->i0 + di + eph->IDOT * tk;

    /* ------------------------------------------------------------------
     * Step 9 — Position in orbital plane
     * ------------------------------------------------------------------ */
    double xk_prime = rk * cos(uk);
    double yk_prime = rk * sin(uk);

    /* ------------------------------------------------------------------
     * Step 10 — Corrected longitude of ascending node
     * Accounts for Earth's rotation during signal travel and node precession.
     * ------------------------------------------------------------------ */
    double Omega_k = eph->Omega0
                   + (eph->Omega_dot - GPS_OMEGA_E_DOT) * tk
                   - GPS_OMEGA_E_DOT * eph->toe;

    /* ------------------------------------------------------------------
     * Step 11 — ECEF coordinates
     * ------------------------------------------------------------------ */
    double cos_Omega = cos(Omega_k);
    double sin_Omega = sin(Omega_k);
    double cos_ik    = cos(ik);
    double sin_ik    = sin(ik);

    state->x = xk_prime * cos_Omega - yk_prime * cos_ik * sin_Omega;
    state->y = xk_prime * sin_Omega + yk_prime * cos_ik * cos_Omega;
    state->z = yk_prime * sin_ik;

    /* ------------------------------------------------------------------
     * Step 12 — Satellite clock bias (includes relativistic correction)
     * ------------------------------------------------------------------ */
    state->clk_bias  = compute_sat_clock(eph, gps_tow);
    state->clk_drift = eph->af1 + 2.0 * eph->af2 * (gps_tow - eph->toc);

    return 0;
}

/* =========================================================================
 * Print helper
 * ====================================================================== */

void print_sat_state(int prn, const SatState *state)
{
    printf("G%02d  X=%14.3f m  Y=%14.3f m  Z=%14.3f m  "
           "clk=%13.6e s\n",
           prn, state->x, state->y, state->z, state->clk_bias);
}
