/**
 * @file    hatch.h
 * @brief   Hatch filter: carrier-phase smoothing of L1 code pseudoranges.
 *
 * The L1 carrier phase observable is ~100× less noisy than the C1 code
 * pseudorange but has an unknown integer cycle ambiguity.  The Hatch filter
 * exploits the precise epoch-to-epoch phase *changes* to smooth the noisy
 * code without needing to resolve the ambiguity:
 *
 *   smooth(k) = (1/N)·C1(k)  +  ((N-1)/N)·(smooth(k-1) + ΔΦ(k))
 *
 * where:
 *   C1(k)    = raw code pseudorange at epoch k           (metres)
 *   ΔΦ(k)   = L1_phase(k) - L1_phase(k-1)  × λ_L1      (metres)
 *   N        = smoothing window length (grows to MAX_HATCH_N, then stays)
 *   λ_L1     = c / f_L1  = 0.19029 m
 *
 * The filter resets for a satellite when:
 *   - A cycle slip is detected  (|ΔΦ - ΔC1| > SLIP_THRESH metres)
 *   - The satellite was absent for one or more epochs
 *
 * After ~100 epochs the code noise drops from ~1–3 m (C1) to ~0.1–0.3 m.
 * This directly reduces the pseudorange RMS residual and tightens the fix.
 *
 * Reference: Hatch, R. (1982). "The synergism of GPS code and carrier
 *            measurements." Proc. 3rd Int. Geodetic Symposium on Satellite
 *            Doppler Positioning, Vol. 2, pp. 1213–1232.
 */

#ifndef HATCH_H
#define HATCH_H

/* Maximum smoothing window — 500 s at 1 Hz gives ~0.05 m noise after filter.
 * For a static post-processing receiver there is no reason to cap earlier;
 * the 1/N code weight becomes 0.002, reducing code noise by ~22× vs raw C1. */
#define MAX_HATCH_N   500

/* Maximum PRN number tracked */
#define MAX_PRN       32

/* Cycle-slip threshold (metres).  If the code-phase divergence exceeds
 * this between consecutive epochs the filter resets for that satellite. */
#define SLIP_THRESH   10.0

/* L1 wavelength λ = c / f_L1  (metres) */
#define L1_WAVELENGTH 0.190293672798

/* -------------------------------------------------------------------------
 * Per-satellite filter state
 * ---------------------------------------------------------------------- */
typedef struct
{
    double smoothed;    /**< Current smoothed pseudorange (m).              */
    double prev_phase;  /**< L1 phase from previous epoch (m, = cycles×λ). */
    int    N;           /**< Current window size (1 … MAX_HATCH_N).         */
    int    valid;       /**< 1 = state is initialised, 0 = reset/empty.    */
} HatchState;

/* -------------------------------------------------------------------------
 * Filter bank — one entry per GPS PRN
 * ---------------------------------------------------------------------- */
typedef struct
{
    HatchState sats[MAX_PRN + 1];  /**< Indexed by PRN (1-based).          */
} HatchFilter;

/* -------------------------------------------------------------------------
 * Public API
 * ---------------------------------------------------------------------- */

/** @brief Zero-initialise all filter states. */
void hatch_init(HatchFilter *hf);

/**
 * @brief Update the filter for one satellite and return the smoothed range.
 *
 * @param hf         The filter bank.
 * @param prn        GPS PRN (1–32).
 * @param code_m     Raw C1 pseudorange (metres).
 * @param phase_cyc  L1 carrier phase (cycles — the raw obs value).
 *                   Pass 0.0 and set phase_valid=0 to force a code-only epoch.
 * @param phase_valid 1 if a valid L1 phase obs is available, 0 otherwise.
 * @return Smoothed pseudorange (metres).  Returns code_m unmodified if the
 *         filter is not yet initialised or phase is unavailable.
 */
double hatch_update(HatchFilter *hf, int prn,
                    double code_m, double phase_cyc, int phase_valid);

/**
 * @brief Reset the filter for a specific PRN (e.g. after confirmed cycle slip).
 */
void hatch_reset(HatchFilter *hf, int prn);

#endif /* HATCH_H */
