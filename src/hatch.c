#include "hatch.h"
#include "logger.h"

#include <math.h>
#include <string.h>

void hatch_init(HatchFilter *hf)
{
    memset(hf, 0, sizeof(*hf));
}

void hatch_reset(HatchFilter *hf, int prn)
{
    if (prn < 1 || prn > MAX_PRN) return;
    memset(&hf->sats[prn], 0, sizeof(HatchState));
    LOG_DEBUG("Hatch G%02d: RESET", prn);
}

double hatch_update(HatchFilter *hf, int prn,
                    double code_m, double phase_cyc, int phase_valid)
{
    if (prn < 1 || prn > MAX_PRN)
        return code_m;

    HatchState *s = &hf->sats[prn];

    /* Convert phase from cycles to metres */
    double phase_m = phase_cyc * L1_WAVELENGTH;

    /* ----------------------------------------------------------------
     * Case 1: no valid phase — return raw code and reset filter so we
     * don't accumulate a stale phase difference next epoch.
     * ---------------------------------------------------------------- */
    if (!phase_valid || phase_m == 0.0)
    {
        hatch_reset(hf, prn);
        return code_m;
    }

    /* ----------------------------------------------------------------
     * Case 2: filter not yet initialised — seed with first code obs.
     * ---------------------------------------------------------------- */
    if (!s->valid)
    {
        s->smoothed   = code_m;
        s->prev_phase = phase_m;
        s->N          = 1;
        s->valid      = 1;
        LOG_DEBUG("Hatch G%02d: INIT  code=%.3f", prn, code_m);
        return code_m;
    }

    /* ----------------------------------------------------------------
     * Case 3: normal update.
     * ΔΦ = phase(k) - phase(k-1)  in metres
     * predicted = smooth(k-1) + ΔΦ
     * divergence = |code(k) - predicted|
     * ---------------------------------------------------------------- */
    double delta_phase = phase_m - s->prev_phase;
    double predicted   = s->smoothed + delta_phase;
    double divergence  = fabs(code_m - predicted);

    /* Cycle slip / outlier — reset and re-seed */
    if (divergence > SLIP_THRESH)
    {
        LOG_DEBUG("Hatch G%02d: SLIP  div=%.2f m  N=%d — reset", prn, divergence, s->N);
        s->smoothed   = code_m;
        s->prev_phase = phase_m;
        s->N          = 1;
        return code_m;
    }

    /* Grow window up to MAX_HATCH_N */
    if (s->N < MAX_HATCH_N)
        s->N++;

    /* Hatch recursion */
    s->smoothed   = (1.0 / s->N) * code_m
                  + ((s->N - 1.0) / s->N) * predicted;
    s->prev_phase = phase_m;

    LOG_DEBUG("Hatch G%02d: N=%3d  raw=%.3f  smooth=%.3f  reduction=%.3f m",
              prn, s->N, code_m, s->smoothed, code_m - s->smoothed);

    return s->smoothed;
}
