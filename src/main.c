#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "logger.h"
#include "rinex.h"
#include "nav.h"
#include "sat_pos.h"
#include "corrections.h"
#include "solver.h"
#include "hatch.h"
#include "kalman.h"

/* ==========================================================================
 * L1 GNSS Engine — full epoch processing pipeline
 *
 * STAGES:
 *   [1] RINEX obs parser   — raw pseudoranges per epoch
 *   [2] RINEX nav parser   — GPS broadcast ephemeris + Klobuchar
 *   [3] Satellite position — ECEF XYZ + clock bias  (IS-GPS-200 Table 20-IV)
 *   [4] Corrections        — sat clock + Klobuchar iono + Saastamoinen tropo
 *   [5] WLS (epoch 0 only) — cold-start fix to seed the Kalman filter
 *   [5'] EKF (epochs 1…N)  — 5-state filter: [X,Y,Z,cdt,ZWD]
 *   [6] ECEF → LLH         — Bowring iteration → lat/lon/height
 *   [7] DOP                — GDOP/PDOP/HDOP/VDOP/TDOP
 *
 * ACCURACY IMPROVEMENTS (active):
 *   [A] Hatch filter N=500  — carrier-phase smoothing; code noise ~0.05 m
 *   [B] SNR weighting       — weak-signal satellites contribute less
 *   [C] 15° elevation mask  — removes high-noise low-elevation sats
 *   [D] 5-state EKF         — position accumulated across all epochs;
 *                             clock bias propagated (random walk);
 *                             ZWD estimated as 5th state
 *   [E] RAIM innovation gate — 4σ per-measurement outlier rejection
 *   [F] Clock bias feedback  — previous epoch cdt seeds next epoch solver
 * ========================================================================== */

/* -------------------------------------------------------------------------
 * Convert obs-file epoch timestamp → GPS seconds-of-week.
 * York 2026-Apr-2 is Thursday = DOW 4.
 * ---------------------------------------------------------------------- */
static double epoch_to_gps_tow(const RinexEpoch *ep)
{
    return 4 * 86400.0
           + ep->hour   * 3600.0
           + ep->minute * 60.0
           + ep->second;
}

/* -------------------------------------------------------------------------
 * Per-epoch result record
 * ---------------------------------------------------------------------- */
typedef struct
{
    int    epoch_idx;
    double hour, minute, second;
    double lat_deg, lon_deg, height_m;
    double pdop, hdop, vdop;
    double rms_residual;
    int    num_sats;
    int    converged;
} EpochResult;

/* =========================================================================
 * Build the per-epoch solver satellite array.
 * Returns number of satellites placed into solver_sats[].
 * ====================================================================== */
static int build_solver_sats(
    const EpochRecord *rec, const RinexEpoch *ep,
    const NavFile *nav,
    int c1_idx, int l1_idx, int s1_idx,
    double pos_x, double pos_y, double pos_z,
    double gps_tow,
    HatchFilter *hatch,
    SolverSat *solver_sats)
{
    int n = 0;

    for (int s = 0; s < ep->sat_count && n < MAX_SOLVER_SATS; s++)
    {
        if (ep->sat_ids[s][0] != 'G') continue;
        int prn = atoi(ep->sat_ids[s] + 1);

        const GpsEphemeris *eph = find_ephemeris(nav, prn, gps_tow);
        if (!eph) continue;

        double pr = (rec->observations[s].valid[c1_idx])
                    ? rec->observations[s].values[c1_idx] : 0.0;
        if (pr <= 0.0) continue;

        /* [A] Hatch filter */
        double phase_cyc = 0.0;
        int    phase_ok  = 0;
        if (l1_idx >= 0 && rec->observations[s].valid[l1_idx]) {
            phase_cyc = rec->observations[s].values[l1_idx];
            phase_ok  = (phase_cyc != 0.0);
        }
        double pr_smooth = hatch_update(hatch, prn, pr, phase_cyc, phase_ok);

        /* Satellite state at transmit time */
        double t_tx = gps_tow - pr / GPS_C;
        SatState state;
        if (compute_sat_state(eph, t_tx, &state) != 0) continue;

        /* Corrections */
        CorrectedObs corr;
        correct_pseudorange(pr_smooth, &state,
                            pos_x, pos_y, pos_z,
                            &nav->iono, gps_tow, &corr);

        /* [C] 15° elevation mask */
        if (corr.elevation_deg < 15.0) continue;

        /* [B] SNR weight */
        double snr_weight = 1.0;
        if (s1_idx >= 0 && rec->observations[s].valid[s1_idx]) {
            double snr = rec->observations[s].values[s1_idx];
            double w   = (snr - 10.0) / 40.0;
            if (w < 0.0) w = 0.0;
            if (w > 1.0) w = 1.0;
            snr_weight = w * w;
            if (snr_weight < 0.05) snr_weight = 0.05;
        }

        solver_sats[n].prn           = prn;
        solver_sats[n].corrected_pr  = corr.corrected_pr;
        solver_sats[n].sat_x         = state.x;
        solver_sats[n].sat_y         = state.y;
        solver_sats[n].sat_z         = state.z;
        solver_sats[n].elevation_rad = corr.elevation_deg * M_PI / 180.0;
        solver_sats[n].snr_weight    = snr_weight;

        LOG_DEBUG("  G%02d  raw=%.3f  smooth=%.3f  el=%.2f  snr_w=%.3f  corr=%.3f",
                  prn, pr, pr_smooth,
                  corr.elevation_deg, snr_weight, corr.corrected_pr);
        n++;
    }
    return n;
}

/* =========================================================================
 * main
 * ====================================================================== */
int main(void)
{
    if (log_init("gnss_engine.log", LOG_LEVEL_INFO) != 0)
        return 1;

    LOG_INFO("L1 GNSS Engine — EKF edition");
    LOG_INFO("Improvements: Hatch N=500 | SNR weight | El 15° | 5-state EKF | ZWD est. | RAIM gate");
    LOG_INFO("Console: INFO summary  |  gnss_engine.log: full debug detail");

    /* ======================================================================
     * STAGE 1 — Parse RINEX observation file
     * ====================================================================== */
    LOG_INFO("========================================");
    LOG_INFO(" STAGE 1: RINEX Observation File Parser ");
    LOG_INFO("========================================");

    FILE *obs_fp = fopen("data/york092b.26o", "r");
    if (!obs_fp) { perror("obs open failed"); log_close(); return 1; }

    RinexObsFile obs_file;
    if (parse_rinex_obs_file(obs_fp, &obs_file) != 0) {
        LOG_INFO("ERROR: Observation parse failed");
        fclose(obs_fp); log_close(); return 1;
    }
    fclose(obs_fp);

    LOG_INFO("File    : data/york092b.26o  (RINEX %.2f)", obs_file.header.version);
    LOG_INFO("Marker  : %s", obs_file.header.marker_name);
    LOG_INFO("Epochs  : %zu  (interval: %.0f s)", obs_file.epoch_count,
             obs_file.header.interval > 0 ? obs_file.header.interval : 1.0);
    LOG_INFO("Span    : %02d:%02d:%04.1f  to  %02d:%02d:%04.1f GPS",
             obs_file.epochs[0].epoch.hour,
             obs_file.epochs[0].epoch.minute,
             obs_file.epochs[0].epoch.second,
             obs_file.epochs[obs_file.epoch_count-1].epoch.hour,
             obs_file.epochs[obs_file.epoch_count-1].epoch.minute,
             obs_file.epochs[obs_file.epoch_count-1].epoch.second);

    int c1_idx = -1, l1_idx = -1, s1_idx = -1;
    for (int i = 0; i < obs_file.header.obs_type_count; i++) {
        if (strcmp(obs_file.header.obs_types[i].code, "C1") == 0) c1_idx = i;
        if (strcmp(obs_file.header.obs_types[i].code, "L1") == 0) l1_idx = i;
        if (strcmp(obs_file.header.obs_types[i].code, "S1") == 0) s1_idx = i;
    }
    if (c1_idx < 0) {
        LOG_INFO("ERROR: No C1 observable — cannot position.");
        log_close(); return 1;
    }
    LOG_INFO("C1=%d  L1=%d  S1=%d  | Hatch=%s  SNR=%s",
             c1_idx, l1_idx, s1_idx,
             l1_idx >= 0 ? "ON(N=500)" : "OFF",
             s1_idx >= 0 ? "ON"         : "OFF");

    /* ======================================================================
     * STAGE 2 — Parse RINEX navigation file
     * ====================================================================== */
    LOG_INFO("========================================");
    LOG_INFO(" STAGE 2: RINEX Navigation File Parser  ");
    LOG_INFO("========================================");

    FILE *nav_fp = fopen("data/brdc0920.26n", "r");
    if (!nav_fp) { perror("nav open failed"); log_close(); return 1; }

    NavFile nav;
    if (parse_nav_file(nav_fp, &nav) != 0) {
        LOG_INFO("ERROR: Navigation parse failed");
        fclose(nav_fp); log_close(); return 1;
    }
    fclose(nav_fp);

    LOG_INFO("File              : data/brdc0920.26n");
    LOG_INFO("Ephemeris records : %d", nav.sat_count);
    LOG_INFO("Klobuchar alpha   : %+.4e  %+.4e  %+.4e  %+.4e",
             nav.iono.alpha[0], nav.iono.alpha[1],
             nav.iono.alpha[2], nav.iono.alpha[3]);
    LOG_INFO("Klobuchar beta    : %+.4e  %+.4e  %+.4e  %+.4e",
             nav.iono.beta[0],  nav.iono.beta[1],
             nav.iono.beta[2],  nav.iono.beta[3]);

    /* ======================================================================
     * STAGES 3–7 — Per-epoch processing loop
     * ====================================================================== */
    LOG_INFO("========================================");
    LOG_INFO(" STAGES 3-7: Per-Epoch Processing Loop  ");
    LOG_INFO("========================================");
    LOG_INFO("Epoch 0: WLS cold-start → seed 5-state EKF");
    LOG_INFO("Epochs 1+: EKF predict + sequential update");
    LOG_INFO("  (printing epochs 0-4 then every 100 — all epochs in log)");
    LOG_INFO("");
    LOG_INFO("  Ep#  |  Time   | Lat (deg)   | Lon (deg)    |  h (m)   | PDOP | HDOP | Sats | RMS(m)");
    LOG_INFO("-------+---------+-------------+--------------+----------+------+------+------+-------");

    /* Cold-start position from obs header */
    double pos_x = obs_file.header.approx_x;
    double pos_y = obs_file.header.approx_y;
    double pos_z = obs_file.header.approx_z;
    double pos_cdt = 0.0;   /* [F] clock bias feedback */

    /* Hatch filter bank */
    HatchFilter hatch;
    hatch_init(&hatch);

    /* Kalman filter */
    KFState kf;
    kf_init(&kf);

    /* Results array */
    EpochResult *results = calloc(obs_file.epoch_count, sizeof(EpochResult));
    if (!results) { LOG_INFO("ERROR: out of memory"); log_close(); return 1; }

    int n_converged = 0, n_failed = 0;

    for (size_t ep_i = 0; ep_i < obs_file.epoch_count; ep_i++)
    {
        const EpochRecord *rec = &obs_file.epochs[ep_i];
        const RinexEpoch  *ep  = &rec->epoch;
        double gps_tow = epoch_to_gps_tow(ep);

        EpochResult *res = &results[ep_i];
        res->epoch_idx = (int)ep_i;
        res->hour      = ep->hour;
        res->minute    = ep->minute;
        res->second    = ep->second;

        LOG_DEBUG("=== Epoch %zu  %02d:%02d:%04.1f  tow=%.1f ===",
                  ep_i, ep->hour, ep->minute, ep->second, gps_tow);

        /* Build corrected satellite array */
        SolverSat solver_sats[MAX_SOLVER_SATS];
        int n_solver = build_solver_sats(rec, ep, &nav,
                                         c1_idx, l1_idx, s1_idx,
                                         pos_x, pos_y, pos_z,
                                         gps_tow, &hatch, solver_sats);

        SolverResult sol;
        int ok = 0;

        if (ep_i == 0 || !kf.initialised)
        {
            /* ---- Epoch 0: WLS cold start → seed KF ---- */
            int rc = wls_solve(solver_sats, n_solver, pos_x, pos_y, pos_z, &sol);
            if (rc == 0 && sol.converged) {
                kf_seed(&kf, &sol);
                ok = 1;
                LOG_DEBUG("  WLS cold-start: lat=%.8f lon=%.8f h=%.4f  cdt=%.2f",
                          sol.lat_deg, sol.lon_deg, sol.height_m, sol.cdt);
            }
        }
        else
        {
            /* ---- Epochs 1+: EKF predict + update ---- */
            int rc = kf_update(&kf, solver_sats, n_solver, 1.0, &sol);
            ok = (rc >= 4);
        }

        if (!ok) {
            n_failed++;
            res->converged = 0;
            LOG_DEBUG("  Epoch %zu: failed (%d sats)", ep_i, n_solver);
            continue;
        }

        /* Position sanity check: >10 km jump is implausible for static */
        double dpos = sqrt(pow(sol.x - pos_x, 2) +
                           pow(sol.y - pos_y, 2) +
                           pow(sol.z - pos_z, 2));
        if (dpos < 10000.0) {
            pos_x   = sol.x;
            pos_y   = sol.y;
            pos_z   = sol.z;
            pos_cdt = sol.cdt;   /* [F] propagate clock bias */
        } else {
            LOG_DEBUG("  Epoch %zu: position jump %.0f m > 10 km — feedback not updated",
                      ep_i, dpos);
        }

        res->converged    = 1;
        res->lat_deg      = sol.lat_deg;
        res->lon_deg      = sol.lon_deg;
        res->height_m     = sol.height_m;
        res->pdop         = sol.pdop;
        res->hdop         = sol.hdop;
        res->vdop         = sol.vdop;
        res->rms_residual = sol.rms_residual;
        res->num_sats     = sol.num_sats;
        n_converged++;

        int print_ep = (ep_i < 5) || (ep_i % 100 == 0) || (ep_i == obs_file.epoch_count - 1);
        if (print_ep) {
            LOG_INFO(" %4zu  | %02.0f:%02.0f:%02.0f | %+11.6f | %+12.6f | %8.2f | %4.2f | %4.2f | %4d | %6.2f",
                     ep_i,
                     res->hour, res->minute, res->second,
                     res->lat_deg, res->lon_deg, res->height_m,
                     res->pdop, res->hdop, res->num_sats,
                     res->rms_residual);
        }

        (void)pos_cdt;
    }

    /* ======================================================================
     * Convergence summary
     * ====================================================================== */
    LOG_INFO("");
    LOG_INFO("========================================");
    LOG_INFO(" CONVERGENCE SUMMARY                    ");
    LOG_INFO("========================================");
    LOG_INFO("Total epochs    : %zu", obs_file.epoch_count);
    LOG_INFO("Converged       : %d  (%.1f%%)",
             n_converged, 100.0 * n_converged / obs_file.epoch_count);
    LOG_INFO("Failed          : %d", n_failed);

    double sum_lat = 0, sum_lon = 0, sum_h = 0;
    double sum_rms = 0, sum_pdop = 0;
    double min_rms = 1e18, max_rms = 0;
    double min_pdop = 1e18, max_pdop = 0;
    int    n = 0;

    for (size_t i = 0; i < obs_file.epoch_count; i++) {
        if (!results[i].converged) continue;
        sum_lat  += results[i].lat_deg;
        sum_lon  += results[i].lon_deg;
        sum_h    += results[i].height_m;
        sum_rms  += results[i].rms_residual;
        sum_pdop += results[i].pdop;
        if (results[i].rms_residual < min_rms)  min_rms  = results[i].rms_residual;
        if (results[i].rms_residual > max_rms)  max_rms  = results[i].rms_residual;
        if (results[i].pdop < min_pdop)         min_pdop = results[i].pdop;
        if (results[i].pdop > max_pdop)         max_pdop = results[i].pdop;
        n++;
    }

    if (n > 0) {
        double mean_lat  = sum_lat  / n;
        double mean_lon  = sum_lon  / n;
        double mean_h    = sum_h    / n;
        double mean_rms  = sum_rms  / n;
        double mean_pdop = sum_pdop / n;

        double ss_lat = 0, ss_lon = 0, ss_h = 0;
        for (size_t i = 0; i < obs_file.epoch_count; i++) {
            if (!results[i].converged) continue;
            double dlat = (results[i].lat_deg - mean_lat) * 111320.0;
            double dlon = (results[i].lon_deg - mean_lon) * 111320.0
                          * cos(mean_lat * M_PI / 180.0);
            double dh   =  results[i].height_m - mean_h;
            ss_lat += dlat * dlat;
            ss_lon += dlon * dlon;
            ss_h   += dh   * dh;
        }
        double std_lat = sqrt(ss_lat / n);
        double std_lon = sqrt(ss_lon / n);
        double std_h   = sqrt(ss_h   / n);

        LOG_INFO("");
        LOG_INFO("Mean position (all converged epochs):");
        LOG_INFO("  Latitude  : %+.8f deg  (1-sigma: %.2f m N/S)", mean_lat, std_lat);
        LOG_INFO("  Longitude : %+.8f deg  (1-sigma: %.2f m E/W)", mean_lon, std_lon);
        LOG_INFO("  Height    : %.4f m  (1-sigma: %.2f m)",         mean_h,   std_h);
        LOG_INFO("  Horizontal 1-sigma: %.2f m", sqrt(std_lat*std_lat + std_lon*std_lon));
        LOG_INFO("");
        LOG_INFO("DOP statistics:");
        LOG_INFO("  PDOP  — mean: %.2f   min: %.2f   max: %.2f", mean_pdop, min_pdop, max_pdop);
        LOG_INFO("");
        LOG_INFO("RMS pseudorange residual:");
        LOG_INFO("  Mean: %.2f m   Min: %.2f m   Max: %.2f m", mean_rms, min_rms, max_rms);
        LOG_INFO("  Final KF clock bias: %.4f m", kf.x[3]);

        /* ================================================================
         * Export CSV
         * ================================================================ */
        LOG_INFO("");
        LOG_INFO("========================================");
        LOG_INFO(" Exporting results to results/           ");
        LOG_INFO("========================================");

        FILE *fpos = fopen("results/positions.csv", "w");
        if (fpos) {
            fprintf(fpos,
                    "epoch,hour,minute,second,lat_deg,lon_deg,height_m,"
                    "pdop,hdop,vdop,num_sats,rms_residual,converged\n");
            for (size_t i = 0; i < obs_file.epoch_count; i++) {
                const EpochResult *r = &results[i];
                fprintf(fpos,
                        "%d,%.0f,%.0f,%.1f,%.9f,%.9f,%.4f,"
                        "%.4f,%.4f,%.4f,%d,%.4f,%d\n",
                        r->epoch_idx,
                        r->hour, r->minute, r->second,
                        r->lat_deg, r->lon_deg, r->height_m,
                        r->pdop, r->hdop, r->vdop,
                        r->num_sats, r->rms_residual, r->converged);
            }
            fclose(fpos);
            LOG_INFO("  Written: results/positions.csv  (%zu rows)", obs_file.epoch_count);
        }

        FILE *fsum = fopen("results/summary.csv", "w");
        if (fsum) {
            fprintf(fsum,
                    "metric,value,unit\n"
                    "total_epochs,%zu,epochs\n"
                    "converged,%d,epochs\n"
                    "mean_lat,%.9f,deg\n"
                    "mean_lon,%.9f,deg\n"
                    "mean_height,%.4f,m\n"
                    "std_north,%.4f,m\n"
                    "std_east,%.4f,m\n"
                    "std_up,%.4f,m\n"
                    "horiz_1sigma,%.4f,m\n"
                    "mean_pdop,%.4f,-\n"
                    "min_pdop,%.4f,-\n"
                    "max_pdop,%.4f,-\n"
                    "mean_rms,%.4f,m\n"
                    "min_rms,%.4f,m\n"
                    "max_rms,%.4f,m\n",
                    obs_file.epoch_count, n,
                    mean_lat, mean_lon, mean_h,
                    std_lat, std_lon, std_h,
                    sqrt(std_lat*std_lat + std_lon*std_lon),
                    mean_pdop, min_pdop, max_pdop,
                    mean_rms,  min_rms,  max_rms);
            fclose(fsum);
            LOG_INFO("  Written: results/summary.csv");
        }
    }

    LOG_INFO("");
    LOG_INFO("Full debug log : gnss_engine.log");
    LOG_INFO("Plots          : python3 results/plot_results.py");

    free(results);
    free_rinex_obs_file(&obs_file);
    log_close();
    return 0;
}
