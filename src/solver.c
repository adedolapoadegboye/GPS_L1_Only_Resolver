#include "solver.h"
#include "corrections.h"  /* ecef_to_geodetic */
#include "logger.h"

#include <math.h>
#include <string.h>

/* =========================================================================
 * Internal: 4x4 matrix operations
 *
 * All matrices are stored in row-major order, flat arrays of 16 doubles.
 * We only need (H^T W H)^-1 which is 4x4 — no general matrix library needed.
 * ====================================================================== */

/* Multiply A (4x4) by v (4x1) → out (4x1) */
static void mat4_vec4_mul(const double A[16], const double v[4], double out[4])
{
    for (int r = 0; r < 4; r++)
    {
        double s = 0.0;
        for (int c = 0; c < 4; c++)
            s += A[r*4+c] * v[c];
        out[r] = s;
    }
}

/*
 * Invert a 4x4 matrix using Gauss-Jordan elimination with partial pivoting.
 * Returns 0 on success, -1 if the matrix is singular (rank-deficient geometry).
 */
static int mat4_inv(const double M[16], double inv[16])
{
    double A[4][8];
    for (int r = 0; r < 4; r++)
        for (int c = 0; c < 4; c++)
        {
            A[r][c]   = M[r*4+c];
            A[r][c+4] = (r == c) ? 1.0 : 0.0;
        }

    for (int col = 0; col < 4; col++)
    {
        int    pivot = col;
        double best  = fabs(A[col][col]);
        for (int r = col+1; r < 4; r++)
            if (fabs(A[r][col]) > best) { best = fabs(A[r][col]); pivot = r; }

        if (best < 1e-12) return -1;

        if (pivot != col)
            for (int c = 0; c < 8; c++)
            { double tmp = A[col][c]; A[col][c] = A[pivot][c]; A[pivot][c] = tmp; }

        double s = A[col][col];
        for (int c = 0; c < 8; c++) A[col][c] /= s;

        for (int r = 0; r < 4; r++)
        {
            if (r == col) continue;
            double f = A[r][col];
            for (int c = 0; c < 8; c++) A[r][c] -= f * A[col][c];
        }
    }

    for (int r = 0; r < 4; r++)
        for (int c = 0; c < 4; c++)
            inv[r*4+c] = A[r][c+4];

    return 0;
}

/* =========================================================================
 * compute_dop  (internal)
 *
 * DOP values come from the unweighted covariance matrix Q = (H^T H)^-1
 * where H is built at the converged position.  We use the unweighted form
 * (not H^T W H) so that DOP reflects pure geometry, not the weight scheme.
 *
 * PDOP/GDOP/TDOP are directly from Q in ECEF.
 * HDOP/VDOP require rotating the 3×3 position block into a local NEU frame:
 *   Q_neu = R * Q_xyz * R^T
 *   HDOP  = sqrt(Q_neu[N,N] + Q_neu[E,E])
 *   VDOP  = sqrt(Q_neu[U,U])
 * ====================================================================== */

void solver_compute_dop(const SolverSat *sats, int n,
                        double x, double y, double z,
                        SolverResult *result)
{
    /* Build unweighted H^T H */
    double HtH[16] = {0};

    for (int i = 0; i < n; i++)
    {
        double dsx = sats[i].sat_x - x;
        double dsy = sats[i].sat_y - y;
        double dsz = sats[i].sat_z - z;
        double r   = sqrt(dsx*dsx + dsy*dsy + dsz*dsz);
        if (r < 1.0) continue;

        double h[4] = { -dsx/r, -dsy/r, -dsz/r, 1.0 };

        for (int row = 0; row < 4; row++)
            for (int col = 0; col < 4; col++)
                HtH[row*4+col] += h[row] * h[col];
    }

    double Q[16];
    if (mat4_inv(HtH, Q) != 0)
    {
        LOG_DEBUG("compute_dop: singular geometry matrix — DOP undefined");
        result->gdop = result->pdop = result->hdop =
        result->vdop = result->tdop = -1.0;
        return;
    }

    /* PDOP, TDOP, GDOP directly from Q in ECEF */
    result->pdop = sqrt(Q[0]  + Q[5]  + Q[10]);   /* sqrt(Qxx+Qyy+Qzz) */
    result->tdop = sqrt(Q[15]);                     /* sqrt(Qtt)         */
    result->gdop = sqrt(Q[0] + Q[5] + Q[10] + Q[15]);

    /* HDOP / VDOP: rotate 3×3 position block Q_xyz → Q_neu
     *
     * Receiver geodetic coordinates */
    double lat, lon, h_ell;
    ecef_to_geodetic(x, y, z, &lat, &lon, &h_ell);

    double sin_lat = sin(lat), cos_lat = cos(lat);
    double sin_lon = sin(lon), cos_lon = cos(lon);

    /* Rotation matrix R (3×3), rows = North, East, Up in ECEF  */
    double R[3][3] = {
        { -sin_lat*cos_lon, -sin_lat*sin_lon,  cos_lat },  /* North */
        { -sin_lon,          cos_lon,           0.0     },  /* East  */
        {  cos_lat*cos_lon,  cos_lat*sin_lon,  sin_lat  }   /* Up    */
    };

    /* Upper-left 3×3 of Q is Q_xyz */
    double Qxyz[3][3];
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++)
            Qxyz[r][c] = Q[r*4+c];

    /* Q_neu = R * Q_xyz * R^T */
    double RQxyz[3][3] = {{0}};
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++)
            for (int k = 0; k < 3; k++)
                RQxyz[r][c] += R[r][k] * Qxyz[k][c];

    double Qneu[3][3] = {{0}};
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++)
            for (int k = 0; k < 3; k++)
                Qneu[r][c] += RQxyz[r][k] * R[c][k];  /* R^T = R transposed */

    /* Qneu[0][0]=North, [1][1]=East, [2][2]=Up */
    result->hdop = sqrt(Qneu[0][0] + Qneu[1][1]);
    result->vdop = sqrt(Qneu[2][2]);

    LOG_DEBUG("DOP: GDOP=%.2f  PDOP=%.2f  HDOP=%.2f  VDOP=%.2f  TDOP=%.2f",
              result->gdop, result->pdop, result->hdop,
              result->vdop, result->tdop);
}

/* =========================================================================
 * wls_solve
 * ====================================================================== */

int wls_solve(const SolverSat *sats, int n,
              double x0, double y0, double z0,
              SolverResult *result)
{
    memset(result, 0, sizeof(*result));

    if (n < 4)
    {
        LOG_DEBUG("wls_solve: need >= 4 sats, got %d", n);
        return -1;
    }

    double x = x0, y = y0, z = z0, cdt = 0.0;
    int    iter;
    double dx_norm = 1e9;

/* Outlier threshold: reject satellites whose residual exceeds this after
 * the first iteration.  1000 m is generous but catches data glitches like
 * duplicate pseudoranges while passing genuine large-iono low-el sats.   */
#define MAX_ITER        10
#define CONVERGE_M      1e-4
#define OUTLIER_THRESH  1000.0

    /* Per-satellite outlier mask — 1 = use, 0 = rejected */
    int use[MAX_SOLVER_SATS];
    for (int i = 0; i < n; i++) use[i] = 1;

    for (iter = 0; iter < MAX_ITER && dx_norm > CONVERGE_M; iter++)
    {
        double HtWH[16] = {0};
        double HtWdy[4] = {0};
        double rms_sum  = 0.0;
        int    n_used   = 0;

        for (int i = 0; i < n; i++)
        {
            if (!use[i]) continue;

            double dsx = sats[i].sat_x - x;
            double dsy = sats[i].sat_y - y;
            double dsz = sats[i].sat_z - z;
            double r   = sqrt(dsx*dsx + dsy*dsy + dsz*dsz);
            if (r < 1.0) continue;

            double h[4] = { -dsx/r, -dsy/r, -dsz/r, 1.0 };
            double dy_i = sats[i].corrected_pr - (r + cdt);

            /* After first iteration, flag outliers and restart accumulation */
            if (iter >= 1 && fabs(dy_i) > OUTLIER_THRESH)
            {
                LOG_DEBUG("iter%d  G%02d  OUTLIER: dy=%.1f m — excluded",
                          iter, sats[i].prn, dy_i);
                use[i] = 0;
                continue;
            }

            double sin_el = sin(sats[i].elevation_rad);
            double w      = sin_el * sin_el * sats[i].snr_weight;
            if (w < 0.01) w = 0.01;

            for (int r2 = 0; r2 < 4; r2++)
                for (int c = 0; c < 4; c++)
                    HtWH[r2*4+c] += w * h[r2] * h[c];

            for (int r2 = 0; r2 < 4; r2++)
                HtWdy[r2] += w * h[r2] * dy_i;

            rms_sum += dy_i * dy_i;
            n_used++;

            LOG_DEBUG("iter%d  G%02d  r=%.3f  dy=%.3f  w=%.4f  el=%.2f deg",
                      iter, sats[i].prn, r, dy_i, w,
                      sats[i].elevation_rad * 180.0 / M_PI);
        }

        if (n_used < 4)
        {
            LOG_DEBUG("wls_solve: too few sats after outlier rejection: %d", n_used);
            return -1;
        }

        result->num_sats = n_used;

        double HtWH_inv[16];
        if (mat4_inv(HtWH, HtWH_inv) != 0)
        {
            LOG_DEBUG("wls_solve: singular normal matrix at iter %d", iter);
            return -1;
        }

        double dx[4];
        mat4_vec4_mul(HtWH_inv, HtWdy, dx);

        x   += dx[0];
        y   += dx[1];
        z   += dx[2];
        cdt += dx[3];

        dx_norm = sqrt(dx[0]*dx[0] + dx[1]*dx[1] + dx[2]*dx[2]);
        result->rms_residual = sqrt(rms_sum / n_used);

        LOG_DEBUG("iter%d  dx=%.6f dy=%.6f dz=%.6f dcdt=%.6f  |dx|=%.6f m",
                  iter, dx[0], dx[1], dx[2], dx[3], dx_norm);
    }

    result->x          = x;
    result->y          = y;
    result->z          = z;
    result->cdt        = cdt;
    result->iterations = iter;
    result->converged  = (dx_norm <= CONVERGE_M) ? 1 : 0;

    if (!result->converged)
        return -1;

    /* Stage 6: ECEF → LLH */
    double lat, lon, h_ell;
    ecef_to_geodetic(x, y, z, &lat, &lon, &h_ell);
    result->lat_deg  = lat * 180.0 / M_PI;
    result->lon_deg  = lon * 180.0 / M_PI;
    result->height_m = h_ell;

    LOG_DEBUG("LLH: lat=%.8f deg  lon=%.8f deg  h=%.4f m",
              result->lat_deg, result->lon_deg, result->height_m);

    /* Stage 7: DOP */
    solver_compute_dop(sats, n, x, y, z, result);

    return 0;
}

/* =========================================================================
 * print_solver_result
 * ====================================================================== */

void print_solver_result(const SolverResult *result)
{
    LOG_INFO("Solver converged         : %s  (%d iterations, %d sats used)",
             result->converged ? "YES" : "NO",
             result->iterations, result->num_sats);
    LOG_INFO("RMS pseudorange residual : %.4f m", result->rms_residual);
    LOG_INFO("Receiver clock bias      : cdt=%+.4f m  (%+.3f us)",
             result->cdt, result->cdt / 299.792458);
}
