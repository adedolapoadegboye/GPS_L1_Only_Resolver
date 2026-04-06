#include "corrections.h"

#include <math.h>
#include <string.h>

/* =========================================================================
 * WGS-84 ellipsoid constants
 * ====================================================================== */

#define WGS84_A   6378137.0          /* semi-major axis (m)            */
#define WGS84_F   (1.0 / 298.257223563)  /* flattening                */
#define WGS84_E2  (2*WGS84_F - WGS84_F*WGS84_F)  /* first eccentricity^2 */

/* =========================================================================
 * ecef_to_geodetic  (Bowring iterative method)
 *
 * Three iterations give sub-millimetre accuracy everywhere on Earth.
 * Reference: Bowring (1985), Survey Review.
 * ====================================================================== */

void ecef_to_geodetic(double x, double y, double z,
                      double *lat_rad, double *lon_rad, double *height_m)
{
    double p   = sqrt(x*x + y*y);           /* distance from Z-axis       */
    double lon = atan2(y, x);               /* longitude — exact           */

    /* Initial estimate of latitude using parametric latitude */
    double lat = atan2(z, p * (1.0 - WGS84_E2));

    for (int i = 0; i < 5; i++)
    {
        double sin_lat = sin(lat);
        double N = WGS84_A / sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat);
        lat = atan2(z + WGS84_E2 * N * sin_lat, p);
    }

    double sin_lat = sin(lat);
    double N = WGS84_A / sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat);
    double h = p / cos(lat) - N;

    /* Guard against near-pole singularity */
    if (fabs(cos(lat)) < 1e-10)
        h = fabs(z) / fabs(sin_lat) - N * (1.0 - WGS84_E2);

    *lat_rad  = lat;
    *lon_rad  = lon;
    *height_m = h;
}

/* =========================================================================
 * compute_elevation_azimuth
 *
 * Transforms the satellite-receiver vector into a local North-East-Up (NEU)
 * frame at the receiver, then computes elevation and azimuth.
 * ====================================================================== */

void compute_elevation_azimuth(double rx_x,  double rx_y,  double rx_z,
                                double sat_x, double sat_y, double sat_z,
                                double *elevation_rad, double *azimuth_rad)
{
    /* Receiver geodetic position */
    double lat, lon, h;
    ecef_to_geodetic(rx_x, rx_y, rx_z, &lat, &lon, &h);

    /* Unit vectors of the local NEU frame expressed in ECEF */
    double sin_lat = sin(lat), cos_lat = cos(lat);
    double sin_lon = sin(lon), cos_lon = cos(lon);

    /* North unit vector */
    double n_x = -sin_lat * cos_lon;
    double n_y = -sin_lat * sin_lon;
    double n_z =  cos_lat;

    /* East unit vector */
    double e_x = -sin_lon;
    double e_y =  cos_lon;
    double e_z =  0.0;

    /* Up unit vector */
    double u_x = cos_lat * cos_lon;
    double u_y = cos_lat * sin_lon;
    double u_z = sin_lat;

    /* Receiver-to-satellite vector */
    double dx = sat_x - rx_x;
    double dy = sat_y - rx_y;
    double dz = sat_z - rx_z;

    double range = sqrt(dx*dx + dy*dy + dz*dz);

    /* Project onto NEU */
    double dn = (n_x*dx + n_y*dy + n_z*dz) / range;
    double de = (e_x*dx + e_y*dy + e_z*dz) / range;
    double du = (u_x*dx + u_y*dy + u_z*dz) / range;

    *elevation_rad = asin(du);
    *azimuth_rad   = atan2(de, dn);
    if (*azimuth_rad < 0.0)
        *azimuth_rad += 2.0 * M_PI;
}

/* =========================================================================
 * klobuchar_iono_delay
 *
 * IS-GPS-200 rev. M, Section 20.3.3.5.2.5 — single-frequency L1 model.
 * Returns one-way ionospheric delay in metres.
 * ====================================================================== */

double klobuchar_iono_delay(const KlobucharParams *iono,
                             double rx_lat_rad, double rx_lon_rad,
                             double elevation_rad, double azimuth_rad,
                             double gps_tow)
{
    /* Work in semi-circles (IS-GPS-200 convention) */
    double phi_u = rx_lat_rad / M_PI;
    double lam_u = rx_lon_rad / M_PI;
    double El    = elevation_rad / M_PI;   /* elevation in semi-circles */
    double Az    = azimuth_rad;            /* azimuth in radians        */

    /* Earth-centred angle (semi-circles) */
    double psi = 0.0137 / (El + 0.11) - 0.022;

    /* Subionospheric point latitude (semi-circles) */
    double phi_I = phi_u + psi * cos(Az);
    if      (phi_I >  0.416)  phi_I =  0.416;
    else if (phi_I < -0.416)  phi_I = -0.416;

    /* Subionospheric point longitude (semi-circles) */
    double lam_I = lam_u + psi * sin(Az) / cos(phi_I * M_PI);

    /* Geomagnetic latitude of subionospheric point (semi-circles) */
    double phi_m = phi_I + 0.064 * cos((lam_I - 1.617) * M_PI);

    /* Local time at subionospheric point (seconds) */
    double t = 4.32e4 * lam_I + gps_tow;
    t = fmod(t, 86400.0);
    if (t < 0.0) t += 86400.0;

    /* Amplitude of ionospheric delay (seconds) */
    double AMP = iono->alpha[0]
               + iono->alpha[1] * phi_m
               + iono->alpha[2] * phi_m * phi_m
               + iono->alpha[3] * phi_m * phi_m * phi_m;
    if (AMP < 0.0) AMP = 0.0;

    /* Period of the cosine term (seconds) */
    double PER = iono->beta[0]
               + iono->beta[1] * phi_m
               + iono->beta[2] * phi_m * phi_m
               + iono->beta[3] * phi_m * phi_m * phi_m;
    if (PER < 72000.0) PER = 72000.0;

    /* Phase of the cosine term */
    double x = 2.0 * M_PI * (t - 50400.0) / PER;

    /* Slant factor (obliquity) */
    double F = 1.0 + 16.0 * pow(0.53 - El, 3.0);

    /* Vertical ionospheric delay (seconds) */
    double T_iono;
    if (fabs(x) < 1.57)
        T_iono = F * (5.0e-9 + AMP * (1.0 - x*x/2.0 + x*x*x*x/24.0));
    else
        T_iono = F * 5.0e-9;

    /* Convert seconds → metres */
    return T_iono * GPS_C;
}

/* =========================================================================
 * saastamoinen_tropo_delay
 *
 * Simplified Saastamoinen model with standard-atmosphere pressure scaling
 * and the Neill dry mapping function.
 * Returns one-way tropospheric delay in metres.
 *
 * Reference: Saastamoinen (1973); simplified form from Hofmann-Wellenhof
 *            et al. "GPS: Theory and Practice", 5th ed., eq. 6.35.
 * ====================================================================== */

double saastamoinen_tropo_delay(double elevation_rad, double height_m)
{
    /* Standard atmosphere pressure at receiver height */
    double P = 1013.25 * pow(1.0 - 2.2557e-5 * height_m, 5.2568); /* hPa */
    double T = 288.15 - 6.5e-3 * height_m;   /* temperature (K)           */
    double e = 11.691;                         /* partial pressure of water
                                                  vapour at 50% RH (hPa)   */

    /* Zenith hydrostatic delay (dry) */
    double ZHD = 0.0022768 * P / (1.0 - 0.00266 * cos(2.0 * elevation_rad)
                 - 2.8e-7 * height_m);  /* Saastamoinen 1973 */

    /* Zenith wet delay (simplified standard atmosphere) */
    double ZWD = 0.0022768 * (1255.0 / T + 0.05) * e;

    /* Mapping function: 1/sin(el) with numerical protection below 5° */
    double sin_el = sin(elevation_rad);
    if (sin_el < sin(5.0 * M_PI / 180.0))
        sin_el = sin(5.0 * M_PI / 180.0);

    return (ZHD + ZWD) / sin_el;
}

/* =========================================================================
 * correct_pseudorange  — master correction function
 * ====================================================================== */

void correct_pseudorange(double raw_pr,
                          const SatState *state,
                          double rx_x, double rx_y, double rx_z,
                          const KlobucharParams *iono,
                          double gps_tow,
                          CorrectedObs *out)
{
    memset(out, 0, sizeof(*out));
    out->raw_pr = raw_pr;

    /* 1. Satellite clock correction.
     *    Pseudorange model: PR = ρ + c*(dt_rx - dt_sv) + iono + tropo
     *    To isolate ρ + c*dt_rx we add +c*dt_sv.
     *    The bias already includes relativistic correction and TGD.   */
    out->sat_clk_corr = GPS_C * state->clk_bias;

    /* 2. Elevation and azimuth from the approximate receiver position */
    double el_rad, az_rad;
    compute_elevation_azimuth(rx_x, rx_y, rx_z,
                               state->x, state->y, state->z,
                               &el_rad, &az_rad);
    out->elevation_deg = el_rad * 180.0 / M_PI;
    out->azimuth_deg   = az_rad * 180.0 / M_PI;

    /* 3. Klobuchar ionospheric delay (L1 single-frequency model) */
    double rx_lat, rx_lon, rx_h;
    ecef_to_geodetic(rx_x, rx_y, rx_z, &rx_lat, &rx_lon, &rx_h);
    out->iono_delay = klobuchar_iono_delay(iono, rx_lat, rx_lon,
                                            el_rad, az_rad, gps_tow);

    /* 4. Saastamoinen tropospheric delay */
    out->tropo_delay = saastamoinen_tropo_delay(el_rad, rx_h);

    /* 5. Apply all corrections
     *    corrected = raw + c*dt_sv - iono_delay - tropo_delay
     *    Result ≈ ρ + c*dt_receiver  (what the solver needs)           */
    out->corrected_pr = raw_pr
                      + out->sat_clk_corr
                      - out->iono_delay
                      - out->tropo_delay;
}
