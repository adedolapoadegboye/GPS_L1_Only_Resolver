#!/usr/bin/env python3
"""
plot_results.py — L1 GNSS Engine visualisation suite
=====================================================
Reads results/positions.csv and results/summary.csv and produces
four publication-quality figures saved as PNG files in results/.

Figures
-------
  1. position_timeseries.png  — Latitude, Longitude, and Height over time
  2. dop_timeseries.png       — PDOP / HDOP / VDOP over time
  3. rms_timeseries.png       — Pseudorange RMS residual over time
  4. horizontal_scatter.png   — 2-D horizontal scatter around mean position

Usage
-----
  python3 results/plot_results.py
"""

import sys
import os
import csv
import math
import statistics

# ---------------------------------------------------------------------------
# Check for matplotlib
# ---------------------------------------------------------------------------
try:
    import matplotlib
    matplotlib.use("Agg")          # non-interactive backend (no display needed)
    import matplotlib.pyplot as plt
    import matplotlib.ticker as ticker
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
except ImportError:
    print("ERROR: matplotlib not found.  Install it with:")
    print("       pip3 install matplotlib")
    sys.exit(1)

# ---------------------------------------------------------------------------
# Paths (relative to where this script is called from, which should be the
# project root via  python3 results/plot_results.py)
# ---------------------------------------------------------------------------
SCRIPT_DIR   = os.path.dirname(os.path.abspath(__file__))
POS_CSV      = os.path.join(SCRIPT_DIR, "positions.csv")
SUM_CSV      = os.path.join(SCRIPT_DIR, "summary.csv")
OUT_DIR      = SCRIPT_DIR

# ---------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------
plt.style.use("seaborn-v0_8-whitegrid")
COLORS = {
    "lat":   "#2196F3",   # blue
    "lon":   "#4CAF50",   # green
    "h":     "#FF9800",   # amber
    "pdop":  "#E91E63",   # pink
    "hdop":  "#9C27B0",   # purple
    "vdop":  "#FF5722",   # deep orange
    "rms":   "#009688",   # teal
    "sats":  "#607D8B",   # blue-grey
}

# ---------------------------------------------------------------------------
# Load positions.csv
# ---------------------------------------------------------------------------
def load_positions(path):
    rows = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append({k: float(v) for k, v in row.items()})
    return rows

def load_summary(path):
    summary = {}
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            summary[row["metric"]] = float(row["value"])
    return summary

# ---------------------------------------------------------------------------
# Helper: epoch seconds-of-hour for the x-axis
# ---------------------------------------------------------------------------
def epoch_minutes(rows):
    """Return elapsed time in minutes from the first epoch."""
    t0 = rows[0]["hour"] * 3600 + rows[0]["minute"] * 60 + rows[0]["second"]
    return [(r["hour"] * 3600 + r["minute"] * 60 + r["second"] - t0) / 60.0
            for r in rows]

# ---------------------------------------------------------------------------
# Figure 1 — Position time series
# ---------------------------------------------------------------------------
def plot_position_timeseries(rows, summary, out_dir):
    conv  = [r for r in rows if r["converged"] > 0.5]
    t_min = epoch_minutes(conv)

    mean_lat = summary["mean_lat"]
    mean_lon = summary["mean_lon"]
    mean_h   = summary["mean_height"]

    # Convert lat/lon offsets to metres
    lat_m = [(r["lat_deg"] - mean_lat) * 111320.0          for r in conv]
    lon_m = [(r["lon_deg"] - mean_lon) * 111320.0
             * math.cos(math.radians(mean_lat))             for r in conv]
    h_m   = [r["height_m"] - mean_h                        for r in conv]

    fig, axes = plt.subplots(3, 1, figsize=(12, 9), sharex=True)
    fig.suptitle(
        f"L1 GNSS Position Time Series\n"
        f"Mean: {mean_lat:+.6f}° N,  {mean_lon:+.6f}° E,  {mean_h:.1f} m",
        fontsize=13, fontweight="bold"
    )

    # — North offset —
    axes[0].plot(t_min, lat_m, lw=0.6, color=COLORS["lat"], alpha=0.8)
    axes[0].axhline(0, color="black", lw=0.8, ls="--")
    axes[0].set_ylabel("North offset (m)", fontsize=10)
    _std = statistics.stdev(lat_m)
    axes[0].fill_between(t_min, -_std, +_std, alpha=0.12, color=COLORS["lat"])
    axes[0].set_title(f"Latitude  σ = {_std:.1f} m", fontsize=10, loc="right")

    # — East offset —
    axes[1].plot(t_min, lon_m, lw=0.6, color=COLORS["lon"], alpha=0.8)
    axes[1].axhline(0, color="black", lw=0.8, ls="--")
    axes[1].set_ylabel("East offset (m)", fontsize=10)
    _std = statistics.stdev(lon_m)
    axes[1].fill_between(t_min, -_std, +_std, alpha=0.12, color=COLORS["lon"])
    axes[1].set_title(f"Longitude  σ = {_std:.1f} m", fontsize=10, loc="right")

    # — Height offset —
    axes[2].plot(t_min, h_m, lw=0.6, color=COLORS["h"], alpha=0.8)
    axes[2].axhline(0, color="black", lw=0.8, ls="--")
    axes[2].set_ylabel("Height offset (m)", fontsize=10)
    axes[2].set_xlabel("Elapsed time (minutes)", fontsize=10)
    _std = statistics.stdev(h_m)
    axes[2].fill_between(t_min, -_std, +_std, alpha=0.12, color=COLORS["h"])
    axes[2].set_title(f"Height  σ = {_std:.1f} m", fontsize=10, loc="right")

    for ax in axes:
        ax.xaxis.set_minor_locator(ticker.AutoMinorLocator())

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = os.path.join(out_dir, "position_timeseries.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  Saved: {out}")

# ---------------------------------------------------------------------------
# Figure 2 — DOP time series
# ---------------------------------------------------------------------------
def plot_dop_timeseries(rows, out_dir):
    conv  = [r for r in rows if r["converged"] > 0.5]
    t_min = epoch_minutes(conv)

    pdop = [r["pdop"]     for r in conv]
    hdop = [r["hdop"]     for r in conv]
    vdop = [r["vdop"]     for r in conv]
    sats = [r["num_sats"] for r in conv]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 7), sharex=True,
                                   gridspec_kw={"height_ratios": [3, 1]})
    fig.suptitle("Dilution of Precision (DOP) over Time", fontsize=13, fontweight="bold")

    ax1.plot(t_min, pdop, lw=0.8, color=COLORS["pdop"],  label="PDOP", alpha=0.9)
    ax1.plot(t_min, hdop, lw=0.8, color=COLORS["hdop"],  label="HDOP", alpha=0.9)
    ax1.plot(t_min, vdop, lw=0.8, color=COLORS["vdop"],  label="VDOP", alpha=0.9)
    ax1.axhline(2.0, color="red",   lw=1.0, ls="--", alpha=0.5, label="PDOP=2 threshold")
    ax1.axhline(1.0, color="green", lw=1.0, ls="--", alpha=0.5, label="HDOP=1 threshold")
    ax1.set_ylabel("DOP value", fontsize=10)
    ax1.legend(loc="upper left", fontsize=9)
    ax1.set_ylim(bottom=0)

    # Satellite count as bar chart
    ax2.step(t_min, sats, where="mid", lw=0.8, color=COLORS["sats"])
    ax2.fill_between(t_min, 0, sats, step="mid", alpha=0.25, color=COLORS["sats"])
    ax2.set_ylabel("Sats used", fontsize=10)
    ax2.set_xlabel("Elapsed time (minutes)", fontsize=10)
    ax2.yaxis.set_major_locator(ticker.MaxNLocator(integer=True))
    ax2.set_ylim(0, max(sats) + 1)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(out_dir, "dop_timeseries.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  Saved: {out}")

# ---------------------------------------------------------------------------
# Figure 3 — RMS residual over time
# ---------------------------------------------------------------------------
def plot_rms_timeseries(rows, out_dir):
    conv  = [r for r in rows if r["converged"] > 0.5]
    t_min = epoch_minutes(conv)
    rms   = [r["rms_residual"] for r in conv]

    # Compute rolling mean (window = 60 s)
    W = 60
    rms_smooth = []
    for i in range(len(rms)):
        lo = max(0, i - W // 2)
        hi = min(len(rms), i + W // 2 + 1)
        rms_smooth.append(statistics.mean(rms[lo:hi]))

    fig, ax = plt.subplots(figsize=(12, 5))
    fig.suptitle("Pseudorange RMS Residual over Time", fontsize=13, fontweight="bold")

    ax.plot(t_min, rms,        lw=0.4, color=COLORS["rms"], alpha=0.4, label="Per-epoch RMS")
    ax.plot(t_min, rms_smooth, lw=1.5, color=COLORS["rms"], alpha=0.9, label="60-epoch rolling mean")

    mean_rms = statistics.mean(rms)
    min_rms  = min(rms)
    ax.axhline(mean_rms, color="navy", lw=1.0, ls="--", alpha=0.6,
               label=f"Mean {mean_rms:.1f} m")
    ax.axhline(min_rms,  color="green", lw=1.0, ls=":",  alpha=0.6,
               label=f"Min  {min_rms:.1f} m")

    ax.set_ylabel("RMS residual (m)", fontsize=10)
    ax.set_xlabel("Elapsed time (minutes)", fontsize=10)
    ax.legend(fontsize=9)
    ax.set_ylim(bottom=0)

    # Annotate the region where Hatch filter matures (~100 s)
    ax.axvspan(0, 100/60, alpha=0.08, color="gold")
    ax.text(50/60, ax.get_ylim()[1] * 0.95, "Hatch filter\nwarm-up",
            ha="center", va="top", fontsize=8, color="goldenrod")

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(out_dir, "rms_timeseries.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  Saved: {out}")

# ---------------------------------------------------------------------------
# Figure 4 — Horizontal scatter (lat/lon offsets in metres)
# ---------------------------------------------------------------------------
def plot_horizontal_scatter(rows, summary, out_dir):
    conv = [r for r in rows if r["converged"] > 0.5]

    mean_lat = summary["mean_lat"]
    mean_lon = summary["mean_lon"]
    std_n    = summary["std_north"]
    std_e    = summary["std_east"]
    horiz_1s = summary["horiz_1sigma"]

    east_m  = [(r["lon_deg"] - mean_lon) * 111320.0
               * math.cos(math.radians(mean_lat)) for r in conv]
    north_m = [(r["lat_deg"] - mean_lat) * 111320.0 for r in conv]

    # Colour points by epoch index so we can see temporal drift
    n = len(conv)
    colors_idx = [i / n for i in range(n)]

    fig, ax = plt.subplots(figsize=(8, 8))
    fig.suptitle(
        f"Horizontal Position Scatter\n"
        f"Mean: {mean_lat:+.6f}° N,  {mean_lon:+.6f}° E\n"
        f"σ_N = {std_n:.1f} m   σ_E = {std_e:.1f} m   2D 1σ = {horiz_1s:.1f} m",
        fontsize=11, fontweight="bold"
    )

    sc = ax.scatter(east_m, north_m, c=colors_idx, cmap="plasma",
                    s=2, alpha=0.5, rasterized=True)

    # 1-sigma and 2-sigma ellipses (circular approx)
    theta = [i * 2 * math.pi / 360 for i in range(361)]
    for k, ls in [(1, "-"), (2, "--")]:
        rx = k * std_e
        ry = k * std_n
        ex = [rx * math.cos(t) for t in theta]
        ey = [ry * math.sin(t) for t in theta]
        ax.plot(ex, ey, color="red", lw=1.2, ls=ls,
                label=f"{k}σ ellipse ({k}×{k:.0f}/{k:.0f} m)")

    ax.plot(0, 0, "r+", ms=12, mew=2, label="Mean position")
    ax.set_xlabel("East offset (m)", fontsize=10)
    ax.set_ylabel("North offset (m)", fontsize=10)
    ax.set_aspect("equal")
    ax.legend(fontsize=9, loc="upper right")

    cbar = fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.02)
    cbar.set_label("Epoch (normalised)", fontsize=9)
    cbar.set_ticks([0, 0.5, 1.0])
    cbar.set_ticklabels(["Start", "Middle", "End"])

    plt.tight_layout(rect=[0, 0, 1, 0.90])
    out = os.path.join(out_dir, "horizontal_scatter.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  Saved: {out}")

# ---------------------------------------------------------------------------
# Figure 5 — Summary statistics table (saved as PNG)
# ---------------------------------------------------------------------------
def plot_summary_table(summary, out_dir):
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.axis("off")
    fig.suptitle("L1 GNSS Engine — Run Summary", fontsize=14, fontweight="bold")

    table_data = [
        ["Metric",                    "Value",                         "Unit"],
        ["Total epochs",              f"{int(summary['total_epochs'])}", "epochs"],
        ["Converged",                 f"{int(summary['converged'])} "
                                      f"({100*summary['converged']/summary['total_epochs']:.1f}%)",
                                      "epochs"],
        ["Mean latitude",             f"{summary['mean_lat']:+.8f}",   "deg"],
        ["Mean longitude",            f"{summary['mean_lon']:+.8f}",   "deg"],
        ["Mean height",               f"{summary['mean_height']:.2f}", "m"],
        ["North σ",                   f"{summary['std_north']:.2f}",   "m"],
        ["East σ",                    f"{summary['std_east']:.2f}",    "m"],
        ["Up σ",                      f"{summary['std_up']:.2f}",      "m"],
        ["Horizontal 1-sigma (2D)",   f"{summary['horiz_1sigma']:.2f}","m"],
        ["Mean PDOP",                 f"{summary['mean_pdop']:.2f}",   "—"],
        ["PDOP range",                f"{summary['min_pdop']:.2f} – {summary['max_pdop']:.2f}", "—"],
        ["Mean RMS residual",         f"{summary['mean_rms']:.2f}",    "m"],
        ["Min / Max RMS residual",    f"{summary['min_rms']:.2f} / {summary['max_rms']:.2f}", "m"],
    ]

    col_widths = [0.45, 0.35, 0.20]
    tbl = ax.table(
        cellText=table_data[1:],
        colLabels=table_data[0],
        colWidths=col_widths,
        loc="center",
        cellLoc="center",
    )
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(10)
    tbl.scale(1, 1.55)

    # Header row styling
    for col in range(3):
        cell = tbl[0, col]
        cell.set_facecolor("#263238")
        cell.set_text_props(color="white", fontweight="bold")

    # Alternating row colours
    for row in range(1, len(table_data)):
        bg = "#ECEFF1" if row % 2 == 0 else "white"
        for col in range(3):
            tbl[row, col].set_facecolor(bg)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = os.path.join(out_dir, "summary_table.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out}")

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    print("L1 GNSS Engine — Result Plotter")
    print("================================")

    if not os.path.exists(POS_CSV):
        print(f"ERROR: {POS_CSV} not found — run the engine first.")
        sys.exit(1)
    if not os.path.exists(SUM_CSV):
        print(f"ERROR: {SUM_CSV} not found — run the engine first.")
        sys.exit(1)

    print(f"  Loading {POS_CSV}...")
    rows = load_positions(POS_CSV)
    print(f"  Loading {SUM_CSV}...")
    summary = load_summary(SUM_CSV)

    n_total = len(rows)
    n_conv  = sum(1 for r in rows if r["converged"] > 0.5)
    print(f"  Epochs: {n_total}  |  Converged: {n_conv}  ({100*n_conv/n_total:.1f}%)")
    print()
    print("Generating plots...")

    plot_position_timeseries(rows, summary, OUT_DIR)
    plot_dop_timeseries(rows, OUT_DIR)
    plot_rms_timeseries(rows, OUT_DIR)
    plot_horizontal_scatter(rows, summary, OUT_DIR)
    plot_summary_table(summary, OUT_DIR)

    print()
    print("All plots saved to results/")
    print("  position_timeseries.png — N/E/U offsets from mean position")
    print("  dop_timeseries.png      — PDOP / HDOP / VDOP + satellite count")
    print("  rms_timeseries.png      — Pseudorange RMS residual (raw + smoothed)")
    print("  horizontal_scatter.png  — 2-D scatter with 1σ / 2σ ellipses")
    print("  summary_table.png       — Summary statistics table")

if __name__ == "__main__":
    main()
