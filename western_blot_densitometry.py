"""Western blot densitometry in Python.

Simulates a Western blot image (target protein + loading control) for three
conditions with three biological replicates each, then quantifies the bands
the way a bench scientist would in ImageJ:

1. Define a region of interest (ROI) for every lane and band.
2. Sum the pixel intensities inside each band ROI (integrated density).
3. Subtract the local background, estimated from the rows flanking the band.
4. Normalize each target band to its lane's loading control.
5. Express the result as fold change versus the control condition and test
   the differences with one-way ANOVA and t-tests against control.

The data are simulated and declared as such. Because the true relative
protein levels are known, the script validates the quantification by
checking how well the recovered fold changes match the simulated truth.

True simulated levels (target protein, relative to control):
    Control      1.00
    Treatment A  0.45  (knockdown-like decrease)
    Treatment B  1.80  (increase)
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

rng = np.random.default_rng(42)

RESULTS_DIR = Path(__file__).parent / "results"
RESULTS_DIR.mkdir(exist_ok=True)

# ---------------------------------------------------------------------------
# 1. Simulate the blot image
# ---------------------------------------------------------------------------

CONDITIONS = ["Control", "Treatment A", "Treatment B"]
TRUE_LEVELS = {"Control": 1.00, "Treatment A": 0.45, "Treatment B": 1.80}
N_REPLICATES = 3

IMG_H, IMG_W = 260, 900
TARGET_ROW = 80  # center row of the target band
LOADING_ROW = 200  # center row of the loading-control band
BAND_HALF_HEIGHT = 12
LANE_WIDTH = 70
LANE_GAP = 25

lanes = []
for cond in CONDITIONS:
    for rep in range(1, N_REPLICATES + 1):
        lanes.append({"condition": cond, "replicate": rep})

n_lanes = len(lanes)
total_w = n_lanes * LANE_WIDTH + (n_lanes - 1) * LANE_GAP
x_start = (IMG_W - total_w) // 2
for i, lane in enumerate(lanes):
    lane["x0"] = x_start + i * (LANE_WIDTH + LANE_GAP)
    lane["x1"] = lane["x0"] + LANE_WIDTH

# Background: smooth gradient plus noise, like an unevenly lit membrane.
yy, xx = np.mgrid[0:IMG_H, 0:IMG_W]
image = 25 + 0.02 * xx + 0.01 * yy + rng.normal(0, 2.5, (IMG_H, IMG_W))


def add_band(img, x0, x1, row_center, amplitude):
    """Add a soft-edged band (2D Gaussian) to the image."""
    xs = np.arange(img.shape[1])
    ys = np.arange(img.shape[0])
    x_center = (x0 + x1) / 2
    gx = np.exp(-0.5 * ((xs - x_center) / (LANE_WIDTH * 0.28)) ** 2)
    gy = np.exp(-0.5 * ((ys - row_center) / 5.0) ** 2)
    img += amplitude * np.outer(gy, gx)


BASE_AMPLITUDE = 190.0
for lane in lanes:
    # Biological variability per replicate (lognormal, ~12% CV).
    target_amp = (
        BASE_AMPLITUDE
        * TRUE_LEVELS[lane["condition"]]
        * rng.lognormal(mean=0.0, sigma=0.12)
    )
    loading_amp = BASE_AMPLITUDE * 0.85 * rng.lognormal(mean=0.0, sigma=0.08)
    add_band(image, lane["x0"], lane["x1"], TARGET_ROW, target_amp)
    add_band(image, lane["x0"], lane["x1"], LOADING_ROW, loading_amp)
    lane["true_target"] = TRUE_LEVELS[lane["condition"]]

image = np.clip(image, 0, 255)

# ---------------------------------------------------------------------------
# 2. Quantify: integrated density with local background subtraction
# ---------------------------------------------------------------------------


def quantify_band(img, x0, x1, row_center):
    """Integrated density of a band ROI minus local background."""
    r0, r1 = row_center - BAND_HALF_HEIGHT, row_center + BAND_HALF_HEIGHT
    roi = img[r0:r1, x0:x1]
    # Local background: median of the 6 rows above and below the ROI.
    bg_rows = np.concatenate(
        [img[r0 - 8 : r0 - 2, x0:x1].ravel(), img[r1 + 2 : r1 + 8, x0:x1].ravel()]
    )
    background = np.median(bg_rows)
    return float((roi - background).sum())


rows = []
for i, lane in enumerate(lanes, start=1):
    target = quantify_band(image, lane["x0"], lane["x1"], TARGET_ROW)
    loading = quantify_band(image, lane["x0"], lane["x1"], LOADING_ROW)
    rows.append(
        {
            "lane": i,
            "condition": lane["condition"],
            "replicate": lane["replicate"],
            "target_integrated_density": round(target, 1),
            "loading_integrated_density": round(loading, 1),
            "normalized_ratio": target / loading,
            "true_level": lane["true_target"],
        }
    )

df = pd.DataFrame(rows)
control_mean = df.loc[df["condition"] == "Control", "normalized_ratio"].mean()
df["fold_change_vs_control"] = df["normalized_ratio"] / control_mean

# ---------------------------------------------------------------------------
# 3. Statistics
# ---------------------------------------------------------------------------

groups = [g["fold_change_vs_control"].to_numpy() for _, g in df.groupby("condition", sort=False)]
f_stat, anova_p = stats.f_oneway(*groups)

control_fc = df.loc[df["condition"] == "Control", "fold_change_vs_control"]
stats_rows = []
for cond in CONDITIONS[1:]:
    vals = df.loc[df["condition"] == cond, "fold_change_vs_control"]
    t_stat, p_val = stats.ttest_ind(vals, control_fc, equal_var=False)
    stats_rows.append(
        {
            "comparison": f"{cond} vs Control",
            "mean_fold_change": round(float(vals.mean()), 3),
            "true_fold_change": TRUE_LEVELS[cond],
            "t_statistic": round(float(t_stat), 3),
            "p_value": float(p_val),
        }
    )
stats_df = pd.DataFrame(stats_rows)

df.to_csv(RESULTS_DIR / "densitometry_results.csv", index=False)
stats_df.to_csv(RESULTS_DIR / "statistics.csv", index=False)

# ---------------------------------------------------------------------------
# 4. Figures
# ---------------------------------------------------------------------------

# Figure 1: the simulated blot with lane ROIs.
fig, ax = plt.subplots(figsize=(9, 3.2))
ax.imshow(image, cmap="gray_r", vmin=0, vmax=255, aspect="auto")
for lane in lanes:
    for row in (TARGET_ROW, LOADING_ROW):
        rect = plt.Rectangle(
            (lane["x0"], row - BAND_HALF_HEIGHT),
            LANE_WIDTH,
            2 * BAND_HALF_HEIGHT,
            fill=False,
            edgecolor="#c0392b",
            linewidth=0.8,
        )
        ax.add_patch(rect)
for i, lane in enumerate(lanes):
    ax.text(
        (lane["x0"] + lane["x1"]) / 2,
        18,
        f"{lane['condition'].replace('Treatment ', 'T')}\nR{lane['replicate']}",
        ha="center",
        va="center",
        fontsize=7,
    )
ax.text(8, TARGET_ROW, "Target", va="center", fontsize=8, rotation=90)
ax.text(8, LOADING_ROW, "Loading\ncontrol", va="center", fontsize=8, rotation=90)
ax.set_title("Simulated Western blot with densitometry ROIs")
ax.axis("off")
fig.tight_layout()
fig.savefig(RESULTS_DIR / "blot_with_rois.png", dpi=200)
plt.close(fig)

# Figure 2: lane profile of one representative lane per condition.
fig, ax = plt.subplots(figsize=(7, 3.6))
for cond in CONDITIONS:
    lane = next(l for l in lanes if l["condition"] == cond and l["replicate"] == 1)
    profile = image[:, lane["x0"] : lane["x1"]].mean(axis=1)
    ax.plot(profile, label=f"{cond} R1")
ax.axvspan(TARGET_ROW - BAND_HALF_HEIGHT, TARGET_ROW + BAND_HALF_HEIGHT, alpha=0.15)
ax.axvspan(LOADING_ROW - BAND_HALF_HEIGHT, LOADING_ROW + BAND_HALF_HEIGHT, alpha=0.15)
ax.set_xlabel("Row (pixels)")
ax.set_ylabel("Mean intensity (a.u.)")
ax.set_title("Lane intensity profiles (replicate 1 per condition)")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(RESULTS_DIR / "lane_profiles.png", dpi=200)
plt.close(fig)

# Figure 3: normalized fold change with individual replicates.
fig, ax = plt.subplots(figsize=(6.5, 4))
colors = {"Control": "#7f8c8d", "Treatment A": "#2471a3", "Treatment B": "#b03a2e"}
for i, cond in enumerate(CONDITIONS):
    vals = df.loc[df["condition"] == cond, "fold_change_vs_control"].to_numpy()
    ax.bar(i, vals.mean(), width=0.55, color=colors[cond], alpha=0.75)
    ax.errorbar(i, vals.mean(), yerr=vals.std(ddof=1), color="black", capsize=4, linewidth=1)
    jitter = rng.normal(0, 0.04, size=len(vals))
    ax.scatter(i + jitter, vals, color="black", s=28, zorder=3)
    ax.plot(
        [i - 0.28, i + 0.28],
        [TRUE_LEVELS[cond], TRUE_LEVELS[cond]],
        color="black",
        linestyle="--",
        linewidth=1,
    )
ax.set_xticks(range(len(CONDITIONS)))
ax.set_xticklabels(CONDITIONS)
ax.set_ylabel("Fold change vs Control (normalized)")
ax.set_title("Densitometry result: dashed line = simulated truth")
fig.tight_layout()
fig.savefig(RESULTS_DIR / "fold_change.png", dpi=200)
plt.close(fig)

# ---------------------------------------------------------------------------
# 5. Console summary and validation
# ---------------------------------------------------------------------------

print(df.to_string(index=False))
print()
print(f"One-way ANOVA: F = {f_stat:.3f}, p = {anova_p:.4g}")
print(stats_df.to_string(index=False))
print()
for _, r in stats_df.iterrows():
    err = abs(r["mean_fold_change"] - r["true_fold_change"]) / r["true_fold_change"] * 100
    print(
        f"{r['comparison']}: recovered {r['mean_fold_change']:.2f} vs true "
        f"{r['true_fold_change']:.2f} (error {err:.1f}%)"
    )
