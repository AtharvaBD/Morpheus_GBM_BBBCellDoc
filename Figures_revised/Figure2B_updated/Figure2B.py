"""
Figure 2, Panel B — AQP4 impairs interstitial water.
Astrocyte cell volume over time (proxy for interstitial water accumulation
driven by AQP4/AQP1 dysregulation).

Outputs: fig2b_aqp4_interstitial_water.png / .pdf / .svg
"""

import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("Figure2B_updated\logger.csv", sep="\t")

active_cells = [4, 5, 6, 7]
df_active = df[df["cell.id"].isin(active_cells)]
traj = df_active.groupby("time")["cell.volume"].mean().reset_index()

baseline_volume = 3000.0
color = "#1f77b4"

plt.rcParams.update({
    "font.size": 14,
    "axes.edgecolor": "black",
    "axes.labelsize": 16,
    "axes.labelweight": "bold",
    "axes.titlesize": 18,
    "axes.titleweight": "bold",
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    "legend.fontsize": 12,
    "legend.title_fontsize": 13,
    "lines.linewidth": 2.6,
    "axes.linewidth": 1.8,
    "xtick.major.width": 1.8,
    "ytick.major.width": 1.8,
})

fig, ax = plt.subplots(figsize=(6.6, 5.5), dpi=300)
fig.patch.set_facecolor("white")
ax.set_facecolor("white")

ax.plot(traj["time"], traj["cell.volume"], color=color, linewidth=2.8,
         label="Cell Volume (\u03bcm\u00b3)", zorder=3)
ax.axhline(baseline_volume, color=color, linestyle=":",
           linewidth=1.4, alpha=0.85, zorder=2)

ax.set_xlabel("Time (Hrs)", color="black")
ax.set_ylabel("Cell Volume (\u03bcm\u00b3)", color="black")
ax.set_title("B. AQP4 impairs interstitial water",
             color="black", fontsize=16, fontweight="bold", pad=16)

ax.tick_params(colors="black")
for spine in ax.spines.values():
    spine.set_color("black")

ax.grid(True, color="#888888", alpha=0.25, linewidth=0.6)

legend = ax.legend(
    loc="upper left", frameon=True,
    fontsize=12, labelcolor="black", edgecolor="black",
    title="Solid: simulation\nDotted: healthy baseline",
    title_fontsize=12,
)
legend.get_frame().set_facecolor("white")
legend.get_frame().set_alpha(0.9)
legend.get_title().set_color("black")

fig.tight_layout()

fig.savefig("fig2b_aqp4_interstitial_water.png", facecolor=fig.get_facecolor(), bbox_inches="tight", dpi=300)
fig.savefig("fig2b_aqp4_interstitial_water.pdf", facecolor=fig.get_facecolor(), bbox_inches="tight")
fig.savefig("fig2b_aqp4_interstitial_water.svg", facecolor=fig.get_facecolor(), bbox_inches="tight")
print("Saved fig2b_aqp4_interstitial_water.png, .pdf, and .svg")