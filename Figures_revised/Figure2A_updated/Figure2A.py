"""
Figure 2, Panel A — TMAO-induced end feet edema.
ROS, Total AQP4, Perivascular AQP4 (AQP4_pv), AQP1, and Astrocyte
End-Feet Edema (W_brain) over time.

Outputs: fig2a_tmao_endfeet_edema.png / .pdf / .svg
"""

import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("Figure2A_updated\logger.csv", sep="\t")

active_cells = [4, 5, 6, 7]
species = ["ROS", "AQP4", "AQP4_pv", "AQP1", "W_brain"]

df_active = df[df["cell.id"].isin(active_cells)]
traj = df_active.groupby("time")[species].mean().reset_index()

baselines = {
    "ROS": 0.0,
    "AQP4": 1.0,
    "AQP4_pv": 1.0,
    "AQP1": 0.0,
    "W_brain": 0.0,
}

colors = {
    "ROS": "#d62728",
    "AQP4": "#1f77b4",
    "AQP4_pv": "#9467bd",
    "AQP1": "#e67e22",
    "W_brain": "#2ca02c",
}

labels = {
    "ROS": "ROS",
    "AQP4": "Total AQP4",
    "AQP4_pv": "Perivascular AQP4",
    "AQP1": "AQP1",
    "W_brain": "Astrocyte Endfeet Edema",
}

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

fig, ax = plt.subplots(figsize=(7.2, 5.5), dpi=300)
fig.patch.set_facecolor("white")
ax.set_facecolor("white")

for sp in species:
    ax.plot(traj["time"], traj[sp], color=colors[sp], linewidth=2.6,
             label=labels[sp], zorder=3)
    ax.axhline(baselines[sp], color=colors[sp], linestyle=":",
               linewidth=1.4, alpha=0.85, zorder=2)

ax.set_xlabel("Time (Hrs)", color="black")
ax.set_ylabel("Concentration (nmol L$^{-1}$)", color="black")
ax.set_title("A. TMAO-induced end feet edema",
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

fig.savefig("fig2a_tmao_endfeet_edema.png", facecolor=fig.get_facecolor(), bbox_inches="tight", dpi=300)
fig.savefig("fig2a_tmao_endfeet_edema.pdf", facecolor=fig.get_facecolor(), bbox_inches="tight")
fig.savefig("fig2a_tmao_endfeet_edema.svg", facecolor=fig.get_facecolor(), bbox_inches="tight")
print("Saved fig2a_tmao_endfeet_edema.png, .pdf, and .svg")