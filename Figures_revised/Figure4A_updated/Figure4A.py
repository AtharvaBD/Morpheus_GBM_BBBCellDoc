"""
Figure 4, Panel A — M2 polarization, angiogenic signaling, matrix remodeling.
TAM recruitment, M2 polarization, angiogenic signaling, MMP-2/9
matrix remodeling, and IL-33 inflammatory signal over time.

Outputs: fig4a_immune_angiogenic_dynamics.png / .pdf / .svg
"""

import pandas as pd
import matplotlib.pyplot as plt

INPUT_PATH = "Figure4A_updated/logger.csv"

cols_map = {
    "TAM_recruit.external": "TAM_recruit",
    "M2_drive.external": "M2_drive",
    "Angio.external": "Angio",
    "MMP.external": "MMP",
    "IL33.external": "IL33",
}
raw_cols = ["time"] + list(cols_map.keys())

chunksize = 500_000
partials = []
reader = pd.read_csv(INPUT_PATH, sep="\t", usecols=raw_cols, chunksize=chunksize)
for chunk in reader:
    grouped = chunk.groupby("time").agg(["sum", "count"])
    partials.append(grouped)

combined = pd.concat(partials)
combined = combined.groupby(level=0).sum()

traj = pd.DataFrame({"time": combined.index})
for raw_col, short_name in cols_map.items():
    traj[short_name] = (combined[(raw_col, "sum")] / combined[(raw_col, "count")]).values
traj = traj.sort_values("time").reset_index(drop=True)

baseline_lines = {
    "TAM_recruit": 1.0,
    "M2_drive": 0.5,
    "Angio": 0.2,
    "MMP": 0.1,
    "IL33": 0.05,
}

colors = {
    "TAM_recruit": "#1f77b4",
    "M2_drive": "#e67e22",
    "Angio": "#2ca02c",
    "MMP": "#d62728",
    "IL33": "#9467bd",
}

labels = {
    "TAM_recruit": "Macrophage Recruitment Signal",
    "M2_drive": "M2 Polarization Signal",
    "Angio": "Angiogenic Signaling",
    "MMP": "Matrix Remodeling Signal",
    "IL33": "IL-33 Inflammatory Signal",
}

plt.rcParams.update({
    "font.size": 13,
    "axes.edgecolor": "black",
    "axes.labelsize": 16,
    "axes.labelweight": "bold",
    "axes.titlesize": 18,
    "axes.titleweight": "bold",
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    "legend.fontsize": 13,
    "legend.title_fontsize": 14,
    "lines.linewidth": 2.6,
    "axes.linewidth": 1.8,
    "xtick.major.width": 1.8,
    "ytick.major.width": 1.8,
})

fig, ax = plt.subplots(figsize=(7.6, 5.5), dpi=300)
fig.patch.set_facecolor("white")
ax.set_facecolor("white")

for key in cols_map.values():
    ax.plot(traj["time"], traj[key], color=colors[key], linewidth=2.6,
             label=labels[key], zorder=3)
    ax.axhline(baseline_lines[key], color=colors[key], linestyle=":",
               linewidth=1.4, alpha=0.85, zorder=2)


ax.set_xlabel("Time (Hours, Log Scale)", color="black")
ax.set_xscale("log")
ax.set_xticks([10, 100, 1000])
ax.set_xticklabels(["10", "100", "1000"])
ax.set_ylabel("Normalization state (a.u.)", color="black")
ax.set_title("A. M2 polarization, angiogenic signaling, matrix remodeling",
             color="black", fontsize=16, fontweight="bold", pad=16)

ax.tick_params(colors="black", labelsize=13, width=1.8, length=6)
for spine in ax.spines.values():
    spine.set_color("black")

ax.grid(True, which="both", color="#888888", alpha=0.25, linewidth=0.5)

legend = ax.legend(
    loc="upper left", frameon=True, fontsize=9,
    labelcolor="black", title="Solid: Simulation   Dotted: Healthy Baseline",
    title_fontsize=11, edgecolor="black",
    handlelength=1.5, labelspacing=0.3, borderpad=0.4, handletextpad=0.4,
)
legend.get_frame().set_facecolor("white")
legend.get_frame().set_alpha(0.9)
legend.get_frame().set_linewidth(1.5)
legend.get_title().set_color("black")

fig.tight_layout(rect=[0, 0, 1, 0.80])
ax.set_ylim(0, 40)

fig.savefig("fig4a_immune_angiogenic_dynamics.png",
            facecolor=fig.get_facecolor(), bbox_inches="tight", dpi=300)
fig.savefig("fig4a_immune_angiogenic_dynamics.svg",
            facecolor=fig.get_facecolor(), bbox_inches="tight")
fig.savefig("fig4a_immune_angiogenic_dynamics.pdf",
            facecolor=fig.get_facecolor(), bbox_inches="tight", dpi=300)
print("Saved fig4a_immune_angiogenic_dynamics.png, .svg, and .pdf")