"""
Figure 3, Panel B — ceRNA/ETV1 branch + VEGF/MMP/ROS damage competition
Outputs: Fig3B_ceRNA_plus_damage.png / .pdf / .svg
"""

import pandas as pd
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# 1. Load data
# ---------------------------------------------------------------------------
FILEPATH = "Figure3B_updated/logger.csv"  # <-- change to your actual Morpheus TextOutput path

df = pd.read_csv(FILEPATH, sep=None, engine="python")
df.columns = [c.strip().strip('"') for c in df.columns]

df_endo = df[df["cell.id"] == 2]
df_avg = df_endo.groupby("time").mean(numeric_only=True).reset_index()
df_std = df_endo.groupby("time").std(numeric_only=True).reset_index()

# ---------------------------------------------------------------------------
# 2. Global plot style — prominent axes/legend, matching Figure 5
# ---------------------------------------------------------------------------
plt.rcParams.update({
    "font.size": 14,
    "axes.labelsize": 18,
    "axes.labelweight": "bold",
    "axes.titlesize": 19,
    "axes.titleweight": "bold",
    "xtick.labelsize": 14,
    "ytick.labelsize": 14,
    "legend.fontsize": 15,
    "legend.title_fontsize": 16,
    "lines.linewidth": 2.8,
    "axes.linewidth": 2.0,
    "xtick.major.width": 2.0,
    "ytick.major.width": 2.0,
    "xtick.major.size": 6,
    "ytick.major.size": 6,
})

symbol_labels = {
    "FE":  r"ETV1 ($F_E$, a.u.)",
    "P":   r"Tight junction protein ($P$, a.u.)",
    "V":   r"VEGF signaling ($V$, a.u.)",
    "MMP": r"MMP activity (a.u.)",
}

colors = {
    "FE":  "#2ca02c",
    "P":   "#d62728",
    "V":   "#9467bd",
    "MMP": "#ff7f0e",
}

def save_all_formats(fig, basename):
    fig.savefig(f"{basename}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{basename}.pdf", bbox_inches="tight")
    fig.savefig(f"{basename}.svg", bbox_inches="tight")

# ---------------------------------------------------------------------------
# 3. Panel B — ceRNA branch + VEGF/MMP/ROS damage competition
# ---------------------------------------------------------------------------
fig, axB = plt.subplots(figsize=(7.5, 6))

for sym in ["FE", "P", "V", "MMP"]:
    axB.plot(df_avg["time"], df_avg[sym], label=symbol_labels[sym], color=colors[sym])
    axB.fill_between(
        df_avg["time"],
        df_avg[sym] - df_std[sym].fillna(0),
        df_avg[sym] + df_std[sym].fillna(0),
        color=colors[sym], alpha=0.15,
    )

axB.set_xlabel("Time (h)")
axB.set_ylabel("Concentration / signaling level (a.u.)")
axB.set_title("B. Progressive endothelial fragmentation", fontsize=17, pad=16)
axB.set_ylim(bottom=0)
leg = axB.legend(frameon=True, loc="best", edgecolor="black")
leg.get_frame().set_linewidth(1.5)
axB.spines["top"].set_visible(False)
axB.spines["right"].set_visible(False)
fig.tight_layout()
save_all_formats(fig, "Fig3B_ceRNA_plus_damage")

plt.show()