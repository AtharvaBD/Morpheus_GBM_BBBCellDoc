"""
Figure 3, Panel A: isolated ceRNA/ETV1 branch (no VEGF/MMP damage)
Reads a Morpheus logger.csv from a run with kV = 0, k_MMP = 0.

Outputs: Fig3A_bistable_ceRNA.{png,pdf,svg}
"""

import pandas as pd
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# 1. Load data
# ---------------------------------------------------------------------------
FILEPATH = "Figure3B_updated\logger.csv"  # <-- run with kV=0, k_MMP=0

df = pd.read_csv(FILEPATH, sep=None, engine="python")
df.columns = [c.strip().strip('"') for c in df.columns]

# ---------------------------------------------------------------------------
# 2. Filter to endothelial cells only
# ---------------------------------------------------------------------------
ENDOTHELIAL_IDS = [1, 2]  # confirmed endothelial cell.id values from prior runs

df_endo = df[df["cell.id"] == 2]
df_avg = df_endo.groupby("time").mean(numeric_only=True).reset_index()
df_std = df_endo.groupby("time").std(numeric_only=True).reset_index()

# ---------------------------------------------------------------------------
# 3. Global plot style — prominent axes/legend, matching Figure 5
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
    "M":  r"Free miR-195-5p ($M$, a.u.)",
    "FE": r"ETV1 ($F_E$, a.u.)",
    "P":  r"Tight junction protein ($P$, a.u.)",
}

colors = {
    "M":  "#1f77b4",
    "FE": "#2ca02c",
    "P":  "#d62728",
}

def save_all_formats(fig, basename):
    fig.savefig(f"{basename}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{basename}.pdf", bbox_inches="tight")
    fig.savefig(f"{basename}.svg", bbox_inches="tight")

# ---------------------------------------------------------------------------
# 4. Panel A — isolated ceRNA/ETV1 branch
# ---------------------------------------------------------------------------
fig, axA = plt.subplots(figsize=(7.5, 6))

for sym in ["M", "FE", "P"]:
    axA.plot(df_avg["time"], df_avg[sym], label=symbol_labels[sym], color=colors[sym])
    axA.fill_between(
        df_avg["time"],
        df_avg[sym] - df_std[sym].fillna(0),
        df_avg[sym] + df_std[sym].fillna(0),
        color=colors[sym], alpha=0.15,
    )

axA.set_xlabel("Time (h)")
axA.set_ylabel("Concentration (a.u.)")
axA.set_title("A. Bistable barrier with hysteresis (TMAO = 0.05)\n"
              "Increased claudin-5/occludin/ZO-1 protein alteration in GBM cells",
              fontsize=15)
axA.set_ylim(bottom=0)
leg = axA.legend(frameon=True, loc="best", edgecolor="black")
leg.get_frame().set_linewidth(1.5)
axA.spines["top"].set_visible(False)
axA.spines["right"].set_visible(False)
fig.tight_layout()
save_all_formats(fig, "Fig3A_bistable_ceRNA")

plt.show()