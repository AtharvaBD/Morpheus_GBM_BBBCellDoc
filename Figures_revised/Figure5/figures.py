"""
Publication figures for the three builds.
 Fig A: hysteresis loop (bistability) at low TMAO  the two barrier states.
 Fig B: TMAO lowers the fold  up-sweep folds at progressively lower VEGF as T rises.
 Fig C: two-parameter (T, VEGF) phase diagram with the saddle-node boundary,
        shaded healthy / bistable / damaged regions.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from bistability import hysteresis, settle, find_fold_up, q, core_rhs

plt.rcParams.update({
    "figure.dpi": 130, "savefig.dpi": 200,
    "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
    "axes.edgecolor": "#333", "axes.linewidth": 0.8,
    "xtick.color": "#333", "ytick.color": "#333",
    "text.color": "#1a1a1a", "axes.labelcolor": "#1a1a1a",
})

TEAL="#0f6e56"; CORAL="#c1440e"; GOLD="#b8860b"; NAVY="#1a2a3a"; GREY="#888"

betas = np.linspace(0.0, 1.2, 81)

# ---------- FIG A : hysteresis at low TMAO ----------
def fig_hysteresis():
    up, down = hysteresis(0.05, betas, q)
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    ax.plot(betas, up,   color=CORAL, lw=2.2, label="increasing VEGF (healthy start)")
    ax.plot(betas, down, color=TEAL,  lw=2.2, ls="--", label="decreasing VEGF (damaged start)")
    # shade the bistable window
    diff = np.abs(up - down)
    bis = betas[diff > 0.3]
    if len(bis):
        ax.axvspan(bis.min(), bis.max(), color=GOLD, alpha=0.12, label="bistable window")
    ax.set_xlabel("angiogenic / VEGF drive  �")
    ax.set_ylabel("MMP activity  (barrier-damage readout)")
    ax.set_title("A. Bistable barrier with hysteresis (TMAO = 0.05)", color=NAVY, fontweight="bold")
    ax.legend(frameon=False, fontsize=8.2, loc="upper left")
    ax.annotate("healthy\nbranch", (0.15, 0.18), color=TEAL, fontsize=8.5, ha="center")
    ax.annotate("damaged\nbranch", (0.95, 2.35), color=CORAL, fontsize=8.5, ha="center")
    ax.spines[["top","right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig("figA_hysteresis.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("figA done; bistable window:", (bis.min(), bis.max()) if len(bis) else "none")

# ---------- FIG B : TMAO lowers the fold ----------
def fig_fold_shift():
    Ts = [0.02, 0.08, 0.15, 0.25]
    cols = plt.cm.plasma(np.linspace(0.1, 0.8, len(Ts)))
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    folds = []
    for T, c in zip(Ts, cols):
        up, _ = hysteresis(T, betas, q)
        ax.plot(betas, up, color=c, lw=2, label=f"TMAO = {T:.2f}")
        f = find_fold_up(betas, up)
        folds.append(f)
        if not np.isnan(f):
            ax.axvline(f, color=c, ls=":", lw=1, alpha=0.7)
    ax.set_xlabel("angiogenic / VEGF drive  �")
    ax.set_ylabel("MMP activity  (barrier-damage readout)")
    ax.set_title("B. TMAO lowers the failure threshold", color=NAVY, fontweight="bold")
    ax.legend(frameon=False, fontsize=8.2, loc="center right")
    ax.spines[["top","right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig("figB_fold_shift.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("figB done; folds:", [f"{f:.3f}" for f in folds])

# ---------- FIG C : two-parameter phase diagram ----------
def fig_phase():
    Ts = np.linspace(0.0, 0.35, 36)
    up_fold, down_fold = [], []
    for T in Ts:
        up, down = hysteresis(T, betas, q)
        # up fold: first beta where MMP jumps high
        iu = np.where(up > 0.8)[0]
        up_fold.append(betas[iu[0]] if len(iu) else np.nan)
        # down fold: last beta (scanning up) where damaged branch still high => where it drops
        idn = np.where(down > 0.8)[0]
        down_fold.append(betas[idn[0]] if len(idn) else np.nan)
    up_fold = np.array(up_fold); down_fold = np.array(down_fold)

    fig, ax = plt.subplots(figsize=(5.4, 3.9))
    ax.plot(Ts, up_fold,   color=CORAL, lw=2.2, label="saddle-node (healthy?damaged)")
    ax.plot(Ts, down_fold, color=TEAL,  lw=2.2, label="saddle-node (damaged?healthy)")
    # shade regions
    ax.fill_between(Ts, down_fold, up_fold, color=GOLD, alpha=0.15, label="bistable region")
    ax.fill_between(Ts, up_fold, 1.2, color=CORAL, alpha=0.08)
    ax.fill_between(Ts, 0, down_fold, color=TEAL, alpha=0.08)
    ax.text(0.02, 0.95, "damaged\n(irreversible)", color=CORAL, fontsize=8.5, va="top")
    ax.text(0.26, 0.12, "healthy", color=TEAL, fontsize=8.5)
    ax.text(0.20, 0.55, "bistable", color=GOLD, fontsize=8.5, ha="center")
    ax.set_xlabel("plasma TMAO  T")
    ax.set_ylabel("angiogenic / VEGF drive  �")
    ax.set_title("C. (TMAO, VEGF) phase diagram � priming shrinks the healthy zone",
                 color=NAVY, fontweight="bold", fontsize=10)
    ax.legend(frameon=False, fontsize=7.6, loc="upper right")
    ax.set_xlim(0, 0.35); ax.set_ylim(0, 1.2)
    ax.spines[["top","right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig("figC_phase.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("figC done")

if __name__ == "__main__":
    fig_hysteresis()
    fig_fold_shift()
    fig_phase()
    print("all figures generated")