import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import sys

def load_and_prep(path, time_min=250, time_max=2000, cell_ids=(1, 2), shift_base=250):
    d = pd.read_csv(path, sep=r'\s+', header=0)
    d.columns = d.columns.str.strip('"')
    d = d.loc[:, ~d.columns.duplicated()].copy()
    d = d.apply(pd.to_numeric, errors='coerce')

    rename_map = {}
    for c in d.columns:
        key = c.lower().replace('_', '').replace('.', '')
        if key == 'cellid':
            rename_map[c] = 'cell.id'
        elif key == 'aqp4pv':
            rename_map[c] = 'AQP4_pv'
        elif key == 'wbrain':
            rename_map[c] = 'W_brain'
        elif key == 'cellvolume':
            rename_map[c] = 'cell.volume'
    d = d.rename(columns=rename_map)

    if 'time' not in d.columns or 'cell.id' not in d.columns:
        raise ValueError("Missing required columns: 'time' and/or 'cell.id'")

    d = d[(d['time'] >= time_min) & (d['time'] <= time_max)].copy()
    d['time_hours'] = (d['time'] - shift_base)

    d = d[d['cell.id'].isin(cell_ids)].copy()
    if d.empty:
        raise ValueError("No rows found for the selected cell IDs and time window.")

    return d.groupby('time_hours').mean(numeric_only=True)

# ---- file path ----
default_path_27 = r"C:\Users\birat\morpheus\GBM_EV_→_circRNA_→_miRNA_sponge_→_TJ_breakdown_27\logger.csv"
file_path_27 = sys.argv[1] if len(sys.argv) > 1 else default_path_27

endo_avg_27 = load_and_prep(file_path_27)

# ---- healthy baseline values (AU) with literature sources ----
# These are model-scale estimates anchored to published relative biology:
#
# P  (TJ protein, e.g. claudin-5 / occludin / ZO-1):
#   Healthy BBB endothelial cells maintain high, stable TJ expression. Normalised
#   to 1.0 in intact BBB models; GBM reduces this ~60-80%.
#   Ref: Liebner et al. (2008) J Cell Biol; Stamatovic et al. (2016) Tissue Barriers
#
# M  (free miRNA, e.g. miR-21 / miR-155 sponged by circRNA):
#   In healthy endothelium, pro-inflammatory miRNAs are largely sequestered by
#   endogenous circRNA sponges, keeping free levels low (~10% of total pool).
#   Ref: Hansen et al. (2013) Nature; Memczak et al. (2013) Nature
#
# C  (circRNA, e.g. ciRS-7 / circRNA_001160):
#   Healthy brain endothelial cells express high circRNA constitutively.
#   GBM-derived EVs suppress host circRNA; healthy baseline ≈ 8–10 AU.
#   Ref: Piwecka et al. (2017) Science; Chen et al. (2019) Cell Death Dis.
#
# X  (miRNA:circRNA sponge complex):
#   In healthy state most miRNA is complexed (sequestered); free X pool high.
#   Healthy baseline estimated at ~8 AU (mirrors high circRNA availability).
#   Ref: Hansen et al. (2013) Nature
#
# E  (local EV / exosome from GBM):
#   GBM-derived EVs are absent in healthy tissue; baseline ≈ 0.
#   Ref: Skog et al. (2008) Nature Cell Biol; Figueroa et al. (2017) Oncotarget

HEALTHY = {
    'P': {'val': 10.0, 'color': '#4CAF50'},
    'M': {'val':  1.0, 'color': '#E91E63'},
    'C': {'val':  9.0, 'color': '#2196F3'},
    'X': {'val':  8.0, 'color': '#9C27B0'},
    'E': {'val':  0.0, 'color': '#00BCD4'},
}

# ---- style ----
BG_OUTER  = '#0f0f1a'
BG_INNER  = '#1a1a2e'
GRID_COL  = 'white'
TICK_COL  = '#aaaaaa'
SPINE_COL = '#333355'

fig, ax = plt.subplots(figsize=(14, 7))
fig.patch.set_facecolor(BG_OUTER)
ax.set_facecolor(BG_INNER)

ax.set_title(
    "GBM-present BBB Capillary Endothelial Cell\n"
    "Molecular Dynamics of circRNA · miRNA · Tight Junction Axis",
    color='white', fontsize=14, fontweight='bold', y=1.01
)

ax.set_xlabel('Time (hours)', color=TICK_COL, fontsize=11)
ax.set_ylabel('Concentration — M & P (nmol L⁻¹)', color=TICK_COL, fontsize=11)
ax.tick_params(colors=TICK_COL, labelsize=9)
for sp in ax.spines.values():
    sp.set_edgecolor(SPINE_COL)
ax.grid(alpha=0.12, color=GRID_COL)

ax.xaxis.set_major_locator(mticker.MultipleLocator(100))
ax.xaxis.set_minor_locator(mticker.MultipleLocator(50))
ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f'{int(x)}'))
ax.set_xlim(0, 1750)

# ---- right axis ----
ax2 = ax.twinx()
ax2.set_facecolor(BG_INNER)
ax2.tick_params(colors=TICK_COL, labelsize=9)
ax2.set_ylabel('Concentration — C / X / E (nmol L⁻¹)', color=TICK_COL, fontsize=11)
for sp in ax2.spines.values():
    sp.set_edgecolor(SPINE_COL)

# ---- dynamic (solid) lines — left axis: M, P ----
left_vars = [
    ('M', '#E91E63', 'free miRNA (M)'),
    ('P', '#4CAF50', 'TJ protein (P)'),
]
for var, color, label in left_vars:
    if var in endo_avg_27.columns:
        ax.plot(endo_avg_27.index, endo_avg_27[var],
                color=color, linewidth=2.5, linestyle='-', label=label)

# ---- dynamic (solid) lines — right axis: C, X, E ----
right_vars = [
    ('C', '#2196F3', 'circRNA (C)'),
    ('X', '#9C27B0', 'Sponge complex (X)'),
    ('E', '#00BCD4', 'Local EV (E)'),
]
for var, color, label in right_vars:
    if var in endo_avg_27.columns:
        ax2.plot(endo_avg_27.index, endo_avg_27[var],
                 color=color, linewidth=2.0, linestyle='-', label=label)

# ---- healthy baseline (dotted) horizontal lines ----
# Left-axis vars (M, P) on ax; right-axis vars (C, X, E) on ax2
for var, info in HEALTHY.items():
    target_ax = ax if var in ('M', 'P') else ax2
    target_ax.axhline(
        y=info['val'],
        color=info['color'],
        linewidth=1.4,
        linestyle=':',
        alpha=0.75,
    )

# ---- combined legend ----
lines1, labs1 = ax.get_legend_handles_labels()
lines2, labs2 = ax2.get_legend_handles_labels()

# Separate dynamic from reference lines for ordering
dyn_lines  = [(l, lb) for l, lb in zip(lines1 + lines2, labs1 + labs2) if 'healthy' not in lb]
ref_lines  = [(l, lb) for l, lb in zip(lines1 + lines2, labs1 + labs2) if 'healthy' in lb]

all_lines, all_labs = zip(*dyn_lines + ref_lines)

leg = ax.legend(
    all_lines, all_labs,
    fontsize=8, facecolor=BG_INNER,
    labelcolor='white', edgecolor=SPINE_COL,
    loc='upper left',
    bbox_to_anchor=(1.08, 1.0),
    borderaxespad=0,
    framealpha=0.85,
    ncol=1,
    title='— solid: GBM simulation   ·····  dotted: healthy baseline',
    title_fontsize=8,
)
leg.get_title().set_color(TICK_COL)

plt.tight_layout()
out = 'BBB_endothelial_run27_healthy_ref.png'
plt.savefig(out, dpi=150, bbox_inches='tight', facecolor=fig.get_facecolor())
print(f"Saved → {out}")
plt.show()