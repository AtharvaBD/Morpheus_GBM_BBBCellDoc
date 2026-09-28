import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from pathlib import Path
import sys

# ── Healthy baseline values (model AU) anchored to published biology ─────────
HEALTHY = {
    'ROS':          {'val': 0.05, 'ref': 'Abramov et al. (2010); Dringen (2000)'},
    'AQP4':         {'val': 1.0,  'ref': 'Nagelhus & Ottersen (2013); Nielsen et al. (1997)'},
    'AQP4_pv':      {'val': 1.0,  'ref': 'Zeppenfeld et al. (2017); Kress et al. (2014)'},
    'AQP1':         {'val': 0.0,  'ref': 'Amiry-Moghaddam & Ottersen (2003)'},
    'W_brain':      {'val': 0.0,  'ref': 'Risher et al. (2009); Bhatt et al. (2019)'},
    'cell.volume':  {'val': 3000, 'ref': 'Oberheim et al. (2009)'},
    'SUR1':         {'val': 0.0,  'ref': 'Simard et al. (2012)'},
    'ClearanceFrac':{'val': 1.0,  'ref': 'Iliff et al. (2012); Xie et al. (2013)'},
    'DeathSignal':  {'val': 0.0,  'ref': 'N/A — healthy baseline'},
    'Lactate':      {'val': 1.0,  'ref': 'Magistretti & Allaman (2015); Pellerin & Magistretti (1994)'},
}

def load_and_prep(path, time_min=None, time_max=None, astro_ids=(4, 5, 6, 7), shift_time=True):
    d = pd.read_csv(path, sep=r'\s+', header=0)
    d.columns = d.columns.str.strip('"')
    d = d.loc[:, ~d.columns.duplicated()].copy()
    d = d.apply(pd.to_numeric, errors='coerce')

    rename_map = {}
    for c in d.columns:
        key = c.lower().replace('_', '').replace('.', '')
        if key == 'cellid':           rename_map[c] = 'cell.id'
        elif key == 'aqp4pv':         rename_map[c] = 'AQP4_pv'
        elif key == 'wbrain':         rename_map[c] = 'W_brain'
        elif key == 'cellvolume':     rename_map[c] = 'cell.volume'
        elif key == 'clearancefrac':  rename_map[c] = 'ClearanceFrac'
        elif key == 'deathsignal':    rename_map[c] = 'DeathSignal'
    d = d.rename(columns=rename_map)

    required = {'time', 'cell.id'}
    missing = required - set(d.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    if time_min is not None: d = d[d['time'] >= time_min]
    if time_max is not None: d = d[d['time'] <= time_max]

    d = d[d['cell.id'].isin(astro_ids)].copy()
    if d.empty:
        raise ValueError('No astrocyte rows found for the selected cell IDs/time window.')

    if shift_time:
        base_time = d['time'].min()
        d['time_shifted'] = d['time'] - base_time
        time_col = 'time_shifted'
    else:
        time_col = 'time'

    return d.groupby(time_col).mean(numeric_only=True)

DISPLAY_NAMES = {
    'ROS':           'ROS',
    'AQP4':          'Total AQP4',
    'AQP4_pv':       'Perivascular AQP4',
    'AQP1':          'AQP1',
    'W_brain':       'Astrocyte Endfeet Edema',
    'cell.volume':   'Cell Volume (µm³)',
    'SUR1':          'SUR1-TRPM4 Injury Signal',
    'ClearanceFrac': 'Glymphatic Clearance Rate (Fraction)',
    'DeathSignal':   'Necrotic Death Commitment',
    'Lactate':       'Lactate',
}

BG_OUTER  = '#0f0f1a'
BG_INNER  = '#1a1a2e'
GRID_COL  = 'white'
TICK_COL  = '#aaaaaa'
SPINE_COL = '#333355'

def style_axes(ax, title):
    ax.set_facecolor(BG_INNER)
    ax.set_title(title, color='white', fontsize=14, fontweight='bold', pad=12)
    ax.set_xlabel('Time (Hrs)', color=TICK_COL, fontsize=10)
    ax.tick_params(colors=TICK_COL, labelsize=9)
    for sp in ax.spines.values():
        sp.set_edgecolor(SPINE_COL)
    ax.grid(alpha=0.15, color=GRID_COL)
    ax.xaxis.set_major_locator(mticker.MaxNLocator(10))

def add_healthy_lines(ax, variables, colors):
    for var in variables:
        if var in HEALTHY:
            h = HEALTHY[var]
            ax.axhline(
                y=h['val'],
                color=colors[var],
                linewidth=1.3,
                linestyle=':',
                alpha=0.70,
            )

def make_main_plot(df):
    core_vars = ['ROS', 'AQP4', 'AQP4_pv', 'AQP1', 'W_brain']
    colors = {
        'ROS':      '#FF5252',
        'AQP4':     '#40C4FF',
        'AQP4_pv':  '#7C4DFF',
        'AQP1':     '#FFAB40',
        'W_brain':  '#69F0AE',
    }

    fig, ax = plt.subplots(figsize=(15, 7))
    fig.patch.set_facecolor(BG_OUTER)
    style_axes(ax, 'TMAO-Caused Astrocyte Endfeet Edema — Core Changes')
    ax.set_ylabel('Concentration (nmol L⁻¹)', color=TICK_COL, fontsize=10)

    plotted = False
    for var in core_vars:
        if var in df.columns:
            ax.plot(df.index, df[var],
                    linewidth=2.2, linestyle='-',
                    label=DISPLAY_NAMES.get(var, var),
                    color=colors[var])
            plotted = True

    if not plotted:
        raise ValueError('None of the core astrocyte ODE variables were found.')

    add_healthy_lines(ax, core_vars, colors)
    ax.set_xlim(df.index.min(), df.index.max())

    lines, labs = ax.get_legend_handles_labels()
    dyn  = [(l, b) for l, b in zip(lines, labs) if 'healthy' not in b]
    ref  = [(l, b) for l, b in zip(lines, labs) if 'healthy' in b]
    all_l, all_b = zip(*dyn + ref)

    leg = ax.legend(
        all_l, all_b,
        fontsize=8, facecolor=BG_INNER,
        edgecolor=SPINE_COL, labelcolor='white',
        loc='upper left',
        bbox_to_anchor=(1.01, 1.0),
        borderaxespad=0,
        framealpha=0.9,
        title='— solid: simulation   ····· dotted: healthy baseline',
        title_fontsize=8,
    )
    leg.get_title().set_color(TICK_COL)
    plt.tight_layout(rect=[0, 0, 0.78, 1])
    return fig

def make_cell_volume_plot(df):
    if 'cell.volume' not in df.columns:
        raise ValueError("Column 'cell.volume' was not found in the data.")

    colors = {'cell.volume': '#00E5FF'}

    fig, ax = plt.subplots(figsize=(13, 6))
    fig.patch.set_facecolor(BG_OUTER)
    style_axes(ax, 'Astrocyte Cell Volume')
    ax.set_ylabel(DISPLAY_NAMES['cell.volume'], color=TICK_COL, fontsize=10)

    ax.plot(df.index, df['cell.volume'],
            linewidth=2.5, linestyle='-',
            color=colors['cell.volume'],
            label=DISPLAY_NAMES['cell.volume'])

    add_healthy_lines(ax, ['cell.volume'], colors)
    ax.set_xlim(df.index.min(), df.index.max())

    lines, labs = ax.get_legend_handles_labels()
    dyn = [(l, b) for l, b in zip(lines, labs) if 'healthy' not in b]
    ref = [(l, b) for l, b in zip(lines, labs) if 'healthy' in b]
    all_l, all_b = zip(*dyn + ref)

    leg = ax.legend(
        all_l, all_b,
        fontsize=8, facecolor=BG_INNER,
        edgecolor=SPINE_COL, labelcolor='white',
        loc='upper left',
        bbox_to_anchor=(1.01, 1.0),
        borderaxespad=0,
        framealpha=0.9,
        title='— solid: simulation   ····· dotted: healthy baseline',
        title_fontsize=8,
    )
    leg.get_title().set_color(TICK_COL)
    plt.tight_layout(rect=[0, 0, 0.78, 1])
    return fig

def make_injury_plot(df):
    injury_vars = ['SUR1', 'ClearanceFrac', 'DeathSignal', 'Lactate']
    available = [v for v in injury_vars if v in df.columns]
    if not available:
        raise ValueError('None of SUR1, ClearanceFrac, DeathSignal, or Lactate found.')

    colors = {
        'SUR1':          '#FF6B6B',
        'ClearanceFrac': '#4ECDC4',
        'DeathSignal':   '#C77DFF',
        'Lactate':       '#FFD166',
    }

    fig, ax = plt.subplots(figsize=(15, 7))
    fig.patch.set_facecolor(BG_OUTER)
    style_axes(ax, 'Astrocyte Injury · Clearance · Death · Metabolic State')

    # *** FIXED: ClearanceFrac is a rate, not a concentration ***
    ax.set_ylabel('Rate / Fraction (0–1 scale)', color=TICK_COL, fontsize=10)

    for var in available:
        ax.plot(df.index, df[var],
                linewidth=2.2, linestyle='-',
                label=DISPLAY_NAMES.get(var, var),
                color=colors[var])

    # Force ClearanceFrac to 0–1 range
    if 'ClearanceFrac' in available:
        ax.set_ylim(0, 1.05)

    add_healthy_lines(ax, available, colors)
    ax.set_xlim(df.index.min(), df.index.max())

    lines, labs = ax.get_legend_handles_labels()
    dyn = [(l, b) for l, b in zip(lines, labs) if 'healthy' not in b]
    ref = [(l, b) for l, b in zip(lines, labs) if 'healthy' in b]
    all_l, all_b = zip(*dyn + ref)

    leg = ax.legend(
        all_l, all_b,
        fontsize=8, facecolor=BG_INNER,
        edgecolor=SPINE_COL, labelcolor='white',
        loc='upper left',
        bbox_to_anchor=(1.01, 1.0),
        borderaxespad=0,
        framealpha=0.9,
        title='— solid: simulation   ····· dotted: healthy baseline',
        title_fontsize=8,
    )
    leg.get_title().set_color(TICK_COL)
    plt.tight_layout(rect=[0, 0, 0.78, 1])
    return fig

if __name__ == '__main__':
    script_dir = Path(__file__).resolve().parent
    file_path = Path(sys.argv[1]) if len(sys.argv) > 1 else script_dir / 'AstrocyteDysfunction.csv'

    if not file_path.exists():
        raise FileNotFoundError(
            f'Could not find {file_path}\n'
            f'Pass the full path: python script.py C:/full/path/to/logger.csv'
        )

    astro_avg = load_and_prep(file_path)

    fig1 = make_main_plot(astro_avg)
    fig2 = make_cell_volume_plot(astro_avg)
    fig3 = make_injury_plot(astro_avg)

    plt.show()