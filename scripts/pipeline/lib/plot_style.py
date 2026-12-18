"""
Shared figure style for the manuscript figures.

Every panel is drawn at its final printed size (mm) and never rescaled: text 5-6 pt Arial, lines 0.4-1 pt, vector PDF with editable
TrueType fonts (pdf.fonttype 42). Panel letters are added in Illustrator, not in the exported panels.

Use:
    import plot_style as ps
    ps.apply()
    fig, box = ps.new_figure(183, 60)                             # box(x, y, w, h) places axes in mm
    ...
    ps.save(fig, os.path.join(out_dir, 'fig2E_gi_closeness'))     # .pdf (vector) + .png (600 dpi preview)

metric_grid draws the 38-metric grid used by several figures (Figure 2 pathway concordance and GI null, Figure 3 null, the
replication and synergy-subset supplements), so a figure script only supplies the values, the color scale and the layout.
"""
import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
fig_root = os.path.join(repo, 'results', 'figures')     # default figure folder (figure<N>/ inside)
arial_ttf = '/u/local/apps/ansys/2019R3/AnsysEM/AnsysEM19.5/Linux64/mainwin540/Linux64/mw/fonts/arial.ttf'   # Hoffman copy; else system Arial

#distance-vs-synergy heatmaps: diverging, centered at 0, blue = negative (closer targets -> more synergy), one shared limit
corr_cmap = 'RdBu_r'
corr_lim = 0.25                  # larger values saturate (color bars drawn with extend arrows)
corr_ticks = [-0.2, -0.1, 0, 0.1, 0.2]

#one color per screen; light shades for null densities and violins
screen_colors = {'DREAM': 'dodgerblue', "O'Neil": '#556B2F', 'ALMANAC': '#7a1f2b'}
screen_light = {'DREAM': '#a9d3fb', "O'Neil": '#b3c19a', 'ALMANAC': '#d9aab1'}

#DREAM cell lines (only where lines must be told apart); pooled data = navy; other per-line elements = one slate blue
dream_line_colors = {'BT-20': '#17becf', 'BT-474': '#56b4e9', 'CAMA-1': '#3a6fd8', 'MCF7': '#9b7fd1', 'MDA-MB-157': '#8a9bb0'}
pooled_color = '#0b3a73'
line_neutral = '#6f8fb0'

#font sizes (pt), the same in every panel
min_font = 5
fs_axis = 6                      # axis titles, color-bar labels
fs_tick = 5.5                    # tick labels, numeric and categorical
fs_header = 5.5                  # bold headers: screen names, panel / group titles
fs_annot = 5                     # annotations: P, n, legends, heatmap cell values

#synergy subsets
subset_colors = {'pos': '#2a78d6', 'neg': '#eb6834', 'all': '#6b6b6b'}

diffusion_rows = ['T1_to_T2', 'T2_to_T1', 'T1_to_N2', 'T2_to_N1', 'N1_to_N2', 'N2_to_N1']
diffusion_alphas = [0.06, 0.15, 0.3, 0.45, 0.6, 0.75]
row_label = {r: r.replace('_to_', '→') for r in diffusion_rows}          # T1_to_T2 -> T1→T2
grid_line = dict(color='black', lw=0.4)                                   # cell borders in heatmaps
ref_label = r'T2$\rightarrow$N1$_{\mathrm{\alpha D = 0.75}}$'            # reference metric; alpha upright, 'alphaD = 0.75' as one subscript


def mm(w, h):
    """figure size in inches from millimeters"""
    return (w / 25.4, h / 25.4)


def apply(base_size=6):
    """matplotlib settings: Arial (regular, bold, italic), font sizes, thin lines, editable PDF text"""
    if os.path.exists(arial_ttf):
        for f in ('arial.ttf', 'arialbd.ttf', 'ariali.ttf', 'arialbi.ttf'):
            fp = os.path.join(os.path.dirname(arial_ttf), f)
            if os.path.exists(fp):
                fm.fontManager.addfont(fp)
        family = fm.FontProperties(fname=arial_ttf).get_name()
    else:
        family = 'Arial'
    mpl.rcParams.update({
        'font.family': family, 'font.size': base_size,
        'axes.titlesize': fs_header, 'axes.titleweight': 'bold', 'axes.labelsize': fs_axis, 'xtick.labelsize': fs_tick,
        'ytick.labelsize': fs_tick, 'legend.fontsize': fs_annot, 'legend.title_fontsize': fs_annot,
        'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'xtick.direction': 'out', 'ytick.direction': 'out',
        'lines.linewidth': 1.0, 'lines.markersize': 3, 'patch.linewidth': 0.5,
        'axes.spines.top': False, 'axes.spines.right': False,
        'legend.frameon': False, 'savefig.transparent': False,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'figure.dpi': 150, 'savefig.dpi': 600,
        #math text (subscripts, italic n / P) in the same Arial; Greek letters that stay upright are wrapped in \mathrm{}
        'mathtext.fontset': 'custom', 'mathtext.rm': family, 'mathtext.it': family + ':italic', 'mathtext.bf': family + ':bold',
    })


def panel_label(ax, letter, x=-0.12, y=1.08):
    """panel letter for quick drafts only (final letters are added in Illustrator)"""
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=8, fontweight='bold', va='bottom', ha='left')


def save(fig, stem, trim=True):
    """.pdf + .png; trim=True crops empty margins (0.5 mm pad) without rescaling the content"""
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    kw = dict(bbox_inches='tight', pad_inches=0.5 / 25.4) if trim else {}
    fig.savefig(stem + '.pdf', **kw)
    fig.savefig(stem + '.png', dpi=600, **kw)
    print('saved', stem + '.{pdf,png}')


def new_figure(width, height):
    """figure of width x height mm and a function placing axes in mm (x, y from the bottom left)"""
    fig = plt.figure(figsize=mm(width, height))
    return fig, lambda x, y, w, h: fig.add_axes([x / width, y / height, w / width, h / height])


def separators(ax, n):
    """light vertical lines between categories"""
    for k in range(1, n):
        ax.axvline(k - 0.5, color='#dddddd', lw=0.4, zorder=0)


def metric_grid(fig, box, value_of_metric, cmap, norm, fmt, x0=16.0, y0=10.0, cell=39.0 / 6, dots=(), marker='•',
                white_below=0.45, ylabels=True, asp_labels=True, xlabel=True, title=None, title_size=fs_header,
                title_weight='bold', outline=None):
    """the 38 metrics as a 6 x 6 diffusion grid (rows = direction, columns = alphaD) plus the two ASP squares at its right,
    the lower left corner of the grid at (x0, y0) mm. fmt formats a cell's value, metrics in dots get marker after it, and a
    cell's text is white where norm(value) < white_below. outline = the metric whose cell is framed (the reference metric).
    Returns the grid and ASP axes; the color bar is drawn separately (grid_colorbar)."""
    text_color = lambda v: 'white' if norm(v) < white_below else 'black'
    metric_key = lambda d, a: '%s@%s' % (d, a)
    grid = 6 * cell
    ax = box(x0, y0, grid, grid)
    ax.imshow(np.array([[value_of_metric[metric_key(d, a)] for a in diffusion_alphas] for d in diffusion_rows]),
              cmap=cmap, norm=norm, aspect='equal')
    for i, direction in enumerate(diffusion_rows):
        for j, alpha in enumerate(diffusion_alphas):
            metric = metric_key(direction, alpha); value = value_of_metric[metric]
            ax.text(j, i, fmt(value) + (marker if metric in dots else ''), ha='center', va='center', fontsize=fs_annot,
                    color=text_color(value))
            if metric == outline:
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, lw=1.4, ec='black', zorder=5))
    ax.set_xticks(range(6)); ax.set_xticklabels([('%g' % a) for a in diffusion_alphas] if xlabel else [])
    ax.set_yticks(range(6)); ax.set_yticklabels([row_label[d] for d in diffusion_rows] if ylabels else [])
    ax.tick_params(length=0, pad=1.5)
    for spine in ax.spines.values():
        spine.set_visible(True); spine.set_linewidth(0.6); spine.set_color('black')
    ax.set_xticks(np.arange(-.5, 6), minor=True); ax.set_yticks(np.arange(-.5, 6), minor=True)
    ax.grid(which='minor', **grid_line); ax.tick_params(which='minor', length=0)
    if xlabel:
        ax.set_xlabel('Diffusion depth (αD)', labelpad=1.5)
    if title:
        ax.set_title(title, fontsize=title_size, pad=3, fontweight=title_weight)
    #the two shortest-path metrics as a separate column, targets above neighborhood
    asp_metrics = ['ASP_targs', 'ASP_nbhd']
    ax_asp = box(x0 + grid + 0.6, y0 + grid / 2 - cell, cell, 2 * cell)
    ax_asp.imshow(np.array([[value_of_metric[m]] for m in asp_metrics]), cmap=cmap, norm=norm, aspect='equal')
    for i, metric in enumerate(asp_metrics):
        value = value_of_metric[metric]
        ax_asp.text(0, i, fmt(value), ha='center', va='center', fontsize=fs_annot, color=text_color(value))
    ax_asp.set_yticks([0, 1]); ax_asp.set_yticklabels(['targets', 'neighborhood'] if asp_labels else [], fontsize=fs_tick)
    ax_asp.yaxis.tick_right(); ax_asp.set_xticks([])
    ax_asp.set_title('ASP', fontsize=fs_tick, pad=1.5); ax_asp.tick_params(length=0, pad=1.5)
    ax_asp.set_yticks([0.5], minor=True); ax_asp.grid(which='minor', axis='y', **grid_line)
    ax_asp.tick_params(which='minor', length=0)
    for spine in ax_asp.spines.values():
        spine.set_visible(True); spine.set_linewidth(0.6); spine.set_color('black')
    return ax, ax_asp


def grid_colorbar(fig, box, x, y, h, cmap, norm, ticks, ticklabels, label, label_x=None, label_size=fs_axis, w=1.6):
    """vertical color bar for metric_grid, its lower left corner at (x, y) mm. label_x places the label at a fixed x in axes
    fractions (independent of the tick text); without it the label sits beside the ticks."""
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=box(x, y, w, h))
    bar.set_ticks(ticks); bar.set_ticklabels(ticklabels)
    bar.outline.set_linewidth(0.4); bar.ax.tick_params(width=0.4, length=1.5, pad=1)
    bar.set_label(label, fontsize=label_size, labelpad=2)
    if label_x is not None:
        bar.ax.yaxis.set_label_coords(label_x, 0.5)
    return bar
