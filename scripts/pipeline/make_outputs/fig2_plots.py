"""
Figure 2 panels and supplementary figures, from the outputs of fig2_analyses.py and distance_vs_kegg_concordance.py. Sections run
with --sections (default all); sections starting with gi_ use the GI screen only.

screen_closeness_violins (fig2A GI, fig2B DREAM; supplement S_observed_vs_rand_dist): split violins of per-pair distances, tested
    (left half, screen color) vs degree-matched randomizations (right half: all randomizations pooled, light shade); ticks =
    medians; stars = observed median vs the randomization medians (* P < .05, ** P < .01; minimum P = .002 with 1,000
    randomizations). Main: alphaD 0.75 directions + ASP(N); supplement: all 38 metrics, one 2-page PDF (page 1 GI, page 2 DREAM).
kegg_concordance_grids (fig2C GI, fig2D DREAM): Spearman rho of distance vs KEGG pathway overlap, one purple scale shared by both
    screens; dot = diffusion metric tracks pathways more strongly than ASP(N) (paired bootstrap CI of the difference below 0).
pathway_concordance_screens (supplement S_pathway_concordance_screens): the same grids across all four screens, one purple scale
    shared by the six panels: A GI pathway-sharing pairs, B DREAM pathway-sharing combinations, C / D O'Neil targeted x targeted
    all / pathway-sharing, E / F NCI ALMANAC targeted x targeted all / pathway-sharing. The GI and DREAM all-pair grids are
    Figure 2C/D, so only their pathway-sharing grids repeat here.
gi_top_pair_closeness (fig2E): median distance of the top 57 pairs vs the mean (95% range) of the degree-matched randomization and
    structure-matched tested-pair medians; alphaD 0.75 directions + ASP(N).
gi_toxicity_groups (fig2F): rho of each of the 38 metrics per synergy strength x toxicity group (synergistic pairs); gray violins =
    rho of 57-pair draws from the weakly synergistic groups, all metrics pooled.
gi_null_grid (fig2G): z of the top-pair rho vs its degree-matched randomizations, 38 metrics.
gi_null_violins (fig2H): degree-matched randomization rho (violins) vs observed rho (black line), alphaD 0.75 directions + ASP(N).
gi_rank_scatter (supplement S_top57_scatter, file supp_fig2G_gi_rank_scatter_all_metrics): distance rank vs interaction rank of the
    top 57 pairs, all 38 metrics (rank 1 = closest / strongest).

GI colors: burnt orange = GI (top pairs); backgrounds in the sienna-peru range (adjacent groups pass the CVD / normal-vision checks;
identity also carried by position and labels).

Run: python fig2_plots.py
     python fig2_plots.py --sections gi_null_violins

Options:
    --sections name [name ...]  screen_closeness_violins, kegg_concordance_grids, pathway_concordance_screens,
                                gi_top_pair_closeness, gi_toxicity_groups,
                                gi_null_grid, gi_null_violins, gi_rank_scatter (default all)
    --analysis_dir dir          fig2_analyses.py outputs in dir instead of results/figure2/
    --kegg_dir dir              KEGG concordance outputs in dir/<screen>/ instead of results/kegg_concordance/<screen>/
    --out_dir dir               save the figures in dir instead of results/figures/figure2/
"""
import os, sys, argparse
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.ticker import MultipleLocator
from matplotlib.backends.backend_pdf import PdfPages
from scipy.stats import gaussian_kde, rankdata

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
import plot_style as ps

repo = ps.repo
section_names = ['screen_closeness_violins', 'kegg_concordance_grids', 'pathway_concordance_screens', 'gi_top_pair_closeness', 'gi_toxicity_groups',
                 'gi_null_grid', 'gi_null_violins', 'gi_rank_scatter']
gi_main, gi_light = '#cc5500', '#f3c9a0'                               # burnt orange: GI
gi_background_colors = {'tested GI pairs': '#6e3410', 'degree-matched randomizations': '#cd853f'}
dream_main, dream_light = ps.screen_colors['DREAM'], '#bcdcf8'
metric_key = lambda d, a: '%s@%s' % (d, a)
metrics_075 = [metric_key(d, 0.75) for d in ps.diffusion_rows]           # main panels: alphaD 0.75 directions (+ ASP(N))
all_metrics = [metric_key(d, a) for d in ps.diffusion_rows for a in ps.diffusion_alphas] + ['ASP_targs', 'ASP_nbhd']
stars = lambda p: '**' if p < 0.01 else '*' if p < 0.05 else ''         # minimum two-sided P = .002 -> no ***
fmt1 = lambda v: ('%.1f' % v).replace('-', '−')
fmt2 = lambda v: ('%.2f' % v).replace('0.', '.').replace('-', '−')
fmt_p = lambda p: ('$\\it{P}$ ≤ %.3f' % p) if p <= 2.5 / 1001 else ('$\\it{P}$ = %.3f' % p)
row_h, vio_w, grid_w = 55.0, 98.0, 90.0          # left-column panels 98 x 55 mm, right-column grids 90 x 55 mm; plot area y 10-49 mm


#----- split violins (tested vs randomized) -----
def half_violin(ax, x, dists, metric, side, face_color, edge_color, half_width=0.38, rng=None):
    """left half = real distances (KDE), right half = all random distances (KDE of the saved 400-bin histogram); tick = median"""
    if side == 'left':
        values = dists['real|' + metric]
        values = values if len(values) <= 50000 else rng.choice(values, 50000, replace=False)
        lo, hi = np.percentile(values, [0.5, 99.5]); ys = np.linspace(lo, hi, 200); density = gaussian_kde(values)(ys); median = np.median(values)
    else:
        edges, counts = dists['edges|' + metric], dists['null|' + metric].astype(float)
        centers = 0.5 * (edges[1:] + edges[:-1]); nonzero = counts > 0; cdf = np.cumsum(counts) / counts.sum()
        lo, hi = centers[np.searchsorted(cdf, 0.005)], centers[min(np.searchsorted(cdf, 0.995), len(centers) - 1)]
        ys = np.linspace(lo, hi, 200); density = gaussian_kde(centers[nonzero], weights=counts[nonzero])(ys); median = float(dists['nullmed|' + metric])
    density = density / density.max() * half_width
    xs = x - density if side == 'left' else x + density
    ax.fill_betweenx(ys, x, xs, color=face_color, lw=0, alpha=0.9); ax.plot(xs, ys, color=edge_color, lw=0.4)
    ax.plot([x, x - half_width * 0.6 if side == 'left' else x + half_width * 0.6], [median, median], color='white' if side == 'left' else edge_color, lw=0.9)


def split_violin_axis(ax, dists, metrics_shown, p_of_metric, real_color, null_color, labels=None, rng=None):
    for k, metric in enumerate(metrics_shown):
        half_violin(ax, k, dists, metric, 'left', real_color, real_color, rng=rng)
        half_violin(ax, k, dists, metric, 'right', null_color, real_color, rng=rng)
    lo, hi = ax.get_ylim(); ax.set_ylim(lo, hi + 0.14 * (hi - lo))
    for k, metric in enumerate(metrics_shown):
        if stars(p_of_metric[metric]):
            ax.text(k, hi + 0.02 * (hi - lo), stars(p_of_metric[metric]), ha='center', va='bottom', fontsize=ps.fs_annot + 1)
    ax.set_xlim(-0.6, len(metrics_shown) - 0.4); ax.set_xticks(range(len(metrics_shown))); ax.set_xticklabels(labels if labels else [])
    ps.separators(ax, len(metrics_shown))


def screen_closeness_violins(analysis_dir, out_dir):
    closeness_df = pd.read_csv(os.path.join(analysis_dir, 'tested_vs_randomized.csv'))
    rng = np.random.default_rng(0)                                      # subsample of > 50,000 real distances for the KDE
    screens = [('gi', 'GI screen', 'GI', gi_main, gi_light, 'Tested pairs', 'pair', 'fig2A_gi_screen_closeness'),
               ('dream', 'DREAM', 'DREAM', dream_main, dream_light, 'Tested combinations', 'combination', 'fig2B_dream_screen_closeness')]
    supp_pdf = PdfPages(os.path.join(out_dir, 'S_observed_vs_rand_dist.pdf'))   # supplement: one page per screen
    for tag, title, screen, real_color, null_color, real_label, unit, file_name in screens:
        dists = np.load(os.path.join(analysis_dir, 'distance_distributions_%s.npz' % tag))
        p_of_metric = closeness_df[closeness_df.screen == screen].set_index('metric').p
        #main: alphaD 0.75 directions + ASP(N)
        fig, box = ps.new_figure(vio_w, row_h)
        ax, ax_asp = box(13, 10, 63, 39), box(86.5, 10, 9.5, 39)
        split_violin_axis(ax, dists, metrics_075, p_of_metric, real_color, null_color, [ps.row_label[d] for d in ps.diffusion_rows], rng)
        split_violin_axis(ax_asp, dists, ['ASP_nbhd'], p_of_metric, real_color, null_color, rng=rng); ax_asp.tick_params(axis='x', length=0)
        ax.set_xlabel('Diffusion distance (αD = 0.75)', labelpad=1.5); ax.set_ylabel('Diffusion distance'); ax_asp.set_ylabel('ASP(N)', labelpad=1.5)
        ax.text(0.0, 1.03, title, transform=ax.transAxes, fontsize=ps.fs_header, fontweight='bold', ha='left', va='bottom')
        handles = [plt.Rectangle((0, 0), 1, 1, fc=real_color, label=real_label),
                   plt.Rectangle((0, 0), 1, 1, fc=null_color, ec=real_color, lw=0.4, label='Degree-matched randomizations')]
        ax.legend(handles=handles, loc='lower right', bbox_to_anchor=(1.0, 0.995), ncol=2, fontsize=ps.fs_annot, frameon=False,
                  handletextpad=0.3, columnspacing=0.8, handlelength=1.2, borderaxespad=0)
        ps.save(fig, os.path.join(out_dir, file_name), trim=False); plt.close(fig)
        #supplement: all 38 metrics (rows = directions, x = alphaD; ASP targets / neighborhood at right); panel letter drawn here
        width, height, axis_h, gap = 183.0, 150.0, 19.0, 3.0
        fig, box = ps.new_figure(width, height)
        for i, d in enumerate(ps.diffusion_rows):
            ax = box(16, height - 12 - (i + 1) * axis_h - i * gap, 128, axis_h)
            last_row = i == len(ps.diffusion_rows) - 1
            split_violin_axis(ax, dists, [metric_key(d, a) for a in ps.diffusion_alphas], p_of_metric, real_color, null_color,
                              [('%g' % a) for a in ps.diffusion_alphas] if last_row else None, rng)
            ax.set_ylabel(ps.row_label[d], fontsize=ps.fs_axis)
            if last_row:
                ax.set_xlabel('Diffusion depth (αD)', labelpad=1.5)
        for j, (metric, label) in enumerate((('ASP_targs', 'ASP(T)'), ('ASP_nbhd', 'ASP(N)'))):
            ax = box(160, height - 12 - 3 * axis_h - 2 * gap - j * (2 * axis_h + 2 * gap), 18, 2 * axis_h)
            split_violin_axis(ax, dists, [metric], p_of_metric, real_color, null_color, rng=rng); ax.tick_params(axis='x', length=0)
            ax.set_ylabel(label, fontsize=ps.fs_axis)
        fig.text(16 / width, (height - 8) / height, title, fontsize=ps.fs_header, fontweight='bold', ha='left')
        handles = [plt.Rectangle((0, 0), 1, 1, fc=real_color, label=real_label),
                   plt.Rectangle((0, 0), 1, 1, fc=null_color, ec=real_color, lw=0.4, label='Degree-matched randomizations (1,000 per %s)' % unit)]
        fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(40 / width, 1 - 4 / height), ncol=2, fontsize=ps.fs_annot, frameon=False)
        fig.text(2 / width, (height - 8) / height, {'gi': 'A', 'dream': 'B'}[tag], fontsize=8, fontweight='bold', ha='left')
        supp_pdf.savefig(fig, bbox_inches='tight', pad_inches=0.5 / 25.4); plt.close(fig)   # same trim as ps.save
    supp_pdf.close(); print('saved', os.path.join(out_dir, 'S_observed_vs_rand_dist.pdf'))


#----- 38-metric grids (KEGG concordance and GI null z); the grid itself is drawn by ps.metric_grid -----
def grid_figure(file_path, ticks, ticklabels, colorbar_label, **kwargs):
    """one grid per figure, the grid and its color bar at the same place in every panel"""
    fig, box = ps.new_figure(grid_w, row_h)
    ps.metric_grid(fig, box, **kwargs)
    cell = 39.0 / 6
    ps.grid_colorbar(fig, box, 16.0 + 6 * cell + 0.6 + cell + 14.0, 12.0, 6 * cell - 4, kwargs['cmap'], kwargs['norm'],
                     ticks, ticklabels, colorbar_label, label_x=4.4)
    ps.save(fig, file_path, trim=False); plt.close(fig)


def kegg_concordance_grids(kegg_dir, out_dir):
    conc = {screen: pd.read_csv(os.path.join(kegg_dir, screen, 'kegg_concordance.csv')).set_index('metric') for screen in ('GI', 'DREAM')}
    both = pd.concat([conc['GI'].rho, conc['DREAM'].rho])
    lo, hi = np.floor((both.min() - 0.02) * 20) / 20, np.ceil((both.max() + 0.02) * 20) / 20   # one scale for both screens
    cmap = LinearSegmentedColormap.from_list('conc_purple', ['#3b1f5e', '#7a4fa8', '#cdb9e3', '#ffffff'])
    ticks = np.round(np.arange(lo, hi + 1e-9, 0.1), 2)
    for screen, file_name in (('GI', 'fig2C_gi_pathway_concordance'), ('DREAM', 'fig2D_dream_pathway_concordance')):
        rho_df = conc[screen]
        grid_figure(os.path.join(out_dir, file_name), value_of_metric=rho_df.rho.to_dict(), cmap=cmap, norm=Normalize(vmin=lo, vmax=hi, clip=True),
                    fmt=fmt2, ticks=ticks, ticklabels=[('%.1f' % t).replace('-', '−') for t in ticks],
                    colorbar_label='Spearman ρ, distance vs\nKEGG pathway overlap', dots={m for m in rho_df.index if rho_df.loc[m, 'd_vs_aspn_hi'] < 0})
    print('concordance shared scale %.2f to %.2f' % (lo, hi))


def pathway_concordance_screens(kegg_dir, out_dir):
    """supplement S_pathway_concordance_screens: the same grids across all four screens, all pairs and pathway-sharing pairs
    (the GI and DREAM all-pair grids are Figure 2C/D, so only their pathway-sharing grids repeat here)"""
    read = lambda screen, variant: pd.read_csv(os.path.join(kegg_dir, screen, 'kegg_concordance%s.csv' % variant)).set_index('metric')
    panels = [('A', 'GI screen, pathway-sharing pairs', read('GI', '_sharing')),
              ('B', 'DREAM, pathway-sharing combinations', read('DREAM', '_sharing')),
              ('C', "O'Neil, all combinations", read('ONeil', '')),
              ('D', "O'Neil, pathway-sharing combinations", read('ONeil', '_sharing')),
              ('E', 'NCI ALMANAC, all combinations', read('NCI_ALMANAC', '')),
              ('F', 'NCI ALMANAC, pathway-sharing combinations', read('NCI_ALMANAC', '_sharing'))]
    every_rho = pd.concat([table.rho for _, _, table in panels])
    lo = np.floor((every_rho.min() - 0.02) * 20) / 20
    hi = np.ceil((every_rho.max() + 0.02) * 20) / 20                      #one scale shared by the six panels
    cmap = LinearSegmentedColormap.from_list('conc_purple', ['#3b1f5e', '#7a4fa8', '#cdb9e3', '#ffffff'])
    norm = Normalize(vmin=lo, vmax=hi, clip=True)
    ticks = np.round(np.arange(np.ceil(lo * 10) / 10, hi + 1e-9, 0.1), 2)
    cell = 39.0 / 6
    width, panel_h = 180.0, 58.0
    fig, box = ps.new_figure(width, 3 * panel_h)
    print('concordance across screens: rho %.2f to %.2f | scale %.2f to %.2f' % (every_rho.min(), every_rho.max(), lo, hi))
    for i, (letter, title, table) in enumerate(panels):
        x0, y0 = 90.0 * (i % 2), 3 * panel_h - panel_h * (i // 2 + 1)
        dots = {m for m in table.index if not m.startswith('ASP') and table.loc[m, 'd_vs_aspn_hi'] < 0}
        ps.metric_grid(fig, box, value_of_metric=table.rho.to_dict(), cmap=cmap, norm=norm, fmt=fmt2,
                       x0=x0 + 16.0, y0=y0 + 10.0, cell=cell, dots=dots)
        ps.grid_colorbar(fig, box, x0 + 16.0 + 6 * cell + 0.6 + cell + 14.0, y0 + 12.0, 6 * cell - 4, cmap, norm, ticks,
                         [('%.1f' % t).replace('-', '\u2212') for t in ticks], 'Spearman \u03c1, distance vs\nKEGG pathway overlap', label_x=4.4)
        fig.text((x0 + 2) / width, (y0 + panel_h - 3) / (3 * panel_h), letter, fontsize=8, fontweight='bold', ha='left', va='top')
        fig.text((x0 + 16.0 + 19.5) / width, (y0 + panel_h - 3) / (3 * panel_h), title, fontsize=ps.fs_axis, ha='center', va='top')
        print('%s %-42s n %d units %d | reference %.2f [%.2f, %.2f] | dots %d'
              % (letter, title, table.n_pairs.iloc[0], table.n_units.iloc[0], *table.loc['T2_to_N1@0.75', ['rho', 'lo', 'hi']], len(dots)))
    ps.save(fig, os.path.join(out_dir, 'S_pathway_concordance_screens'), trim=False); plt.close(fig)


def gi_null_grid(analysis_dir, out_dir):
    corr_df = pd.read_csv(os.path.join(analysis_dir, 'gi_top_pair_correlations.csv')).set_index('metric')
    z_floor = float(np.floor(corr_df.z.min())); z_ticks = list(range(int(z_floor), 1))
    cmap = LinearSegmentedColormap.from_list('gi_seq_r', ['#7a2e00', gi_main, gi_light, '#ffffff'])
    grid_figure(os.path.join(out_dir, 'fig2G_gi_null_grid'), value_of_metric=corr_df.z.to_dict(), cmap=cmap,
                norm=Normalize(vmin=z_floor, vmax=0, clip=True), fmt=fmt1, ticks=z_ticks,
                ticklabels=[('%g' % t).replace('-', '−') for t in z_ticks], colorbar_label='z-score\n(observed − null mean) / null SD')


#----- GI top pairs -----
def gi_top_pair_closeness(analysis_dir, out_dir):
    closeness_df = pd.read_csv(os.path.join(analysis_dir, 'gi_top_pair_closeness.csv'))
    groups = ['top', 'tested GI pairs', 'degree-matched randomizations']
    offset = dict(zip(groups, [-0.2, 0.0, 0.2])); color = {'top': gi_main, **gi_background_colors}
    label = {'top': 'Top 57 pairs', 'tested GI pairs': 'Tested pairs', 'degree-matched randomizations': 'Degree-matched'}

    def draw(ax, metrics_shown):
        for k, metric in enumerate(metrics_shown):
            rows = closeness_df[closeness_df.metric == metric].set_index('background')
            ax.plot(k + offset['top'], rows.median_obs.iloc[0], marker='o', ms=3.6, color=color['top'], lw=0, zorder=4)
            for background in groups[1:]:
                row = rows.loc[background]; x = k + offset[background]
                ax.errorbar(x, row.median_bg, yerr=[[row.median_bg - row.median_bg_lo], [row.median_bg_hi - row.median_bg]], fmt='o', ms=3.0,
                            color=color[background], ecolor=color[background], elinewidth=0.8, capsize=1.2, capthick=0.6, zorder=3)
                if stars(row.p):
                    ax.text(x, row.median_bg_hi, stars(row.p), ha='center', va='bottom', fontsize=ps.fs_annot + 1, color='black')
        lo, hi = ax.get_ylim(); ax.set_ylim(lo, hi + 0.08 * (hi - lo))
        ax.set_xlim(-0.6, len(metrics_shown) - 0.4); ax.set_xticks(range(len(metrics_shown)))
        ps.separators(ax, len(metrics_shown))

    fig, box = ps.new_figure(vio_w, row_h)
    ax = box(13, 10, 63, 39); draw(ax, metrics_075)
    ax.set_xticklabels([ps.row_label[d] for d in ps.diffusion_rows]); ax.set_xlabel('Diffusion distance (αD = 0.75)', labelpad=1.5)
    ax.set_ylabel('Diffusion distance'); ax.yaxis.set_major_locator(MultipleLocator(1))
    ax_asp = box(86.5, 10, 9.5, 39); draw(ax_asp, ['ASP_nbhd'])
    ax_asp.set_xticklabels([]); ax_asp.tick_params(axis='x', length=0); ax_asp.set_ylabel('ASP(N)', labelpad=1.5)
    ax_asp.yaxis.set_major_locator(MultipleLocator(0.1))
    handles = [plt.Line2D([], [], marker='o', lw=0, ms=3.4, color=color[g], label=label[g]) for g in groups]
    ax.legend(handles=handles, loc='lower left', bbox_to_anchor=(0.0, 0.995), ncol=3, fontsize=ps.fs_annot, handletextpad=0.2,
              columnspacing=1.0, frameon=False, borderaxespad=0)
    ps.save(fig, os.path.join(out_dir, 'fig2E_gi_closeness'), trim=False); plt.close(fig)


def gi_toxicity_groups(analysis_dir, out_dir):
    group_df = pd.read_csv(os.path.join(analysis_dir, 'gi_toxicity_groups.csv'))
    draws = np.load(os.path.join(analysis_dir, 'gi_weak_synergy_draws.npz'))
    groups = ['top 57', 'strong synergy, not toxic', 'weak synergy, toxic', 'weak synergy, not toxic']   # synergistic pairs only
    group_label = {'top 57': 'Strong synergy, toxic\n(top 57)', 'strong synergy, not toxic': 'Strong synergy, not toxic',
                   'weak synergy, toxic': 'Weak synergy, toxic', 'weak synergy, not toxic': 'Weak synergy, not toxic'}
    draw_key = {'weak synergy, toxic': 'weak_synergy_toxic', 'weak synergy, not toxic': 'weak_synergy_not_toxic'}
    fig, box = ps.new_figure(grid_w, row_h); ax = box(31, 10, 43, 39)
    jitter = np.random.default_rng(1)
    for i, group in enumerate(groups):
        rho_df = group_df[group_df.group == group].set_index('metric'); y = len(groups) - 1 - i
        if group in draw_key:
            violin = ax.violinplot(draws[draw_key[group]].ravel(), positions=[y], vert=False, widths=0.75, showextrema=False)
            for body in violin['bodies']:
                body.set_facecolor('#d9d9d9'); body.set_edgecolor('#9a9a9a'); body.set_linewidth(0.4); body.set_alpha(1)
        ax.scatter(rho_df.rho, y + jitter.uniform(-0.12, 0.12, len(rho_df)), s=5, color=gi_main, alpha=0.75, lw=0, zorder=3)
        ax.text(1.03, y, '$\\it{n}$ = %s' % format(int(rho_df.n.max()), ','), transform=ax.get_yaxis_transform(), ha='left', va='center', fontsize=ps.fs_annot)
    ax.axvline(0, color='#999999', lw=0.5, zorder=1)
    ax.set_yticks(range(len(groups))); ax.set_yticklabels([group_label[g] for g in groups[::-1]]); ax.tick_params(axis='y', length=0)
    ax.set_ylim(-0.6, len(groups) - 0.4); ax.set_xlim(-0.6, 0.6); x_ticks = np.arange(-0.6, 0.61, 0.2); ax.set_xticks(x_ticks)
    ax.set_xticklabels([('%.1f' % t).replace('-', '−') if abs(t) > 1e-9 else '0' for t in x_ticks])
    ax.set_xlabel('Spearman ρ, distance vs synergy', labelpad=1.5)
    for spine in ('top', 'right', 'left'):
        ax.spines[spine].set_visible(False)
    handles = [plt.Line2D([], [], ls='', marker='o', ms=2.2, mfc=gi_main, mec='none', alpha=0.75, label='38 metrics'),
               plt.Rectangle((0, 0), 1, 1, fc='#d9d9d9', ec='#9a9a9a', lw=0.4, label='Random 57-pair subsamples (1,000 draws)')]
    ax.legend(handles=handles, loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=ps.fs_annot, frameon=False, handletextpad=0.4,
              columnspacing=1.0, borderaxespad=0.3)
    ps.save(fig, os.path.join(out_dir, 'fig2F_gi_toxicity_groups'), trim=False); plt.close(fig)


def gi_null_violins(analysis_dir, out_dir):
    corr_df = pd.read_csv(os.path.join(analysis_dir, 'gi_top_pair_correlations.csv')).set_index('metric')
    rand_rho = pd.read_csv(os.path.join(analysis_dir, 'gi_top_pair_randomized_rho.csv'))

    #main: vertical violins (randomization rho), black bar = observed rho, P above
    def null_violin_axis(ax, metrics_shown, y_lo, y_hi):
        for k, metric in enumerate(metrics_shown):
            null = rand_rho[metric].dropna().values; ys = np.linspace(null.min(), null.max(), 300)
            density = gaussian_kde(null)(ys); density = density / density.max() * 0.36
            ax.fill_betweenx(ys, k - density, k + density, color=gi_light, lw=0, alpha=0.9)
            ax.plot(k - density, ys, color=gi_main, lw=0.4); ax.plot(k + density, ys, color=gi_main, lw=0.4)
            ax.plot([k - 0.3, k + 0.3], [corr_df.loc[metric, 'rho']] * 2, color='black', lw=1.2, zorder=4)
            ax.text(k, y_hi - 0.01, fmt_p(corr_df.loc[metric, 'p_null']), ha='center', va='top', fontsize=ps.fs_annot)
        ax.axhline(0, color='#999999', lw=0.4, ls=(0, (2, 2)), zorder=0)
        ax.set_ylim(y_lo, y_hi); ax.set_xlim(-0.6, len(metrics_shown) - 0.4); ax.set_xticks(range(len(metrics_shown)))
        ps.separators(ax, len(metrics_shown))

    fig, box = ps.new_figure(vio_w, row_h)
    ax, ax_asp = box(13, 10, 63, 39), box(86.5, 10, 9.5, 39); y_lo, y_hi = -0.45, 0.48
    null_violin_axis(ax, metrics_075, y_lo, y_hi); null_violin_axis(ax_asp, ['ASP_nbhd'], y_lo, y_hi)
    ax.set_xticklabels([ps.row_label[d] for d in ps.diffusion_rows]); ax.set_xlabel('Diffusion distance (αD = 0.75)', labelpad=1.5)
    ax_asp.set_xticklabels([]); ax_asp.tick_params(axis='x', length=0); ax_asp.set_ylabel('ASP(N)', labelpad=1.5)
    for a in (ax, ax_asp):
        a.yaxis.set_major_locator(MultipleLocator(0.2))
        a.set_yticklabels([('%.1f' % t).replace('-', '−') if abs(t) > 1e-9 else '0' for t in a.get_yticks()])
    ax.set_ylabel('Spearman ρ (top 57 pairs)')
    ax.legend(handles=[plt.Line2D([], [], color='black', lw=1.2, label='Observed'),
                       plt.Rectangle((0, 0), 1, 1, fc=gi_light, ec=gi_main, lw=0.4, label='Degree-matched null (1,000 randomizations)')],
              loc='lower left', bbox_to_anchor=(0.0, 0.995), ncol=2, fontsize=ps.fs_annot, handlelength=1.4, columnspacing=1.2, frameon=False, borderaxespad=0)
    ps.save(fig, os.path.join(out_dir, 'fig2H_gi_null_violins'), trim=False); plt.close(fig)


def gi_rank_scatter(analysis_dir, out_dir):
    gi_df = pd.read_csv(os.path.join(analysis_dir, 'gi_pairs.csv')); top_df = gi_df[gi_df.top]
    corr_df = pd.read_csv(os.path.join(analysis_dir, 'gi_top_pair_correlations.csv')).set_index('metric')
    interaction_rank = rankdata(-top_df.s.values)                       # 1 = strongest interaction
    cell, gap = 21.0, 2.2
    width, height = 7 * cell + 6 * gap + 26.0, 6 * cell + 5 * gap + 22.0
    fig, box = ps.new_figure(width, height)

    def rank_panel(ax, metric, x_labels, y_labels):
        dist = top_df[metric].values; finite = np.isfinite(dist)
        x_rank, y_rank = rankdata(dist[finite]), rankdata(interaction_rank[finite]); n = finite.sum()
        ax.scatter(x_rank, y_rank, s=2.2, color=gi_main, alpha=0.75, lw=0)
        slope, intercept = np.polyfit(x_rank, y_rank, 1); ax.plot([1, n], [intercept + slope, intercept + slope * n], color='black', lw=0.5)
        ax.set_xlim(0, n + 2); ax.set_ylim(n + 2, 0); ax.set_xticks([1, n]); ax.set_yticks([1, n])
        ax.tick_params(labelsize=ps.fs_annot, length=1.5, pad=1)
        if not x_labels:
            ax.set_xticklabels([])
        if not y_labels:
            ax.set_yticklabels([])
        ax.text(0.97, 0.04, 'ρ = %s' % fmt2(corr_df.loc[metric, 'rho']), transform=ax.transAxes, ha='right', va='bottom', fontsize=ps.fs_annot,
                bbox=dict(fc='white', ec='none', alpha=0.85, pad=0.6), zorder=5)

    x0, y_top = 14.0, height - 10.0
    for i, d in enumerate(ps.diffusion_rows):
        for j, a in enumerate(ps.diffusion_alphas):
            ax = box(x0 + j * (cell + gap), y_top - (i + 1) * cell - i * gap, cell, cell)
            rank_panel(ax, metric_key(d, a), i == 5, j == 0)
            if i == 0:
                ax.set_title('αD = %g' % a, fontsize=ps.fs_tick, pad=2)
            if j == 0:
                ax.set_ylabel(ps.row_label[d], fontsize=ps.fs_axis, labelpad=1)
    for k, (metric, label) in enumerate((('ASP_targs', 'ASP(T)'), ('ASP_nbhd', 'ASP(N)'))):
        ax = box(x0 + 6 * (cell + gap) + 4, y_top - (k + 2) * cell - (k + 1) * gap - 6 - k * 7, cell, cell)
        rank_panel(ax, metric, True, True); ax.set_title(label, fontsize=ps.fs_tick, pad=2)
    fig.text((x0 + 3 * (cell + gap)) / width, 2.0 / height, 'Distance rank (1 = closest pair)', ha='center', fontsize=ps.fs_axis)
    fig.text(2.0 / width, (y_top - 3 * (cell + gap)) / height, 'Interaction rank (1 = strongest)', rotation=90, va='center', fontsize=ps.fs_axis)
    ps.save(fig, os.path.join(out_dir, 'supp_fig2G_gi_rank_scatter_all_metrics')); plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--analysis_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure2'))
    parser.add_argument('--kegg_dir', metavar='dir', default=os.path.join(repo, 'results', 'kegg_concordance'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(ps.fig_root, 'figure2'))
    args = parser.parse_args()
    ps.apply()
    os.makedirs(args.out_dir, exist_ok=True)
    for section in args.sections:
        if section == 'kegg_concordance_grids':
            kegg_concordance_grids(args.kegg_dir, args.out_dir)
        elif section == 'pathway_concordance_screens':
            pathway_concordance_screens(args.kegg_dir, args.out_dir)
        else:
            globals()[section](args.analysis_dir, args.out_dir)


if __name__ == '__main__':
    main()
