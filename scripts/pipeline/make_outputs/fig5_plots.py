"""
Figure 5 panels and its supplementary figures: how a network distance should be configured, DREAM and O'Neil, synergistic
targeted x targeted combinations. Reads fig5_analyses.py and fig5_dti_analyses.py outputs from analysis_dir. Sections run
with --sections (default all). File names keep the current panel letters.

partials (fig5D_partials): the reference diffusion metric and the two shortest-path metrics, each unadjusted (open marker)
    and adjusted for the other method (filled), as partial Spearman rho with paired drug-level bootstrap CIs.
ranks (fig5E_ranks): median rank of each of the 36 diffusion metrics over the drug resamples (rank 1 = strongest), one
    6 x 6 grid per screen; darker = consistently higher ranked.
feature_effects (fig5F_feature_effects): one network feature at a time, averaged over every pair of metrics differing only
    in that feature; dot + CI per screen, black diamond = both screens combined, right column = the share of combined
    pairings in which the first-named option is stronger.
identity_partial (S_targ_identity_partial): the reference metric adjusted for target-set identity (the leave-one-out mean
    synergy percentile of each set's other combinations in the same line), in the style of fig5D.
dti_source (fig5AB_dti_source): per screen, the median targets of each changed drug under the expanded and the curated
    mapping (dots = trimmed drugs, triangles = corrected), and rho under each mapping with the combined random-curation
    null on the curated tick. Drugs in no analyzed combination cannot move a distance and are left out of the counts.
dti_stepwise (S_dti_stepwise): the same comparison split into its two steps, correcting targets and then trimming them,
    each against the null for that step. A screen with no corrected drug among the analyzed combinations (DREAM) gets
    the two-tick version.
expression (fig5C_expression): rho over all targets and after expression filtering, with the gene-matched random-removal
    null on the filtered tick.
expression_supplement (S_expression): A / B how much of each affected drug's testing the filter touches, C the O'Neil
    leave-one-tissue-out deltas against their nulls, D / E the change when only one drug is filtered.
metric_similarity (S_dist_dist_corr_hm): Spearman rho between every pair of the 38 metrics over the unique synergistic
    targeted x targeted target-set pairs, lower triangle per screen, block outlines colored by which assumptions differ.
    This section computes the matrix itself from the stored distances and prints the five summary comparisons; it writes
    no CSV, since nothing else reads one.

The depth rows of feature_effects read global -> local, while the stored contrasts are local-first, so those rows are
flipped (effect -> -effect, [lo, hi] -> [-hi, -lo], share -> 1 - share).

Run: python fig5_plots.py
     python fig5_plots.py --sections partials ranks

Options:
    --sections name [name ...]  partials, ranks, feature_effects, identity_partial, metric_similarity,
                                dti_source, dti_stepwise, expression, expression_supplement (default all)
    --analysis_dir dir          fig5_analyses.py and fig5_dti_analyses.py outputs in dir instead of results/figure5/
    --dist_dir dir              screen distances in dir/<screen>/multi_targ_38_dist_metric_dicts.pkl instead of
                                results/distances/ (metric_similarity only)
    --data_dir dir              read the screen files from dir instead of data/ (metric_similarity only)
    --out_dir dir               save the figures in dir instead of results/figures/figure5/
"""
import os, sys, copy, argparse
from collections import defaultdict
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Polygon, Rectangle

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'lib'))
sys.path.insert(0, os.path.join(here, '..', 'analyses'))
import plot_style as ps

reference = 'T2_to_N1@0.75'
screen_names = ['DREAM', 'ONeil']
section_names = ['partials', 'ranks', 'feature_effects', 'identity_partial', 'metric_similarity',
                 'dti_source', 'dti_stepwise', 'expression', 'expression_supplement']
#plot_style keys its colors by the name shown to a reader
color_key = {'DREAM': 'DREAM', 'ONeil': "O'Neil"}
screen_label = {'DREAM': 'DREAM', 'ONeil': "O'Neil"}
screen_color = lambda screen: ps.screen_colors[color_key[screen]]
directions = ['T1_to_T2', 'T2_to_T1', 'T1_to_N2', 'T2_to_N1', 'N1_to_N2', 'N2_to_N1']
at_alpha = lambda direction, alpha: '%s@%s' % (direction, alpha)
minus = lambda v: ('%.2f' % v).replace('-', '−')

#the three rows of fig5D, each identified by its contrast feature (ASP_targs appears twice in the file, so the metric alone
#would not pick a row)
contrast_features = {reference: 'Reference', 'ASP_nbhd': 'Shortest path: neighborhood', 'ASP_targs': 'Shortest path: targets'}

marker_legend = [plt.Line2D([], [], color=ps.screen_colors['DREAM'], marker='o', ms=3, lw=0.9, mec='white', mew=0.3, label='DREAM'),
                 plt.Line2D([], [], color=ps.screen_colors["O'Neil"], marker='o', ms=3, lw=0.9, mec='white', mew=0.3, label="O'Neil"),
                 plt.Line2D([], [], color='#555555', marker='o', ms=3, lw=0, mfc='white', mec='#555555', mew=0.7, label='Unadjusted'),
                 plt.Line2D([], [], color='#555555', marker='o', ms=3, lw=0, mec='white', mew=0.3, label='Partial (X | Z: X adjusted for Z)')]


def forest_markers(ax, rows, y_offsets=(('DREAM', -0.17), ('ONeil', 0.17))):
    """one row per entry: the screens' estimates as a CI line plus an open (unadjusted) or filled (partial) marker"""
    for i, (_, value_of, adjusted) in enumerate(rows):
        if value_of is None:
            continue
        for screen, dy in y_offsets:
            value, lo, hi = value_of(screen)
            color = screen_color(screen)
            ax.plot([lo, hi], [i + dy, i + dy], color=color, lw=0.9, solid_capstyle='round', zorder=3)
            ax.plot(value, i + dy, 'o', ms=3.0, mfc=color if adjusted else 'white',
                    mec=color if not adjusted else 'white', mew=0.7 if not adjusted else 0.3, zorder=4)


#----- fig5D: diffusion against shortest path, unadjusted and partial -----
def partials(analysis_dir, out_dir):
    contrasts = pd.read_csv(os.path.join(analysis_dir, 'metric_contrasts.csv'))
    partial = pd.read_csv(os.path.join(analysis_dir, 'partial_correlations.csv'))

    def unadjusted(screen, metric):
        row = contrasts[(contrasts.screen == screen) & (contrasts.feature == contrast_features[metric])].iloc[0]
        return row.rho, row.lo, row.hi

    def adjusted(screen, metric, given):
        row = partial[(partial.screen == screen) & (partial.metric == metric) & (partial.given == given)].iloc[0]
        return row.partial_rho, row.lo, row.hi

    #'X | Z' = X adjusted for Z; the diffusion metric is the reference
    rows = [('Diffusion (' + ps.ref_label + ')', lambda s: unadjusted(s, reference), False),
            ('   Diffusion | ASP, neighborhood', lambda s: adjusted(s, reference, 'ASP_nbhd'), True),
            ('   Diffusion | ASP, targets', lambda s: adjusted(s, reference, 'ASP_targs'), True),
            (None, None, None),
            ('ASP, neighborhood', lambda s: unadjusted(s, 'ASP_nbhd'), False),
            ('   ASP, neighborhood | diffusion', lambda s: adjusted(s, 'ASP_nbhd', reference), True),
            ('ASP, targets', lambda s: unadjusted(s, 'ASP_targs'), False),
            ('   ASP, targets | diffusion', lambda s: adjusted(s, 'ASP_targs', reference), True)]
    width, height = 100.0, 58.0
    fig, box = ps.new_figure(width, height)
    ax = box(48.0, 12.0, 48.0, 40.0)
    forest_markers(ax, rows)
    ax.axvline(0, color='#555555', lw=0.6, zorder=0)
    ax.axhline(3, color='#bbbbbb', lw=0.4, zorder=0)
    labeled = [(i, label) for i, (label, _, _) in enumerate(rows) if label is not None]
    ax.set_yticks([i for i, _ in labeled]); ax.set_yticklabels([t for _, t in labeled], fontsize=5.5)
    ax.tick_params(axis='y', length=0, pad=2)
    for tick in ax.get_yticklabels():
        if not tick.get_text().startswith('   '):
            tick.set_fontweight('bold')                       #the unadjusted rows head each block
    ax.set_ylim(len(rows) - 0.5, -0.6); ax.spines['left'].set_visible(False)
    ax.set_xlabel('Spearman ρ', labelpad=1.5)
    fig.legend(handles=marker_legend, loc='upper center', ncol=4, fontsize=5, bbox_to_anchor=(0.6, 1.0),
               handlelength=1.2, columnspacing=1.0)
    ps.save(fig, os.path.join(out_dir, 'fig5D_partials')); plt.close(fig)


#----- fig5E: how consistently each diffusion configuration ranks -----
def ranks(analysis_dir, out_dir):
    table = pd.read_csv(os.path.join(analysis_dir, 'metric_ranks.csv'))
    norm = Normalize(vmin=1, vmax=36)
    #sequential teal, the midpoint of DREAM dodgerblue and O'Neil olivedrab; darker = higher ranked
    cmap = LinearSegmentedColormap.from_list('rank', ['#173f40', '#448F91', '#a9d1cf', '#ffffff'])
    text_color = lambda v: 'white' if norm(v) < 0.35 else 'black'
    outline = defaultdict(lambda: 'black')
    width, height = 100.0, 52.0
    fig, box = ps.new_figure(width, height)
    cell = 5.6
    grid = 6 * cell
    for k, screen in enumerate(screen_names):
        x0, y0 = 12 + k * (grid + 4.5), 9
        screen_ranks = table[table.screen == screen].set_index('metric')
        ax = box(x0, y0, grid, grid)
        ax.imshow(np.array([[screen_ranks.loc[at_alpha(d, a), 'median_rank'] for a in ps.diffusion_alphas]
                            for d in ps.diffusion_rows]), cmap=cmap, norm=norm, aspect='equal')
        for i, d in enumerate(ps.diffusion_rows):
            for j, a in enumerate(ps.diffusion_alphas):
                median_rank = screen_ranks.loc[at_alpha(d, a), 'median_rank']
                ax.text(j, i - 0.12, '%g' % median_rank, ha='center', va='center', fontsize=5,
                        color=text_color(median_rank))
                if at_alpha(d, a) == reference:
                    ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, lw=1.4, ec=outline[screen], zorder=5))
        ax.set_xticks(range(6))
        ax.set_xticklabels(['%.2f' % a for a in ps.diffusion_alphas], fontsize=ps.fs_tick, rotation=40, ha='right',
                           rotation_mode='anchor')
        ax.set_yticks(range(6))
        ax.set_yticklabels([ps.row_label[d] for d in ps.diffusion_rows] if k == 0 else [])
        ax.tick_params(length=0, pad=1.5)
        for side in ax.spines.values():
            side.set_visible(True); side.set_linewidth(0.6); side.set_color('black')
        ax.set_xticks(np.arange(-.5, 6), minor=True); ax.set_yticks(np.arange(-.5, 6), minor=True)
        ax.grid(which='minor', **ps.grid_line); ax.tick_params(which='minor', length=0)
        ax.set_xlabel('Diffusion depth (\u03b1D)', labelpad=1.5)
        ax.set_title(screen_label[screen], fontsize=5.5, fontweight='bold', pad=3, color=outline[screen])
    cax = box(12 + 2 * grid + 4.5 + 2.5, 11.0, 1.6, grid - 4.0)
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    bar.set_ticks([1, 10, 20, 30, 36]); bar.ax.invert_yaxis()
    bar.outline.set_linewidth(0.4); bar.ax.tick_params(width=0.4, length=1.5, pad=1)
    bar.set_label('Median rank over 1,000\ndrug resamples (1 = strongest)', fontsize=5, labelpad=2)
    ps.save(fig, os.path.join(out_dir, 'fig5E_ranks')); plt.close(fig)


#----- fig5F: one network feature at a time -----
def feature_effects(analysis_dir, out_dir):
    effects = pd.read_csv(os.path.join(analysis_dir, 'feature_effects.csv'))
    #(feature, row label, flip): the depth rows are stored local-first and read global-first here
    groups = [('Direction', [('Direction: 1\u21922 vs 2\u21921', '1\u21922 vs 2\u21921', False)]),
              ('Depth (lower \u03b1D = more global)',
               [('Depth: moderate (0.30) vs global (0.06)', '\u03b1D 0.06 vs 0.30', True),
                ('Depth: local (0.75) vs global (0.06)', '\u03b1D 0.06 vs 0.75', True),
                ('Depth: moderate (0.30) vs local (0.75)', '\u03b1D 0.30 vs 0.75', False)]),
              ('Neighborhood inclusion',
               [('Start: targets vs neighborhood', 'Start: T vs N (TN vs NN)', False),
                ('Destination: targets vs neighborhood', 'Destination: T vs N (TT vs TN)', False)])]
    x_limits, x_step = (-0.15, 0.17), 0.05

    def feature_rows(feature, flip):
        rows = effects[effects.feature == feature].set_index('screen')[['effect', 'lo', 'hi', 'p_option_better']]
        if flip:
            rows = pd.DataFrame(dict(effect=-rows.effect, lo=-rows.hi, hi=-rows.lo,
                                     p_option_better=1 - rows.p_option_better))
        return rows

    row_mm, header_mm = 9.8, 5.8                      #F spans the height of D and E together
    n_rows = sum(len(items) for _, items in groups)
    n_headers = sum(1 for name, _ in groups if name)
    plot_h = n_rows * row_mm + n_headers * header_mm - header_mm * 0.4 + 1.5
    width, gap, bottom, top = 92.0, 19.0, 12.0, 11.0
    height = bottom + plot_h + gap + top
    fig, box = ps.new_figure(width, height)
    ax = box(36.0, height - top - plot_h, 40.0, plot_h)
    y = 0
    ticks, labels = [], []
    for g, (group_name, items) in enumerate(groups):
        if group_name:
            y += 0.55 if g else 0.0
            ax.text(-0.02, y, group_name, transform=ax.get_yaxis_transform(), ha='right', va='center', fontsize=5.5,
                    fontweight='bold')
            y += 0.85
        for feature, label, flip in items:
            rows = feature_rows(feature, flip)
            for screen, dy, color, marker in (('DREAM', -0.26, screen_color('DREAM'), 'o'),
                                              ('ONeil', 0.0, screen_color('ONeil'), 'o'),
                                              ('Combined', 0.26, 'black', 'D')):
                row = rows.loc[screen]
                ax.plot([row.lo, row.hi], [y + dy, y + dy], color=color, lw=0.9, solid_capstyle='round', zorder=3)
                ax.plot(row.effect, y + dy, marker, color=color, ms=3.0 if marker == 'o' else 2.8, mec='white',
                        mew=0.3, zorder=4)
            ax.text(1.03, y, '%d%%' % round(100 * rows.loc['Combined', 'p_option_better']),
                    transform=ax.get_yaxis_transform(), fontsize=5, va='center', ha='left')
            ticks.append(y); labels.append(label); y += 1
    ax.axvline(0, color='#555555', lw=0.6, zorder=0)
    ax.set_xlim(*x_limits)
    ax.set_xticks(np.round(np.arange(np.ceil(x_limits[0] / x_step) * x_step, x_limits[1] + 1e-9, x_step), 2))
    ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=5.5); ax.tick_params(axis='y', length=0, pad=2)
    ax.set_ylim(y - 0.45, -0.35); ax.spines['left'].set_visible(False)
    ax.text(1.03, 1.0 + 3.0 / plot_h, 'Combined:\nfirst assumption\nstronger', transform=ax.transAxes, fontsize=5,
            va='bottom', ha='left', color='#555555', linespacing=1.0)
    ax.set_xlabel('\u0394\u03c1, first \u2212 second assumption\n'
                  '\u2190 first assumption stronger      second assumption stronger \u2192', labelpad=1.5)
    handles = [plt.Line2D([], [], color=screen_color('DREAM'), marker='o', ms=3, lw=0.9, mec='white', mew=0.3, label='DREAM'),
               plt.Line2D([], [], color=screen_color('ONeil'), marker='o', ms=3, lw=0.9, mec='white', mew=0.3, label="O'Neil"),
               plt.Line2D([], [], color='black', marker='D', ms=2.8, lw=0.9, mec='white', mew=0.3, label='Combined')]
    fig.legend(handles=handles, loc='upper center', ncol=3, fontsize=5, bbox_to_anchor=(0.62, 1.0), handlelength=1.4,
               columnspacing=1.2)
    ps.save(fig, os.path.join(out_dir, 'fig5F_feature_effects')); plt.close(fig)


#----- S_targ_identity_partial -----
def identity_partial(analysis_dir, out_dir):
    table = pd.read_csv(os.path.join(analysis_dir, 'target_identity_partial.csv')).set_index(['screen', 'metric'])
    unadjusted = lambda screen: tuple(table.loc[(screen, reference), ['rho_dist_syn', 'dist_syn_lo', 'dist_syn_hi']])
    adjusted = lambda screen: tuple(table.loc[(screen, reference), ['partial_rho', 'partial_lo', 'partial_hi']])
    rows = [('Distance (' + ps.ref_label + ')', unadjusted, False),
            ('   Distance | target set identity', adjusted, True)]
    width, height = 100.0, 28.0
    fig, box = ps.new_figure(width, height)
    ax = box(48.0, 12.0, 48.0, 10.5)
    forest_markers(ax, rows)
    ax.axvline(0, color='#555555', lw=0.6, zorder=0)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([label for label, _, _ in rows], fontsize=5.5)
    ax.tick_params(axis='y', length=0, pad=2)
    ax.get_yticklabels()[0].set_fontweight('bold')
    ax.set_ylim(len(rows) - 0.5, -0.6); ax.spines['left'].set_visible(False)
    ax.set_xlim(-0.36, 0.06)
    ax.set_xlabel('Spearman ρ', labelpad=1.5)
    fig.legend(handles=marker_legend, loc='upper center', ncol=4, fontsize=5, bbox_to_anchor=(0.6, 1.0),
               handlelength=1.2, columnspacing=1.0)
    ps.save(fig, os.path.join(out_dir, 'S_targ_identity_partial')); plt.close(fig)


#----- shared pieces of the DTI and expression panels: a null violin, a delta bracket, the rho axis -----
def null_violin(ax, x, values, percentile_line=True):
    """the null as a violin; a degenerate null (every draw identical) as a short dash.
    percentile_line draws the grey 2.5-97.5 range the rho panels carry; the leave-one-tissue-out panel shows the body only."""
    if np.ptp(values) < 1e-12:
        ax.plot([x - 0.15, x + 0.15], [values[0], values[0]], color='#9a9a9a', lw=0.8, zorder=1)
        return
    violin = ax.violinplot([values], positions=[x], widths=0.55, showextrema=False)
    for body in violin['bodies']:
        body.set_facecolor('#d9d9d9'); body.set_edgecolor('#9a9a9a'); body.set_linewidth(0.4)
        body.set_alpha(0.9); body.set_zorder(1)
    if percentile_line:
        ax.plot([x, x], np.percentile(values, [2.5, 97.5]), color='#9a9a9a', lw=0.6, zorder=1)


def delta_bracket(ax, x1, x2, y, text):
    ax.plot([x1 + 0.04, x1 + 0.04, x2 - 0.04, x2 - 0.04], [y - 0.025, y, y, y - 0.025], color='#333333', lw=0.5, zorder=2)
    ax.text((x1 + x2) / 2, y + 0.015, text, ha='center', va='bottom', fontsize=5, linespacing=1.1)


def null_p_text(ax, x, values, high, p):
    """P above whichever is higher, the null or the observed CI"""
    ax.text(x, max(np.percentile(values, 99.9), high) + 0.02, '$\\it{P}$ = %.3f' % p, ha='center', va='bottom', fontsize=5)


def rho_axis(ax, n_pairs, top=0.56):
    ax.axhline(0, color='#999999', lw=0.4, ls=(0, (2, 2)), zorder=0)
    ax.set_ylim(-0.40, top); ax.set_yticks([-0.4, -0.2, 0, 0.2]); ax.spines['left'].set_bounds(-0.4, 0.2)
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.text(0.02, 0.03, '$\\it{n}$ = %s combinations' % format(int(n_pairs), ','), transform=ax.transAxes,
            ha='left', va='bottom', fontsize=5, color='#555555')


def changed_drugs(analysis_dir):
    """the drug table with 'changed' narrowed to drugs in an analyzed combination, and the trimmed / corrected split"""
    drugs = pd.read_csv(os.path.join(analysis_dir, 'dti_source_drugs.csv'))
    drugs['changed_any'] = drugs.changed
    drugs['changed'] = drugs.changed & drugs.in_analyzed_combination
    dropped = drugs[drugs.changed_any & ~drugs.changed][['screen', 'drug']].values.tolist()
    print('changed drugs in no analyzed combination (left out of the counts):', dropped, flush=True)
    drugs['trimmed'] = drugs.changed & (drugs.n_curated < drugs.n_expanded)
    drugs['corrected'] = drugs.changed & (drugs.n_curated >= drugs.n_expanded)
    return drugs


def dti_tables(analysis_dir):
    """the DTI point estimates and the three nulls, keyed for the two panels"""
    source = pd.read_csv(os.path.join(analysis_dir, 'dti_source.csv'))
    read = lambda name: pd.read_csv(os.path.join(analysis_dir, name))
    return dict(source=source, trimming=read('trimming_null.csv'), trimming_draws=read('trimming_null_draws.csv'),
                replacement=read('replacement_null.csv'), replacement_draws=read('replacement_null_draws.csv'),
                combined=read('combined_null.csv'), combined_draws=read('combined_null_draws.csv'))


def dti_rows(tables, screen):
    """the screen's changed-pair row from dti_source and from the trimming null, checked against each other"""
    source = tables['source']
    row = source[(source.screen == screen) & (source.units == 'changed pairs only') & (source.metric == 'T2_to_N1')].iloc[0]
    baseline = tables['trimming'][(tables['trimming'].screen == screen) & (tables['trimming'].units == 'changed pairs')].iloc[0]
    assert abs(baseline.rho_expanded - row.rho_expanded) < 1e-9 and abs(baseline.rho_curated - row.rho_curated) < 1e-9
    assert int(baseline.n_pairs) == int(row.n_pairs)
    return row, baseline


#----- fig5AB: where a drug's targets come from -----
def dti_source(analysis_dir, out_dir):
    tables = dti_tables(analysis_dir)
    drugs = changed_drugs(analysis_dir)
    width, height = 89.0, 84.0
    fig, box = ps.new_figure(width, height)
    row_h, x_counts, w_counts, x_rho, w_rho = 30.0, 13.0, 26.0, 52.0, 34.0
    row_y = {'DREAM': 49.0, 'ONeil': 11.0}
    for k, screen in enumerate(screen_names):
        y0 = row_y[screen]
        color = screen_color(screen)
        screen_drugs = drugs[drugs.screen == screen]
        n_trimmed, n_corrected = int(screen_drugs.trimmed.sum()), int(screen_drugs.corrected.sum())
        header_y = (y0 + row_h * 0.6 / 0.96 + 2.0) / height
        fig.text(x_counts / width - 0.075, header_y + 5.2 / height, screen_label[screen], ha='left', va='bottom',
                 fontsize=5.5, fontweight='bold')
        fig.text(x_counts / width - 0.075, header_y, '%d trimmed\n%d corrected' % (n_trimmed, n_corrected), ha='left',
                 va='bottom', fontsize=5, linespacing=1.15)
        #(a) targets per changed drug: bars = median, dots = trimmed drugs, triangles = corrected
        ax = box(x_counts, y0, w_counts, row_h * 0.6 / 0.96)
        jitter = np.random.default_rng(k)
        changed = screen_drugs[screen_drugs.changed]
        for j, (column, filled) in enumerate((('n_expanded', False), ('n_curated', True))):
            ax.bar(j, changed[column].median(), width=0.75, color=color if filled else 'white', edgecolor=color,
                   lw=0.7, zorder=2)
            trimmed = screen_drugs[screen_drugs.trimmed]; corrected = screen_drugs[screen_drugs.corrected]
            ax.scatter(j + jitter.uniform(-0.2, 0.2, len(trimmed)), trimmed[column], s=2, color='#333333', alpha=0.55,
                       lw=0, zorder=3)
            ax.scatter(j + jitter.uniform(-0.2, 0.2, len(corrected)), corrected[column], s=3, marker='^',
                       facecolor='white', edgecolor='#222222', lw=0.4, zorder=4)
        ax.set_xticks([0, 1]); ax.set_xticklabels(['Expanded', 'Curated'], fontsize=5.5)
        ax.tick_params(axis='x', length=0)
        ax.set_xlim(-0.6, 1.6); ax.set_ylim(0, 25); ax.set_yticks([0, 10, 20])
        ax.set_ylabel('Median targets\nper drug', labelpad=1.5)
        ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
        ax.yaxis.set_label_coords(-0.20, 0.5)
        #(b) expanded against curated, with the combined random-curation null on the curated tick
        ax = box(x_rho, y0, w_rho, row_h)
        row, _ = dti_rows(tables, screen)
        combined = tables['combined'][tables['combined'].screen == screen].iloc[0]
        assert abs(combined.observed_delta - row.difference) < 1e-9
        null_curated = row.rho_expanded + tables['combined_draws'][tables['combined_draws'].screen == screen].null_delta.values
        null_violin(ax, 1, null_curated)
        null_p_text(ax, 1, null_curated, row.hi_c, combined.p_two_sided)
        for x, rho, lo, hi, fill in ((0, row.rho_expanded, row.lo_e, row.hi_e, 'white'),
                                     (1, row.rho_curated, row.lo_c, row.hi_c, color)):
            ax.plot([x, x], [lo, hi], color=color, lw=0.9, solid_capstyle='round', zorder=3)
            ax.plot(x, rho, 'o', color=fill, mec=color, mew=0.8, ms=3.4, zorder=4)
        delta_bracket(ax, 0, 1, 0.42, 'Δρ = %s' % minus(row.difference))
        rho_axis(ax, row.n_pairs)
        ax.set_xlim(-0.5, 1.5); ax.set_xticks([0, 1]); ax.set_xticklabels(['Expanded', 'Curated'], fontsize=5.5)
        ax.set_ylabel('Spearman ρ', labelpad=1.5); ax.yaxis.set_label_coords(-0.27, 0.37)
    fig.legend(handles=[plt.Line2D([], [], marker='o', ls='', mfc='#333333', mec='none', alpha=0.55, ms=1.6, label='Targets trimmed'),
                        plt.Line2D([], [], marker='^', ls='', mfc='white', mec='#222222', mew=0.4, ms=2.0, label='Targets corrected')],
               loc='lower left', bbox_to_anchor=(0.0, 0.0), ncol=1, fontsize=5, frameon=False, handlelength=0.9,
               labelspacing=0.3)
    draws = format(int(tables['combined'].n_draws.iloc[0]), ',')
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc='#d9d9d9', ec='#9a9a9a', lw=0.4,
                                      label='Random curation (%s randomizations)' % draws)],
               loc='lower right', bbox_to_anchor=(1.0, 0.0), fontsize=5, frameon=False, handlelength=1.2)
    ps.save(fig, os.path.join(out_dir, 'fig5AB_dti_source'), trim=False); plt.close(fig)


#----- S_dti_stepwise: the curation split into its two steps -----
def dti_stepwise(analysis_dir, out_dir):
    tables = dti_tables(analysis_dir)
    drugs = changed_drugs(analysis_dir)
    width, height = 76.0, 88.0
    fig, _ = ps.new_figure(width, height)
    for k, screen in enumerate(screen_names):
        color = screen_color(screen)
        row, baseline = dti_rows(tables, screen)
        screen_drugs = drugs[drugs.screen == screen]
        n_trimmed, n_corrected = int(screen_drugs.trimmed.sum()), int(screen_drugs.corrected.sum())
        ax = fig.add_axes([16.0 / width, (52.0 - k * 40.0) / height, 58.0 / width, 29.0 / height])
        trimming_draws = tables['trimming_draws']
        null_trim = baseline.rho_baseline + trimming_draws[(trimming_draws.screen == screen)
                                                           & (trimming_draws.units == 'changed pairs')].null_delta.values
        replacement = tables['replacement'][tables['replacement'].screen == screen]
        if n_corrected == 0:
            #no corrected drug among the analyzed combinations (DREAM): expanded against curated only, columns as in 5B
            assert abs(baseline.baseline_minus_expanded) < 1e-12
            null_violin(ax, 2, null_trim)
            for x, rho, lo, hi, fill in ((0, row.rho_expanded, row.lo_e, row.hi_e, 'white'),
                                         (2, row.rho_curated, row.lo_c, row.hi_c, color)):
                ax.plot([x, x], [lo, hi], color=color, lw=0.9, solid_capstyle='round', zorder=3)
                ax.plot(x, rho, 'o', color=fill, mec=color, mew=0.8, ms=3.4, zorder=4)
            null_p_text(ax, 2, null_trim, row.hi_c, baseline.p_two_sided)
            delta_bracket(ax, 0, 2, 0.30, 'Trimmed (%d drugs)\nΔρ = %s' % (n_trimmed, minus(baseline.observed_delta)))
            rho_axis(ax, row.n_pairs, top=0.66)
            ax.set_xlim(-0.45, 2.45); ax.set_xticks([0, 2])
            ax.set_xticklabels(['Expanded', 'Curated\n(trimmed)'], fontsize=5.5)
        else:
            step = replacement.iloc[0]
            assert abs(step.observed_delta - baseline.baseline_minus_expanded) < 1e-9
            null_replace = step.rho_expanded + tables['replacement_draws'][tables['replacement_draws'].screen == screen].null_delta.values
            null_violin(ax, 1, null_replace); null_violin(ax, 2, null_trim)
            for x, rho, lo, hi, fill in ((0, row.rho_expanded, row.lo_e, row.hi_e, 'white'),
                                         (1, baseline.rho_baseline, baseline.lo_b, baseline.hi_b, ps.screen_light[color_key[screen]]),
                                         (2, row.rho_curated, row.lo_c, row.hi_c, color)):
                ax.plot([x, x], [lo, hi], color=color, lw=0.9, solid_capstyle='round', zorder=3)
                ax.plot(x, rho, 'o', color=fill, mec=color, mew=0.8, ms=3.4, zorder=4)
            null_p_text(ax, 1, null_replace, baseline.hi_b, step.p_two_sided)
            null_p_text(ax, 2, null_trim, row.hi_c, baseline.p_two_sided)
            delta_bracket(ax, 0, 1, 0.30, 'Corrected (%d drug%s)\nΔρ = %s'
                          % (n_corrected, '' if n_corrected == 1 else 's', minus(baseline.baseline_minus_expanded)))
            delta_bracket(ax, 1, 2, 0.30, 'Trimmed (%d drugs)\nΔρ = %s' % (n_trimmed, minus(baseline.observed_delta)))
            delta_bracket(ax, 0, 2, 0.52, 'Δρ = %s' % minus(row.difference))
            rho_axis(ax, row.n_pairs, top=0.66)
            ax.set_xlim(-0.45, 2.45); ax.set_xticks([0, 1, 2])
            ax.set_xticklabels(['Expanded', 'Expanded +\ncorrected targets', 'Curated\n(corrected + trimmed)'], fontsize=5.5)
        ax.set_ylabel('Spearman ρ', labelpad=1.5); ax.yaxis.set_label_coords(-0.155, 0.34)
        letter_y = (52.0 - k * 40.0 + 29.0 * 1.08) / height
        fig.text(1.0 / width, letter_y, 'AB'[k], ha='left', va='bottom', fontsize=8, fontweight='bold')
        fig.text(6.0 / width, letter_y + 0.3 / height, screen_label[screen], ha='left', va='bottom', fontsize=5.5,
                 fontweight='bold')
    draws = format(int(tables['replacement'].n_draws.iloc[0]), ',')
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc='#d9d9d9', ec='#9a9a9a', lw=0.4,
                                      label='Random curation (%s per step)' % draws)],
               loc='upper right', bbox_to_anchor=(1.0, 1.0), fontsize=5, frameon=False, handlelength=1.2)
    ps.save(fig, os.path.join(out_dir, 'S_dti_stepwise')); plt.close(fig)


#----- fig5C: expression filtering against random removal -----
tissues = ['breast', 'colon', 'lung', 'melanoma', 'ovarian', 'prostate']
#O'Neil drug names in sentence case, except code names (MK-*, BEZ-*)
drug_name = lambda d, screen: d.capitalize() if (screen == 'ONeil' and d.isupper() and not d.startswith(('MK-', 'BEZ-'))) else d


def expression(analysis_dir, out_dir):
    points = pd.read_csv(os.path.join(analysis_dir, 'expression_points.csv'))
    summary = pd.read_csv(os.path.join(analysis_dir, 'expression_null_summary.csv'))
    draws = pd.read_csv(os.path.join(analysis_dir, 'expression_null_draws.csv'))
    threshold = 'zfpkm'
    width, height = 51.0, 84.0                      #page height and rows match fig5AB_dti_source
    fig, box = ps.new_figure(width, height)
    row_h, x_rho, w_rho = 30.0, 14.0, 34.0
    row_y = {'DREAM': 49.0, 'ONeil': 11.0}
    for screen in screen_names:
        y0 = row_y[screen]
        color = screen_color(screen)
        ax = box(x_rho, y0, w_rho, row_h)
        point = points[(points.threshold == threshold) & (points.screen == screen) & (points.metric == reference)].iloc[0]
        null_row = summary[(summary.screen == screen) & (summary.metric == reference)].iloc[0]
        assert abs(null_row.rho_filtered - point.rho_filtered) < 1e-9
        assert abs(null_row.rho_unfiltered - point.rho_unfiltered) < 1e-9
        null_values = draws[draws.screen == screen][reference].values
        null_violin(ax, 1, null_values)
        for x, variant, fill in ((0, 'unfiltered', 'white'), (1, 'filtered', color)):
            ax.plot([x, x], [point['lo_' + variant], point['hi_' + variant]], color=color, lw=0.9,
                    solid_capstyle='round', zorder=3)
            ax.plot(x, point['rho_' + variant], 'o', color=fill, mec=color, mew=0.8, ms=3.4, zorder=4)
        at_floor = null_row.p_two_sided <= 2.0 / (null_row.n_draws + 1) + 1e-12
        ax.text(1, max(np.percentile(null_values, 99.9) + 0.02, point.hi_filtered + 0.02, 0.03),
                ('$\\it{P}$ ≤ %.3f' if at_floor else '$\\it{P}$ = %.3f') % null_row.p_two_sided,
                ha='center', va='bottom', fontsize=5)
        ax.axhline(0, color='#999999', lw=0.4, ls=(0, (2, 2)), zorder=0)
        delta_bracket(ax, 0, 1, 0.42, 'Δρ = %s' % minus(point.filtered_minus_unfiltered))
        ax.set_xlim(-0.5, 1.5); ax.set_xticks([0, 1]); ax.set_ylim(-0.40, 0.56); ax.set_yticks([-0.4, -0.2, 0, 0.2])
        ax.set_xticklabels(['All targets', 'Expression-\nfiltered'], fontsize=5.5)
        ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
        ax.spines['left'].set_bounds(-0.4, 0.2)
        ax.set_ylabel('Spearman ρ', labelpad=1.5); ax.yaxis.set_label_coords(-0.265, 0.37)
        ax.text(0.02, 0.70, '$\\it{n}$ = %s → %s combinations'
                % (format(int(point.n_unfiltered), ','), format(int(point.n_filtered), ',')),
                transform=ax.transAxes, ha='left', va='top', fontsize=5, color='#555555')
    draw_count = format(int(summary.n_draws.iloc[0]), ',')
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc='#d9d9d9', ec='#9a9a9a', lw=0.4,
                                      label='Random filtering (%s randomizations)' % draw_count)],
               loc='lower right', bbox_to_anchor=(1.0, 0.0), fontsize=5, frameon=False, handlelength=1.2)
    ps.save(fig, os.path.join(out_dir, 'fig5C_expression'), trim=False); plt.close(fig)


#----- S_expression: which drugs the filter touches, and what each contributes -----
def expression_supplement(analysis_dir, out_dir):
    categories = pd.read_csv(os.path.join(analysis_dir, 'expression_categories.csv'))
    decomposition = pd.read_csv(os.path.join(analysis_dir, 'decomposition.csv'))
    width, height = 118.0, 136.0
    fig, box = ps.new_figure(width, height)
    labels = []                                      #letters are placed after drawing, once the tick labels are known
    add_letter = lambda ax, y, letter, title=None: labels.append((ax, y, letter, title))
    geometry = {'DREAM': (78.0, 50.0), 'ONeil': (50.0, 12.0)}
    #one x scale for D and E, over both screens' contributions
    every_effect = np.concatenate([
        decomposition[(decomposition.screen == s) & (decomposition.variant == 'ONLY d, from unfiltered')][reference].values
        - decomposition[(decomposition.screen == s) & (decomposition.variant == 'unfiltered')][reference].iloc[0]
        for s in screen_names])
    effect_lo = min(-0.01, np.floor(every_effect.min() / 0.005) * 0.005 - 0.002)
    effect_hi = max(0.01, np.ceil(every_effect.max() / 0.005) * 0.005 + 0.002)
    for k, screen in enumerate(screen_names):
        y0, panel_h = geometry[screen]
        color = screen_color(screen)
        screen_categories = categories[(categories.threshold == 'zfpkm') & (categories.screen == screen)]
        per_drug = screen_categories.groupby('drug').agg(
            lines=('cl', 'nunique'), filtered=('category', lambda c: (c == 'trimmed').sum()),
            removed=('category', lambda c: (c == 'removed').sum())).reset_index()
        per_drug = per_drug[(per_drug.filtered + per_drug.removed) > 0] \
            .assign(share=lambda x: (x.filtered + x.removed) / x.lines) \
            .sort_values(['share', 'filtered', 'drug'], ascending=[True, True, False])
        #A / B: how much of each affected drug's testing the filter touches
        ax = box(22, y0, 22, panel_h)
        y = np.arange(len(per_drug))
        ax.barh(y, 100 * per_drug.filtered / per_drug.lines, height=0.72, color=color, edgecolor=color, lw=0.5)
        ax.barh(y, 100 * per_drug.removed / per_drug.lines, left=100 * per_drug.filtered / per_drug.lines,
                height=0.72, color='white', edgecolor=color, lw=0.5)
        for y_, row in zip(y, per_drug.itertuples()):
            ax.text(103, y_, '%d/%d' % (row.filtered + row.removed, row.lines), va='center', ha='left', fontsize=5,
                    color='#555555')
        ax.set_yticks(y); ax.set_yticklabels([drug_name(d, screen) for d in per_drug.drug], fontsize=5)
        ax.tick_params(axis='y', length=0, pad=1)
        ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100]); ax.set_ylim(-0.6, len(per_drug) - 0.4)
        ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
        add_letter(ax, y0 + panel_h + 2.0, 'AB'[k], '%s   %d of %d drugs affected'
                   % (screen_label[screen], len(per_drug), screen_categories.drug.nunique()))
        ax.set_xlabel('% of tested lines', labelpad=1.5)
        #D / E: the change when only that drug is filtered
        base = decomposition[(decomposition.screen == screen) & (decomposition.variant == 'unfiltered')].iloc[0][reference]
        only = decomposition[(decomposition.screen == screen) & (decomposition.variant == 'ONLY d, from unfiltered')] \
            .assign(effect=lambda x: x[reference] - base).sort_values('effect', ascending=False)
        bar_h = panel_h * len(only) / max(len(per_drug), 1)
        ax = box(84, y0 + panel_h - bar_h, 30, bar_h)
        y = np.arange(len(only))
        ax.barh(y, only.effect, color=color, edgecolor=color, lw=0.5, height=0.72)
        ax.axvline(0, color='#555555', lw=0.5)
        ax.set_yticks(y); ax.set_yticklabels([drug_name(d, screen) for d in only.drug], fontsize=5)
        ax.tick_params(axis='y', length=0, pad=1)
        ticks = [t for t in np.arange(-0.04, 0.041, 0.01) if effect_lo <= t + 1e-9 and t - 1e-9 <= effect_hi]
        ax.set_xlim(effect_lo, effect_hi); ax.set_xticks(ticks)
        ax.set_xticklabels([('%.2f' % t).replace('-', '−') if abs(t) > 1e-9 else '0' for t in ticks], fontsize=5)
        ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
        add_letter(ax, y0 + panel_h + 2.0, 'DE'[k])
        ax.set_xlabel('Δρ when only this drug\nis expression filtered\n← stronger      weaker →', labelpad=1.5)
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc='#555555', ec='#555555', lw=0.5, label='Targets filtered'),
                        plt.Rectangle((0, 0), 1, 1, fc='white', ec='#555555', lw=0.5, label='No expressed target')],
               loc='upper left', bbox_to_anchor=(20.5 / width, 43.0 / height), ncol=2, fontsize=5, frameon=False,
               handlelength=0.9)
    #C: O'Neil leave-one-tissue-out; DREAM has no equivalent, since filtering gains nothing there
    color = screen_color('ONeil')
    rows = []
    for label, suffix in [('All lines', '')] + [('\u2212' + t.capitalize(), '_loto_' + t) for t in tissues]:
        summary = pd.read_csv(os.path.join(analysis_dir, 'expression_null_summary%s.csv' % suffix))
        row = summary[(summary.screen == 'ONeil') & (summary.metric == reference)].iloc[0]
        boot = pd.read_csv(os.path.join(analysis_dir, 'expression_null_boot_draws%s.csv' % suffix))
        boot_values = boot[boot.screen == 'ONeil'][reference].values
        draws = pd.read_csv(os.path.join(analysis_dir, 'expression_null_draws%s.csv' % suffix))
        null_values = draws[draws.screen == 'ONeil'][reference].values - row.rho_unfiltered
        rows.append((label, row.delta_filtered, np.percentile(boot_values, 2.5), np.percentile(boot_values, 97.5),
                     null_values, row.p_two_sided, row.n_draws))
    ax = box(22, 9.0, 74, 25.0)
    positions = [0] + [i + 0.6 for i in range(1, len(rows))]
    for x, (label, delta, lo, hi, null_values, p, n_draws) in zip(positions, rows):
        null_violin(ax, x, null_values, percentile_line=False)
        ax.plot([x, x], [lo, hi], color=color, lw=0.9, solid_capstyle='round', zorder=3)
        ax.plot(x, delta, 'o', color=color if label != 'All lines' else 'white', mec=color, mew=0.8, ms=3.0, zorder=4)
        at_floor = p <= 2.0 / (n_draws + 1) + 1e-12
        ax.text(x, 0.052, ('$\\it{P}$ ≤ %.3f' if at_floor else '$\\it{P}$ = %.3f') % p, va='bottom', ha='center',
                fontsize=5)
    ax.axhline(0, color='#999999', lw=0.4, ls=(0, (2, 2)), zorder=0)
    ax.set_xticks(positions); ax.set_xticklabels([r[0] for r in rows], fontsize=5)
    ax.tick_params(axis='x', length=0, pad=2)
    ax.set_xlim(-0.6, positions[-1] + 0.6)
    ax.set_ylim(-0.12, 0.075); ax.set_yticks([-0.1, -0.05, 0, 0.05])
    ax.set_yticklabels(['−0.10', '−0.05', '0', '0.05'], fontsize=5)
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False); ax.spines['bottom'].set_visible(False)
    ax.set_ylabel('Δρ,\nexpression-filtered − all targets', labelpad=1.5)
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc='#d9d9d9', ec='#9a9a9a', lw=0.4,
                                     label='Random filtering (%s randomizations)' % format(int(rows[0][6]), ','))],
              loc='lower right', bbox_to_anchor=(1.0, 1.0), fontsize=5, frameon=False, handlelength=0.9,
              borderaxespad=0.2)
    add_letter(ax, 35.0, 'C')
    #letters aligned per column (A-C left, D-E right), just left of that column's widest tick labels
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    left_edge = lambda ax: ax.get_tightbbox(renderer).x0 / fig.bbox.width * width
    column_of = {letter: ('L' if letter in 'ABC' else 'R') for _, _, letter, _ in labels}
    column_x = {c: min(left_edge(ax) for ax, _, letter, _ in labels if column_of[letter] == c) - 4.5 for c in 'LR'}
    for ax, y, letter, title in labels:
        fig.text(column_x[column_of[letter]] / width, y / height, letter, fontsize=8, fontweight='bold', ha='left',
                 va='bottom')
        if title:
            fig.text((column_x[column_of[letter]] + 5.0) / width, (y + 0.3) / height, title, ha='left', va='bottom',
                     fontsize=5.5, fontweight='bold')
    ps.save(fig, os.path.join(out_dir, 'S_expression')); plt.close(fig)


#----- S_dist_dist_corr_hm: how alike the 38 metrics are -----
#which assumptions a pair of diffusion rows differs in, beyond alphaD
row_feature = {'T1_to_T2': (1, 'TT'), 'T2_to_T1': (2, 'TT'), 'T1_to_N2': (1, 'TN'),
               'T2_to_N1': (2, 'TN'), 'N1_to_N2': (1, 'NN'), 'N2_to_N1': (2, 'NN')}
block_colors = {'aD': 'black', 'dir': '#9b30ff', 'ni': '#3d9df3', 'both': '#e8392b', 'asp': '#1b9e77'}


def block_category(row, column):
    (source_row, ends_row), (source_col, ends_col) = row_feature[row], row_feature[column]
    return 'dir' if ends_row == ends_col else ('ni' if source_row == source_col else 'both')


def metric_similarity(data_dir, dist_dir, out_dir):
    """Spearman rho between every pair of the 38 metrics over the unique synergistic targeted x targeted pairs"""
    from fig5_analyses import tt_pairs
    metric_order = [at_alpha(d, a) for d in directions for a in ps.diffusion_alphas] + ['ASP_targs', 'ASP_nbhd']
    norm = Normalize(vmin=0.4, vmax=1.0)
    cmap = plt.get_cmap('copper')
    width, height = 183.0, 92.0
    fig, box = ps.new_figure(width, height)
    grid = 66.0
    for k, screen in enumerate(screen_names):
        pairs = tt_pairs(data_dir, screen, os.path.join(dist_dir, screen, 'multi_targ_38_dist_metric_dicts.pkl'))
        units = pairs.groupby(['cl', 'combo']).agg(s=('s', 'mean'), **{m: (m, 'first') for m in metric_order}).reset_index()
        units = units[units.s >= 0]
        n_line_units = len(units)
        #distances do not depend on the cell line, so line repeats only reweight a pair by its number of synergistic lines
        units = units.drop_duplicates('combo')
        print('%s: %d synergistic line x target-set units -> %d unique target-set pairs'
              % (screen_label[screen], n_line_units, len(units)), flush=True)
        corr = units[metric_order].rank().corr()                      #Pearson on ranks = Spearman
        values = np.ma.masked_where(np.triu(np.ones((len(corr), len(corr)), bool), 1), corr.values.astype(float))
        n = len(corr)
        x0 = 20 + k * 80
        ax = box(x0, 14, grid, grid)
        shaded = copy.copy(cmap); shaded.set_bad('white')
        ax.imshow(values, cmap=shaded, norm=norm, aspect='equal', interpolation='nearest')
        for side in ax.spines.values():
            side.set_visible(False)
        ax.add_patch(Polygon([(-0.5, -0.5), (n - 0.5, n - 0.5), (n - 0.5, -0.5)], closed=True, fc='white', ec='none', zorder=4))
        #each box inset by half its line width so neighboring borders sit side by side and every box keeps all four sides
        line_w = 0.75
        inset = (line_w * 0.3528 / 2) * (n + 0.2) / grid
        rectangle = lambda x, y, w, h, c: ax.add_patch(Rectangle((x + inset, y + inset), w - 2 * inset, h - 2 * inset,
                                                                 fill=False, ec=c, lw=line_w, zorder=5))
        triangle = lambda x, y, a, c: ax.add_patch(Polygon(
            [(x + inset, y + inset * (1 + np.sqrt(2))), (x + inset, y + a - inset),
             (x + a - inset * (1 + np.sqrt(2)), y + a - inset)], closed=True, fill=False, ec=c, lw=line_w, zorder=5,
            joinstyle='miter'))
        for i, row in enumerate(directions):
            start = 6 * i - 0.5
            triangle(start, start, 6, block_colors['aD'])
            for j, column in enumerate(directions[:i]):
                rectangle(6 * j - 0.5, start, 6, 6, block_colors[block_category(row, column)])
            rectangle(start, 35.5, 6, 2, block_colors['asp'])
        triangle(35.5, 35.5, 2, block_colors['aD'])
        #the two ASP rows and columns share one label (targets above / left of neighborhood, as elsewhere)
        ax.set_yticks([6 * i + 2.5 for i in range(6)] + [36.5])
        ax.set_yticklabels([ps.row_label[r] for r in directions] + ['ASP'], fontsize=5)
        ax.set_xticks([6 * i + 2.5 for i in range(6)] + [36.5])
        ax.set_xticklabels([ps.row_label[r] for r in directions] + ['ASP'], fontsize=5)
        ax.tick_params(axis='y', length=0, pad=1.5); ax.tick_params(axis='x', length=0, pad=12)
        ax.set_xlim(-0.6, n - 0.4); ax.set_ylim(n - 0.4, -0.6)
        ax.set_title(screen_label[screen], fontsize=6.5, pad=2)
        ax.annotate('', xy=(5.5, 39.4), xytext=(-0.5, 39.4), xycoords='data',
                    arrowprops=dict(arrowstyle='->', lw=0.6, color='black'), annotation_clip=False)
        ax.text(-0.5, 37.8, 'Increasing αD', fontsize=4.5, va='top', ha='left', clip_on=False)
        if k == 0:
            lx, ly = x0 + grid * 0.50, 14 + grid - 1.0
            fig.text((lx + 1.5) / width, (ly - 1.2) / height, 'Metric pairs differ in:', fontsize=5, va='top', ha='left')
            fig.add_artist(Rectangle((lx / width, (ly - 21.0) / height), 37.0 / width, 21.0 / height,
                                     transform=fig.transFigure, fill=False, ec='black', lw=0.6))
            for q, (label, key) in enumerate((('αD', 'aD'), ('αD + direction', 'dir'),
                                              ('αD + neighborhood inclusion', 'ni'),
                                              ('αD + neighborhood incl. + direction', 'both'),
                                              ('Method (diffusion vs ASP)', 'asp'))):
                fig.text((lx + 1.5) / width, (ly - 4.6 - 3.1 * q) / height, label, fontsize=5, va='top', ha='left',
                         color=block_colors[key])
        print_similarity_summary(screen_label[screen], corr, metric_order, len(units))
    cax = box(176.0, 26.0, 1.6, 40.0)
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    bar.set_ticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    bar.outline.set_linewidth(0.4); bar.ax.tick_params(width=0.4, length=1.5, pad=1)
    bar.set_label('Spearman ρ between metrics', fontsize=5.5, labelpad=2)
    ps.save(fig, os.path.join(out_dir, 'S_dist_dist_corr_hm')); plt.close(fig)


def print_similarity_summary(screen, corr, metric_order, n_units):
    """the five comparisons the text quotes; printed rather than written, since nothing reads a file of them"""
    diffusion = metric_order[:36]
    upper = np.triu_indices(36, 1)
    same_row = [corr.loc[at_alpha(d, a), at_alpha(d, b)]
                for d in directions for i, a in enumerate(ps.diffusion_alphas) for b in ps.diffusion_alphas[i + 1:]]
    opposite = [corr.loc[at_alpha(x, a), at_alpha(y, a)]
                for x, y in (('T1_to_T2', 'T2_to_T1'), ('T1_to_N2', 'T2_to_N1'), ('N1_to_N2', 'N2_to_N1'))
                for a in ps.diffusion_alphas]
    for label, values in (('all diffusion pairs', corr.loc[diffusion, diffusion].values[upper]),
                          ('same row, different alphaD', same_row),
                          ('2->1 vs 1->2, same alphaD', opposite),
                          ('diffusion vs ASP', corr.loc[diffusion, ['ASP_nbhd', 'ASP_targs']].values.ravel()),
                          ('ASP_nbhd vs ASP_targs', [corr.loc['ASP_nbhd', 'ASP_targs']])):
        values = np.asarray(values, float)
        print('%-8s %-28s n %4d  median %.2f  min %.2f  max %.2f  (%d pairs)'
              % (screen, label, len(values), np.median(values), values.min(), values.max(), n_units), flush=True)


def main():
    repo = os.path.join(here, '..', '..', '..')
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--analysis_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure5'))
    parser.add_argument('--dist_dir', metavar='dir', default=os.path.join(repo, 'results', 'distances'))
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(ps.fig_root, 'figure5'))
    args = parser.parse_args()

    ps.apply()
    os.makedirs(args.out_dir, exist_ok=True)
    for section in args.sections:
        if section == 'partials':
            partials(args.analysis_dir, args.out_dir)
        elif section == 'ranks':
            ranks(args.analysis_dir, args.out_dir)
        elif section == 'feature_effects':
            feature_effects(args.analysis_dir, args.out_dir)
        elif section == 'identity_partial':
            identity_partial(args.analysis_dir, args.out_dir)
        elif section == 'metric_similarity':
            metric_similarity(args.data_dir, args.dist_dir, args.out_dir)
        elif section == 'dti_source':
            dti_source(args.analysis_dir, args.out_dir)
        elif section == 'dti_stepwise':
            dti_stepwise(args.analysis_dir, args.out_dir)
        elif section == 'expression':
            expression(args.analysis_dir, args.out_dir)
        elif section == 'expression_supplement':
            expression_supplement(args.analysis_dir, args.out_dir)
        print(section, 'done', flush=True)


if __name__ == '__main__':
    main()
