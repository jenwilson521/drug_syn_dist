"""
Figure 3 panels and its supplementary figure, from fig3_analyses.py (analysis_dir) and calc_null_correlations.py (null_dir).
Sections run with --sections (default all). File names keep the current panel letters.

null_grid (fig3A): 38-metric grid of z = (observed rho - null mean) / null sd against the degree-matched null, cell lines
    pooled; one sequential scale, darker = observed further below the null. The reference metric's cell is outlined.
null_violins (fig3B): the reference metric's 1,000 null correlations per cell line and pooled, as violins, with the observed
    rho as a black bar and the two-sided empirical P above.
leave_one_out (fig3C): pooled rho with its bootstrap CI for all the data, with each cell line left out, and with all the drugs
    of each pathway left out; the right column gives the combinations remaining.
viability_gradient (fig3D): rho per quintile of the pair's average single-drug viability, pooled with CIs and per cell line.
supp_viability_gradient (S_dream_viability_gradient): A combinations per cell line and quintile, B-F the five binning variants,
    G synergy and distance distributions per quintile.

Run: python fig3_plots.py

Options:
    --sections name [name ...]  null_grid, null_violins, leave_one_out, viability_gradient, supp_viability_gradient
                                (default all)
    --analysis_dir dir          fig3_analyses.py outputs in dir instead of results/figure3/
    --null_dir dir              calc_null_correlations.py outputs in dir instead of results/null_correlations/DREAM/
    --out_dir dir               save the figures in dir instead of results/figures/figure3/
"""
import os, sys, argparse
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.ticker import MultipleLocator
from scipy.stats import gaussian_kde

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
import plot_style as ps

reference = 'T2_to_N1@0.75'
cell_lines = ['BT-20', 'BT-474', 'CAMA-1', 'MCF7', 'MDA-MB-157']
section_names = ['null_grid', 'null_violins', 'leave_one_out', 'viability_gradient', 'supp_viability_gradient']
#the supplement's five binning variants: analysis name -> panel position, letter, title and x label
variant_panels = {'quartiles': (75, 122, 'B', 'Quartiles', 'Average single-drug viability'),
                  'deciles': (136, 122, 'C', 'Deciles', 'Average single-drug viability'),
                  'IC50 reached by both drugs': (14, 66, 'D', 'Quintiles, IC50 reached by both drugs', 'Average single-drug viability'),
                  'more effective drug': (75, 66, 'E', 'Quintiles of the more effective drug', 'Viability of the more effective drug'),
                  'less effective drug': (136, 66, 'F', 'Quintiles of the less effective drug', 'Viability of the less effective drug')}


def null_tables(null_dir):
    """the degree-matched null summary and the reference metric's null draws, per cell line and pooled"""
    summary = pd.read_csv(os.path.join(null_dir, 'null_summary.csv'))
    draws = pd.read_csv(os.path.join(null_dir, 'null_draws_reference.csv'))
    group_name = lambda g: g.replace('line: ', '')
    summary = summary[(summary.stratum == 'all') & summary.group.isin(['pooled'] + ['line: ' + cl for cl in cell_lines])].copy()
    draws = draws[(draws.stratum == 'all') & (draws.metric == reference)].copy()
    summary['group'] = summary.group.map(group_name); draws['group'] = draws.group.map(group_name)
    return summary, draws


def observed_rho(analysis_dir):
    """pooled rho and bootstrap CI over the synergistic combinations, for the reference metric"""
    subsets = pd.read_csv(os.path.join(analysis_dir, 'synergy_subsets.csv'))
    return subsets[(subsets.metric == reference) & (subsets.subset == 'synergistic')].iloc[0]


def null_grid(analysis_dir, null_dir, out_dir):
    summary, _ = null_tables(null_dir)
    pooled = summary[summary.group == 'pooled'].set_index('metric')
    zmap = LinearSegmentedColormap.from_list('dream_blue_r', ['#0b3a73', ps.screen_colors['DREAM'], '#b9dcff', '#ffffff'])
    znorm = Normalize(vmin=float(np.floor(summary.z.min())), vmax=0)
    value = lambda v: ('%.1f' % v).replace('-', '−')

    cell, x0, y0 = 6.0, 14.0, 9.0
    fig, box = ps.new_figure(90.0, 58.0)
    ps.metric_grid(fig, box, pooled.z.to_dict(), zmap, znorm, value, x0=x0, y0=y0, cell=cell, white_below=0.4,
                   title='Cell lines pooled', title_size=6.5, title_weight='normal', outline=reference)
    ticks = list(range(int(znorm.vmin), 1))
    bar = ps.grid_colorbar(fig, box, x0 + 6 * cell + 0.6 + cell + 13.5, 12.0, 6 * cell - 6.0, zmap, znorm, ticks,
                           [str(t).replace('-', '−') for t in ticks], 'z-score', label_size=ps.fs_tick)
    bar.ax.text(5.2, 0.5, '(observed − null mean) / null SD', transform=bar.ax.transAxes, rotation=90, ha='left',
                va='center', fontsize=5)
    ps.save(fig, os.path.join(out_dir, 'fig3A_null_grid'), trim=False); plt.close(fig)


def null_violins(analysis_dir, null_dir, out_dir):
    summary, draws = null_tables(null_dir)
    summary = summary[summary.metric == reference].set_index('group')
    order = cell_lines + ['pooled']
    label = {'pooled': 'Pooled'}
    dream, light = ps.screen_colors['DREAM'], ps.screen_light['DREAM']
    p_text = lambda row: ('$\\it{P}$ ≤ %.3f' if row.p_two_sided <= 2.5 / (row.n_null + 1) else '$\\it{P}$ = %.3f') % row.p_two_sided

    #main: one violin per cell line and pooled, observed rho as a black bar
    width, height = 92.0, 58.0
    fig = plt.figure(figsize=ps.mm(width, height)); ax = fig.add_axes([14 / width, 12 / height, 74 / width, 38 / height])
    ylo, yhi = -0.45, 0.45
    positions = [0, 1, 2, 3, 4, 5.4]                               # gap before pooled
    for x, group in zip(positions, order):
        null_rho = draws[draws.group == group].rho.values; row = summary.loc[group]; pooled = group == 'pooled'
        ys = np.linspace(null_rho.min(), null_rho.max(), 300)
        density = gaussian_kde(null_rho)(ys); density = density / density.max() * 0.36
        ax.fill_betweenx(ys, x - density, x + density, color=dream if pooled else light, alpha=0.35 if pooled else 0.55, lw=0)
        for side in (-1, 1):
            ax.plot(x + side * density, ys, color=dream, lw=0.6 if pooled else 0.4)
        ax.plot([x - 0.3, x + 0.3], [row.r_real] * 2, color='black', lw=1.2, zorder=4)
        ax.text(x, yhi - 0.01, p_text(row), ha='center', va='top', fontsize=5)
    ax.axhline(0, color='#999999', lw=0.4, ls=(0, (2, 2)), zorder=0)
    for boundary in (0.5, 1.5, 2.5, 3.5):
        ax.axvline(boundary, color='#dddddd', lw=0.4, zorder=0)
    ax.axvline(4.7, color='#999999', lw=0.5, zorder=0)             # cell lines | pooled
    ax.set_xlim(-0.6, positions[-1] + 0.6); ax.set_ylim(ylo, yhi); ax.set_xticks(positions)
    ax.set_xticklabels(['%s\n$\\it{n}$ = %d' % (label.get(g, g), summary.loc[g].n_units) for g in order], fontsize=5)
    ax.get_xticklabels()[-1].set_fontweight('bold')
    ax.tick_params(axis='x', length=0, pad=2)
    ax.yaxis.set_major_locator(MultipleLocator(0.2))
    ax.set_yticklabels([('%.1f' % t).replace('-', '−') if abs(t) > 1e-9 else '0' for t in ax.get_yticks()])
    ax.set_ylabel('Spearman ρ, ' + ps.ref_label, labelpad=1.5)
    ax.legend(handles=[plt.Line2D([], [], color='black', lw=1.2, label='Observed'),
                       plt.Rectangle((0, 0), 1, 1, fc=light, ec=dream, lw=0.4, alpha=0.8,
                                     label='Degree-matched null (1,000 randomizations)')],
              loc='lower left', bbox_to_anchor=(0.0, 0.995), ncol=2, fontsize=5, handlelength=1.4, columnspacing=1.2,
              frameon=False, borderaxespad=0)
    ps.save(fig, os.path.join(out_dir, 'fig3B_null_violins'), trim=False); plt.close(fig)



def leave_one_out(analysis_dir, null_dir, out_dir):
    all_data = observed_rho(analysis_dir)
    lines = pd.read_csv(os.path.join(analysis_dir, 'cell_lines.csv'))
    lines = lines[lines.unit.str.startswith('without ') & (lines.metric == reference)].copy()
    lines['label'] = '−' + lines.unit.str.replace('without ', '', regex=False)
    lines = lines.sort_values('rho')
    pathways = pd.read_csv(os.path.join(analysis_dir, 'leave_one_pathway_out.csv'))
    pathways = pathways[pathways.metric == reference].sort_values(['n_drugs_removed', 'n_units'], ascending=[False, True]).copy()
    pathway_name = {'Cell Cycle': 'Cell cycle', 'DNA Damage Response': 'DNA damage response', 'other': 'Other'}
    pathways['label'] = ['−%s (%d)' % (pathway_name.get(p, p), n) for p, n in zip(pathways.pathway, pathways.n_drugs_removed)]
    all_row = pd.DataFrame([dict(label='All lines and pathways', rho=all_data.rho, lo=all_data.lo, hi=all_data.hi,
                                 n_units=all_data.n_units)])
    groups = [(None, all_row, ps.pooled_color), ('Leave-one-line-out', lines, ps.line_neutral),
              ('Leave-one-pathway-out (n drugs)', pathways, '#555555')]

    width, height = 88.0, 72.0
    fig = plt.figure(figsize=ps.mm(width, height))
    ax = fig.add_axes([36 / width, 12 / height, 43 / width, 57 / height])
    header = ax.get_yaxis_transform() + mtransforms.ScaledTranslation(-2.5 / 72, 0, fig.dpi_scale_trans)
    right = mtransforms.blended_transform_factory(fig.transFigure, ax.transData)
    y, ticks, tick_labels = 0, [], []
    for name, table, color in groups:
        if name:
            y += 0.6
            ax.text(0, y, name, fontsize=5.5, fontweight='bold', va='center', ha='right', transform=header)
            y += 1
        for _, row in table.iterrows():
            ax.plot([row.lo, row.hi], [y, y], color=color, lw=0.9, solid_capstyle='round')
            ax.plot(row.rho, y, 'o', color=color, ms=2.8, mec='white', mew=0.3, zorder=3)
            ax.text(84 / width, y, '%.0f' % (100 * row.n_units / all_data.n_units), fontsize=5, color='#555555', va='center',
                    ha='right', transform=right)
            ticks.append(y); tick_labels.append(row.label); y += 1
    ax.text(84 / width, -1.9, 'Combinations\nremaining (%)', fontsize=5, color='#555555', va='center', ha='right',
            transform=right, linespacing=1.0)
    ax.axvline(all_data.rho, color='#bbbbbb', lw=0.6, zorder=0); ax.axvline(0, color='#999999', lw=0.5, ls=':')
    ax.set_yticks(ticks); ax.set_yticklabels(tick_labels, fontsize=5); ax.tick_params(axis='y', length=0, pad=2.5)
    ax.set_ylim(y - 0.4, -2.6)
    ax.spines['left'].set_visible(False)
    ax.set_xlabel('Pooled Spearman ρ, ' + ps.ref_label + '\n(95% bootstrap CI)', labelpad=1.5)
    ax.set_xlim(-0.45, 0.1)
    ps.save(fig, os.path.join(out_dir, 'fig3C_leave_one_out'), trim=False); plt.close(fig)


def gradient_tables(analysis_dir):
    """the quintile gradient, its per-line estimates and the first - last difference, for the reference metric"""
    bins = pd.read_csv(os.path.join(analysis_dir, 'viability_gradient.csv'))
    bins = bins[bins.metric == reference].sort_values('bin')
    per_line = pd.read_csv(os.path.join(analysis_dir, 'viability_gradient_per_line.csv'))
    per_line = per_line[per_line.metric == reference]
    differences = pd.read_csv(os.path.join(analysis_dir, 'viability_gradient_differences.csv'))
    difference = differences[(differences.metric == reference) & (differences.variant == 'quintiles of average viability')].iloc[0]
    return bins, per_line, difference


def viability_gradient(analysis_dir, null_dir, out_dir):
    bins, per_line, difference = gradient_tables(analysis_dir)
    line_colors = ps.dream_line_colors
    pooled_color = ps.pooled_color
    bin_median = bins.set_index('bin').response_median

    width, height = 92.0, 72.0
    fig = plt.figure(figsize=ps.mm(width, height))
    ax = fig.add_axes([14 / width, 13 / height, 58 / width, 56 / height])
    ax.set_axisbelow(True); ax.grid(axis='y', color='#e3e3e3', lw=0.4)
    for cl, color in line_colors.items():
        line = per_line[(per_line.cl == cl) & per_line.rho.notna()].sort_values('bin')
        ax.plot(line.bin.map(bin_median), line.rho, '-o', color=color, lw=0.9, ms=2.4, mec='white', mew=0.25, zorder=2, alpha=0.6)
    ax.plot(bins.response_median, bins.rho, '-', color=pooled_color, lw=1.3, zorder=4)
    ax.errorbar(bins.response_median, bins.rho, yerr=[bins.rho - bins.lo, bins.hi - bins.rho], fmt='o', color=pooled_color,
                ms=3.4, elinewidth=0.9, capsize=0, mec='white', mew=0.3, zorder=5)
    ax.axhline(0, color='#999999', lw=0.5, ls=':')
    ax.set_xlabel('Average single-drug viability (%, quintile median)\n← more cell killing', labelpad=1.5)
    ax.set_ylabel('Spearman ρ, ' + ps.ref_label, labelpad=2)
    ax.set_xlim(20, 100); ax.set_ylim(-0.7, 0.45)
    ax.set_xticks(bins.response_median.tolist())
    ax.set_xticklabels(['Q%d\n%.0f' % (b, m) for b, m in zip(bins.bin, bins.response_median)])
    ax.text(0.02, 0.98, 'Q1 − Q5: %s [%s, %s]' % tuple(('%.2f' % v).replace('-', '−')
            for v in (difference.difference, difference.lo, difference.hi)),
            transform=ax.transAxes, va='top', fontsize=5, color=pooled_color)
    for i, (label, color) in enumerate(list(line_colors.items()) + [('Pooled', pooled_color)]):
        fig.text(74.0 / width, (60.0 - i * 3.2 - (0.6 if label == 'Pooled' else 0)) / height, '— ' + label, fontsize=5,
                 color=color, va='top', fontweight='bold' if label == 'Pooled' else 'normal')
    ps.save(fig, os.path.join(out_dir, 'fig3D_viability_gradient'), trim=False); plt.close(fig)


def supp_viability_gradient(analysis_dir, null_dir, out_dir):
    bins, per_line, _ = gradient_tables(analysis_dir)
    variants = pd.read_csv(os.path.join(analysis_dir, 'viability_gradient_variants.csv'))
    variants = variants[variants.metric == reference]
    differences = pd.read_csv(os.path.join(analysis_dir, 'viability_gradient_differences.csv'))
    differences = differences[differences.metric == reference].set_index('variant')
    pairs = pd.read_csv(os.path.join(analysis_dir, 'viability_gradient_pairs.csv'))
    pooled_color, line_colors = ps.pooled_color, ps.dream_line_colors
    pairs_per_variant = variants.groupby('variant').n_pairs.sum()

    width, height = 183.0, 168.0
    fig = plt.figure(figsize=ps.mm(width, height))
    letter = lambda x, y, text: fig.text(x / width, y / height, text, fontsize=8, fontweight='bold', ha='left', va='bottom')

    #A: combinations per cell line and quintile
    x0, y0, row_h = 8.0, 148.0, 3.0
    columns = [x0, x0 + 16.5] + [x0 + 16.5 + 4.0 * k for k in range(1, 5)]
    fig.text(x0 / width, (y0 + 4.6) / height, 'Combinations ($\\it{n}$)', fontsize=5, fontweight='bold', va='bottom')
    for k in range(5):
        fig.text((columns[k + 1] + 1.8) / width, (y0 + 1.2) / height, 'Q%d' % (k + 1), fontsize=5, ha='right', va='bottom',
                 color='#555555')
    table_rows = [(cl, color, per_line[per_line.cl == cl].sort_values('bin').n_pairs.tolist()) for cl, color in line_colors.items()]
    table_rows.append(('Pooled', pooled_color, bins.n_pairs.tolist()))
    for i, (label, color, counts) in enumerate(table_rows):
        y = y0 - i * row_h - (0.6 if label == 'Pooled' else 0)
        weight = 'bold' if label == 'Pooled' else 'normal'
        fig.text(x0 / width, y / height, '— ' + label, fontsize=5, color=color, va='top', fontweight=weight)
        for k, count in enumerate(counts):
            fig.text((columns[k + 1] + 1.8) / width, y / height, '%d' % count, fontsize=5, ha='right', va='top',
                     color='#333333', fontweight=weight)
    rule_x = columns[1] - 2.7
    fig.add_artist(plt.Line2D([rule_x / width] * 2, [(y0 - 5 * row_h - 3.0) / height, (y0 + 3.8) / height], color='#333333', lw=0.9))
    fig.add_artist(plt.Line2D([x0 / width, (columns[-1] + 2.2) / width], [(y0 + 0.8) / height] * 2, color='#333333', lw=0.9))
    fig.add_artist(plt.Line2D([x0 / width, (columns[-1] + 2.2) / width], [(y0 - 5 * row_h + 0.2) / height] * 2, color='#999999', lw=0.4))
    letter(1, 162, 'A')

    #B-F: the binning variants, pooled rho with CIs per bin
    for variant, (x, y, text, title, x_label) in variant_panels.items():
        variant_bins = variants[variants.variant == variant].sort_values('bin')
        difference = differences.loc[variant]; n_bins = len(variant_bins)
        prefix = 'D' if n_bins == 10 else 'Q'
        ax = fig.add_axes([x / width, y / height, 44 / width, 36 / height])
        ax.set_axisbelow(True); ax.grid(axis='y', color='#e3e3e3', lw=0.4)
        xs = np.arange(n_bins)
        ax.plot(xs, variant_bins.rho, '-', color=pooled_color, lw=1.1, zorder=4)
        ax.errorbar(xs, variant_bins.rho, yerr=[variant_bins.rho - variant_bins.lo, variant_bins.hi - variant_bins.rho],
                    fmt='o', color=pooled_color, ms=2.8, elinewidth=0.8, capsize=0, mec='white', mew=0.3, zorder=5)
        for x_bin, count in zip(xs, variant_bins.n_pairs):
            ax.text(x_bin, -0.93, '%d' % count, ha='center', va='bottom', fontsize=5, color='#555555')
        ax.axhline(0, color='#999999', lw=0.5, ls=':')
        ax.set_xticks(xs)
        ax.set_xticklabels(['%s%d\n%.0f' % (prefix, b, m) for b, m in zip(variant_bins.bin, variant_bins.response_median)])
        ax.set_xlim(-0.6, n_bins - 0.4); ax.set_ylim(-0.95, 0.5)
        if variant == 'IC50 reached by both drugs':
            title = '%s\n($\\it{n}$ = %d of %d)' % (title, pairs_per_variant[variant], pairs_per_variant.max())
        ax.set_title(title, fontsize=6, pad=3)
        ax.text(0.03, 0.97, '%s1 − %s%d: %s [%s, %s]' % ((prefix, prefix, n_bins) + tuple(('%.2f' % v).replace('-', '−')
                for v in (difference.difference, difference.lo, difference.hi))),
                transform=ax.transAxes, va='top', fontsize=5, color=pooled_color)
        ax.set_xlabel(x_label + ' (%, bin median)\n← more cell killing', labelpad=1.5)
        if text in ('B', 'D'):                                     # first panel of each row
            ax.set_ylabel('Spearman ρ, ' + ps.ref_label, labelpad=2)
        letter(x - 13, y + 40, text)

    #G: synergy and distance distributions per quintile
    boxes = [('All', pairs, pooled_color)] + [('Q%d' % k, pairs[pairs.bin == k], ps.line_neutral) for k in range(1, 6)]
    positions = [0] + [k + 0.5 for k in range(1, 6)]               # gap after the All box
    for column, label, x in (('s', 'Synergy', 14.0), (reference, 'Distance, ' + ps.ref_label, 75.0)):
        ax = fig.add_axes([x / width, 10 / height, 44 / width, 28 / height])
        for (name, group, color), position in zip(boxes, positions):
            p5, p25, p50, p75, p95 = np.percentile(group[column], [5, 25, 50, 75, 95])
            ax.plot([position, position], [p5, p95], color=color, lw=0.7, zorder=2)
            ax.add_patch(plt.Rectangle((position - 0.3, p25), 0.6, p75 - p25, fc=color, ec=color, lw=0.5, zorder=3))
            ax.plot([position - 0.3, position + 0.3], [p50] * 2, color='white', lw=0.9, zorder=4)
        ax.set_xlim(-0.6, positions[-1] + 0.6); ax.set_xticks(positions); ax.set_xticklabels([b[0] for b in boxes])
        ax.tick_params(axis='x', length=0, pad=2)
        ax.spines['bottom'].set_visible(False)
        ax.set_ylabel(label, labelpad=1.5)
        if column == 's':
            ax.set_ylim(0, 60); ax.yaxis.set_major_locator(MultipleLocator(20)); ax.yaxis.set_minor_locator(MultipleLocator(10))
        else:
            ax.yaxis.set_major_locator(MultipleLocator(2)); ax.yaxis.set_minor_locator(MultipleLocator(1))
        ax.tick_params(axis='y', which='minor', length=1.5, width=0.5)
        ax.get_xticklabels()[0].set_color(pooled_color); ax.get_xticklabels()[0].set_fontweight('bold')
    letter(1, 42, 'G')
    ps.save(fig, os.path.join(out_dir, 'S_dream_viability_gradient'), trim=False); plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--analysis_dir', metavar='dir', default=os.path.join(ps.repo, 'results', 'figure3'))
    parser.add_argument('--null_dir', metavar='dir', default=os.path.join(ps.repo, 'results', 'null_correlations', 'DREAM'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(ps.fig_root, 'figure3'))
    args = parser.parse_args()
    ps.apply()
    os.makedirs(args.out_dir, exist_ok=True)
    for section in section_names:
        if section in args.sections:
            globals()[section](args.analysis_dir, args.null_dir, args.out_dir)


if __name__ == '__main__':
    main()
