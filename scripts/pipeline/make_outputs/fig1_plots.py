"""
Figure 1 panels and supplementary figures, from the outputs of fig1_analyses.py. Sections run with --sections (default all).

sp_histogram: supplement, shortest-path lengths of random protein pairs (fig1_analyses.py sp_through_ubc; disconnected pairs
    dropped). Side-by-side bars per step, interactome pairs = pale yellow of the network schematics, druggable pairs = red of the
    same gradient; y = number of pairs; x cut at 8 steps (longer paths are < 1% of pairs); dashed line = median (3 steps for both).

neighborhoods: supplement, how the PageRank-Nibble neighborhoods used throughout the paper compare with each target's
    immediate interactome neighbors (distances/neighborhoods/summarize_neighborhoods.py). Size (A, C) and conductance (B, D)
    of both neighborhood kinds, the genetic interaction screen above and DREAM below, with the median per-target change
    written inside the PRN panel; E and F follow the medians across the restart probability.

Run: python fig1_plots.py

Options:
    --sections name [name ...]  sp_histogram, neighborhoods (default all)
    --analysis_dir dir          fig1_analyses.py outputs in dir instead of results/figure1/
    --neighborhood_dir dir      summarize_neighborhoods.py outputs in dir instead of results/neighborhoods/summary/
    --out_dir dir               save the figures in dir instead of results/figures/figure1/
"""
import os, sys, argparse
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
import plot_style as ps

section_names = ['sp_histogram', 'neighborhoods']
screen_title = {'GI': 'Genetic interaction screen', 'DREAM': 'DREAM'}


def sp_histogram(analysis_dir, out_dir, max_steps=8):
    pair_df = pd.read_csv(os.path.join(analysis_dir, 'sp_random_pairs.csv'))
    pair_df = pair_df[np.isfinite(pair_df.sp)]
    backgrounds = (('interactome', '#FFEC9D', 'Random protein pairs'), ('druggable', '#8D0026', 'Random druggable protein pairs'))
    median = {bg: np.median(pair_df.sp[pair_df.background == bg]) for bg, _, _ in backgrounds}
    for bg, _, _ in backgrounds:
        sp = pair_df.sp[pair_df.background == bg]
        print('%-11s n %d, median %g, beyond %d steps %.2f%%' % (bg, len(sp), median[bg], max_steps, 100 * (sp > max_steps).mean()))

    height, bottom, axis_h, left, axis_w = 40.0, 15.0, 22.0, 11.0, 44.0      # mm
    width = left + axis_w + 2.0
    fig = plt.figure(figsize=ps.mm(width, height)); ax = fig.add_axes([left / width, bottom / height, axis_w / width, axis_h / height])
    bar_w, steps = 0.38, np.arange(1, max_steps + 1)
    for k, (bg, color, label) in enumerate(backgrounds):
        sp = pair_df.sp[pair_df.background == bg].values
        ax.bar(steps + (k - 0.5) * bar_w, [(sp == s).sum() for s in steps], width=bar_w, color=color, edgecolor='black', lw=0.3,
               label='%s (n = %s)' % (label, format(len(sp), ',')), zorder=2)
    for m in sorted(set(median.values())):                                  # one line when both medians are equal
        ax.axvline(m, color='#BDBDBD', lw=0.8, ls=(0, (2.5, 1.5)), zorder=3)
    ax.set_xlim(0.4, max_steps + 0.6); ax.set_xticks(steps)
    ax.set_xlabel('Shortest-path length (steps)', labelpad=1.5); ax.set_ylabel('Number of pairs', labelpad=2)
    ax.tick_params(axis='both', length=2, pad=1.5)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda t, _: format(int(t), ',')))
    fig.legend(loc='lower left', bbox_to_anchor=(1.0 / width, 0.8 / height), ncol=1, fontsize=ps.fs_annot, handlelength=1.0, handleheight=0.8,
               handletextpad=0.4, labelspacing=0.3, frameon=False, borderaxespad=0, borderpad=0)
    ps.save(fig, os.path.join(out_dir, 'S_sp_dist_rand_pairs'), trim=False); plt.close(fig)


def neighborhoods(neighborhood_dir, out_dir):
    """supplement: first-neighbor against PageRank-Nibble neighborhoods, their size (A, C) and conductance (B, D), and the
       medians across the restart probability (E, F); one row of panels per screen"""
    per_target = pd.read_csv(os.path.join(neighborhood_dir, 'neighborhoods_per_target.csv'))
    per_alpha = pd.read_csv(os.path.join(neighborhood_dir, 'neighborhoods_per_alpha.csv'))
    dark = {'GI': '#cc5500', 'DREAM': ps.screen_colors['DREAM']}
    light = {'GI': '#f3c9a0', 'DREAM': ps.screen_light['DREAM']}
    width, height = 183.0, 158.0
    fig, box = ps.new_figure(width, height)
    axis_w, axis_h, x_first, x_prn, x_alpha, alpha_w = 42.0, 22.0, 14.0, 66.0, 132.0, 44.0
    size_row = {'GI': 121.0, 'DREAM': 44.0}                                 # the conductance row sits 34 mm below
    for x0, label in ((x_first, 'First-neighbor neighborhoods'), (x_prn, 'PageRank-Nibble (PRN) neighborhoods')):
        fig.text((x0 + axis_w / 2) / width, (size_row['GI'] + axis_h + 9.0) / height, label, fontsize=ps.fs_header,
                 fontweight='bold', ha='center', va='bottom')
    for screen in ('GI', 'DREAM'):
        rows = per_target[per_target.screen == screen]
        y_size = size_row[screen]
        for row, (y0, kind) in enumerate(((y_size, 'size'), (y_size - 34.0, 'cond'))):
            is_size = kind == 'size'
            bins = np.arange(0, 510, 10) if is_size else np.linspace(0, 1, 26)
            color = dark[screen] if is_size else light[screen]
            axes = []
            for k, (x0, which) in enumerate(((x_first, 'firstn'), (x_prn, 'prn'))):
                ax = box(x0, y0, axis_w, axis_h)
                values = rows['%s_%s' % (kind, which)].values
                ax.hist(np.clip(values, 0, bins[-1] - 1e-9), bins=bins, color=color, edgecolor='white', lw=0.3)
                median = np.median(values)
                ax.axvline(median, color='#333333', lw=0.7, ls=(0, (2, 1.5)))
                #the size median is labeled to the right of its line, the conductance median to the left
                ax.annotate('Median = %s' % (('%g' % median) if is_size else ('%.2f' % median)), xy=(median, 1.0),
                            xycoords=ax.get_xaxis_transform(), xytext=(3 if is_size else -3, 0), textcoords='offset points',
                            ha='left' if is_size else 'right', va='top', fontsize=ps.fs_annot)
                ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
                ax.set_xlim(bins[0], bins[-1])
                ax.set_xlabel('Neighborhood size' if is_size else 'Neighborhood conductance', labelpad=1.5)
                if k == 0:
                    ax.set_ylabel('Number of targets' if screen == 'DREAM' else 'Number of genes', labelpad=1.5)
                    if row == 0:
                        ax.set_title('%s ($\\it{n}$ = %d)' % (screen_title[screen], len(rows)), loc='left',
                                     fontsize=ps.fs_header, fontweight='bold', pad=6)
                axes.append(ax)
            top = max(ax.get_ylim()[1] for ax in axes)
            for ax in axes:
                ax.set_ylim(0, top * 1.12)
            change = (rows['%s_prn' % kind] / rows['%s_firstn' % kind]).median() - 1
            wording = ('smaller' if change < 0 else 'larger') if is_size else ('more\ncompact' if change < 0 else 'less\ncompact')
            axes[1].text(0.98, 0.72, '%d%% %s\nper target' % (round(abs(100 * change)), wording), transform=axes[1].transAxes,
                         fontsize=ps.fs_annot, ha='right', va='center', linespacing=1.1)
            fig.text(2.0 / width, (y0 + axis_h + 3.0) / height, 'ABCD'[(0 if screen == 'GI' else 2) + row], fontsize=8,
                     fontweight='bold', ha='left', va='bottom')
        #E / F: the medians across the restart probability, stacked to line up with the size and conductance rows
        alpha_rows = per_alpha[per_alpha.screen == screen]
        for ax, column, color, label in ((box(x_alpha, y_size, alpha_w, axis_h), 'median_size', dark[screen], 'Median PRN size'),
                                         (box(x_alpha, y_size - 34.0, alpha_w, axis_h), 'median_cond', light[screen],
                                          'Median PRN conductance')):
            ax.plot(alpha_rows.alpha, alpha_rows[column], '-o', color=color, ms=2.2, lw=0.8,
                    mec='white' if color == dark[screen] else color, mew=0.3)
            ax.set_ylabel(label, labelpad=1.5)
            ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
            ax.set_xlim(0, 0.78); ax.set_xticks([0, 0.15, 0.3, 0.45, 0.6, 0.75])
            ax.set_xticklabels(['0', '0.15', '0.30', '0.45', '0.60', '0.75'])
            ax.set_xlabel('PRN restart probability (\u03b1)', labelpad=1.5)
        fig.text((x_alpha - 14.0) / width, (y_size + axis_h + 3.0) / height, 'E' if screen == 'GI' else 'F', fontsize=8,
                 fontweight='bold', ha='left', va='bottom')
    ps.save(fig, os.path.join(out_dir, 'S_neighborhoods')); plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--analysis_dir', metavar='dir', default=os.path.join(ps.repo, 'results', 'figure1'))
    parser.add_argument('--neighborhood_dir', metavar='dir',
                        default=os.path.join(ps.repo, 'results', 'neighborhoods', 'summary'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(ps.fig_root, 'figure1'))
    args = parser.parse_args()
    ps.apply()
    os.makedirs(args.out_dir, exist_ok=True)
    if 'sp_histogram' in args.sections:
        sp_histogram(args.analysis_dir, args.out_dir)
    if 'neighborhoods' in args.sections:
        neighborhoods(args.neighborhood_dir, args.out_dir)


if __name__ == '__main__':
    main()
