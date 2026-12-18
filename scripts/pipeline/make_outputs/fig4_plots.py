"""
Figure 4 panels and its supplementary figures, from fig4_analyses.py (analysis_dir), calc_null_correlations.py and
calc_class_direction_null.py (null_dir/<screen>/) and the Figure 3 outputs (dream_dir, for the DREAM columns).
Sections run with --sections (default all). File names keep the current panel letters.

drug_classes (fig4A): drugs entering the analysis per class, one axes per screen.
single_agent (fig4B): single-drug response at the drug's top combination concentration by class, violins per screen,
    own y axis per screen (O'Neil viability %, NCI ALMANAC percent growth); dashed line at 100 = no effect.
screen_nulls (fig4C_oneil_null, fig4D_almanac_null): the reference metric's degree-matched null per tissue and pooled as
    vertical violins, the observed rho as a black bar and the two-sided empirical P above (as Figure 3B).
orientation (fig4E_orientation): in cytotoxic x targeted combinations, the share of synergistic combinations whose
    targeted drug is T2 (so the reference metric diffuses targeted -> cytotoxic), 100% stacked bars per screen.
class_direction (fig4F_direction): the reference metric, targeted -> cytotoxic, cytotoxic -> targeted and their
    difference, with the degree-matched null as violins and the observed rho as a point.
strata (S_strata): the drug-class strata (tt, ct, cc), reference metric and ASP (neighborhood) nulls per screen.
synergy_subsets (S_synergy_subsets): all / synergistic / antagonistic correlation grids, one row per screen
    (A DREAM, B O'Neil, C NCI ALMANAC); star = the drug-level bootstrap CI excludes zero.
replication (S_oneil_replication, S_almanac_replication): A pooled and per-tissue z grids against the degree-matched
    null (dot = BH q < 0.05), B leave-one-tissue-out with bootstrap CIs.
single_drug_effects (S_single_drug_effects): A DREAM all fits vs resolved fits (low-confidence fits excluded),
    B NCI ALMANAC per screening site.
viability_gradient (S_oneil_almanac_viability_gradient): rho per quintile of the drugs' single-drug response, rows =
    activity score, columns = screen x stratum; --per_tissue adds the variant with faint per-tissue lines.

Run: python fig4_plots.py
     python fig4_plots.py --sections orientation class_direction

Options:
    --sections name [name ...]  drug_classes, single_agent, screen_nulls, orientation, class_direction, strata,
                                synergy_subsets, replication, single_drug_effects, viability_gradient (default all)
    --analysis_dir dir          fig4_analyses.py outputs in dir instead of results/figure4/
    --null_dir dir              null outputs in dir/<screen>/ instead of results/null_correlations/
    --dream_dir dir             Figure 3 outputs in dir instead of results/figure3/
    --out_dir dir               save the figures in dir instead of results/figures/figure4/
    --per_tissue                also write the per-tissue variant of the viability gradient
"""
import os, sys, argparse
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.ticker import MultipleLocator
from scipy.stats import gaussian_kde

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
import plot_style as ps
from load_inputs import dream_cytotoxic_drugs

reference = 'T2_to_N1@0.75'
screen_names = ['ONeil', 'NCI_ALMANAC']
section_names = ['drug_classes', 'single_agent', 'screen_nulls', 'orientation', 'class_direction', 'strata',
                 'synergy_subsets', 'replication', 'single_drug_effects', 'viability_gradient']
#plot_style colour keys and the names shown to a reader ('NCI' in every ALMANAC label)
color_key = {'DREAM': 'DREAM', 'ONeil': "O'Neil", 'NCI_ALMANAC': 'ALMANAC'}
screen_label = {'DREAM': 'DREAM', 'ONeil': "O'Neil", 'NCI_ALMANAC': 'NCI ALMANAC'}
response_label = {'DREAM': 'Viability (%)', 'ONeil': 'Viability (%)', 'NCI_ALMANAC': 'Percent growth (%)'}
drug_classes = [('targeted', 'Targeted'), ('cytotoxic', 'Cytotoxic'), ('other', 'Other')]
strata_labels = [('tt', 'Targeted ×\ntargeted'), ('ct', 'Cytotoxic ×\ntargeted'), ('cc', 'Cytotoxic ×\ncytotoxic')]

short = lambda tissue: tissue.replace(' Cancer', '').replace('Non-Small Cell Lung', 'NSCLC')
fmt2 = lambda v: ('%.2f' % v).replace('0.', '.').replace('-.', '−.')
fmt1 = lambda v: ('%.1f' % v).replace('-', '−')
minus = lambda v: ('%.2f' % v).replace('-', '−')


def p_text(p, n_null):
    """P at the resolution the number of randomizations supports"""
    return ('$\\it{P}$ ≤ %.3f' % p) if p <= 2.5 / (n_null + 1) else ('$\\it{P}$ = %.3f' % p)


def class_style(screen):
    """fill and edge per drug class: targeted solid, cytotoxic the light tint, other white"""
    color, light = ps.screen_colors[color_key[screen]], ps.screen_light[color_key[screen]]
    return {'targeted': (color, color), 'cytotoxic': (light, color), 'other': ('white', color)}


def null_tables(null_dir, screen):
    """the degree-matched null summary and the reference metric's draws"""
    summary = pd.read_csv(os.path.join(null_dir, screen, 'null_summary.csv'))
    draws = pd.read_csv(os.path.join(null_dir, screen, 'null_draws_reference.csv'))
    return summary, draws


#----- fig4A / fig4B: the screens' drugs and their single-drug response -----
def drug_classes_panel(analysis_dir, out_dir):
    drugs = pd.read_csv(os.path.join(analysis_dir, 'drugs.csv'))
    width, height = 75.0, 40.0
    fig, box = ps.new_figure(width, height)
    for i, screen in enumerate(screen_names):
        ax = box(12.0 + i * 33.0, 10.0, 27.0, 24.0)
        kept = drugs[(drugs.screen == screen) & drugs.in_analysis]
        style = class_style(screen)
        for j, (key, _) in enumerate(drug_classes):
            n = int((kept.drug_class == key).sum())
            ax.bar(j, n, width=0.7, color=style[key][0], edgecolor='black', lw=0.5)
            ax.text(j, n + 1, str(n), ha='center', va='bottom', fontsize=ps.fs_annot)
        ax.set_xticks(range(len(drug_classes)))
        ax.set_xticklabels([t for _, t in drug_classes], rotation=40, ha='right', rotation_mode='anchor')
        ax.set_ylim(0, max(45, kept.drug_class.value_counts().max() * 1.2))
        ax.tick_params(axis='x', length=0)
        if i == 0:
            ax.set_ylabel('Drugs', labelpad=1.5)
        ax.set_title(screen_label[screen], fontsize=ps.fs_header, fontweight='bold', pad=2)
    ps.save(fig, os.path.join(out_dir, 'fig4A_drug_classes'), trim=False); plt.close(fig)


def response_violins(response, screen, site, ax, ylabel=True, title=None):
    """single-drug response by drug class; groups under 20 points are drawn as points, not a violin"""
    rows = response[(response.screen == screen) & (response.site == site) & (response.in_analysis == True)]
    present = [c for c in drug_classes if (rows.drug_class == c[0]).any()]
    style = class_style(screen)
    for j, (key, _) in enumerate(present):
        values = rows[rows.drug_class == key].response.dropna().values
        if len(values) == 0:
            continue
        fill = style[key][0]
        median = np.median(values)
        if len(values) < 20:
            jitter = np.random.default_rng(j).uniform(-0.15, 0.15, len(values))
            ax.scatter(j + jitter, values, s=6, facecolor=fill, edgecolor='black', lw=0.4, zorder=3)
            ax.plot([j - 0.2, j + 0.2], [median] * 2, color='black', lw=1.0, zorder=4)
            ax.annotate('%.0f' % median, (j + 0.22, median), xytext=(1.5, 0), textcoords='offset points',
                        ha='left', va='center', fontsize=ps.fs_annot, color='black', zorder=5)
        else:
            violin = ax.violinplot(values, positions=[j], widths=0.75, showextrema=False)
            for body in violin['bodies']:
                body.set_facecolor(fill); body.set_edgecolor('black'); body.set_linewidth(0.5); body.set_alpha(1.0)
            on_dark = key == 'targeted'
            ax.plot([j - 0.2, j + 0.2], [median] * 2, color='white' if on_dark else 'black', lw=1.0, zorder=3)
            ax.annotate('%.0f' % median, (j, median), xytext=(0, 0.3), textcoords='offset points', ha='center',
                        va='bottom', fontsize=ps.fs_annot, color='white' if on_dark else 'black', zorder=5)
        ax.text(j, 1.0, '$\\it{n}$ =\n%s' % format(len(values), ','), transform=ax.get_xaxis_transform(),
                ha='center', va='bottom', fontsize=ps.fs_annot, color='#555555', linespacing=1.0)
    ax.axhline(100, color='#999999', lw=0.5, ls=(0, (2, 2)), zorder=0)
    ax.set_xticks(range(len(present)))
    ax.set_xticklabels([t for _, t in present], rotation=40, ha='right', rotation_mode='anchor')
    ax.tick_params(axis='x', length=0)
    ax.set_xlim(-0.6, len(present) - 0.4)
    if ylabel:
        ax.set_ylabel(response_label[screen], labelpad=1.5)
    if title:
        ax.set_title(title, fontsize=ps.fs_header, fontweight='bold', pad=13)


def single_agent(analysis_dir, out_dir):
    response = pd.read_csv(os.path.join(analysis_dir, 'single_drug_response.csv'))
    width, height = 106.0, 40.0
    fig, box = ps.new_figure(width, height)
    for i, screen in enumerate(screen_names):
        response_violins(response, screen, 'pooled', box(12.0 + i * 52.0, 9.0, 40.0, 21.5), title=screen_label[screen])
    ps.save(fig, os.path.join(out_dir, 'fig4B_single_agent'), trim=False); plt.close(fig)


def dream_response_rows(dream_dir):
    """DREAM single-drug viabilities per (cell line, drug) from the Figure 3 pair table, as all fits and resolved fits"""
    pairs = pd.read_csv(os.path.join(dream_dir, 'viability_gradient_pairs.csv'))
    long = pd.concat([pairs[['cl', 'a', 'viability_a', 'low_confidence']].rename(columns={'a': 'drug', 'viability_a': 'response'}),
                      pairs[['cl', 'b', 'viability_b', 'low_confidence']].rename(columns={'b': 'drug', 'viability_b': 'response'})],
                     ignore_index=True)
    long = long.groupby(['cl', 'drug'], as_index=False).agg(response=('response', 'median'),
                                                            low_confidence=('low_confidence', 'any'))
    long['drug_class'] = np.where(long.drug.isin(dream_cytotoxic_drugs), 'cytotoxic', 'targeted')
    long['screen'] = 'DREAM'; long['in_analysis'] = True
    return pd.concat([long.assign(site='all fits'),
                      long[~long.low_confidence].assign(site='resolved fits')], ignore_index=True)


def single_drug_effects(analysis_dir, dream_dir, out_dir):
    response = pd.concat([pd.read_csv(os.path.join(analysis_dir, 'single_drug_response.csv')),
                          dream_response_rows(dream_dir)], ignore_index=True)
    sites = sorted(s for s in response[response.screen == 'NCI_ALMANAC'].site.unique() if s != 'pooled')
    width, height = 24.0 + 30.0 * len(sites), 84.0
    fig, box = ps.new_figure(width, height)
    for i, (site, title) in enumerate((('all fits', 'DREAM, all fits'), ('resolved fits', 'DREAM, resolved fits'))):
        ax = box(12.0 + i * 30.0, 51.0, 16.0, 23.0)              #two classes -> two thirds of the width
        response_violins(response, 'DREAM', site, ax, ylabel=(i == 0), title=title)
        ax.set_ylim(-5, 115)
    site_axes = []
    for i, site in enumerate(sites):
        ax = box(12.0 + i * 30.0, 7.0, 24.0, 23.0)
        response_violins(response, 'NCI_ALMANAC', site, ax, ylabel=(i == 0), title='NCI ALMANAC, site %s' % site)
        site_axes.append(ax)
    low = min(a.get_ylim()[0] for a in site_axes); high = max(a.get_ylim()[1] for a in site_axes)
    for ax in site_axes:
        ax.set_ylim(low, high)
    for letter, y in (('A', 51.0 + 23.0 + 9.0), ('B', 7.0 + 23.0 + 9.0)):
        fig.text(1.0 / width, y / height, letter, fontsize=8, fontweight='bold', ha='left', va='bottom')
    ps.save(fig, os.path.join(out_dir, 'S_single_drug_effects')); plt.close(fig)


#----- fig4C / fig4D: the reference metric's null per tissue and pooled -----
def screen_nulls(analysis_dir, null_dir, out_dir):
    tissues = pd.read_csv(os.path.join(analysis_dir, 'tissues.csv'))
    for screen, file_name in (('ONeil', 'fig4C_oneil_null'), ('NCI_ALMANAC', 'fig4D_almanac_null')):
        if not os.path.exists(os.path.join(null_dir, screen, 'null_summary.csv')):
            print('%s: no null_summary.csv - run calc_null_correlations.py for this screen' % screen); continue
        summary, draws = null_tables(null_dir, screen)
        summary = summary[(summary.stratum == 'all') & (summary.metric == reference)].set_index('group')
        draws = draws[(draws.stratum == 'all') & (draws.metric == reference)]
        observed = tissues[(tissues.screen == screen) & (tissues.metric == reference)].set_index('unit')
        names = sorted(g.replace('tissue: ', '') for g in summary.index if g.startswith('tissue: '))
        groups = ['tissue: ' + t for t in names] + ['pooled']
        for group in groups:                                     #the plotted point is the null summary's observed rho
            assert abs(observed.loc[group, 'rho'] - summary.loc[group, 'r_real']) < 1e-9, (screen, group)
        color, light = ps.screen_colors[color_key[screen]], ps.screen_light[color_key[screen]]
        n = len(groups); positions = list(range(n - 1)) + [n - 1 + 0.4]          #gap before pooled
        width = 14.0 + 9.0 * 10.4 + 4.0; height = 58.0
        fig, box = ps.new_figure(width, height)
        ax = box(14.0, 12.0, width - 18.0, 38.0)
        spread = np.concatenate([draws[draws.group == g].rho.values for g in groups] + [observed.loc[groups].rho.values])
        low = np.floor(spread.min() * 10) / 10 - 0.05
        high = np.ceil(spread.max() * 10) / 10 + 0.06                            #headroom for the P labels
        for x, group in zip(positions, groups):
            values = draws[draws.group == group].rho.values
            pooled = group == 'pooled'
            grid = np.linspace(values.min(), values.max(), 300)
            density = gaussian_kde(values)(grid); density = density / density.max() * 0.36
            ax.fill_betweenx(grid, x - density, x + density, color=color if pooled else light,
                             alpha=0.35 if pooled else 0.55, lw=0)
            for side in (-1, 1):
                ax.plot(x + side * density, grid, color=color, lw=0.6 if pooled else 0.4)
            ax.plot([x - 0.3, x + 0.3], [observed.loc[group, 'rho']] * 2, color='black', lw=1.2, zorder=4)
            ax.text(x, high - 0.01, p_text(summary.loc[group, 'p_two_sided'], summary.loc[group, 'n_null']),
                    ha='center', va='top', fontsize=4.8)
        ax.axhline(0, color='#999999', lw=0.4, ls=(0, (2, 2)), zorder=0)
        for boundary in np.arange(0.5, n - 2, 1.0):
            ax.axvline(boundary, color='#dddddd', lw=0.4, zorder=0)
        ax.axvline(n - 1.3, color='#999999', lw=0.5, zorder=0)                   #tissues | pooled
        ax.set_xlim(-0.6, positions[-1] + 0.6); ax.set_ylim(low, high); ax.set_xticks(positions)
        names_shown = [short(g.replace('tissue: ', '')) if g != 'pooled' else 'Pooled' for g in groups]
        ax.set_xticklabels(['%s\n$\\it{n}$ = %s' % (t, format(int(summary.loc[g, 'n_units']), ','))
                            for t, g in zip(names_shown, groups)], fontsize=4.8)
        ax.get_xticklabels()[-1].set_fontweight('bold')
        ax.tick_params(axis='x', length=0, pad=2)
        ax.yaxis.set_major_locator(MultipleLocator(0.1))
        ax.set_yticklabels([('%.1f' % t).replace('-', '−') if abs(t) > 1e-9 else '0' for t in ax.get_yticks()])
        ax.set_ylabel('Spearman ρ, ' + ps.ref_label, labelpad=1.5)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        ax.legend(handles=[plt.Line2D([], [], color='black', lw=1.2, label='Observed'),
                           plt.Rectangle((0, 0), 1, 1, fc=light, ec=color, lw=0.4, alpha=0.8,
                                         label='Degree-matched null (1,000 randomizations)')],
                  loc='lower left', bbox_to_anchor=(0.0, 0.995), ncol=2, fontsize=5, handlelength=1.4,
                  columnspacing=1.2, frameon=False, borderaxespad=0)
        fig.text(14.0 / width, (height - 1.0) / height, screen_label[screen], ha='left', va='top', fontsize=6,
                 fontweight='bold')
        ps.save(fig, os.path.join(out_dir, file_name), trim=False); plt.close(fig)


#----- fig4E: which drug of a cytotoxic x targeted combination is the targeted one -----
def orientation(analysis_dir, out_dir):
    shares = pd.read_csv(os.path.join(analysis_dir, 'orientation.csv'))
    shares = shares[shares.unit_set == 'synergistic units'].set_index('screen')
    width, height = 70.0, 22.0
    fig, box = ps.new_figure(width, height)
    ax = box(16.0, 8.0, 46.0, 10.0)
    for i, screen in enumerate(screen_names):
        row = shares.loc[screen]
        as_t2 = 100 * row.share_targeted_T2
        as_t1 = 100 - as_t2
        color, light = ps.screen_colors[color_key[screen]], ps.screen_light[color_key[screen]]
        ax.barh(i, as_t2, color=color, edgecolor='black', lw=0.5, height=0.65)
        ax.barh(i, as_t1, left=as_t2, color=light, edgecolor='black', lw=0.5, height=0.65)
        ax.text(as_t2 / 2, i, '%.0f%%' % as_t2, ha='center', va='center', fontsize=5, color='white')
        ax.text(as_t2 + as_t1 / 2, i, '%.0f%%' % as_t1, ha='center', va='center', fontsize=5, color='black')
        ax.text(101.5, i, '$\\it{n}$ = %s' % format(int(row.n), ','), ha='left', va='center', fontsize=5, color='#555555')
    ax.set_yticks(range(len(screen_names))); ax.set_yticklabels([screen_label[s] for s in screen_names])
    ax.invert_yaxis()
    ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100])
    ax.set_xlabel('Cytotoxic × targeted combinations (%)', labelpad=1.5)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc='#777777', ec='black', lw=0.5, label='Targeted drug = drug 2 (T2)'),
                        plt.Rectangle((0, 0), 1, 1, fc='#dddddd', ec='black', lw=0.5, label='Targeted drug = drug 1 (T1)')],
               loc='upper left', bbox_to_anchor=(14.0 / width, 1.0), ncol=2, fontsize=5, handlelength=1.2,
               columnspacing=1.0, frameon=False)
    ps.save(fig, os.path.join(out_dir, 'fig4E_orientation'), trim=False); plt.close(fig)


#----- fig4F: class-ordered against size-ordered direction, cytotoxic x targeted -----
def class_direction(analysis_dir, null_dir, out_dir):
    observed = pd.read_csv(os.path.join(analysis_dir, 'class_direction.csv')).set_index(['screen', 'stat'])
    #the size-defined side (T1->N2, size difference) stays in the csv but is not drawn: the text does not cite it
    stats = [('T2_to_N1', 'Reference\n' + ps.ref_label), ('t2c', 'Targeted$\\rightarrow$\ncytotoxic'),
             ('c2t', 'Cytotoxic$\\rightarrow$\ntargeted'), ('class_diff', 'Difference\n(t$\\rightarrow$c $-$ c$\\rightarrow$t)')]
    positions = [0, 1.4, 2.4, 3.4]
    width, height = 72.0, 92.0
    fig, box = ps.new_figure(width, height)
    axes, spread = [], []
    for i, screen in enumerate(screen_names):
        null_file = os.path.join(null_dir, screen, 'class_direction_null.csv')
        if not os.path.exists(null_file):
            print('%s: no class_direction_null.csv - run calc_class_direction_null.py' % screen); continue
        null_summary = pd.read_csv(null_file).set_index('stat')
        null_draws = pd.read_csv(os.path.join(null_dir, screen, 'class_direction_null_draws.csv'))
        color, light = ps.screen_colors[color_key[screen]], ps.screen_light[color_key[screen]]
        ax = box(16.0, height - 14.0 - (i + 1) * 27.0 - i * 13.0, 53.0, 27.0); axes.append(ax)
        for x, (stat, _) in zip(positions, stats):
            values = null_draws[stat].dropna().values
            spread.extend([values.min(), values.max()])
            if len(values) >= 20:
                violin = ax.violinplot(values, positions=[x], widths=0.7, showextrema=False)
                for body in violin['bodies']:
                    body.set_facecolor(light); body.set_edgecolor(color); body.set_linewidth(0.4); body.set_alpha(0.8)
            rho = observed.loc[(screen, stat), 'rho']; spread.append(rho)
            ax.plot(x, rho, 'o', ms=3.2, color='black', zorder=3)
            ax.text(x, 1.0, p_text(null_summary.loc[stat, 'p_two_sided'], null_summary.loc[stat, 'n_null']),
                    transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=4.8)
        ax.axhline(0, color='#999999', lw=0.4, ls=(0, (2, 2)), zorder=0)
        ax.axvline(0.7, color='#cccccc', lw=0.5)
        ax.set_xlim(-0.6, 4.0); ax.set_xticks(positions)
        ax.set_xticklabels([t for _, t in stats] if i == len(screen_names) - 1 else [], fontsize=5)
        ax.set_ylabel('Spearman ρ', labelpad=1.5)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        ax.text(0.0, 1.1, '%s ($\\it{n}$ = %s)' % (screen_label[screen],
                format(int(observed.loc[(screen, 'T2_to_N1'), 'n_units']), ',')), transform=ax.transAxes,
                ha='left', va='bottom', fontsize=6, fontweight='bold')
    for ax in axes:
        ax.set_ylim(np.floor(min(spread) * 10) / 10, np.ceil(max(spread) * 10) / 10)
    fig.legend(handles=[plt.Line2D([], [], color='black', marker='o', ms=3, lw=0, label='Observed'),
                        plt.Rectangle((0, 0), 1, 1, fc='#dddddd', ec='#777777', lw=0.4,
                                      label='Degree-matched null (1,000 randomizations)')],
               loc='lower center', bbox_to_anchor=(0.5, 0.0), ncol=2, fontsize=5, handlelength=1.4,
               columnspacing=1.0, frameon=False)
    ps.save(fig, os.path.join(out_dir, 'fig4F_direction'), trim=False); plt.close(fig)


#----- S_strata: the drug-class strata against their own nulls -----
def strata(null_dir, out_dir):
    metrics = [(reference, 0.75), ('ASP_nbhd', 0.25)]        #same screen colour, the reference darker
    width, height = 92.0, 92.0
    fig, box = ps.new_figure(width, height)
    axes, spread = [], []
    for i, screen in enumerate(screen_names):
        if not os.path.exists(os.path.join(null_dir, screen, 'null_summary.csv')):
            print('%s: no null_summary.csv - run calc_null_correlations.py for this screen' % screen); continue
        summary, draws = null_tables(null_dir, screen)
        summary = summary[summary.group == 'pooled'].set_index(['stratum', 'metric'])
        draws = draws[draws.group == 'pooled']
        color = ps.screen_colors[color_key[screen]]
        ax = box(16.0, height - 14.0 - (i + 1) * 27.0 - i * 13.0, 72.0, 27.0); axes.append(ax)
        for j, (stratum, _) in enumerate(strata_labels):
            if (stratum, reference) not in summary.index:     #O'Neil has no cytotoxic x cytotoxic combinations
                ax.text(j * 2.4 + 0.5, 0.75, 'None in screen', transform=ax.get_xaxis_transform(), ha='center',
                        va='center', fontsize=5, color='#888888')
                continue
            for k, (metric, alpha) in enumerate(metrics):
                x = j * 2.4 + k
                values = draws[(draws.stratum == stratum) & (draws.metric == metric)].rho.dropna().values
                spread.extend([values.min(), values.max()])
                violin = ax.violinplot(values, positions=[x], widths=0.8, showextrema=False)
                for body in violin['bodies']:
                    body.set_facecolor(color); body.set_edgecolor('none'); body.set_alpha(alpha)
                outline = ax.violinplot(values, positions=[x], widths=0.8, showextrema=False)['bodies'][0]
                outline.set(facecolor='none', edgecolor=color, linewidth=0.4)
                row = summary.loc[(stratum, metric)]; spread.append(row.r_real)
                ax.plot(x, row.r_real, 'o', ms=3.2, color='black', zorder=3)
                ax.text(x, 1.0, p_text(row.p_two_sided, row.n_null), transform=ax.get_xaxis_transform(),
                        ha='center', va='bottom', fontsize=4.8)
            ax.text(j * 2.4 + 0.5, 0.02, '$\\it{n}$ = %s' % format(int(summary.loc[(stratum, reference)].n_units), ','),
                    transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=4.8, color='#555555')
        ax.axhline(0, color='#999999', lw=0.4, ls=(0, (2, 2)), zorder=0)
        for boundary in (1.7, 4.1):
            ax.axvline(boundary, color='#cccccc', lw=0.5)
        ax.set_xlim(-0.6, 6.4); ax.set_xticks([j * 2.4 + 0.5 for j in range(len(strata_labels))])
        ax.set_xticklabels([t for _, t in strata_labels] if i == len(screen_names) - 1 else [], fontsize=5.5)
        ax.tick_params(axis='x', length=0)
        ax.set_ylabel('Spearman ρ', labelpad=1.5)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        ax.text(-0.19, 1.1, screen_label[screen], transform=ax.transAxes, ha='left', va='bottom', fontsize=6,
                fontweight='bold')
    for ax in axes:
        ax.set_ylim(np.floor(min(spread) * 10) / 10, np.ceil(max(spread) * 10) / 10)
    fig.legend(handles=[plt.Line2D([], [], color='black', marker='o', ms=3, lw=0, label='Observed'),
                        plt.Rectangle((0, 0), 1, 1, fc=(0.35, 0.35, 0.35, 0.75), ec='#555555', lw=0.4,
                                      label='Null, ' + ps.ref_label),
                        plt.Rectangle((0, 0), 1, 1, fc=(0.35, 0.35, 0.35, 0.25), ec='#555555', lw=0.4,
                                      label='Null, ASP (neighborhood)')],
               loc='lower center', bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=5, handlelength=1.4,
               columnspacing=1.0, frameon=False)
    ps.save(fig, os.path.join(out_dir, 'S_strata')); plt.close(fig)


#----- S_synergy_subsets: the synergy split in all three screens -----
def synergy_subsets(analysis_dir, dream_dir, out_dir):
    dream = pd.read_csv(os.path.join(dream_dir, 'synergy_subsets.csv')).assign(screen='DREAM', stratum='all')
    both = pd.concat([dream, pd.read_csv(os.path.join(analysis_dir, 'synergy_subsets.csv'))], ignore_index=True)
    titles = {'all': 'All combinations', 'synergistic': 'Synergistic', 'antagonistic': 'Antagonistic'}
    norm = TwoSlopeNorm(vmin=-ps.corr_lim, vcenter=0, vmax=ps.corr_lim)
    cmap = plt.get_cmap(ps.corr_cmap)
    cell = 5.6
    slot_w, row_h, x0 = 7 * cell + 9.0, 6 * cell + 12.0, 20.0        #ASP labels only on the last column
    colorbar_x = x0 + 2 * slot_w + 7 * cell + 0.6 + 17.0
    width = colorbar_x + 12.0; height = 8 + 3 * row_h + 6
    fig, box = ps.new_figure(width, height)
    for i, screen in enumerate(['DREAM'] + screen_names):
        y = height - 8 - 6 * cell - i * row_h
        rows = both[(both.screen == screen) & (both.stratum == 'all')]
        for k, subset in enumerate(['all', 'synergistic', 'antagonistic']):
            table = rows[rows.subset == subset].set_index('metric')
            starred = {m for m in table.index if table.loc[m, 'hi'] < 0 or table.loc[m, 'lo'] > 0}
            ps.metric_grid(fig, box, value_of_metric=table.rho.to_dict(), cmap=cmap, norm=norm, fmt=fmt2,
                           x0=x0 + k * slot_w, y0=y, cell=cell, dots=starred, marker='*',
                           ylabels=(k == 0), asp_labels=(k == 2), xlabel=(i == 2), outline=reference,
                           title='%s ($\\it{n}$ = %s)' % (titles[subset], format(int(table.loc[reference, 'n_units']), ',')))
        fig.text(3.0 / width, (y + 3 * cell) / height, screen_label[screen], rotation=90, ha='center', va='center',
                 fontsize=ps.fs_axis, fontweight='bold')
        fig.text(2.0 / width, (y + 6 * cell + 2.0) / height, 'ABC'[i], fontsize=8, fontweight='bold', ha='left',
                 va='bottom')
        ps.grid_colorbar(fig, box, width - 6.0, y + 2, 6 * cell - 4, cmap, norm, ps.corr_ticks,
                         [('%g' % t).replace('-', '−') for t in ps.corr_ticks], 'Spearman ρ')
    ps.save(fig, os.path.join(out_dir, 'S_synergy_subsets')); plt.close(fig)


#----- S_oneil_replication / S_almanac_replication -----
def replication(analysis_dir, null_dir, out_dir):
    tissues = pd.read_csv(os.path.join(analysis_dir, 'tissues.csv'))
    for screen, file_name in (('ONeil', 'S_oneil_replication'), ('NCI_ALMANAC', 'S_almanac_replication')):
        if not os.path.exists(os.path.join(null_dir, screen, 'null_summary.csv')):
            print('%s: no null_summary.csv - run calc_null_correlations.py for this screen' % screen); continue
        summary = pd.read_csv(os.path.join(null_dir, screen, 'null_summary.csv'))
        summary = summary[summary.stratum == 'all']
        names = sorted(g for g in summary.group.unique() if g.startswith('tissue: '))
        color = ps.screen_colors[color_key[screen]]
        zmap = LinearSegmentedColormap.from_list('z_' + screen, [ps.screen_colors[color_key[screen]],
                                                                 ps.screen_light[color_key[screen]], '#ffffff'])
        z_floor = float(np.floor(summary[summary.group.isin(['pooled'] + names)].z.min()))
        znorm = Normalize(vmin=z_floor, vmax=0, clip=True)   #positive z is drawn white, its value still printed
        groups = ['pooled'] + names
        n_slots = len(groups) + 2                                    #two slots for the leave-one-tissue-out forest
        n_rows = int(np.ceil(n_slots / 3))
        cell = 5.0                                                   #one cell size for both screens
        slot_w, row_h, x0 = 7 * cell + 21.0, 6 * cell + 13.0, 14.0
        width = 186.0; height = 8 + n_rows * row_h + 4
        fig, box = ps.new_figure(width, height)
        y_top = height - 8 - 6 * cell
        for k, group in enumerate(groups):
            row, column = divmod(k, 3)
            table = summary[summary.group == group].set_index('metric')
            name = 'Pooled' if group == 'pooled' else short(group.replace('tissue: ', ''))
            last_row = (k + 3 >= len(groups)) or (row == n_rows - 1)
            ps.metric_grid(fig, box, value_of_metric=table.z.to_dict(), cmap=zmap,
                           norm=znorm, fmt=fmt1, x0=x0 + column * slot_w, y0=y_top - row * row_h, cell=cell,
                           dots={m for m in table.index if table.loc[m, 'q_bh'] < 0.05},
                           ylabels=(column == 0), asp_labels=(column == 2 or k == len(groups) - 1), xlabel=last_row,
                           outline=reference, title_weight='normal',
                           title='$\\bf{%s}$ ($\\it{n}$ = %s)' % (name.replace(' ', '\\ '),
                                                                  format(int(table.loc[reference, 'n_units']), ',')))
        ticks = list(range(int(z_floor), 1))
        ps.grid_colorbar(fig, box, width - 6.0, y_top + 2, 6 * cell - 4, zmap, znorm, ticks,
                         [('%g' % t).replace('-', '−') for t in ticks], 'z-score vs null')
        fig.text(1.0 / width, (height - 4.0) / height, 'A', fontsize=8, fontweight='bold', ha='left', va='top')
        #leave-one-tissue-out in the free slots of the last grid row
        row_b, column_b = divmod(len(groups), 3)
        observed = tissues[(tissues.screen == screen) & (tissues.metric == reference)].set_index('unit')
        forest_rows = ['pooled'] + sorted(['without ' + t.replace('tissue: ', '') for t in names],
                                         key=lambda u: observed.loc[u, 'rho'])
        bx = x0 + column_b * slot_w + 24.0
        ax = box(bx, y_top - row_b * row_h, (3 - column_b) * slot_w - 30.0, 6 * cell)
        fig.text((bx - 22.0) / width, (y_top - row_b * row_h + 6 * cell + 3.5) / height, 'B', fontsize=8,
                 fontweight='bold', ha='left', va='top')
        for k, unit in enumerate(forest_rows):
            r = observed.loc[unit]
            c = 'black' if unit == 'pooled' else color
            ax.plot([r.lo, r.hi], [k, k], color=c, lw=0.9, solid_capstyle='round')
            ax.plot(r.rho, k, 'o', ms=3.0, color=c, mec='white', mew=0.3, zorder=3)
        ax.axvline(0, color='#555555', lw=0.6, zorder=0)
        ax.axhline(0.5, color='#bbbbbb', lw=0.4, zorder=0)
        ax.set_yticks(range(len(forest_rows)))
        ax.set_yticklabels(['All tissues'] + ['\u2212' + short(u.replace('without ', '')) for u in forest_rows[1:]])
        ax.invert_yaxis()
        ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0)
        ax.set_xlabel('Spearman \u03c1, ' + ps.ref_label, labelpad=1.5)
        ps.save(fig, os.path.join(out_dir, file_name)); plt.close(fig)


#----- S_oneil_almanac_viability_gradient -----
def gradient_columns(dream_dir):
    """the DREAM quintile rows and their Q1 - Q5 differences (Figure 3 outputs), keyed by the activity score of Figure 4"""
    pooled = pd.read_csv(os.path.join(dream_dir, 'viability_gradient.csv'))
    variants = pd.read_csv(os.path.join(dream_dir, 'viability_gradient_variants.csv'))
    differences = pd.read_csv(os.path.join(dream_dir, 'viability_gradient_differences.csv'))
    #Figure 3 names the two single-drug variants by the drug they score; Figure 4 calls the same rows min and max
    variant_of_score = {'mean': 'quintiles of average viability', 'min': 'more effective drug', 'max': 'less effective drug'}
    rows, q1_minus_q5 = {}, {}
    for score, variant in variant_of_score.items():
        table = pooled if score == 'mean' else variants[variants.variant == variant]
        rows[score] = table[table.metric == reference].sort_values('bin')
        row = differences[(differences.variant == variant) & (differences.metric == reference)].iloc[0]
        q1_minus_q5[score] = (row.difference, row.lo, row.hi)
    return rows, q1_minus_q5, pd.read_csv(os.path.join(dream_dir, 'viability_gradient_per_line.csv'))


def viability_gradient(analysis_dir, dream_dir, out_dir, per_tissue_too=False):
    gradient = pd.read_csv(os.path.join(analysis_dir, 'viability_gradient.csv'))
    differences = pd.read_csv(os.path.join(analysis_dir, 'viability_gradient_differences.csv'))
    dream_rows, dream_difference, per_line = gradient_columns(dream_dir)
    columns = [('DREAM', 'tt', reference, 'DREAM\ntargeted × targeted'),
               ('ONeil', 'tt', reference, "O'Neil\ntargeted × targeted"),
               ('NCI_ALMANAC', 'tt', reference, 'NCI ALMANAC\ntargeted × targeted'),
               ('ONeil', 'ct', 't2c', "O'Neil\ncytotoxic × targeted"),
               ('NCI_ALMANAC', 'ct', 't2c', 'NCI ALMANAC\ncytotoxic × targeted')]
    scores = [('mean', 'Mean of both drugs'), ('min', 'More effective drug'), ('max', 'Less effective drug')]
    for per_tissue in ([False, True] if per_tissue_too else [False]):
        width, height = 186.0, 112.0
        fig, box = ps.new_figure(width, height)
        axes = {}
        for i, (score, score_label) in enumerate(scores):
            for j, (screen, stratum, metric, title) in enumerate(columns):
                ax = box(16.0 + j * 34.5, height - 16.0 - (i + 1) * 23.0 - i * 9.0, 27.0, 23.0)
                axes[(i, j)] = ax
                color = ps.screen_colors[color_key[screen]]
                if screen == 'DREAM':
                    rows = dream_rows[score]
                    medians = rows.response_median.values
                    difference = dream_difference[score]
                    if per_tissue and score == 'mean':
                        for _, lines in per_line.groupby('cl'):
                            lines = lines.sort_values('bin')
                            ax.plot(lines.bin.values, lines.rho.values, color=ps.screen_light['DREAM'], lw=0.6, zorder=1)
                else:
                    pick = ((gradient.screen == screen) & (gradient.stratum == stratum) & (gradient.score == score)
                            & (gradient.metric == metric))
                    rows = gradient[pick & (gradient.unit == 'pooled')].sort_values('bin')
                    medians = rows.response_median.values
                    row = differences[(differences.screen == screen) & (differences.stratum == stratum)
                                      & (differences.score == score) & (differences.metric == metric)].iloc[0]
                    difference = (row.difference, row.lo, row.hi)
                    if per_tissue:
                        for _, tissue_rows in gradient[pick & gradient.unit.str.startswith('tissue')].groupby('unit'):
                            tissue_rows = tissue_rows.sort_values('bin')
                            ax.plot(tissue_rows.bin.values, tissue_rows.rho.values,
                                    color=ps.screen_light[color_key[screen]], lw=0.6, zorder=1)
                x = rows.bin.values
                ax.vlines(x, rows.lo.values, rows.hi.values, color=color, lw=0.9, zorder=2)
                ax.plot(x, rows.rho.values, '-', color=color, lw=0.6, zorder=2)
                ax.plot(x, rows.rho.values, 'o', ms=3.0, color=color, mec='white', mew=0.3, zorder=3)
                ax.axhline(0, color='#999999', lw=0.4, ls=(0, (2, 2)), zorder=0)
                ax.set_xticks(x); ax.set_xticklabels(['%.0f' % m for m in medians], fontsize=ps.fs_tick)
                ax.set_xlim(0.5, 5.5)
                ax.text(0.03, 0.03, 'Q1 − Q5: %s [%s, %s]' % tuple(minus(v) for v in difference),
                        transform=ax.transAxes, ha='left', va='bottom', fontsize=ps.fs_annot)
                if i == 0:
                    ax.set_title(title, fontsize=ps.fs_header, fontweight='bold', pad=3)
                if j == 0:
                    ax.set_ylabel('%s\nSpearman ρ' % score_label, labelpad=1.5)
                if i == len(scores) - 1:
                    ax.set_xlabel('Median single-drug %s (%%)\nper quintile (Q1 → Q5)'
                                  % ('growth' if screen == 'NCI_ALMANAC' else 'viability'), labelpad=1.5)
        low = min(a.get_ylim()[0] for a in axes.values()); high = max(a.get_ylim()[1] for a in axes.values())
        for ax in axes.values():
            ax.set_ylim(low, high)
        name = 'S_oneil_almanac_viability_gradient' + ('_per_tissue' if per_tissue else '')
        ps.save(fig, os.path.join(out_dir, name)); plt.close(fig)


def main():
    repo = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..')
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--analysis_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure4'))
    parser.add_argument('--null_dir', metavar='dir', default=os.path.join(repo, 'results', 'null_correlations'))
    parser.add_argument('--dream_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure3'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(ps.fig_root, 'figure4'))
    parser.add_argument('--per_tissue', action='store_true')
    args = parser.parse_args()

    ps.apply()
    os.makedirs(args.out_dir, exist_ok=True)
    for section in args.sections:
        if section == 'drug_classes':
            drug_classes_panel(args.analysis_dir, args.out_dir)
        elif section == 'single_agent':
            single_agent(args.analysis_dir, args.out_dir)
        elif section == 'screen_nulls':
            screen_nulls(args.analysis_dir, args.null_dir, args.out_dir)
        elif section == 'orientation':
            orientation(args.analysis_dir, args.out_dir)
        elif section == 'class_direction':
            class_direction(args.analysis_dir, args.null_dir, args.out_dir)
        elif section == 'strata':
            strata(args.null_dir, args.out_dir)
        elif section == 'synergy_subsets':
            synergy_subsets(args.analysis_dir, args.dream_dir, args.out_dir)
        elif section == 'replication':
            replication(args.analysis_dir, args.null_dir, args.out_dir)
        elif section == 'single_drug_effects':
            single_drug_effects(args.analysis_dir, args.dream_dir, args.out_dir)
        elif section == 'viability_gradient':
            viability_gradient(args.analysis_dir, args.dream_dir, args.out_dir, args.per_tissue)
        print(section, 'done', flush=True)


if __name__ == '__main__':
    main()
