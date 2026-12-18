"""
Supplementary results tables (one workbook per table; sheets per screen or comparison), from the analysis outputs. Tables run
with --tables (default all). Input tables (drug targets, example-target GO enrichment) have their own scripts (make_S2_table.py,
make_S3_table.py). All 38 metrics in every table; GI tables highlight no metric (the GI screen precedes the reference metric).

S_observed_vs_rand_dist: closeness of tested pairs to size-matched backgrounds (fig2_analyses.py). Sheet A GI: top 57 vs tested GI
    pairs (structure-matched) and vs degree-matched randomizations, all tested pairs vs degree-matched randomizations; sheet B DREAM:
    tested target-set combinations vs degree-matched randomizations.
S_gi_correlations: GI distance vs interaction strength (fig2_analyses.py). Sheet A: top 57 pairs, rho, gene-level bootstrap CI,
    degree-matched randomizations (mean, 95% range, z, P, q), leave-one-gene-out range; sheet B: synergy strength x toxicity groups
    (buffering pairs: rho only, no tests), toxicity-label permutation and 57-pair draws.
S_synergy_subsets: distance vs synergy in all, synergistic and antagonistic combinations with bootstrap CIs, and the synergy -
    antagonism strength difference (fig3_analyses.py synergy_subsets). Sheet A DREAM, sheets B O'Neil and C NCI ALMANAC by
    drug-class stratum (fig4_analyses.py).
S_observed_vs_rand_corr: observed correlations vs the degree-matched randomizations, pooled and per cell line
    (calc_null_correlations.py). Sheet A DREAM, sheets B O'Neil and C NCI ALMANAC over all combinations, sheets D and E the same
    two screens by drug-class stratum. A screen whose null has not run is skipped with a message instead of failing.
S_leave_one_drug_out: the pooled correlation with each drug removed in turn, one row per drug with its pathway and targets
    (fig3_analyses.py leave_one_drug_out; the all-drugs row is the synergistic subset of synergy_subsets.csv, the same unit set).
    Sheet A DREAM, sheets B O'Neil and C NCI ALMANAC (fig4_analyses.py; drug class by ATC code in place of DREAM's curated pathways).

The screens' sheets need the Figure 4 outputs (fig4_dir) and, for the null table, each screen's null directory.

Out (out_dir):
    Table_S_observed_vs_rand_dist.xlsx
    Table_S_gi_correlations.xlsx
    Table_S_synergy_subsets.xlsx
    Table_S_observed_vs_rand_corr.xlsx
    Table_S_leave_one_drug_out.xlsx
    Table_S_class_direction.xlsx
    Table_S_expression.xlsx

Run: python make_supp_tables.py
     python make_supp_tables.py --tables S_gi_correlations

Options:
    --tables name [name ...]    S_observed_vs_rand_dist, S_gi_correlations, S_synergy_subsets, S_observed_vs_rand_corr,
                                S_leave_one_drug_out, S_class_direction, S_expression (default all)
    --fig2_dir dir              fig2_analyses.py outputs in dir instead of results/figure2/
    --fig3_dir dir              fig3_analyses.py outputs in dir instead of results/figure3/
    --fig4_dir dir              class_direction.py and fig4_analyses.py outputs in dir instead of results/figure4/
    --expr_dir dir              fig5_expression_analyses.py outputs in dir instead of results/figure5/
    --null_dir dir              null outputs in dir/<screen>/ instead of results/null_correlations/
    --data_dir dir              read the pathway sheet and target sets from dir instead of data/
    --out_dir dir               save the tables in dir instead of results/tables/
    --overwrite                 replace tables that already exist (by default the script stops instead)
"""
import os, sys, argparse
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border
from _table_style import f, thin, hair, order, ref, strata, label, title_rows, header, widths

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'lib')); sys.path.insert(0, os.path.join(here, '..', 'analyses'))
from load_inputs import dream_cell_lines, dream_drug_target_sets, screen_drug_target_sets, drug_class_files
from fig3_analyses import drug_pathways

repo = os.path.dirname(os.path.dirname(os.path.dirname(here)))
table_names = ['S_observed_vs_rand_dist', 'S_gi_correlations', 'S_synergy_subsets', 'S_observed_vs_rand_corr', 'S_leave_one_drug_out',
               'S_class_direction', 'S_expression']
screen_label = {'DREAM': 'DREAM', 'ONeil': "O'Neil", 'NCI_ALMANAC': 'NCI ALMANAC'}
rho_format, p_format, n_format, z_format = '0.000;-0.000;0.000', '0.000', '#,##0', '0.00;-0.00;0.00'
#O'Neil names are stored uppercase; show them in sentence case except code names, as the figures do
drug_name = lambda drug, screen: (drug.capitalize() if screen == 'ONeil' and drug.isupper()
                                  and not drug.startswith(('MK-', 'BEZ-')) else drug)
p_note = 'P: two-sided empirical, min(1, 2 x min(P_lower, P_upper)) with +1 correction (smallest attainable 0.002). '


def write_rows(ws, rows, column_names, column_widths, number_formats, group_column=False, bold_reference=False):
    """
        one row per metric under a header: [group,] metric family, direction / set, alphaD, values

        :param rows: value lists [group columns (group_column of them), metric key, values...]
        :param number_formats: formats of the value columns
        :param group_column: how many leading text columns the rows carry (True = 1), hairline-separated when they change
        :param bold_reference: bold the reference metric's row (the GI tables highlight no metric)
        :return: number of rows written
    """
    header_row = header(ws, column_names); r = header_row; previous_group = None
    n_group = int(group_column)
    n_left = 3 + n_group                                                   # text columns (left aligned)
    for row in rows:
        r += 1
        group, metric, values = tuple(row[:n_group]), row[n_group], row[n_group + 1:]
        family, direction, alpha = label(metric)
        cells = list(group) + [family, direction, alpha] + list(values)
        bold = bold_reference and metric == ref
        for c, v in enumerate(cells, 1):
            cell = ws.cell(r, c, v); cell.font = f(bold=bold); cell.alignment = Alignment(horizontal='left' if c <= n_left else 'right')
        ws.cell(r, n_left).number_format = '0.00'                          # alphaD
        for k, number_format in enumerate(number_formats):
            ws.cell(r, n_left + 1 + k).number_format = number_format
        if n_group and previous_group is not None and group != previous_group:       # hairline between groups
            for c in range(1, len(column_names) + 1):
                ws.cell(r - 1, c).border = Border(bottom=hair)
        previous_group = group
    for c in range(1, len(column_names) + 1):
        ws.cell(r, c).border = Border(bottom=thin)
    widths(ws, column_widths); ws.freeze_panes = ws.cell(header_row + 1, 1)
    return r - header_row


def observed_vs_rand_dist(fig2_dir, out_file):
    """closeness of tested pairs to size-matched backgrounds: sheet A GI, sheet B DREAM"""
    tested_df = pd.read_csv(os.path.join(fig2_dir, 'tested_vs_randomized.csv'))
    top_df = pd.read_csv(os.path.join(fig2_dir, 'gi_top_pair_closeness.csv'))
    closeness_df = pd.concat([top_df, tested_df])
    value_formats = [n_format, rho_format, rho_format, rho_format, rho_format, p_format, p_format]
    distance_note = 'Distances: diffusion = -log mean visitation probability; ASP = average shortest path.'
    wb = Workbook()

    ws = wb.active; ws.title = 'Table SA GI'
    comparisons = [('top', 'tested GI pairs', 'Top 57 vs tested GI pairs'), ('top', 'degree-matched randomizations', 'Top 57 vs degree-matched'),
                   ('all tested', 'degree-matched randomizations', 'All tested pairs vs degree-matched')]
    title_rows(ws, 'Table SA. Closeness of GI screen gene pairs to size-matched backgrounds, all 38 distance metrics.',
               'Observed: median distance of the pair set. Backgrounds keep the pair structure of the set (which gene sits in which pairs) and '
               'replace its genes: tested GI pairs = each of the 61 top genes relabeled with a distinct random screen gene, every relabeled '
               'pair a tested pair (1,000 draws); degree-matched = each gene replaced by a druggable protein of matching degree (1,000 '
               'randomizations, distinct mappings); per randomization the median over pairs with a finite real and random distance. '
               + p_note + 'q: Benjamini-Hochberg across the 38 metrics within each comparison. ' + distance_note, 11, height=64)
    rows = []
    for unit_set, background, comparison in comparisons:
        rows_df = closeness_df[(closeness_df.screen == 'GI') & (closeness_df.set == unit_set) & (closeness_df.background == background)].set_index('metric')
        rows += [[comparison, m, int(rows_df.loc[m, 'n'])] + list(rows_df.loc[m, ['median_obs', 'median_bg', 'median_bg_lo', 'median_bg_hi', 'p', 'q_bh']])
                 for m in order]
    print('S_observed_vs_rand_dist A GI rows', write_rows(ws, rows, ['Comparison', 'Metric family', 'Direction / set', 'αD', 'n pairs',
          'Observed median', 'Background mean', 'Background 2.5%', 'Background 97.5%', 'P (two-sided)', 'q (BH)'],
          [32, 20, 15, 7, 10, 12, 13, 13, 13, 12, 9], value_formats, group_column=True))

    ws = wb.create_sheet('Table SB DREAM')
    dream_df = closeness_df[closeness_df.screen == 'DREAM'].set_index('metric')
    title_rows(ws, 'Table SB. Closeness of tested DREAM target-set combinations to degree-matched random target sets, all 38 distance metrics.',
               'Observed: median distance of the %d tested target-set combinations (synergistic and antagonistic). Degree-matched '
               'randomizations: each target set replaced by a degree-matched random set (1,000 randomizations, distinct mappings); per randomization the median '
               'over combinations with a finite real and random distance (observed median taken over the same combinations). ' % dream_df.n.max()
               + p_note + 'q: Benjamini-Hochberg across the 38 metrics. ' + distance_note, 11, height=64)
    rows = [['Tested combinations vs degree-matched', m, int(dream_df.loc[m, 'n'])] +
            list(dream_df.loc[m, ['median_obs', 'median_bg', 'median_bg_lo', 'median_bg_hi', 'p', 'q_bh']]) for m in order]
    print('S_observed_vs_rand_dist B DREAM rows', write_rows(ws, rows, ['Comparison', 'Metric family', 'Direction / set', 'αD', 'n combinations',
          'Observed median', 'Randomization mean', 'Randomization 2.5%', 'Randomization 97.5%', 'P (two-sided)', 'q (BH)'],
          [34, 20, 15, 7, 13, 12, 11, 11, 11, 12, 9], value_formats, group_column=True))
    wb.save(out_file); print('saved', out_file)


def gi_correlations(fig2_dir, out_file):
    """GI distance vs interaction strength: sheet A top 57 pairs, sheet B synergy strength x toxicity groups"""
    corr_df = pd.read_csv(os.path.join(fig2_dir, 'gi_top_pair_correlations.csv')).set_index('metric')
    group_df = pd.read_csv(os.path.join(fig2_dir, 'gi_toxicity_groups.csv'))
    draw_df = pd.read_csv(os.path.join(fig2_dir, 'gi_weak_synergy_draws.csv'))
    perm_df = pd.read_csv(os.path.join(fig2_dir, 'gi_toxicity_permutation.csv')).set_index('metric')
    wb = Workbook()

    ws = wb.active; ws.title = 'Table SA'
    title_rows(ws, 'Table SA. Distance vs genetic-interaction strength in the 57 top GI pairs, all 38 distance metrics, with randomization comparisons.',
               'Top pairs: GI score < -3.07 and pair growth phenotype < -4 (Han et al. 2017). rho: Spearman correlation between distance and '
               'interaction strength (-GI score; negative = closer genes interact more strongly). Bootstrap: genes resampled (1,000), pair weight = '
               'count(a) x count(b), weighted Spearman, 95% percentile CI. Degree-matched randomizations: each gene replaced by a druggable protein of '
               'matching degree (1,000 randomizations, distinct mappings), GI scores kept, distances recomputed; z = (observed - randomization mean) / '
               'randomization SD; q = Benjamini-Hochberg across the 38 metrics. Leave-one-gene-out: each of the 61 genes dropped in turn (all its '
               'pairs removed). ' + p_note, 15, height=70)
    rows = [[m, int(corr_df.loc[m, 'n_pairs'])] + list(corr_df.loc[m, ['rho', 'boot_lo', 'boot_hi', 'null_mean', 'null_lo', 'null_hi', 'z',
            'p_null', 'q_bh', 'logo_min', 'logo_max']]) for m in order]
    print('S_gi_correlations A rows', write_rows(ws, rows, ['Metric family', 'Direction / set', 'αD', 'n pairs', 'ρ', 'Bootstrap 2.5%',
          'Bootstrap 97.5%', 'Randomization mean ρ', 'Randomization 2.5%', 'Randomization 97.5%', 'z', 'P vs randomizations', 'q (BH)',
          'Leave-one-gene-out min ρ', 'Leave-one-gene-out max ρ'], [20, 15, 7, 8, 8, 11, 11, 12, 12, 12, 7, 11, 8, 13, 13],
          [n_format, rho_format, rho_format, rho_format, rho_format, rho_format, rho_format, z_format, p_format, p_format, rho_format, rho_format]))

    ws = wb.create_sheet('Table SB')
    groups = [('top 57', 'Strong synergy, toxic (top 57)'), ('strong synergy, not toxic', 'Strong synergy, not toxic'),
              ('weak synergy, toxic', 'Weak synergy, toxic'), ('weak synergy, not toxic', 'Weak synergy, not toxic'),
              ('buffering, toxic', 'Buffering, toxic'), ('buffering, not toxic', 'Buffering, not toxic')]
    title_rows(ws, 'Table SB. Where the GI association is found: synergy strength x toxicity among synergistic pairs, all 38 distance metrics.',
               'Synergistic pairs (GI score < 0). Strong synergy: GI score < -3.07; weak synergy: -3.07 <= GI score < 0; toxic: pair growth phenotype '
               '< -4. Buffering pairs (GI score >= 0) are given for reference only (rho, no tests). rho: Spearman correlation between distance and '
               'interaction strength (-GI score) in all pairs of the group. Strong synergy, not toxic vs top 57: toxicity labels permuted among the '
               '103 strongly synergistic pairs (1,000 permutations); P = observed difference in rho vs the permuted differences. Weak-synergy groups: '
               '1,000 random draws of 57 pairs from the group (pairs finite on all 38 metrics), rho per draw; P = top-57 rho vs the draws. ' + p_note,
               11, height=78)
    rows = []
    for group, group_label in groups:
        rho_df = group_df[group_df.group == group].set_index('metric')
        draws = draw_df[draw_df.group == group].set_index('metric') if group in set(draw_df.group) else None
        for m in order:
            draw_values = list(draws.loc[m, ['draw_median', 'draw_lo', 'draw_hi', 'p']]) if draws is not None else [None] * 4
            p_permutation = perm_df.loc[m, 'p_perm'] if group == 'strong synergy, not toxic' else None
            rows.append([group_label, m, int(rho_df.loc[m, 'n']), rho_df.loc[m, 'rho'], p_permutation] + draw_values)
    print('S_gi_correlations B rows', write_rows(ws, rows, ['Group', 'Metric family', 'Direction / set', 'αD', 'n pairs', 'ρ',
          'P vs top 57 (label permutation)', '57-pair draws median ρ', 'Draws 2.5%', 'Draws 97.5%', 'P top 57 vs draws'],
          [32, 20, 15, 7, 9, 8, 14, 13, 11, 11, 12], [n_format, rho_format, p_format, rho_format, rho_format, rho_format, p_format], group_column=True))
    wb.save(out_file); print('saved', out_file)


def synergy_subsets(fig3_dir, fig4_dir, out_file):
    """distance vs synergy in all, synergistic and antagonistic combinations: sheet A DREAM, B O'Neil, C NCI ALMANAC"""
    subsets_df = pd.read_csv(os.path.join(fig3_dir, 'synergy_subsets.csv'))
    columns = [('all', 'All'), ('synergistic', 'Synergistic'), ('antagonistic', 'Antagonistic'),
               ('synergy - antagonism strength', 'Synergy − antagonism strength')]
    wb = Workbook()

    ws = wb.active; ws.title = 'Table SA DREAM'
    title_rows(ws, 'Table SA. Distance vs synergy in all, synergistic and antagonistic DREAM combinations, all 38 distance metrics.',
               'rho: Spearman correlation between target-set distance and synergy (unit = cell line x target-set combination, synergy averaged '
               'over the combination\'s drug pairs and ranked within the cell line, pooled across the five lines) in all, synergistic '
               '(synergy >= 0) and antagonistic (synergy < 0) combinations. CI: paired drug-level bootstrap (1,000 resamples; drugs resampled '
               'with replacement, pair weight = count(a) x count(b)), 95% percentile CI, unadjusted for the 38 metrics. Synergy − antagonism '
               'strength: rho(synergistic) + rho(antagonistic) from the same resamples, which compares the two magnitudes because a positive '
               'rho among antagonistic combinations means closer targets are more antagonistic; 0 = distance tracks both equally, negative = '
               'synergy strength tracked more strongly. *: CI excludes zero. Bold: reference metric T2→N1, αD = 0.75.', 18, height=76)
    rows = []
    for metric in order:
        metric_df = subsets_df[subsets_df.metric == metric].set_index('subset')
        values = []
        for subset, _ in columns:
            row = metric_df.loc[subset]
            values += [row.rho, row.lo, row.hi, '*' if (row.lo > 0 or row.hi < 0) else '']
        rows.append([metric] + values + [int(metric_df.loc['synergistic', 'n_units']), int(metric_df.loc['antagonistic', 'n_units'])])
    column_names = ['Metric family', 'Direction / set', 'αD'] + \
                   [name for _, column_label in columns for name in ('%s ρ' % column_label, '95% CI low', '95% CI high', '*')] + \
                   ['n synergistic', 'n antagonistic']
    print('S_synergy_subsets A DREAM rows', write_rows(ws, rows, column_names, [20, 15, 7] + [11, 9, 9, 3] * len(columns) + [11, 11],
          [rho_format, rho_format, rho_format, '@'] * len(columns) + [n_format, n_format], bold_reference=True))

    screen_subsets = pd.read_csv(os.path.join(fig4_dir, 'synergy_subsets.csv'))
    for sheet, screen in (('B', 'ONeil'), ('C', 'NCI_ALMANAC')):
        ws = wb.create_sheet('Table S%s %s' % (sheet, screen_label[screen]))
        title_rows(ws, 'Table S%s. Distance vs synergy in all, synergistic and antagonistic %s combinations, by drug-class stratum, '
                   'all 38 distance metrics.' % (sheet, screen_label[screen]),
                   'As Table SA, for %s. Stratum: the drug classes of the combination\'s two drugs, assigned by ATC code (targeted, '
                   'cytotoxic, or other). Non-finite distances (disconnected targets, or targets with no neighborhood) are left out per '
                   'metric, so n can differ between metrics. *: CI excludes zero. Bold: reference metric T2\u2192N1, '
                   '\u03b1D = 0.75.' % screen_label[screen], 19, height=76)
        screen_df = screen_subsets[screen_subsets.screen == screen]
        rows = []
        for stratum, stratum_label in strata:
            stratum_df = screen_df[screen_df.stratum == stratum]
            if stratum_df.empty:
                continue
            for metric in order:
                metric_df = stratum_df[stratum_df.metric == metric].set_index('subset')
                if metric_df.empty:
                    continue
                values = []
                for subset, _ in columns:
                    subset_row = metric_df.loc[subset]
                    values += [subset_row.rho, subset_row.lo, subset_row.hi,
                               '*' if (subset_row.lo > 0 or subset_row.hi < 0) else '']
                rows.append([stratum_label, metric] + values + [int(metric_df.loc['synergistic', 'n_units']),
                                                                int(metric_df.loc['antagonistic', 'n_units'])])
        print('S_synergy_subsets %s %s rows' % (sheet, screen_label[screen]),
              write_rows(ws, rows, ['Stratum'] + column_names, [30, 20, 15, 7] + [11, 9, 9, 3] * len(columns) + [11, 11],
                         [rho_format, rho_format, rho_format, '@'] * len(columns) + [n_format, n_format],
                         group_column=1, bold_reference=True))
    wb.save(out_file); print('saved', out_file)


def observed_vs_rand_corr(null_dir, out_file):
    """observed correlations vs the degree-matched randomizations: sheet A DREAM, B / C the screens, D / E the screens by stratum"""
    summary_df = pd.read_csv(os.path.join(null_dir, 'DREAM', 'null_summary.csv'))
    summary_df = summary_df[summary_df.stratum == 'all']
    groups = [('pooled', 'Pooled')] + [('line: %s' % cl, cl) for cl in sorted(dream_cell_lines)]
    wb = Workbook()

    ws = wb.active; ws.title = 'Table SA DREAM'
    title_rows(ws, 'Table SA. Observed distance-synergy correlations vs degree-matched randomizations (DREAM, synergistic combinations), '
               'all 38 distance metrics.',
               'Observed: Spearman correlation between target-set distance and synergy percentile (synergy >= 0; pooled rows rank synergy '
               'within cell line). Randomizations: 1,000 degree-matched random target-set mappings, each real target set replaced by a random '
               'set of matching degree, the random combination\'s distance used with the same synergy values. z = (observed − randomization '
               'mean) / randomization SD. ' + p_note + 'q: Benjamini-Hochberg across the 38 metrics within each group. Bold: reference metric '
               'T2→N1, αD = 0.75.', 11, height=70)
    rows = []
    for group, group_label in groups:
        group_df = summary_df[summary_df.group == group].set_index('metric')
        rows += [[group_label, m, int(group_df.loc[m, 'n_units'])] +
                 list(group_df.loc[m, ['r_real', 'r_null_mean', 'r_null_sd', 'z', 'p_two_sided', 'q_bh']]) for m in order]
    value_names = ['n combinations', 'Observed ρ', 'Randomization mean ρ', 'Randomization SD', 'z', 'P (two-sided)', 'q (BH)']
    value_formats = [n_format, rho_format, rho_format, rho_format, z_format, p_format, p_format]
    print('S_observed_vs_rand_corr A DREAM rows', write_rows(ws, rows, ['Group', 'Metric family', 'Direction / set', 'αD'] + value_names,
          [22, 20, 15, 7, 13, 11, 13, 12, 8, 12, 9], value_formats, group_column=True, bold_reference=True))

    #B / C: all combinations; D / E: the same screens by drug-class stratum. The strata sheets carry a stratum column as well
    for sheet, screen, wanted in (('B', 'ONeil', ['all']), ('C', 'NCI_ALMANAC', ['all']),
                                  ('D', 'ONeil', ['tt', 'ct', 'cc', 'other']), ('E', 'NCI_ALMANAC', ['tt', 'ct', 'cc', 'other'])):
        summary_file = os.path.join(null_dir, screen, 'null_summary.csv')
        if not os.path.exists(summary_file):
            print('S_observed_vs_rand_corr %s %s skipped - no %s' % (sheet, screen_label[screen], summary_file))
            continue
        by_stratum = sheet in ('D', 'E')
        ws = wb.create_sheet('Table S%s %s%s' % (sheet, screen_label[screen], ' strata' if by_stratum else ''))
        title_rows(ws, 'Table S%s. Observed distance-synergy correlations vs degree-matched randomizations (%s, synergistic '
                   'combinations%s), all 38 distance metrics.'
                   % (sheet, screen_label[screen], ', by drug-class stratum' if by_stratum else ''),
                   'As Table SA, for %s. Pooled rows rank synergy within cell line; tissue and cell-line rows rank within that tissue or '
                   'line. Per-line rows carry the reference metrics only. %sq: Benjamini-Hochberg across the 38 metrics within each '
                   'stratum x group. Bold: reference metric T2\u2192N1, \u03b1D = 0.75.'
                   % (screen_label[screen], 'Stratum: the drug classes of the two drugs, assigned by ATC code. ' if by_stratum else ''),
                   12 if by_stratum else 11, height=70)
        screen_summary = pd.read_csv(summary_file)
        rows = []
        for stratum, stratum_label in strata:
            stratum_df = screen_summary[screen_summary.stratum == stratum]
            if stratum not in wanted or stratum_df.empty:
                continue
            groups = ['pooled'] + sorted(g for g in stratum_df.group.unique() if g.startswith('tissue: ')) \
                                + sorted(g for g in stratum_df.group.unique() if g.startswith('line: '))
            for group in groups:
                group_df = stratum_df[stratum_df.group == group].set_index('metric')
                group_name = 'Pooled' if group == 'pooled' else group.replace('tissue: ', '').replace('line: ', 'Line: ')
                for metric in order:
                    if metric not in group_df.index:
                        continue
                    lead = [stratum_label, group_name] if by_stratum else [group_name]
                    rows.append(lead + [metric] + list(group_df.loc[metric, ['n_units', 'r_real', 'r_null_mean', 'r_null_sd', 'z',
                                                                            'p_two_sided', 'q_bh']]))
        print('S_observed_vs_rand_corr %s %s rows' % (sheet, screen_label[screen]),
              write_rows(ws, rows, (['Stratum'] if by_stratum else []) + ['Group', 'Metric family', 'Direction / set', 'αD'] + value_names,
                         ([30] if by_stratum else []) + [22, 20, 15, 7, 13, 11, 13, 12, 8, 12, 9], value_formats,
                         group_column=2 if by_stratum else 1, bold_reference=True))
    wb.save(out_file); print('saved', out_file)


def screen_drug_display_names(data_dir, screen):
    """{drug id: the name to print}; the ALMANAC tables are keyed by DrugBank id, so they need the name column"""
    folder, file_name, id_column = drug_class_files[screen]
    classes = pd.read_csv(os.path.join(data_dir, folder, file_name), sep='\t')
    if id_column == 'drug_name':
        return {drug: drug_name(drug, screen) for drug in classes.drug_name}
    return classes.set_index(id_column).drug_name.to_dict()


def leave_one_drug_out(fig3_dir, fig4_dir, data_dir, out_file):
    """the pooled correlation with each drug removed in turn: sheet A DREAM, B O'Neil, C NCI ALMANAC, one row per drug"""
    drug_df = pd.read_csv(os.path.join(fig3_dir, 'leave_one_drug_out.csv'))
    subsets_df = pd.read_csv(os.path.join(fig3_dir, 'synergy_subsets.csv'))
    all_drugs = subsets_df[subsets_df.subset == 'synergistic'].set_index('metric')      # the all-drugs row of the same unit set
    pathway_of = {drug: pathway for pathway, drugs in drug_pathways(data_dir, set(drug_df.removed)).items() for drug in drugs}
    targets_of = {drug: targset.replace('_', ', ') for drug, targset in dream_drug_target_sets(data_dir).items()}
    pathway_name = {'Cell Cycle': 'Cell cycle', 'DNA Damage Response': 'DNA damage response', 'other': 'Other'}
    metrics = [(ref, 'T2→N1 (αD = 0.75)'), ('ASP_targs', 'ASP targets'), ('ASP_nbhd', 'ASP neighborhood')]
    drug_df = drug_df.assign(pathway=[pathway_name.get(pathway_of[d], pathway_of[d]) for d in drug_df.removed]) \
                     .sort_values(['pathway', 'removed'])
    wb = Workbook()

    ws = wb.active; ws.title = 'Table SA DREAM'
    title_rows(ws, 'Table SA. Leave-one-drug-out robustness of the pooled distance-synergy correlation (DREAM, synergistic combinations).',
               'Each drug was removed in turn with all of its drug-pair measurements across the five breast cancer cell lines; the remaining '
               'measurements were re-averaged to target-set combinations and the synergistic ones (mean synergy >= 0) ranked within cell line. '
               'rho: pooled Spearman correlation between distance and synergy percentile, point estimates without resampling. Removing a drug '
               'can raise the number of synergistic combinations, when an antagonistic pair leaves a shared target-set combination. Delta rho = '
               'rho after removal − rho with all drugs. Pathways: Menden et al. 2019 (\'Drug portfolio\'); targets: the putative target sets '
               'used throughout.', 12, height=76)
    column_names = ['Drug removed', 'Pathway', 'Putative targets', 'Drug-pair measurements removed', 'Synergistic combinations remaining',
                    '% remaining'] + [name for _, metric_label in metrics for name in ('ρ, %s' % metric_label, 'Δρ, %s' % metric_label)]
    header_row = header(ws, column_names); r = header_row + 1
    baseline = [all_drugs.loc[m, 'rho'] for m, _ in metrics]
    n_all = int(all_drugs.loc[ref, 'n_units'])
    first_row = ['None (all drugs)', '', '', 0, n_all, 1.0] + [v for rho in baseline for v in (rho, None)]
    for c, v in enumerate(first_row, 1):
        cell = ws.cell(r, c, v); cell.font = f(bold=True); cell.border = Border(bottom=hair)
    for drug in drug_df.itertuples():
        r += 1
        values = []
        for (metric, _), rho_all in zip(metrics, baseline):
            rho = drug_df.loc[drug.Index, metric]
            values += [rho, rho - rho_all]
        for c, v in enumerate([drug.removed, drug.pathway, targets_of[drug.removed], int(drug.n_pairs_removed), int(drug.n),
                               drug.n / n_all] + values, 1):
            ws.cell(r, c, v).font = f()
    for row_index in range(header_row + 1, r + 1):
        for c in range(1, len(column_names) + 1):
            ws.cell(row_index, c).alignment = Alignment(horizontal='left' if c <= 3 else 'right')
        ws.cell(row_index, 6).number_format = '0.0%'
        for c in range(7, len(column_names) + 1):
            ws.cell(row_index, c).number_format = rho_format
    for c in range(1, len(column_names) + 1):
        ws.cell(r, c).border = Border(bottom=thin)
    widths(ws, [22, 20, 30, 13, 14, 10] + [13, 11] * len(metrics)); ws.freeze_panes = ws.cell(header_row + 1, 1)
    print('S_leave_one_drug_out A DREAM rows %d | all drugs %+.3f, range [%+.3f, %+.3f]'
          % (r - header_row, baseline[0], drug_df[ref].min(), drug_df[ref].max()))

    screen_drugs = pd.read_csv(os.path.join(fig4_dir, 'leave_one_drug_out.csv'))
    screen_subsets = pd.read_csv(os.path.join(fig4_dir, 'synergy_subsets.csv'))
    for sheet, screen in (('B', 'ONeil'), ('C', 'NCI_ALMANAC')):
        screen_df = screen_drugs[screen_drugs.screen == screen].copy()
        screen_all = screen_subsets[(screen_subsets.screen == screen) & (screen_subsets.stratum == 'all')
                                    & (screen_subsets.subset == 'synergistic')].set_index('metric')
        targets_of = {drug: targset.replace('_', ', ') for drug, targset in screen_drug_target_sets(data_dir, screen).items()}
        names_of = screen_drug_display_names(data_dir, screen)
        screen_df['shown_name'] = [names_of.get(d, drug_name(d, screen)) for d in screen_df.removed]
        screen_df['shown_class'] = screen_df.drug_class.str.capitalize()
        screen_df = screen_df.sort_values(['shown_class', 'shown_name'])

        ws = wb.create_sheet('Table S%s %s' % (sheet, screen_label[screen]))
        title_rows(ws, 'Table S%s. Leave-one-drug-out robustness of the pooled distance-synergy correlation (%s, synergistic '
                   'combinations).' % (sheet, screen_label[screen]),
                   'As Table SA, for %s. Each drug was removed in turn with all of its drug-pair measurements across every cell line; the '
                   'remaining measurements were re-averaged to target-set combinations and the synergistic ones (mean synergy >= 0) ranked '
                   'within cell line. Drug class is assigned by ATC code, and the drugs carry their GtoPdb targets, so no curated pathway '
                   'labels exist for these screens. Delta rho = rho after removal \u2212 rho with all drugs.' % screen_label[screen],
                   12, height=76)
        screen_columns = ['Drug removed', 'Drug class', 'Targets', 'Drug-pair measurements removed',
                          'Synergistic combinations remaining', '% remaining'] + \
                         [name for _, metric_label in metrics for name in ('\u03c1, %s' % metric_label, '\u0394\u03c1, %s' % metric_label)]
        header_row = header(ws, screen_columns); r = header_row + 1
        screen_baseline = [screen_all.loc[m, 'rho'] for m, _ in metrics]
        screen_n_all = int(screen_all.loc[ref, 'n_units'])
        first_row = ['None (all drugs)', '', '', 0, screen_n_all, 1.0] + [v for rho in screen_baseline for v in (rho, None)]
        for c, v in enumerate(first_row, 1):
            cell = ws.cell(r, c, v); cell.font = f(bold=True); cell.border = Border(bottom=hair)
        for drug in screen_df.itertuples():
            r += 1
            values = []
            for (metric, _), rho_all in zip(metrics, screen_baseline):
                rho = screen_df.loc[drug.Index, metric]
                values += [rho, rho - rho_all]
            for c, v in enumerate([drug.shown_name, drug.shown_class, targets_of.get(drug.removed, ''), int(drug.n_pairs_removed),
                                   int(drug.n), drug.n / screen_n_all] + values, 1):
                ws.cell(r, c, v).font = f()
        for row_index in range(header_row + 1, r + 1):
            for c in range(1, len(screen_columns) + 1):
                ws.cell(row_index, c).alignment = Alignment(horizontal='left' if c <= 3 else 'right', vertical='top',
                                                            wrap_text=(c == 3))
            ws.cell(row_index, 6).number_format = '0.0%'
            for c in range(7, len(screen_columns) + 1):
                ws.cell(row_index, c).number_format = rho_format
        for c in range(1, len(screen_columns) + 1):
            ws.cell(r, c).border = Border(bottom=thin)
        widths(ws, [22, 14, 34, 13, 14, 10] + [13, 11] * len(metrics)); ws.freeze_panes = ws.cell(header_row + 1, 1)
        print('S_leave_one_drug_out %s %s rows %d | all drugs %+.3f, range [%+.3f, %+.3f]'
              % (sheet, screen_label[screen], r - header_row, screen_baseline[0], screen_df[ref].min(), screen_df[ref].max()))
    wb.save(out_file); print('saved', out_file)


def class_direction(fig4_dir, null_dir, out_file):
    """class-defined diffusion direction in cytotoxic x targeted combinations: one sheet, O'Neil and NCI ALMANAC"""
    summary = pd.read_csv(os.path.join(fig4_dir, 'class_direction.csv')).set_index(['screen', 'stat'])
    subsets = pd.read_csv(os.path.join(fig4_dir, 'synergy_subsets.csv'))
    subsets = subsets[(subsets.stratum == 'ct') & (subsets.subset == 'synergistic') & (subsets.metric == ref)].set_index('screen')
    stats = [('t2c', 'Targeted→cytotoxic'), ('c2t', 'Cytotoxic→targeted'),
             ('class_diff', 'Difference (targeted→cytotoxic − cytotoxic→targeted)')]
    rows = []
    for screen in ('ONeil', 'NCI_ALMANAC'):
        null = pd.read_csv(os.path.join(null_dir, screen, 'class_direction_null.csv')).set_index(['screen', 'stat'])
        summary_file = os.path.join(null_dir, screen, 'null_summary.csv')
        subset_row = subsets.loc[screen]
        if os.path.exists(summary_file):
            reference = pd.read_csv(summary_file)
            reference = reference[(reference.stratum == 'ct') & (reference.group == 'pooled') & (reference.metric == ref)].iloc[0]
            rows.append([screen_label[screen], 'Reference (T2→N1, αD = 0.75)', int(reference.n_units), reference.r_real,
                         subset_row.lo, subset_row.hi, reference.r_null_mean, reference.r_null_sd, reference.p_two_sided])
        else:
            print('%s: no null_summary.csv, the reference row carries no randomization columns' % screen)
            rows.append([screen_label[screen], 'Reference (T2→N1, αD = 0.75)', int(subset_row.n_units), subset_row.rho,
                         subset_row.lo, subset_row.hi, None, None, None])
        for stat, stat_label in stats:
            null_row = null.loc[(screen, stat)]
            lo = hi = None
            if stat != 'class_diff':
                boot = summary.loc[(screen, stat)]; lo, hi = boot.lo, boot.hi
            rows.append([screen_label[screen], stat_label, int(null_row.n_units), null_row.r_real, lo, hi,
                         null_row.r_null_mean, null_row.r_null_sd, null_row.p_two_sided])

    wb = Workbook(); ws = wb.active; ws.title = 'S_class_direction'
    column_names = ['Screen', 'Direction', 'n combinations', 'Observed ρ', '95% CI low', '95% CI high', 'Null mean ρ', 'Null SD', 'z',
                    'P (two-sided)']
    title_rows(ws, 'Table S_class_direction. Class-defined diffusion direction in cytotoxic × targeted combinations '
               "(O'Neil and NCI ALMANAC).",
               'Cytotoxic × targeted combinations (synergistic; target-set level; synergy percentile within cell line, pooled across cell '
               'lines). Reference: T2→N1, αD = 0.75 (drug 1 = larger neighborhood; the same values as S_observed_vs_rand_corr and '
               'S_synergy_subsets). Targeted→cytotoxic / cytotoxic→targeted: diffusion from the targeted (cytotoxic) drug\'s targets to the '
               'cytotoxic (targeted) drug\'s neighborhood, αD = 0.75. Difference: ρ(targeted→cytotoxic) − ρ(cytotoxic→targeted), which the '
               'text reports with a P rather than a CI. CI: paired drug-level bootstrap (1,000 resamples), 95% percentile CI. '
               'Randomizations: 1,000 degree-matched random target-set mappings of both drugs. z = (observed − randomization mean) / '
               'randomization SD. ' + p_note, len(column_names), height=78)
    row = header(ws, column_names)
    for position, values in enumerate(rows):
        row += 1
        for column, value in enumerate(values[:8] + [None, values[8]], 1):
            ws.cell(row, column, None if (value is None or (isinstance(value, float) and pd.isna(value))) else value)
        if ws.cell(row, 7).value is not None:
            ws.cell(row, 9, '=(D%d-G%d)/H%d' % (row, row, row))
        for column in range(1, len(column_names) + 1):
            cell = ws.cell(row, column); cell.font = f()
            cell.alignment = Alignment(horizontal='left' if column <= 2 else 'right')
            cell.number_format = n_format if column == 3 else (p_format if column == 10 else rho_format)
        if position == len(stats):
            for column in range(1, len(column_names) + 1):
                ws.cell(row, column).border = Border(bottom=hair)
    for column in range(1, len(column_names) + 1):
        ws.cell(row, column).border = Border(bottom=thin)
    widths(ws, [14, 46, 14, 12, 12, 12, 13, 10, 8, 13])
    wb.calculation.fullCalcOnLoad = True
    print('S_class_direction rows', len(rows))
    wb.save(out_file); print('saved', out_file)


def expression_filtering(expr_dir, out_file):
    """targets removed by expression filtering: sheet A DREAM, sheet B O'Neil, one row per affected targeted drug"""
    removed = pd.read_csv(os.path.join(expr_dir, 'removed_targets.csv'))
    column_names = ['Drug', 'Targets', 'Lines tested', 'Lines with targets filtered', 'Lines with no expressed target',
                    'Removed targets (lines)']
    wb = Workbook(); wb.remove(wb.active)
    for sheet, screen in (('A DREAM', 'DREAM'), ("B O'Neil", 'ONeil')):
        screen_df = removed[removed.screen == screen].sort_values(['n_lines_trimmed', 'n_lines_no_expressed_target', 'drug'],
                                                                  ascending=[False, False, True])
        ws = wb.create_sheet(sheet)
        title_rows(ws, 'Table S_expression %s. Targets removed by expression filtering (%s).' % (sheet[0], screen_label[screen]),
                   'Targeted drugs with at least one target removed by expression filtering in at least one cell line. A target is removed '
                   'in a cell line if it is measured and not expressed (zFPKM < −3); unmeasured targets are kept. Lines tested: cell lines '
                   'with expression data in which the drug was tested. Lines with targets filtered: at least one target removed and at least '
                   'one kept. Lines with no expressed target: all targets removed, so the drug × cell line leaves the filtered analysis. '
                   'Removed targets: the number of cell lines in which each target was removed, in parentheses.', len(column_names), height=64)
        row = header(ws, column_names)
        for _, drug_row in screen_df.iterrows():
            row += 1
            values = [drug_name(drug_row.drug, screen), drug_row.targets.replace(';', ', '), int(drug_row.n_lines_tested),
                      int(drug_row.n_lines_trimmed), int(drug_row.n_lines_no_expressed_target), drug_row.removed_targets_lines]
            for column, value in enumerate(values, 1):
                cell = ws.cell(row, column, value); cell.font = f()
                cell.alignment = Alignment(horizontal='left' if column in (1, 2, 6) else 'right', vertical='top',
                                           wrap_text=column in (2, 6))
        for column in range(1, len(column_names) + 1):
            ws.cell(row, column).border = Border(bottom=thin)
        widths(ws, [16, 40, 10, 12, 14, 48])
        print('S_expression %s: %d drugs' % (sheet, len(screen_df)))
    wb.save(out_file); print('saved', out_file)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--tables', metavar='name', nargs='+', choices=table_names, default=table_names)
    parser.add_argument('--fig2_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure2'))
    parser.add_argument('--fig3_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure3'))
    parser.add_argument('--fig4_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure4'))
    parser.add_argument('--expr_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure5'))
    parser.add_argument('--null_dir', metavar='dir', default=os.path.join(repo, 'results', 'null_correlations'))
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'results', 'tables'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    out_files = {t: os.path.join(args.out_dir, 'Table_%s.xlsx' % t) for t in args.tables}
    for path in out_files.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)
    os.makedirs(args.out_dir, exist_ok=True)

    if 'S_observed_vs_rand_dist' in args.tables:
        observed_vs_rand_dist(args.fig2_dir, out_files['S_observed_vs_rand_dist'])
    if 'S_gi_correlations' in args.tables:
        gi_correlations(args.fig2_dir, out_files['S_gi_correlations'])
    if 'S_synergy_subsets' in args.tables:
        synergy_subsets(args.fig3_dir, args.fig4_dir, out_files['S_synergy_subsets'])
    if 'S_observed_vs_rand_corr' in args.tables:
        observed_vs_rand_corr(args.null_dir, out_files['S_observed_vs_rand_corr'])
    if 'S_leave_one_drug_out' in args.tables:
        leave_one_drug_out(args.fig3_dir, args.fig4_dir, args.data_dir, out_files['S_leave_one_drug_out'])
    if 'S_class_direction' in args.tables:
        class_direction(args.fig4_dir, args.null_dir, out_files['S_class_direction'])
    if 'S_expression' in args.tables:
        expression_filtering(args.expr_dir, out_files['S_expression'])


if __name__ == '__main__':
    main()
