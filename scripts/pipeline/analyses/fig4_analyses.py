"""
Figure 4 analyses: does the distance-synergy association replicate in two screens with more diverse drug classes, and does the
direction in which distance is measured matter? Sections run with --sections (default all). The degree-matched null of Figure 4C
and 4D is not here: it comes from calc_null_correlations.py (null_summary.csv and null_draws_reference.csv).

Screens are the O'Neil screen (Loewe synergy, 39 lines) and the NCI ALMANAC (ComboScore, 60 lines). Units are (cell line,
target-set combination) as in Figure 3, synergy averaged over the combination's drug pairs and ranked within the line;
'synergistic' = synergy >= 0. Uncertainty everywhere: the paired drug-level bootstrap (lib/stats.py). Drug pairs carry a
drug-class stratum from their two drugs' ATC codes: tt (targeted x targeted), ct (cytotoxic x targeted), cc and other.
Drugs whose only targets of known action are DNA are left out (lib/load_inputs.dna_rule_drugs).

synergy_subsets: rho per synergy subset (synergistic, antagonistic, all) and per stratum for the 38 metrics, with the two
    contrasts of Figure 3 (synergistic - antagonistic, and synergy - antagonism strength = their sum).
tissues: rho pooled, per tissue, with each tissue left out (leave-one-tissue-out) and per cell line, synergistic combinations.
leave_one_drug_out: every drug removed in turn (stats.leave_one_out; point estimates, no resampling).
orientation: in cytotoxic x targeted combinations, is the targeted drug's target set T1 or T2? T1 = the set with the larger
    merged PageRank-Nibble neighborhood, so the reference metric T2->N1 diffuses targeted -> cytotoxic whenever the targeted
    drug is T2. Counted over synergistic units and over distinct target-set combinations.
class_direction: the two directions of the cytotoxic x targeted distance (class_direction.py): targeted -> cytotoxic (t2c)
    against cytotoxic -> targeted (c2t), and the size direction T1->N2 against T2->N1, each with its difference. These are the
    stored distances relabeled, not new ones; their degree-matched null is calc_class_direction_null.py.
screen_description: the drugs entering the analysis per class, and each drug x cell line single-drug response at the drug's
    top combination concentration (Figure 4A and 4B; the ALMANAC also per screening site for the supplement).
viability_gradient: rho across bins of the drugs' single-drug response (viability_gradient.py, as Figure 3), per stratum
    (tt and ct) and per tissue, with the bins cut on the average response, the more and the less effective drug. The
    cytotoxic x targeted bins carry the class-ordered distance t2c as well as the reference metric.

Out (out_dir), one row per screen throughout:
    synergy_subsets.csv           screen, stratum, metric, subset, rho, lo, hi, n_units, n_drugs
    tissues.csv                   screen, unit (pooled, tissue, LOTO, line), metric, rho, lo, hi, n_units
    leave_one_drug_out.csv        screen, removed, drug_class, n_pairs_removed, n, rho per metric
    orientation.csv               screen, unit_set, n, targeted_is_T2, targeted_is_T1, share_targeted_T2
    class_direction.csv           screen, stat (T1_to_N2, T2_to_N1, size_diff, t2c, c2t, class_diff), rho, lo, hi, n_units,
                                  n_combos, targeted_is_T1_combos
    screen_summary.csv            screen, cell lines, tissues, drugs screened and analyzed per class, pairs per stratum
    drugs.csv                     screen, drug, name, drug_class, in_analysis
    single_drug_response.csv      screen, site, cl, drug, drug_class, response, conc, in_analysis
    viability_gradient.csv        screen, stratum, score, unit (pooled or tissue), bin, metric, response_median, rho, lo, hi,
                                  n_pairs, n_drugs
    viability_gradient_differences.csv  screen, stratum, score, contrast (first - last bin), metric, difference, lo, hi,
                                  frac_resamples_below_0

Run: python fig4_analyses.py
     python fig4_analyses.py --sections viability_gradient --screens ONeil

Options:
    --sections name [name ...]  synergy_subsets, tissues, leave_one_drug_out, orientation, class_direction,
                                screen_description, viability_gradient (default all)
    --screens name [name ...]   ONeil, NCI_ALMANAC (default both)
    --B n                       bootstrap resamples (default 1000)
    --seed n                    one random seed for every section, instead of the per-section seeds used for the paper
    --dist_dir dir              screen distances in dir/<screen>/multi_targ_38_dist_metric_dicts.pkl instead of
                                results/distances/
    --nbhd_file file            neighborhoods for the orientation instead of results/neighborhoods/<screen>/PRN_nbhd_opt_alpha.pkl
    --data_dir dir              read the screen files from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/figure4/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import numpy as np, pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from stats import ci, drug_level_bootstrap, leave_one_out
from load_inputs import drug_class_files, screen_drug_pairs, screen_drug_classes, screen_single_drug_response
from viability_gradient import binned_pairs, gradient
from class_direction import direction_stats, orient_by_class, orientation, with_differences

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
alphas = [0.06, 0.15, 0.3, 0.45, 0.6, 0.75]
directions = ['T1_to_T2', 'T2_to_T1', 'T1_to_N2', 'T2_to_N1', 'N1_to_N2', 'N2_to_N1']
metrics = ['%s@%s' % (d, a) for d in directions for a in alphas] + ['ASP_nbhd', 'ASP_targs']
file_metric_name = {'ASP_nbhd': 'ASP', 'ASP_targs': 'SP_targs'}    # names in the distance files
reference = 'T2_to_N1@0.75'
leave_out_metrics = [reference, 'ASP_nbhd', 'ASP_targs']
screen_names = ['ONeil', 'NCI_ALMANAC']
section_names = ['synergy_subsets', 'tissues', 'leave_one_drug_out', 'orientation', 'class_direction',
                 'screen_description', 'viability_gradient']
#the seeds each section ran with for the paper
section_seeds = {'synergy_subsets': 0, 'tissues': 5, 'class_direction': 6, 'viability_gradient': 13}
#strata a section reports: the drug classes of the pair, 'class' = the three classes together, 'all' = every pair
strata_of = {'all': None, 'class': ('tt', 'ct', 'cc'), 'tt': ('tt',), 'ct': ('ct',), 'cc': ('cc',), 'other': ('other',)}
min_combos_per_stratum = 20                                        # strata with fewer combinations are not reported


def screen_pairs(data_dir, screen, dist_file):
    """the screen's combination experiments with their target-set combination's 38 distances (lib/load_inputs.screen_drug_pairs)"""
    pairs = screen_drug_pairs(data_dir, screen)
    metric_to_dist_dict = pickle.load(open(dist_file, 'rb'))
    for metric in metrics:
        name = file_metric_name.get(metric, metric.split('@')[0])
        combo_to_dist = metric_to_dist_dict[name][float(metric.split('@')[1]) if '@' in metric else 0]
        pairs[metric] = pairs.combo.map(combo_to_dist)
    return pairs.dropna(subset=[reference]).reset_index(drop=True)


def nbhd_file(args, screen):
    """the neighborhoods the orientation reads (the screen's own store unless one is given)"""
    return args.nbhd_file or os.path.join(repo, 'results', 'neighborhoods', screen, 'PRN_nbhd_opt_alpha.pkl')


def stratum_pairs(pairs, stratum):
    """the pairs of one stratum ('all': every pair)"""
    keep = strata_of[stratum]
    return pairs if keep is None else pairs[pairs.stratum.isin(keep)].reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--screens', metavar='name', nargs='+', choices=screen_names, default=screen_names)
    parser.add_argument('--B', metavar='n', type=int, default=1000)
    parser.add_argument('--seed', metavar='n', type=int, default=None)
    parser.add_argument('--dist_dir', metavar='dir', default=os.path.join(repo, 'results', 'distances'))
    parser.add_argument('--nbhd_file', metavar='file', default=None)
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure4'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    section_files = {'synergy_subsets': ['synergy_subsets.csv'], 'tissues': ['tissues.csv'],
                     'leave_one_drug_out': ['leave_one_drug_out.csv'], 'orientation': ['orientation.csv'],
                     'class_direction': ['class_direction.csv'],
                     'screen_description': ['screen_summary.csv', 'drugs.csv', 'single_drug_response.csv'],
                     'viability_gradient': ['viability_gradient.csv', 'viability_gradient_differences.csv']}
    out_files = {f: os.path.join(args.out_dir, f) for s in args.sections for f in section_files[s]}
    for path in out_files.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)
    os.makedirs(args.out_dir, exist_ok=True)
    pd.set_option('display.width', 250)
    #one generator per section, drawn on across screens and strata, as the paper ran it
    rngs = {section: np.random.default_rng(args.seed if args.seed is not None else section_seeds.get(section, 0))
            for section in section_names}

    pairs_of_screen = {}
    for screen in args.screens:
        dist_file = os.path.join(args.dist_dir, screen, 'multi_targ_38_dist_metric_dicts.pkl')
        pairs = screen_pairs(args.data_dir, screen, dist_file)
        pairs_of_screen[screen] = pairs
        units = pairs.groupby(['cl', 'combo']).s.mean()
        print('%s: experiments %d %s | lines %d | tissues %d | drugs %d | units %d (synergistic %d)'
              % (screen, len(pairs), pairs.stratum.value_counts().to_dict(), pairs.cl.nunique(), pairs.tissue.nunique(),
                 len(set(pairs.a) | set(pairs.b)), len(units), (units >= 0).sum()), flush=True)

    #rho per synergy subset and stratum, with the two contrasts from the same resamples
    if 'synergy_subsets' in args.sections:
        rows = []
        for screen, pairs in pairs_of_screen.items():
            for stratum in strata_of:
                in_stratum = stratum_pairs(pairs, stratum)
                if in_stratum.combo.nunique() < min_combos_per_stratum:
                    continue
                bootstrap = drug_level_bootstrap(in_stratum, metrics)
                subsets = {'synergistic': 'pos', 'antagonistic': 'neg', 'all': 'all'}
                all_pairs = np.ones(len(in_stratum))
                observed = {label: bootstrap.correlations(all_pairs, subset) for label, subset in subsets.items()}
                resampled = {label: [] for label in subsets}
                for counts in bootstrap.draws(rngs['synergy_subsets'], args.B):
                    for label, subset in subsets.items():
                        resampled[label].append(bootstrap.correlations(counts, subset))
                for metric in metrics:
                    for label in subsets:
                        boot_rho = np.array([r[metric] for r in resampled[label]])
                        rows.append(dict(screen=screen, stratum=stratum, metric=metric, subset=label,
                                         rho=observed[label][metric], lo=ci(boot_rho)[0], hi=ci(boot_rho)[1],
                                         n_units=observed[label]['n'], n_drugs=bootstrap.n_drugs))
                    for label, sign in (('synergistic - antagonistic', -1), ('synergy - antagonism strength', 1)):
                        boot_rho = np.array([r[metric] + sign * q[metric]
                                             for r, q in zip(resampled['synergistic'], resampled['antagonistic'])])
                        rows.append(dict(screen=screen, stratum=stratum, metric=metric, subset=label, n_units=np.nan,
                                         rho=observed['synergistic'][metric] + sign * observed['antagonistic'][metric],
                                         lo=ci(boot_rho)[0], hi=ci(boot_rho)[1], n_drugs=bootstrap.n_drugs))
                print('synergy_subsets %-11s %-5s units synergistic/antagonistic/all %d/%d/%d | %s %+.3f'
                      % (screen, stratum, observed['synergistic']['n'], observed['antagonistic']['n'],
                         observed['all']['n'], reference, observed['synergistic'][reference]), flush=True)
        pd.DataFrame(rows).to_csv(out_files['synergy_subsets.csv'], index=False)

    #rho pooled, per tissue, with each tissue left out, and per cell line
    if 'tissues' in args.sections:
        rows = []
        for screen, pairs in pairs_of_screen.items():
            with_tissue = pairs.dropna(subset=['tissue']).reset_index(drop=True)
            lines_of_tissue = {t: sorted(with_tissue[with_tissue.tissue == t].cl.unique())
                               for t in sorted(with_tissue.tissue.unique())}
            unit_to_lines = {'pooled': None}
            unit_to_lines.update({'tissue: ' + t: lines for t, lines in lines_of_tissue.items()})
            unit_to_lines.update({'without ' + t: sorted(set(with_tissue.cl) - set(lines))
                                  for t, lines in lines_of_tissue.items()})
            unit_to_lines.update({'line: ' + cl: [cl] for cl in sorted(with_tissue.cl.unique())})
            bootstrap = drug_level_bootstrap(with_tissue, [reference, 'ASP_nbhd'])
            all_pairs = np.ones(len(with_tissue))
            observed = {unit: bootstrap.correlations(all_pairs, 'pos', lines) for unit, lines in unit_to_lines.items()}
            resampled = {unit: [] for unit in unit_to_lines}
            for counts in bootstrap.draws(rngs['tissues'], args.B):
                for unit, lines in unit_to_lines.items():
                    resampled[unit].append(bootstrap.correlations(counts, 'pos', lines))
            for unit in unit_to_lines:
                for metric in (reference, 'ASP_nbhd'):
                    boot_rho = np.array([r[metric] for r in resampled[unit]])
                    rows.append(dict(screen=screen, unit=unit, metric=metric, rho=observed[unit][metric],
                                     lo=ci(boot_rho)[0], hi=ci(boot_rho)[1], n_units=observed[unit]['n']))
            print('tissues %s: pooled %+.3f | %s' % (screen, observed['pooled'][reference], ' | '.join(
                  '%s %+.3f' % (t, observed['tissue: ' + t][reference]) for t in lines_of_tissue)), flush=True)
        pd.DataFrame(rows).to_csv(out_files['tissues.csv'], index=False)

    #every drug removed in turn
    if 'leave_one_drug_out' in args.sections:
        drug_dfs = []
        for screen, pairs in pairs_of_screen.items():
            drug_to_class = screen_drug_classes(args.data_dir, screen)
            drug_df = leave_one_out(pairs, leave_out_metrics)
            drug_df['drug_class'] = drug_df.removed.map(drug_to_class)
            drug_dfs.append(drug_df.assign(screen=screen))
            print('leave_one_drug_out %s: %d drugs | %s range [%+.3f, %+.3f]'
                  % (screen, len(drug_df), reference, drug_df[reference].min(), drug_df[reference].max()), flush=True)
        columns = ['screen', 'removed', 'drug_class', 'n_pairs_removed', 'n'] + leave_out_metrics
        pd.concat(drug_dfs)[columns].to_csv(out_files['leave_one_drug_out.csv'], index=False)

    #is the targeted drug's target set T1 or T2 in cytotoxic x targeted combinations?
    if 'orientation' in args.sections:
        rows = []
        for screen, pairs in pairs_of_screen.items():
            targeted_is_t1 = orientation(args.data_dir, screen, sorted(pairs[pairs.stratum == 'ct'].combo.unique()),
                                         nbhd_file(args, screen))
            synergistic = pairs[(pairs.stratum == 'ct') & pairs.combo.isin(targeted_is_t1)].groupby(['cl', 'combo']).s.mean()
            unit_sets = {'synergistic units': [targeted_is_t1[combo] for _, combo in synergistic[synergistic >= 0].index],
                         'distinct combos': list(targeted_is_t1.values())}
            for unit_set, roles in unit_sets.items():
                as_t2 = sum(1 for is_t1 in roles if not is_t1)
                rows.append(dict(screen=screen, unit_set=unit_set, n=len(roles), targeted_is_T2=as_t2,
                                 targeted_is_T1=len(roles) - as_t2, share_targeted_T2=as_t2 / len(roles)))
            print('orientation %s: synergistic ct units %d, targeted = drug 2 in %.1f%% | distinct combos %d, %.1f%%'
                  % (screen, rows[-2]['n'], 100 * rows[-2]['share_targeted_T2'], rows[-1]['n'],
                     100 * rows[-1]['share_targeted_T2']), flush=True)
        pd.DataFrame(rows).to_csv(out_files['orientation.csv'], index=False)

    #the two directions of the cytotoxic x targeted distance, observed with bootstrap CIs (the null: calc_class_direction_null.py)
    if 'class_direction' in args.sections:
        rows = []
        for screen, pairs in pairs_of_screen.items():
            ct_pairs = orient_by_class(pairs, args.data_dir, screen, nbhd_file(args, screen))
            directions = [reference, 'T1_to_N2@0.75', 't2c', 'c2t']
            bootstrap = drug_level_bootstrap(ct_pairs, directions)
            observed_rho = bootstrap.correlations(np.ones(len(ct_pairs)))
            observed = with_differences(observed_rho)
            resampled = [with_differences(bootstrap.correlations(counts))
                         for counts in bootstrap.draws(rngs['class_direction'], args.B)]
            for stat in direction_stats:
                boot_rho = np.array([r[stat] for r in resampled])
                rows.append(dict(screen=screen, stat=stat, rho=observed[stat], lo=ci(boot_rho)[0], hi=ci(boot_rho)[1],
                                 n_units=observed_rho['n'], n_combos=ct_pairs.combo.nunique(),
                                 targeted_is_T1_combos=int(ct_pairs.drop_duplicates('combo').targeted_is_T1.sum())))
            print('class_direction %-11s t2c %+.3f [%+.3f, %+.3f] | c2t %+.3f | class_diff %+.3f | size_diff %+.3f'
                  % (screen, observed['t2c'], rows[-3]['lo'], rows[-3]['hi'], observed['c2t'], observed['class_diff'],
                     observed['size_diff']), flush=True)
        pd.DataFrame(rows).to_csv(out_files['class_direction.csv'], index=False)

    #the drugs entering the analysis, and their single-drug response
    if 'screen_description' in args.sections:
        drug_rows, summary_rows, response_dfs = [], [], []
        for screen, pairs in pairs_of_screen.items():
            drug_to_class = screen_drug_classes(args.data_dir, screen)
            folder, file_name, id_column = drug_class_files[screen]
            class_table = pd.read_csv(os.path.join(args.data_dir, folder, file_name), sep='\t')
            name_of_drug = dict(zip(class_table[id_column], class_table.drug_name))
            response = screen_single_drug_response(args.data_dir, screen)
            if screen == 'NCI_ALMANAC':
                response = pd.concat([response, screen_single_drug_response(args.data_dir, screen, per_site=True)])
            analyzed = set(pairs.a) | set(pairs.b)
            screened = set(response.drug)
            for drug in sorted(screened | analyzed):
                drug_rows.append(dict(screen=screen, drug=drug, name=name_of_drug.get(drug, drug),
                                      drug_class=drug_to_class.get(drug, 'unmapped'), in_analysis=drug in analyzed))
            drug_df = pd.DataFrame([r for r in drug_rows if r['screen'] == screen])
            summary_rows.append(dict(screen=screen, cell_lines=pairs.cl.nunique(), tissues=pairs.tissue.nunique(),
                                     drugs_screened=len(screened), drugs_in_analysis=len(analyzed),
                                     **{'drugs_' + c: int(((drug_df.drug_class == c) & drug_df.in_analysis).sum())
                                        for c in ('targeted', 'cytotoxic', 'other')},
                                     drug_pairs=pairs[['a', 'b']].drop_duplicates().shape[0],
                                     target_set_combos=pairs.combo.nunique(), pair_line_measurements=len(pairs),
                                     **{'pairs_' + s: int((pairs.stratum == s).sum()) for s in ('tt', 'ct', 'cc', 'other')}))
            response['screen'] = screen
            response['drug_class'] = response.drug.map(lambda d: drug_to_class.get(d, 'unmapped'))
            response['in_analysis'] = response.drug.isin(analyzed)
            response_dfs.append(response)
            print('screen_description %s: drugs screened %d, analyzed %d | single-drug response rows %d'
                  % (screen, len(screened), len(analyzed), len(response)), flush=True)
        pd.DataFrame(summary_rows).to_csv(out_files['screen_summary.csv'], index=False)
        pd.DataFrame(drug_rows).to_csv(out_files['drugs.csv'], index=False)
        columns = ['screen', 'site', 'cl', 'drug', 'drug_class', 'response', 'conc', 'in_analysis']
        pd.concat(response_dfs)[columns].to_csv(out_files['single_drug_response.csv'], index=False)

    #rho across bins of the drugs' single-drug response, per stratum
    if 'viability_gradient' in args.sections:
        bin_dfs, difference_dfs = [], []
        for screen, pairs in pairs_of_screen.items():
            for stratum in ('tt', 'ct'):
                #the cytotoxic x targeted pairs carry the class-ordered distance too, targeted set -> cytotoxic neighborhood
                in_stratum = (orient_by_class(pairs, args.data_dir, screen, nbhd_file(args, screen)) if stratum == 'ct'
                              else stratum_pairs(pairs, stratum))
                gradient_metrics = [reference] + (['t2c'] if stratum == 'ct' else [])
                for score in ('mean', 'min', 'max'):
                    binned = binned_pairs(in_stratum, score=score)
                    tissues = {'tissue: ' + t: sorted(binned[binned.tissue == t].cl.unique())
                               for t in sorted(binned.tissue.dropna().unique())}
                    bin_df, difference_df, tissue_df = gradient(binned, gradient_metrics, rngs['viability_gradient'],
                                                                args.B, groups=tissues)
                    labels = dict(screen=screen, stratum=stratum, score=score)
                    tissue_df = tissue_df.rename(columns={'cl': 'unit'})
                    bin_dfs.append(pd.concat([bin_df.assign(unit='pooled'), tissue_df]).assign(**labels))
                    difference_dfs.append(difference_df.assign(**labels))
                    for metric in gradient_metrics:
                        bins, difference = bin_df[bin_df.metric == metric], difference_df[difference_df.metric == metric]
                        print('viability_gradient %-11s %-3s %-5s %-13s: %s | first - last %+.3f [%+.3f, %+.3f]'
                              % (screen, stratum, score, metric, ' '.join('%+.2f' % r for r in bins.rho),
                                 difference.difference.iloc[0], difference.lo.iloc[0], difference.hi.iloc[0]), flush=True)
        columns = ['screen', 'stratum', 'score', 'unit', 'bin', 'metric', 'response_median', 'rho', 'lo', 'hi',
                   'n_pairs', 'n_drugs']
        pd.concat(bin_dfs)[columns].to_csv(out_files['viability_gradient.csv'], index=False)
        pd.concat(difference_dfs).to_csv(out_files['viability_gradient_differences.csv'], index=False)


if __name__ == '__main__':
    main()
