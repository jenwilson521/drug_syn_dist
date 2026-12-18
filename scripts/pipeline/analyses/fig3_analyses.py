"""
Figure 3 analyses: in the DREAM breast cancer screen, does network distance track synergy, and what carries the association?
Sections run with --sections (default all). The degree-matched null of Figure 3A and 3B is not here: it comes from
calc_null_correlations.py (null_summary.csv and null_draws_reference.csv).

Units are (cell line, target-set combination), synergy averaged over the combination's drug pairs and ranked within the line;
'synergistic' = synergy >= 0. Uncertainty everywhere: the paired drug-level bootstrap (scripts/ch1/lib/stats.py), drugs
resampled with replacement and the pair weight = count(a) x count(b), so a combination counts as often as its drug pairs are
drawn. The viability gradient works at drug-pair level instead, each experiment its own unit, because single-drug response is
a property of the experiment, not of the target sets.

synergy_subsets: rho per synergy subset (synergistic, antagonistic, all) for the 38 metrics, and how strong the two are
    relative to each other: synergy - antagonism strength = rho(synergistic) + rho(antagonistic), from the same resamples
    (adding them compares magnitudes, because a positive rho within antagonistic pairs means closer -> more antagonistic).
cell_lines: rho per cell line and with each line left out (leave-one-cell-line-out), synergistic combinations.
leave_one_pathway_out: all drugs annotated to a pathway removed at once (Menden et al. 2019 'Drug portfolio' sheet).
leave_one_drug_out: every drug removed in turn (stats.leave_one_out; point estimates, no resampling).
viability_gradient: rho across bins of the drugs' single-agent viability (lib/viability_gradient.py; the same functions serve
    the other screens in Figure 4), with the bins cut on average viability, and on the more and the less effective drug.

Out (out_dir):
    synergy_subsets.csv               metric, subset (synergistic, antagonistic, all, synergy - antagonism strength),
                                      rho, lo, hi, n_units
    cell_lines.csv                    unit (cell line or 'without <line>'), metric, rho, lo, hi, n_units
    leave_one_pathway_out.csv         pathway, n_drugs_removed, n_drugs_left, metric, rho, lo, hi, n_units
    leave_one_drug_out.csv            removed, n_pairs_removed, n, rho per metric
    viability_gradient.csv            bin, metric, response_median, rho, lo, hi, n_pairs, n_drugs (quintiles of average viability)
    viability_gradient_per_line.csv   cl, bin, metric, response_median, rho, n_pairs
    viability_gradient_variants.csv   variant, then the viability_gradient.csv columns
    viability_gradient_differences.csv  variant, contrast (first - last bin), metric, difference, lo, hi, frac_resamples_below_0
    viability_gradient_pairs.csv      the binned pairs behind the quintiles: cl, drugs, synergy, reference distance, viabilities

Run: python fig3_analyses.py
     python fig3_analyses.py --sections viability_gradient

Options:
    --sections name [name ...]  synergy_subsets, cell_lines, leave_one_pathway_out, leave_one_drug_out, viability_gradient
                                (default all)
    --B n                       bootstrap resamples (default 1000)
    --seed n                    random seed (default 0, as run for the paper)
    --real_dist file            DREAM distances instead of results/distances/DREAM/multi_targ_38_dist_metric_dicts.pkl
    --data_dir dir              read the screen files from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/figure3/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import numpy as np, pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from stats import ci, drug_level_bootstrap, leave_one_out
from load_inputs import dream_drug_pairs, dream_cell_lines
from viability_gradient import binned_pairs, gradient

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
alphas = [0.06, 0.15, 0.3, 0.45, 0.6, 0.75]
directions = ['T1_to_T2', 'T2_to_T1', 'T1_to_N2', 'T2_to_N1', 'N1_to_N2', 'N2_to_N1']
metrics = ['%s@%s' % (d, a) for d in directions for a in alphas] + ['ASP_nbhd', 'ASP_targs']
file_metric_name = {'ASP_nbhd': 'ASP', 'ASP_targs': 'SP_targs'}    # names in the distance files
reference = 'T2_to_N1@0.75'
leave_out_metrics = [reference, 'ASP_nbhd', 'ASP_targs']
section_names = ['synergy_subsets', 'cell_lines', 'leave_one_pathway_out', 'leave_one_drug_out', 'viability_gradient']
#bins of the pair's single-drug viability: name, bins, score, high-confidence fits only
gradient_variants = [('quartiles', 4, 'mean', False), ('deciles', 10, 'mean', False),
                     ('IC50 reached by both drugs', 5, 'mean', True),
                     ('more effective drug', 5, 'min', False), ('less effective drug', 5, 'max', False)]
pathway_file = '41467_2019_9799_MOESM3_ESM (1).xlsx'               # Menden et al. 2019 Nat Commun supplementary data


def dream_pairs(data_dir, dist_file):
    """DREAM combination experiments with their target-set combination's 38 distances (combinations without a distance dropped)"""
    pairs = dream_drug_pairs(data_dir)
    metric_to_dist_dict = pickle.load(open(dist_file, 'rb'))
    for metric in metrics:
        name = file_metric_name.get(metric, metric.split('@')[0])
        combo_to_dist = metric_to_dist_dict[name][float(metric.split('@')[1]) if '@' in metric else 0]
        pairs[metric] = pairs.combo.map(combo_to_dist)
    return pairs.dropna(subset=[reference]).reset_index(drop=True)


def drug_pathways(data_dir, drugs):
    """{pathway: its drugs} from Menden et al. 2019 ('Drug portfolio' sheet), matched on the challenge drug name"""
    portfolio = pd.read_excel(os.path.join(data_dir, 'DREAM_inputs', pathway_file), sheet_name='Drug portfolio', header=16)
    drug_to_pathway = dict(zip(portfolio['Challenge drug name'], portfolio['Pathway']))
    drug_to_pathway['CHK1'] = drug_to_pathway.get('CHEK1')         # the challenge calls it CHK1, Menden CHEK1
    missing = sorted(d for d in drugs if not drug_to_pathway.get(d))
    if missing:
        raise ValueError('no pathway for %s' % ', '.join(missing))
    pathway_to_drugs = {}
    for drug in sorted(drugs):
        pathway_to_drugs.setdefault(drug_to_pathway[drug], []).append(drug)
    return pathway_to_drugs


def bootstrap_rows(pairs, metrics_used, unit_to_lines, rng, B):
    """
        rho and bootstrap CI for each set of cell lines, from one set of resamples

        :param unit_to_lines: {row label: lines to keep}, e.g. one line, or every line but one
        :return: rows with unit, metric, rho, lo, hi, n_units
    """
    bootstrap = drug_level_bootstrap(pairs, metrics_used)
    all_pairs = np.ones(len(pairs))
    observed = {unit: bootstrap.correlations(all_pairs, 'pos', lines) for unit, lines in unit_to_lines.items()}
    resampled = {unit: [] for unit in unit_to_lines}
    for counts in bootstrap.draws(rng, B):
        for unit, lines in unit_to_lines.items():
            resampled[unit].append(bootstrap.correlations(counts, 'pos', lines))
    rows = []
    for unit in unit_to_lines:
        for metric in metrics_used:
            boot_rho = np.array([r[metric] for r in resampled[unit]])
            rows.append(dict(unit=unit, metric=metric, rho=observed[unit][metric], lo=ci(boot_rho)[0], hi=ci(boot_rho)[1],
                             n_units=observed[unit]['n']))
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--B', metavar='n', type=int, default=1000)
    parser.add_argument('--seed', metavar='n', type=int, default=0)
    parser.add_argument('--real_dist', metavar='file',
                        default=os.path.join(repo, 'results', 'distances', 'DREAM', 'multi_targ_38_dist_metric_dicts.pkl'))
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure3'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    section_files = {'synergy_subsets': ['synergy_subsets.csv'], 'cell_lines': ['cell_lines.csv'],
                     'leave_one_pathway_out': ['leave_one_pathway_out.csv'], 'leave_one_drug_out': ['leave_one_drug_out.csv'],
                     'viability_gradient': ['viability_gradient.csv', 'viability_gradient_per_line.csv',
                                            'viability_gradient_variants.csv', 'viability_gradient_differences.csv',
                                            'viability_gradient_pairs.csv']}
    out_files = {f: os.path.join(args.out_dir, f) for s in args.sections for f in section_files[s]}
    for path in out_files.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)
    os.makedirs(args.out_dir, exist_ok=True)
    pd.set_option('display.width', 250)

    pairs = dream_pairs(args.data_dir, args.real_dist)
    units = pairs.groupby(['cl', 'combo']).s.mean()
    print('DREAM experiments %d, drugs %d | units %d (synergistic %d)' % (len(pairs), len(set(pairs.a) | set(pairs.b)),
          len(units), (units >= 0).sum()), flush=True)

    #rho per synergy subset, with the two contrasts from the same resamples
    if 'synergy_subsets' in args.sections:
        bootstrap = drug_level_bootstrap(pairs, metrics)
        subsets = {'synergistic': 'pos', 'antagonistic': 'neg', 'all': 'all'}
        observed = {label: bootstrap.correlations(np.ones(len(pairs)), subset) for label, subset in subsets.items()}
        resampled = {label: [] for label in subsets}
        for counts in bootstrap.draws(np.random.default_rng(args.seed), args.B):
            for label, subset in subsets.items():
                resampled[label].append(bootstrap.correlations(counts, subset))
        rows = []
        for metric in metrics:
            for label in subsets:
                boot_rho = np.array([r[metric] for r in resampled[label]])
                rows.append(dict(metric=metric, subset=label, rho=observed[label][metric], lo=ci(boot_rho)[0],
                                 hi=ci(boot_rho)[1], n_units=observed[label]['n']))
            #how the two strengths compare: positive rho among antagonistic pairs = closer -> more antagonistic, so the sum
            boot_rho = np.array([r[metric] + q[metric] for r, q in zip(resampled['synergistic'], resampled['antagonistic'])])
            rows.append(dict(metric=metric, subset='synergy - antagonism strength', n_units=np.nan,
                             rho=observed['synergistic'][metric] + observed['antagonistic'][metric],
                             lo=ci(boot_rho)[0], hi=ci(boot_rho)[1]))
        subsets_df = pd.DataFrame(rows)
        subsets_df.to_csv(out_files['synergy_subsets.csv'], index=False)
        reference_row = subsets_df[(subsets_df.metric == reference) & (subsets_df.subset == 'synergistic')].iloc[0]
        print('synergy_subsets: units per subset %s | %s synergistic %+.3f [%+.3f, %+.3f]' % (
              subsets_df[subsets_df.subset.isin(subsets)].groupby('subset').n_units.first().to_dict(),
              reference, reference_row.rho, reference_row.lo, reference_row.hi), flush=True)

    #rho per cell line and with each line left out
    if 'cell_lines' in args.sections:
        unit_to_lines = {cl: [cl] for cl in dream_cell_lines}
        unit_to_lines.update({'without ' + cl: [x for x in dream_cell_lines if x != cl] for cl in dream_cell_lines})
        lines_df = bootstrap_rows(pairs, [reference, 'ASP_nbhd'], unit_to_lines, np.random.default_rng(args.seed), args.B)
        lines_df.to_csv(out_files['cell_lines.csv'], index=False)
        print('cell_lines (%s):' % reference)
        print(lines_df[lines_df.metric == reference].round(3).to_string(index=False), flush=True)

    #all drugs annotated to a pathway removed at once
    if 'leave_one_pathway_out' in args.sections:
        pathway_to_drugs = drug_pathways(args.data_dir, set(pairs.a) | set(pairs.b))
        rng = np.random.default_rng(args.seed)
        pathway_dfs = []
        for pathway, drugs in pathway_to_drugs.items():
            kept = pairs[~pairs.a.isin(drugs) & ~pairs.b.isin(drugs)].reset_index(drop=True)
            pathway_df = bootstrap_rows(kept, [reference, 'ASP_nbhd'], {pathway: None}, rng, args.B)
            pathway_dfs.append(pathway_df.assign(n_drugs_removed=len(drugs), n_drugs_left=len(set(kept.a) | set(kept.b))))
            print('leave_one_pathway_out done:', pathway, flush=True)
        pathway_df = pd.concat(pathway_dfs).rename(columns={'unit': 'pathway'})
        pathway_df.to_csv(out_files['leave_one_pathway_out.csv'], index=False)
        print(pathway_df[pathway_df.metric == reference].sort_values('rho').round(3).to_string(index=False), flush=True)

    #every drug removed in turn
    if 'leave_one_drug_out' in args.sections:
        drug_df = leave_one_out(pairs, leave_out_metrics)
        drug_df.to_csv(out_files['leave_one_drug_out.csv'], index=False)
        full = drug_level_bootstrap(pairs, leave_out_metrics).correlations(np.ones(len(pairs)))
        print('leave_one_drug_out: %d drugs | %s full %+.3f, range [%+.3f, %+.3f]' % (len(drug_df), reference, full[reference],
              drug_df[reference].min(), drug_df[reference].max()), flush=True)

    #rho across bins of the drugs' single-agent viability
    if 'viability_gradient' in args.sections:
        binned = binned_pairs(pairs, 5, 'mean')
        bins_df, differences_df, per_line_df = gradient(binned, [reference, 'ASP_nbhd'], np.random.default_rng(args.seed),
                                                        args.B, dream_cell_lines)
        bins_df.to_csv(out_files['viability_gradient.csv'], index=False)
        per_line_df.to_csv(out_files['viability_gradient_per_line.csv'], index=False)
        binned[['cl', 'a', 'b', 's', reference, 'viability_a', 'viability_b', 'response', 'bin', 'low_confidence']] \
            .assign(bin=binned.bin + 1).to_csv(out_files['viability_gradient_pairs.csv'], index=False)
        print('viability_gradient (%s):' % reference)
        print(bins_df[bins_df.metric == reference].round(3).to_string(index=False), flush=True)
        variant_dfs, difference_dfs = [], [differences_df.assign(variant='quintiles of average viability')]
        for variant, n_bins, score, high_confidence_only in gradient_variants:
            variant_pairs = pairs[~pairs.low_confidence] if high_confidence_only else pairs
            variant_bins, variant_differences, _ = gradient(binned_pairs(variant_pairs, n_bins, score), [reference],
                                                            np.random.default_rng(args.seed), args.B)
            variant_dfs.append(variant_bins.assign(variant=variant))
            difference_dfs.append(variant_differences.assign(variant=variant))
            difference_row = variant_differences.iloc[0]
            print('viability_gradient variant %s: first - last %+.3f [%+.3f, %+.3f]' % (variant, difference_row.difference,
                  difference_row.lo, difference_row.hi), flush=True)
        pd.concat(variant_dfs).to_csv(out_files['viability_gradient_variants.csv'], index=False)
        pd.concat(difference_dfs).to_csv(out_files['viability_gradient_differences.csv'], index=False)


if __name__ == '__main__':
    main()
