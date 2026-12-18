"""
Do network distances track an annotation independent of the interactome? For each pair of target sets (GI: genes) the KEGG
concordance is the Jaccard index of the two sets' pathways (pathways hit by any of their genes; kegg_pathway_sets.py), and
rho = Spearman(distance, Jaccard) for each of the 38 metrics (negative = closer pairs share more pathways).

Pairs: every pair of the screen's target sets in the distance file (GI: genes; same-set pairs left out), or with --tested the
tested ones (GI: tested gene pairs; DREAM: tested target-set combinations, any line, any synergy; O'Neil and NCI ALMANAC: tested
targeted x targeted combinations). Pairs need both sides annotated in KEGG and a finite distance for all 38 metrics, so every
metric uses the same pairs. Uncertainty: paired bootstrap over target sets (GI: genes), as the drug-level bootstrap
(scripts/ch1/lib/stats.py): target sets resampled with replacement, pair weight = count(a) x count(b); one resample serves every
metric, so differences between metrics (dependent correlations on the same pairs) get bootstrap CIs too. 95% percentile CIs; a
difference is significant when its CI excludes 0.

Out (out_dir; suffix _tested with --tested, then _sharing with --sharing_only, _degree with --degree):
    kegg_concordance_pairs{_tested}.csv         pair, target sets, Jaccard, shared pathways, 38 distances (all annotated pairs)
    kegg_concordance{suffix}.csv                per metric: n_pairs, n_units, rho, lo, hi
                                                --diffusion_vs_asp: + d_vs_aspn / d_vs_aspt (rho(metric) - rho(ASP(N) / ASP(T)), lo, hi)
                                                --degree: rho = partial Spearman given the pair's degree, log(deg(a) x deg(b))
                                                (target-set degree = mean interactome degree of its targets) + rho_unadjusted,
                                                rho_dist_degree, rho_degree_jaccard (lo, hi)
    kegg_concordance{suffix}_nbhd_vs_targ.csv   --nbhd_vs_targ: metrics that differ only in neighborhood inclusion, per alphaD
                                                (T1_to_N2 and N1_to_N2 vs T1_to_T2; T2_to_N1 and N2_to_N1 vs T2_to_T1), ASP(N) vs
                                                ASP(T), and family means (N1<->N2 or T<->N vs T1<->T2): delta = rho(neighborhood) -
                                                rho(targets) (negative = the neighborhood metric tracks pathways more strongly), lo, hi

Run: python distance_vs_kegg_concordance.py --screen GI --tested --diffusion_vs_asp

Options:
    --screen name           GI, DREAM, ONeil or NCI_ALMANAC
    --tested                tested pairs only (as in the paper; default all pairs)
    --diffusion_vs_asp      compare each metric with ASP(N) and ASP(T)
    --nbhd_vs_targ          compare metrics that differ only in neighborhood inclusion
    --sharing_only          pairs sharing at least one pathway (Jaccard > 0) only
    --degree                partial correlations given the pair's degree
    --metrics m [m ...]     run only these metrics (default all 38; pairs are still those finite on all 38, so results match the
                            full run); a comparison asked for needs its metrics in the list (--diffusion_vs_asp: ASP_nbhd and
                            ASP_targs; --nbhd_vs_targ: runs the comparisons the list completes)
    --B n                   bootstrap resamples (default 1000)
    --seed n                random seed (default 7)
    --real_dist file        real distances instead of results/distances/<screen>/multi_targ_38_dist_metric_dicts.pkl
    --kegg_file file        KEGG pathway sets instead of data/KEGG_inputs/gene_to_kegg_pathways.pkl
    --data_dir dir          read the screen and interactome files from dir instead of data/
    --out_dir dir           save the outputs in dir instead of results/kegg_concordance/<screen>/
    --overwrite             replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import numpy as np, pandas as pd, networkx as nx

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from load_inputs import read_interactome
from stats import wrank, wcorr, wresid, ci, drug_level_bootstrap

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
alphas = [0.06, 0.15, 0.3, 0.45, 0.6, 0.75]
directions = ['T1_to_T2', 'T2_to_T1', 'T1_to_N2', 'T2_to_N1', 'N1_to_N2', 'N2_to_N1']
metrics = ['%s@%s' % (d, a) for d in directions for a in alphas] + ['ASP_nbhd', 'ASP_targs']
nbhd_direction_to_targ_direction = {'T1_to_N2': 'T1_to_T2', 'N1_to_N2': 'T1_to_T2', 'T2_to_N1': 'T2_to_T1', 'N2_to_N1': 'T2_to_T1'}   # same seed side, only neighborhood inclusion differs
direction_families = {'N1<->N2': ['N1_to_N2', 'N2_to_N1'], 'T<->N': ['T1_to_N2', 'T2_to_N1'], 'T1<->T2': ['T1_to_T2', 'T2_to_T1']}


def tested_pairs(data_dir, screen):
    """accesses tested target-set combinations (GI: gene pairs), keys T1set__T2set (sorted)"""
    if screen == 'GI':
        gi_df = pd.read_excel(os.path.join(data_dir, 'GI_inputs', 'Han_et_al_GI_Scores.xlsx'))
        return {'__'.join(sorted(gene_pair.split('__'))) for gene_pair in gi_df.Gene_Pair}
    if screen == 'DREAM':
        cl_to_combo_to_syn = pickle.load(open(os.path.join(data_dir, 'DREAM_inputs', 'cl_to_targsetcombo_to_syn_putative_dict_092126.pkl'), 'rb'))
    else:
        syn_file = {'ONeil': ('ONeil_inputs', 'stratum_to_cl_to_targsetcombo_to_syn_gtopdb_093026.pkl'),
                    'NCI_ALMANAC': ('NCI_ALMANAC_inputs', 'stratum_to_cl_to_targsetcombo_to_syn_gtopdb_102226.pkl')}[screen]
        cl_to_combo_to_syn = pickle.load(open(os.path.join(data_dir, *syn_file), 'rb'))['tt']
    return {combo for combo_to_syn in cl_to_combo_to_syn.values() for combo in combo_to_syn}


def pair_table(pairs, gene_to_pathways, metric_to_dist_dict):
    """Jaccard of the two sides' KEGG pathways and the 38 distances, pairs with both sides annotated"""
    pathways_of_set = lambda targ_set: set().union(*[gene_to_pathways.get(g, set()) for g in targ_set.split('_')])
    #distance dict keys: metric family (ASP, SP_targs or the diffusion direction), then alphaD (0 for ASP)
    combo_to_dist = lambda metric: metric_to_dist_dict[{'ASP_nbhd': 'ASP', 'ASP_targs': 'SP_targs'}.get(metric, metric.split('@')[0])][
        float(metric.split('@')[1]) if '@' in metric else 0]
    pair_rows = []
    for combo in sorted(pairs):
        targ_set_a, targ_set_b = combo.split('__')
        pathways_a, pathways_b = pathways_of_set(targ_set_a), pathways_of_set(targ_set_b)
        if not pathways_a or not pathways_b:
            continue
        pair_rows.append(dict(combo=combo, a=targ_set_a, b=targ_set_b, jaccard=len(pathways_a & pathways_b) / len(pathways_a | pathways_b),
                              n_shared=len(pathways_a & pathways_b), **{m: combo_to_dist(m).get(combo, np.nan) for m in metrics}))
    return pd.DataFrame(pair_rows)


def rhos(pair_weights, dist_matrix, jaccard, pair_degree=None):
    """
        rho of every metric with Jaccard, pairs counted pair_weights times (ones = real data)

        :param pair_weights: times each pair counts (bootstrap pair counts; ones = real data)
        :param dist_matrix: distances, pairs x metrics
        :param jaccard: KEGG Jaccard index per pair
        :param pair_degree: log pair degree per pair (--degree); None = plain Spearman only

        pair degree = log(deg(a) x deg(b)), deg(set) = mean interactome degree of the set's targets
            (e.g., set a = EGFR_ERBB2 with degrees 200 and 100 -> deg(a) = 150; set b = MTOR with degree 50 -> pair degree = log(150 x 50))
        partial rho = Pearson correlation of the two residual sets left after a linear fit of rank(distance) and of
            rank(Jaccard) on rank(pair degree), i.e. the distance-Jaccard rank correlation not explained by the pair's degree
        :return: {'rho': per metric (partial when pair_degree is given); with pair_degree also 'rho_unadjusted' and 'rho_dist_degree'
                 (per metric) and 'rho_degree_jaccard'}
    """
    counted = pair_weights > 0; weights = pair_weights[counted]   # pairs drawn in this resample
    jaccard_rank = wrank(jaccard[counted], weights)
    dist_ranks = [wrank(dist_matrix[counted, j], weights) for j in range(dist_matrix.shape[1])]
    unadjusted = np.array([wcorr(dist_rank, jaccard_rank, weights) for dist_rank in dist_ranks])
    if pair_degree is None:
        return {'rho': unadjusted}
    degree_rank = wrank(pair_degree[counted], weights)
    jaccard_resid = wresid(jaccard_rank, degree_rank, weights)
    partial = np.array([wcorr(wresid(dist_rank, degree_rank, weights), jaccard_resid, weights) for dist_rank in dist_ranks])
    return {'rho': partial, 'rho_unadjusted': unadjusted, 'rho_degree_jaccard': wcorr(degree_rank, jaccard_rank, weights),
            'rho_dist_degree': np.array([wcorr(dist_rank, degree_rank, weights) for dist_rank in dist_ranks])}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--screen', required=True, choices=['GI', 'DREAM', 'ONeil', 'NCI_ALMANAC'])
    parser.add_argument('--tested', action='store_true')
    parser.add_argument('--diffusion_vs_asp', action='store_true')
    parser.add_argument('--nbhd_vs_targ', action='store_true')
    parser.add_argument('--sharing_only', action='store_true')
    parser.add_argument('--degree', action='store_true')
    parser.add_argument('--metrics', metavar='m', nargs='+', default=None)
    parser.add_argument('--B', metavar='n', type=int, default=1000)
    parser.add_argument('--seed', metavar='n', type=int, default=7)
    parser.add_argument('--real_dist', metavar='file', default=None)
    parser.add_argument('--kegg_file', metavar='file', default=os.path.join(repo, 'data', 'KEGG_inputs', 'gene_to_kegg_pathways.pkl'))
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=None)
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    real_dist_file = args.real_dist or os.path.join(repo, 'results', 'distances', args.screen, 'multi_targ_38_dist_metric_dicts.pkl')
    out_dir = args.out_dir or os.path.join(repo, 'results', 'kegg_concordance', args.screen)
    pair_set = '_tested' if args.tested else ''
    suffix = pair_set + ('_sharing' if args.sharing_only else '') + ('_degree' if args.degree else '')
    out_files = {'pairs': 'kegg_concordance_pairs%s.csv' % pair_set, 'rho': 'kegg_concordance%s.csv' % suffix}
    if args.nbhd_vs_targ:
        out_files['nbhd'] = 'kegg_concordance%s_nbhd_vs_targ.csv' % suffix
    out_files = {key: os.path.join(out_dir, f) for key, f in out_files.items()}
    for key, path in out_files.items():
        if key != 'pairs' and os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)

    #metrics to run (default all 38, in the order of metrics); the comparisons asked for must have their metrics in the subset
    if args.metrics:
        unknown = [m for m in args.metrics if m not in metrics]
        if unknown:
            raise SystemExit('unknown metrics: %s (names as in %s, ...)' % (', '.join(unknown), ', '.join(metrics[:2] + metrics[-2:])))
    selected = [m for m in metrics if args.metrics is None or m in args.metrics]
    if args.diffusion_vs_asp and not {'ASP_nbhd', 'ASP_targs'} <= set(selected):
        raise SystemExit('--diffusion_vs_asp needs ASP_nbhd and ASP_targs in --metrics')
    if args.nbhd_vs_targ:
        #comparison: (name, alphaD, neighborhood metrics, target metrics); family comparisons average their metrics
        comparisons = [('%s vs %s' % (nbhd_dir, targ_dir), alpha, ['%s@%s' % (nbhd_dir, alpha)], ['%s@%s' % (targ_dir, alpha)])
                       for nbhd_dir, targ_dir in nbhd_direction_to_targ_direction.items() for alpha in alphas]
        comparisons += [('ASP_nbhd vs ASP_targs', np.nan, ['ASP_nbhd'], ['ASP_targs'])]
        family_metrics = {family: ['%s@%s' % (d, a) for d in family_dirs for a in alphas] for family, family_dirs in direction_families.items()}
        comparisons += [('%s vs T1<->T2 (family mean)' % family, np.nan, family_metrics[family], family_metrics['T1<->T2']) for family in ('N1<->N2', 'T<->N')]
        comparisons = [c for c in comparisons if set(c[2] + c[3]) <= set(selected)]   # all of them with the default 38
        if not comparisons:
            raise SystemExit('--nbhd_vs_targ needs at least one complete comparison in --metrics (e.g., T1_to_N2@0.75 and T1_to_T2@0.75)')

    #pairs: all (or tested) pairs, both sides (i.e., genes or target sets) annotated in KEGG, finite on all 38 metrics
    metric_to_dist_dict = pickle.load(open(real_dist_file, 'rb'))
    if args.tested:
        pairs = tested_pairs(args.data_dir, args.screen)
    else:
        pairs = {c for c in metric_to_dist_dict['T1_to_T2'][alphas[0]] if c.split('__')[0] != c.split('__')[1]}   # same-set pairs left out
    pair_df = pair_table(pairs, pickle.load(open(args.kegg_file, 'rb')), metric_to_dist_dict)
    os.makedirs(out_dir, exist_ok=True)
    pair_df.to_csv(out_files['pairs'], index=False)
    conc_df = pair_df[np.isfinite(pair_df[metrics]).all(axis=1)]
    if args.sharing_only:
        conc_df = conc_df[conc_df.jaccard > 0]
    conc_df = conc_df.reset_index(drop=True)
    print('%s: %s pairs %d | both sides in KEGG %d | finite on all 38 metrics%s: %d (%.0f%% share >= 1 pathway)' % (args.screen,
          'tested' if args.tested else 'all', len(pairs), len(pair_df), ', sharing only' if args.sharing_only else '', len(conc_df), 100 * (conc_df.jaccard > 0).mean()), flush=True)

    dist_matrix, jaccard = conc_df[selected].values, conc_df.jaccard.values   # pairs x selected metrics, pairs
    if args.degree:
        int_df, _ = read_interactome(args.data_dir)
        gene_degree = dict(nx.from_pandas_edgelist(int_df, 'protein1', 'protein2').degree)
        set_degree = lambda targ_set: np.mean([gene_degree[g] for g in targ_set.split('_')])   # mean degree of the set's targets
        pair_degree = np.log(conc_df.a.map(set_degree).values * conc_df.b.map(set_degree).values)
    else:
        pair_degree = None

    #paired bootstrap over target sets (GI: genes): the drug-level bootstrap's resampling, target sets in place of drugs
    target_set_bootstrap = drug_level_bootstrap(conc_df.assign(cl='all', s=conc_df.jaccard), [])
    obs = rhos(np.ones(len(conc_df)), dist_matrix, jaccard, pair_degree)
    boot_rhos = [rhos(pair_counts, dist_matrix, jaccard, pair_degree) for pair_counts in target_set_bootstrap.draws(np.random.default_rng(args.seed), args.B)]
    boot_rho = np.array([b['rho'] for b in boot_rhos])   # resamples x selected metrics
    metric_col = {m: j for j, m in enumerate(selected)}

    metric_rows = []
    for j, metric in enumerate(selected):
        row = dict(screen=args.screen, metric=metric, n_pairs=len(conc_df), n_units=target_set_bootstrap.n_drugs, rho=obs['rho'][j])
        row['lo'], row['hi'] = ci(boot_rho[:, j])
        if args.diffusion_vs_asp:
            for asp_label, asp_metric in (('aspn', 'ASP_nbhd'), ('aspt', 'ASP_targs')):
                row['d_vs_' + asp_label] = obs['rho'][j] - obs['rho'][metric_col[asp_metric]]
                row['d_vs_%s_lo' % asp_label], row['d_vs_%s_hi' % asp_label] = ci(boot_rho[:, j] - boot_rho[:, metric_col[asp_metric]])
        if args.degree:
            row['rho_unadjusted'], row['rho_dist_degree'] = obs['rho_unadjusted'][j], obs['rho_dist_degree'][j]
            row['rho_degree_jaccard'] = obs['rho_degree_jaccard']
            row['rho_degree_jaccard_lo'], row['rho_degree_jaccard_hi'] = ci([b['rho_degree_jaccard'] for b in boot_rhos])
        metric_rows.append(row)
    rho_df = pd.DataFrame(metric_rows); rho_df.to_csv(out_files['rho'], index=False)
    diffusion_df = rho_df[~rho_df.metric.str.startswith('ASP')]
    print('rho%s: ' % (' given degree' if args.degree else '') + ', '.join(
          (['diffusion %+.2f to %+.2f' % (diffusion_df.rho.min(), diffusion_df.rho.max())] if len(diffusion_df) else []) +
          ['%s %+.2f' % (label, obs['rho'][metric_col[m]]) for label, m in (('ASP(N)', 'ASP_nbhd'), ('ASP(T)', 'ASP_targs')) if m in metric_col]))
    if args.diffusion_vs_asp and len(diffusion_df):
        print('diffusion stronger than ASP(N): %d/%d (CI < 0: %d) | than ASP(T): %d/%d (CI < 0: %d)' % ((diffusion_df.d_vs_aspn < 0).sum(), len(diffusion_df),
              (diffusion_df.d_vs_aspn_hi < 0).sum(), (diffusion_df.d_vs_aspt < 0).sum(), len(diffusion_df), (diffusion_df.d_vs_aspt_hi < 0).sum()))

    if args.nbhd_vs_targ:
        comparison_rows = []
        for name, alpha, nbhd_metrics, targ_metrics in comparisons:
            nbhd_cols, targ_cols = [metric_col[m] for m in nbhd_metrics], [metric_col[m] for m in targ_metrics]
            delta_boot = boot_rho[:, nbhd_cols].mean(1) - boot_rho[:, targ_cols].mean(1)   # same resample for both metrics (paired)
            lo, hi = ci(delta_boot)
            rho_nbhd, rho_targ = obs['rho'][nbhd_cols].mean(), obs['rho'][targ_cols].mean()
            comparison_rows.append(dict(screen=args.screen, comparison=name, alphaD=alpha, n_pairs=len(conc_df), rho_nbhd=rho_nbhd, rho_targ=rho_targ,
                                        delta=rho_nbhd - rho_targ, lo=lo, hi=hi, ci_excludes_0=bool(lo > 0 or hi < 0)))
        nbhd_vs_targ_df = pd.DataFrame(comparison_rows); nbhd_vs_targ_df.to_csv(out_files['nbhd'], index=False)
        per_alpha_df = nbhd_vs_targ_df[nbhd_vs_targ_df.alphaD.notna()]
        print('neighborhood vs targets: neighborhood stronger in %d/%d (CI < 0: %d, CI > 0: %d)' % ((per_alpha_df.delta < 0).sum(), len(per_alpha_df),
              (per_alpha_df.hi < 0).sum(), (per_alpha_df.lo > 0).sum()))
        for _, row in nbhd_vs_targ_df[nbhd_vs_targ_df.alphaD.isna()].iterrows():
            print('   %s: %+.3f vs %+.3f, delta %+.3f [%+.3f, %+.3f]' % (row.comparison, row.rho_nbhd, row.rho_targ, row.delta, row.lo, row.hi))
    print('saved', ', '.join(out_files.values()))


if __name__ == '__main__':
    main()
