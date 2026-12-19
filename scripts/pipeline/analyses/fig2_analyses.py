"""
Figure 2 analyses: do network distances capture biological relatedness? GI screen (Han et al. 2017 CRISPR double knockouts in K562,
genes = drug targets) and DREAM (tested target-set combinations). Sections run with --sections (default all); sections starting
with gi_ use the GI screen only.

GI pairs: tested gene pairs with both genes in the GI distance file; interaction strength = -GI score (synergy-like, so negative
rho = closer genes interact more strongly). Top pairs = GI score < -3.07 AND pair growth phenotype < -4 (strongly synergistic and
toxic; 57 pairs, 61 genes). Toxic = pair growth phenotype < -4. All 38 metrics everywhere; non-finite distances are dropped per
metric (randomizations: per randomization, pairs finite in both the real and the random distance). P = two-sided empirical
(stats.empirical_p); q = BH over the 38 metrics within each comparison.

tested_vs_randomized (GI and DREAM): are tested pairs closer than degree-matched randomizations (each gene / target set replaced
    by a degree-matched druggable protein / protein set; calc_rand_distance_metrics.py)? Per randomization: median random
    distance over the units finite in both; observed = median real distance over the same units (median over randomizations).
gi_top_pair_closeness: are the top pairs closer than (1) their degree-matched randomizations and (2) structure-matched draws of
    tested pairs (each of the 61 top genes relabeled with a distinct random screen gene, keeping which gene sits in which pairs;
    draws with any untested pair are redrawn)?
gi_top_pair_correlations: Spearman(distance, interaction strength) over the top pairs, gene-level bootstrap CI (genes resampled,
    pair weight = count(a) x count(b); stats.drug_level_bootstrap with genes as drugs), degree-matched randomization null (rho of
    the random distances with the real scores), leave-one-gene-out (stats.leave_one_out).
gi_toxicity: where the association sits among synergistic pairs (GI score < 0): rho per synergy strength x toxicity group
    (buffering pairs, GI score >= 0, descriptive only); strongly synergistic toxic (top) vs non-toxic pairs by toxicity-label
    permutation (statistic = rho toxic - rho non-toxic); top-pair rho vs draws of 57 pairs from each weakly synergistic group.

Out (out_dir):
    tested_vs_randomized.csv              screen, set, background, metric, n, median_obs, median_bg (mean over randomizations),
                                          median_bg_lo / hi / sd, z, closer, p, q_bh
    randomized_medians_{gi,dream}.csv     per randomization x metric: median random distance
    distance_distributions_{gi,dream}.npz real|metric (real distances), edges|metric, null|metric (400-bin histogram of all random
                                          distances), nullmed|metric (median of all random distances), for the violins
    gi_pairs.csv                          GI pairs: genes, GI score, growth phenotypes, interaction strength, top, 38 distances
    gi_top_pair_closeness.csv             as tested_vs_randomized.csv, backgrounds degree-matched randomizations and tested GI pairs
    gi_top_pair_correlations.csv          per metric: n_pairs, rho, boot_lo, boot_hi, null_mean, null_lo, null_hi, null_sd, z,
                                          p_null, q_bh, logo_min, logo_max
    gi_top_pair_randomized_rho.csv        per randomization x metric: rho of the top pairs' random distances
    gi_leave_one_gene_out.csv             per gene: removed, n_pairs_removed, n, rho per metric
    gi_toxicity_groups.csv                metric, group, n, rho
    gi_toxicity_permutation.csv           per metric: n / rho toxic and non-toxic (strongly synergistic pairs), diff, p_perm
    gi_weak_synergy_draws.csv             per group and metric: n_group, rho_top, draw median / lo / hi, p
    gi_weak_synergy_draws.npz             draw rho, draws x metrics, per group

Run: python fig2_analyses.py
     python fig2_analyses.py --sections gi_top_pair_correlations gi_toxicity

Options:
    --sections name [name ...]  tested_vs_randomized, gi_top_pair_closeness, gi_top_pair_correlations, gi_toxicity (default all)
    --n_draws n                 bootstrap resamples, structure-matched draws, permutations and 57-pair draws (default 1000)
    --gi_real_dist file         GI distances instead of results/distances/GI/multi_targ_38_dist_metric_dicts.pkl
    --gi_rand_dist file         GI randomizations instead of results/distances/GI/randomizations/rand_multi_targ_38_dist_metrics.npz
    --dream_real_dist file      DREAM distances instead of results/distances/DREAM/multi_targ_38_dist_metric_dicts.pkl
    --dream_rand_dist file      DREAM randomizations instead of results/distances/DREAM/randomizations/rand_multi_targ_38_dist_metrics.npz
    --data_dir dir              read the screen files from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/figure2/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import numpy as np, pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from stats import ci, bh, empirical_p, drug_level_bootstrap, leave_one_out

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
alphas = [0.06, 0.15, 0.3, 0.45, 0.6, 0.75]
directions = ['T1_to_T2', 'T2_to_T1', 'T1_to_N2', 'T2_to_N1', 'N1_to_N2', 'N2_to_N1']
metrics = ['%s@%s' % (d, a) for d in directions for a in alphas] + ['ASP_nbhd', 'ASP_targs']
file_metric_name = {'ASP_nbhd': 'ASP', 'ASP_targs': 'SP_targs'}    # names in the distance files
section_names = ['tested_vs_randomized', 'gi_top_pair_closeness', 'gi_top_pair_correlations', 'gi_toxicity']
seeds = {'structure_matched_draws': 4, 'gene_bootstrap': 0, 'toxicity_permutation': 5, 'weak_synergy_draws': 11}   # as run for the paper
top_pair_gi_score, toxic_growth = -3.07, -4


def real_distances(dist_file, combos):
    """38 real distances of the combinations (pair keys T1set__T2set, sorted), combos x metrics (NaN if missing)"""
    metric_to_dist_dict = pickle.load(open(dist_file, 'rb'))
    columns = []
    for metric in metrics:
        name = file_metric_name.get(metric, metric.split('@')[0])
        combo_to_dist = metric_to_dist_dict[name][float(metric.split('@')[1]) if '@' in metric else 0]
        columns.append([combo_to_dist.get(c, np.nan) for c in combos])
    return np.array(columns, float).T


def randomized_distances(rand_file, combos):
    """random distances of the combinations, randomizations x combos x metrics (calc_rand_distance_metrics.py output)"""
    saved = np.load(rand_file, allow_pickle=True)
    pair_idx = {p: i for i, p in enumerate(saved['pairs'])}
    metric_idx = {m: i for i, m in enumerate(saved['metrics'])}
    combo_cols = np.array([pair_idx[c] for c in combos])
    metric_cols = np.array([metric_idx[file_metric_name.get(m, m)] for m in metrics])
    return saved['dist'][:, combo_cols][:, :, metric_cols]


def gi_pairs(data_dir, dist_file):
    """tested GI pairs with both genes in the distance file (screen order), with scores, flags and the 38 distances"""
    gi_df = pd.read_excel(os.path.join(data_dir, 'GI_inputs', 'Han_et_al_GI_Scores.xlsx'))
    gi_df = gi_df.rename(columns={'GeneAB GIT score': 'gi_score', 'GeneAB Observed\nγ Phenotype': 'pair_growth',
                                  'GeneA γ Phenotype': 'growth_a', 'GeneB γ Phenotype': 'growth_b'})
    gi_df['a'], gi_df['b'] = gi_df.Gene_Pair.str.split('__').str[0], gi_df.Gene_Pair.str.split('__').str[1]
    gi_df['combo'] = ['__'.join(sorted(ab)) for ab in zip(gi_df.a, gi_df.b)]
    metric_to_dist_dict = pickle.load(open(dist_file, 'rb'))
    in_dist_file = gi_df.combo.isin(set(metric_to_dist_dict['T1_to_T2'][alphas[0]])) & (gi_df.a != gi_df.b)
    gi_df = gi_df[in_dist_file].reset_index(drop=True)
    gi_df['s'] = -gi_df.gi_score                                       # interaction strength
    gi_df['top'] = (gi_df.gi_score < top_pair_gi_score) & (gi_df.pair_growth < toxic_growth)
    gi_df[metrics] = real_distances(dist_file, gi_df.combo)
    return gi_df[['a', 'b', 'combo', 'gi_score', 'pair_growth', 'growth_a', 'growth_b', 's', 'top'] + metrics]


def dream_combos(data_dir):
    """tested DREAM target-set combinations (any line, any synergy), sorted"""
    cl_to_combo_to_syn = pickle.load(open(os.path.join(data_dir, 'DREAM_inputs', 'cl_to_targsetcombo_to_syn_putative_dict_092126.pkl'), 'rb'))
    return sorted({combo for combo_to_syn in cl_to_combo_to_syn.values() for combo in combo_to_syn})


def rho(dist, score):
    """Spearman over the finite distances"""
    finite = np.isfinite(dist)
    return spearmanr(dist[finite], score[finite])[0]


def closeness_rows(screen, unit_set, background, real, rand_medians, obs_medians):
    """
        one row per metric: observed median vs the background medians

        :param real: units x metrics (to count finite units)
        :param rand_medians: draws x metrics, background median per draw / randomization
        :param obs_medians: metrics, observed median
    """
    rows = []
    for j, metric in enumerate(metrics):
        bg = rand_medians[:, j][np.isfinite(rand_medians[:, j])]
        lo, hi = ci(bg)
        rows.append(dict(screen=screen, set=unit_set, background=background, metric=metric, n=int(np.isfinite(real[:, j]).sum()),
                         median_obs=obs_medians[j], median_bg=bg.mean(), median_bg_lo=lo, median_bg_hi=hi, median_bg_sd=bg.std(),
                         z=(obs_medians[j] - bg.mean()) / bg.std(), closer=obs_medians[j] < bg.mean(), p=empirical_p(obs_medians[j], bg)[2]))
    closeness_df = pd.DataFrame(rows)
    closeness_df['q_bh'] = bh(closeness_df.p)
    return closeness_df


def vs_randomized(real, rand):
    """
        per randomization: median random distance and median real distance over the units finite in both

        :param real: units x metrics; rand: randomizations x units x metrics
        :return: random medians (randomizations x metrics), observed medians (metrics; median over randomizations)
    """
    rand_medians, obs_medians = np.full((len(rand), len(metrics)), np.nan), np.full(len(metrics), np.nan)
    for j in range(len(metrics)):                                       # one metric at a time (memory)
        finite_both = np.isfinite(real[:, j])[None] & np.isfinite(rand[:, :, j])
        rand_medians[:, j] = np.nanmedian(np.where(finite_both, rand[:, :, j], np.nan), axis=1)
        obs_medians[j] = np.median(np.nanmedian(np.where(finite_both, real[:, j][None], np.nan), axis=1))
    return rand_medians, obs_medians


def distance_histograms(real, rand):
    """real distances + a 400-bin histogram of all random distances per metric (violin plots)"""
    hist = {}
    for j, metric in enumerate(metrics):
        real_m, rand_m = real[:, j][np.isfinite(real[:, j])], rand[:, :, j][np.isfinite(rand[:, :, j])]
        edges = np.linspace(min(real_m.min(), rand_m.min()), max(real_m.max(), rand_m.max()), 401)
        hist['real|' + metric], hist['edges|' + metric] = real_m.astype(np.float32), edges
        hist['null|' + metric], hist['nullmed|' + metric] = np.histogram(rand_m, edges)[0], np.median(rand_m)
    return hist


def structure_matched_draws(gi_df, n_draws, seed):
    """
        median distance of the top pairs after relabeling their genes with distinct random screen genes (draws with any
        untested pair are redrawn), draws x metrics
    """
    top_df = gi_df[gi_df.top]
    top_genes = sorted(set(top_df.a) | set(top_df.b)); top_gene_idx = {g: i for i, g in enumerate(top_genes)}
    top_a, top_b = top_df.a.map(top_gene_idx).values, top_df.b.map(top_gene_idx).values
    screen_genes = np.array(sorted(set(gi_df.a) | set(gi_df.b)))
    pair_row = {frozenset(ab): i for i, ab in enumerate(zip(gi_df.a, gi_df.b))}
    dist_matrix = gi_df[metrics].values
    rng = np.random.default_rng(seed); draw_medians, n_tries = [], 0
    while len(draw_medians) < n_draws:
        n_tries += 1
        new_labels = rng.choice(screen_genes, len(top_genes), replace=False)
        rows = [pair_row.get(frozenset((new_labels[i], new_labels[j]))) for i, j in zip(top_a, top_b)]
        if any(r is None for r in rows):
            continue
        draw_medians.append(np.nanmedian(dist_matrix[rows], axis=0))
    print('   structure-matched draws: %d accepted of %d tries; %d top genes over %d pairs, %d screen genes' % (
          n_draws, n_tries, len(top_genes), len(top_df), len(screen_genes)), flush=True)
    return np.array(draw_medians)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--n_draws', metavar='n', type=int, default=1000)
    for screen in ('gi', 'dream'):
        parser.add_argument('--%s_real_dist' % screen, metavar='file', default=os.path.join(repo, 'results', 'distances', screen.upper(), 'multi_targ_38_dist_metric_dicts.pkl'))
        parser.add_argument('--%s_rand_dist' % screen, metavar='file', default=os.path.join(repo, 'results', 'distances', screen.upper(), 'randomizations', 'rand_multi_targ_38_dist_metrics.npz'))
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure2'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    section_files = {'tested_vs_randomized': ['tested_vs_randomized.csv', 'randomized_medians_gi.csv', 'randomized_medians_dream.csv',
                                              'distance_distributions_gi.npz', 'distance_distributions_dream.npz'],
                     'gi_top_pair_closeness': ['gi_top_pair_closeness.csv'],
                     'gi_top_pair_correlations': ['gi_pairs.csv', 'gi_top_pair_correlations.csv', 'gi_top_pair_randomized_rho.csv', 'gi_leave_one_gene_out.csv'],
                     'gi_toxicity': ['gi_toxicity_groups.csv', 'gi_toxicity_permutation.csv', 'gi_weak_synergy_draws.csv', 'gi_weak_synergy_draws.npz']}
    out_files = {f: os.path.join(args.out_dir, f) for s in args.sections for f in section_files[s]}
    for path in out_files.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)
    os.makedirs(args.out_dir, exist_ok=True)
    pd.set_option('display.width', 250)

    gi_df = gi_pairs(args.data_dir, args.gi_real_dist)
    top_df = gi_df[gi_df.top].reset_index(drop=True)
    print('GI pairs %d (genes %d; finite distances %d) | top pairs %d (genes %d)' % (len(gi_df), len(set(gi_df.a) | set(gi_df.b)),
          np.isfinite(gi_df[metrics].values).any(axis=1).sum(), len(top_df), len(set(top_df.a) | set(top_df.b))), flush=True)
    if {'tested_vs_randomized', 'gi_top_pair_closeness', 'gi_top_pair_correlations'} & set(args.sections):
        gi_rand = randomized_distances(args.gi_rand_dist, gi_df.combo)     # randomizations x GI pairs x metrics
        print('GI randomizations: %d' % len(gi_rand), flush=True)

    #tested pairs (GI) and tested combinations (DREAM) vs their degree-matched randomizations
    if 'tested_vs_randomized' in args.sections:
        combos = dream_combos(args.data_dir)
        screen_units = {'gi': (gi_df[metrics].values, gi_rand),
                        'dream': (real_distances(args.dream_real_dist, combos), randomized_distances(args.dream_rand_dist, combos))}
        closeness_dfs = []
        for screen, (real, rand) in screen_units.items():
            rand_medians, obs_medians = vs_randomized(real, rand)
            closeness_dfs.append(closeness_rows({'gi': 'GI', 'dream': 'DREAM'}[screen], 'all tested', 'degree-matched randomizations',
                                                real, rand_medians, obs_medians))
            pd.DataFrame(rand_medians, columns=metrics).to_csv(out_files['randomized_medians_%s.csv' % screen], index=False)
            np.savez_compressed(out_files['distance_distributions_%s.npz' % screen], **distance_histograms(real, rand))
            closer = closeness_dfs[-1]
            print('tested_vs_randomized %s: %d units, %d randomizations | closer in %d/38 (P < .05 in %d, q < .05 in %d)' % (screen, len(real),
                  len(rand), closer.closer.sum(), (closer.closer & (closer.p < .05)).sum(), (closer.closer & (closer.q_bh < .05)).sum()), flush=True)
        pd.concat(closeness_dfs).to_csv(out_files['tested_vs_randomized.csv'], index=False)

    #GI top pairs vs their degree-matched randomizations and vs structure-matched draws of tested pairs
    if 'gi_top_pair_closeness' in args.sections:
        top_real, top_rand = top_df[metrics].values, gi_rand[:, gi_df.top.values]
        rand_medians, obs_medians = vs_randomized(top_real, top_rand)
        draw_medians = structure_matched_draws(gi_df, args.n_draws, seeds['structure_matched_draws'])
        top_closeness_df = pd.concat([closeness_rows('GI', 'top', 'degree-matched randomizations', top_real, rand_medians, obs_medians),
                                      closeness_rows('GI', 'top', 'tested GI pairs', top_real, draw_medians, np.nanmedian(top_real, axis=0))])
        top_closeness_df.to_csv(out_files['gi_top_pair_closeness.csv'], index=False)
        print('gi_top_pair_closeness (diffusion metrics closer, P < .05):')
        print(top_closeness_df[~top_closeness_df.metric.str.startswith('ASP')].groupby('background').apply(
              lambda x: '%d/36 closer, %d P < .05, %d q < .05' % (x.closer.sum(), (x.closer & (x.p < .05)).sum(), (x.closer & (x.q_bh < .05)).sum())).to_string(), flush=True)

    #GI top pairs: rho, gene-level bootstrap, degree-matched randomization null, leave-one-gene-out
    if 'gi_top_pair_correlations' in args.sections:
        gi_df.to_csv(out_files['gi_pairs.csv'], index=False)
        top_pairs_df = top_df.assign(cl='all')                          # one 'line': correlation over all top pairs
        obs_rho = {m: rho(top_df[m].values, top_df.s.values) for m in metrics}
        gene_bootstrap = drug_level_bootstrap(top_pairs_df, metrics)
        boot = [gene_bootstrap.correlations(pair_counts, 'all') for pair_counts in
                gene_bootstrap.draws(np.random.default_rng(seeds['gene_bootstrap']), args.n_draws)]
        top_rand = gi_rand[:, gi_df.top.values]
        rand_rho = np.array([[rho(top_rand[it, :, j], top_df.s.values) for j in range(len(metrics))] for it in range(len(top_rand))])
        pd.DataFrame(rand_rho, columns=metrics).to_csv(out_files['gi_top_pair_randomized_rho.csv'], index=False)
        logo_df = leave_one_out(top_pairs_df, metrics, subset='all')
        logo_df.to_csv(out_files['gi_leave_one_gene_out.csv'], index=False)
        rows = []
        for j, metric in enumerate(metrics):
            null = rand_rho[:, j][np.isfinite(rand_rho[:, j])]
            boot_lo, boot_hi = ci([b[metric] for b in boot]); null_lo, null_hi = ci(null)
            rows.append(dict(metric=metric, n_pairs=int(np.isfinite(top_df[metric]).sum()), rho=obs_rho[metric], boot_lo=boot_lo, boot_hi=boot_hi,
                             null_mean=null.mean(), null_lo=null_lo, null_hi=null_hi, null_sd=null.std(), z=(obs_rho[metric] - null.mean()) / null.std(),
                             p_null=empirical_p(obs_rho[metric], null)[2], logo_min=logo_df[metric].min(), logo_max=logo_df[metric].max()))
        corr_df = pd.DataFrame(rows); corr_df['q_bh'] = bh(corr_df.p_null)
        corr_df.to_csv(out_files['gi_top_pair_correlations.csv'], index=False)
        print('gi_top_pair_correlations: rho < 0 in %d/38, bootstrap CI below 0 in %d, randomization P < .05 in %d (q < .05 in %d)' % (
              (corr_df.rho < 0).sum(), (corr_df.boot_hi < 0).sum(), (corr_df.p_null < .05).sum(), (corr_df.q_bh < .05).sum()), flush=True)

    #GI synergistic pairs by synergy strength x toxicity
    if 'gi_toxicity' in args.sections:
        strong, toxic, synergistic = gi_df.gi_score < top_pair_gi_score, gi_df.pair_growth < toxic_growth, gi_df.gi_score < 0
        groups = {'top 57': strong & toxic, 'strong synergy, not toxic': strong & ~toxic, 'weak synergy, toxic': ~strong & synergistic & toxic,
                  'weak synergy, not toxic': ~strong & synergistic & ~toxic, 'buffering, toxic': ~synergistic & toxic,
                  'buffering, not toxic': ~synergistic & ~toxic}
        group_df = pd.DataFrame([dict(metric=m, group=name, n=int(np.isfinite(gi_df.loc[in_group, m]).sum()),
                                      rho=rho(gi_df.loc[in_group, m].values, gi_df.loc[in_group, 's'].values))
                                 for m in metrics for name, in_group in groups.items()])
        group_df.to_csv(out_files['gi_toxicity_groups.csv'], index=False)
        print('gi_toxicity: pairs per group', {name: int(in_group.sum()) for name, in_group in groups.items()})

        #strongly synergistic pairs: toxic (top) vs non-toxic, toxicity labels permuted
        strong_df = gi_df[strong].reset_index(drop=True); is_toxic = strong_df.top.values
        rng = np.random.default_rng(seeds['toxicity_permutation'])
        permuted_labels = [rng.permutation(is_toxic) for _ in range(args.n_draws)]
        rows = []
        for metric in metrics:
            dist, score = strong_df[metric].values, strong_df.s.values
            rho_toxic, rho_nontoxic = rho(dist[is_toxic], score[is_toxic]), rho(dist[~is_toxic], score[~is_toxic])
            perm_diff = np.array([rho(dist[lab], score[lab]) - rho(dist[~lab], score[~lab]) for lab in permuted_labels])
            rows.append(dict(metric=metric, n_toxic=int((np.isfinite(dist) & is_toxic).sum()), rho_toxic=rho_toxic,
                             n_nontoxic=int((np.isfinite(dist) & ~is_toxic).sum()), rho_nontoxic=rho_nontoxic,
                             rho_all_strong=rho(dist, score), diff=rho_toxic - rho_nontoxic, p_perm=empirical_p(rho_toxic - rho_nontoxic, perm_diff)[2]))
        perm_df = pd.DataFrame(rows); perm_df.to_csv(out_files['gi_toxicity_permutation.csv'], index=False)
        print('   toxic vs non-toxic (%d vs %d strongly synergistic pairs): permutation P < .05 in %d/38' % (is_toxic.sum(), (~is_toxic).sum(),
              (perm_df.p_perm < .05).sum()))

        #top-pair rho vs draws of 57 pairs from each weakly synergistic group (pairs finite on all 38 metrics)
        top_rho = group_df[group_df.group == 'top 57'].set_index('metric').rho
        dist_matrix, score = gi_df[metrics].values, gi_df.s.values
        rng = np.random.default_rng(seeds['weak_synergy_draws']); rows, draws_by_group = [], {}
        for name in ('weak synergy, toxic', 'weak synergy, not toxic'):
            group_rows = np.flatnonzero(groups[name].values & np.isfinite(dist_matrix).all(axis=1))
            draw_rho = np.empty((args.n_draws, len(metrics)))
            for d in range(args.n_draws):
                drawn = rng.choice(group_rows, len(top_df), replace=False)
                draw_rho[d] = [rho(dist_matrix[drawn, j], score[drawn]) for j in range(len(metrics))]
            draws_by_group[name.replace(' ', '_').replace(',', '')] = draw_rho
            for j, metric in enumerate(metrics):
                lo, hi = ci(draw_rho[:, j])
                rows.append(dict(group=name, n_group=len(group_rows), metric=metric, rho_top=top_rho[metric], draw_median=np.median(draw_rho[:, j]),
                                 draw_lo=lo, draw_hi=hi, p=empirical_p(top_rho[metric], draw_rho[:, j])[2]))
        draw_df = pd.DataFrame(rows); draw_df.to_csv(out_files['gi_weak_synergy_draws.csv'], index=False)
        np.savez_compressed(out_files['gi_weak_synergy_draws.npz'], metrics=np.array(metrics), **draws_by_group)
        print('   57-pair draws: P < .05 in', draw_df.groupby('group').p.apply(lambda p: int((p < .05).sum())).to_dict(), flush=True)
    print('saved', ', '.join(out_files.values()))


if __name__ == '__main__':
    main()
