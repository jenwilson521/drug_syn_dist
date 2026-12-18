"""
Figure 5, how a network distance should be configured for synergy: targeted x targeted combinations, DREAM first and O'Neil
as the replication. Every section runs on the same units as Figures 3 and 4 (one unit per cell line and target-set
combination, synergistic = mean synergy >= 0, synergy percentile within the line, paired drug-level bootstrap).

The two sections share one bootstrap pass per screen, since the contrasts' differences from the reference and the partial
correlations have to come from the same resamples:

metric_contrasts: one feature changed at a time against the reference T2_to_N1 at alphaD 0.75 (diffusion depth, start set,
    destination, source set, the two-direction mean, and shortest path in place of diffusion), each with its own CI and the
    paired difference from the reference.
partial_correlations: the reference given each shortest-path metric, and each shortest-path metric given the reference,
    from the same weighted ranks.

metric_ranks: which configurations rank high consistently rather than which has the largest point estimate. In every
    resample the 36 diffusion metrics are ranked by rho (rank 1 = strongest), giving each metric a median rank, a 95%
    rank interval and its probability of landing in the top 1, 5 and 10.

feature_effects: one network feature at a time, averaged over every pair of metrics that differ only in that feature
    (direction, start set, destination, diffusion depth, and diffusion against shortest path). Negative = the first option
    gives the stronger association. The metric pairs share drugs and distance information, so they are not independent
    tests and the bootstrap carries that dependence.

For both of those the two screens are combined by averaging their rho, and since they are resampled independently (they
share no drugs to pair on) every pairing of a DREAM draw with an O'Neil draw is used rather than an arbitrary draw-to-draw
matching.

Out (out_dir):
    metric_contrasts.csv      screen, feature, metric, rho, lo, hi, difference, difference_lo, difference_hi, vs, n_units,
                              n_drugs
    partial_correlations.csv  screen, metric, given, partial_rho, lo, hi
    metric_ranks.csv          screen (incl. Combined), metric, rho, observed_rank, median_rank, rank_lo, rank_hi,
                              p_rank1, p_top5, p_top10
    feature_effects.csv       screen (incl. Combined), feature, n_pairs, effect, lo, hi, p_option_better
    feature_effects_draws.csv screen, draw, one column per feature

Run: python fig5_analyses.py
     python fig5_analyses.py --screens DREAM --B 200

Options:
    --sections name [name ...]  metric_contrasts, partial_correlations, metric_ranks, feature_effects (default all)
    --screens name [name ...]   DREAM, ONeil (default both)
    --B n                       bootstrap resamples (default 1000)
    --seed n                    one seed for every section, instead of the per-section seeds used for the paper
    --dist_dir dir              screen distances in dir/<screen>/multi_targ_38_dist_metric_dicts.pkl instead of
                                results/distances/
    --data_dir dir              read the screen files from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/figure5/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse
import numpy as np, pandas as pd
from scipy.stats import rankdata

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'lib'))
from stats import ci, drug_level_bootstrap, wcorr, wrank
from fig3_analyses import dream_pairs
from fig4_analyses import metrics, reference, screen_pairs

repo = os.path.dirname(os.path.dirname(os.path.dirname(here)))
section_names = ['metric_contrasts', 'partial_correlations', 'metric_ranks', 'feature_effects']
#the seed each section ran with for the paper (the first two share one bootstrap pass)
section_seeds = {'metric_contrasts': 0, 'partial_correlations': 0, 'metric_ranks': 4, 'feature_effects': 5}
directions = ['T1_to_T2', 'T2_to_T1', 'T1_to_N2', 'T2_to_N1', 'N1_to_N2', 'N2_to_N1']
alphas = [0.06, 0.15, 0.3, 0.45, 0.6, 0.75]
screen_names = ['DREAM', 'ONeil']
two_direction = 'bidir@0.75'                       # the mean of the two target-to-neighborhood directions
#one feature changed at a time, against the reference
contrasts = [('Depth (alphaD 0.06)', 'T2_to_N1@0.06'), ('Start set: neighborhood', 'N2_to_N1@0.75'),
             ('Destination: targets', 'T2_to_T1@0.75'), ('Source: larger set (T1)', 'T1_to_N2@0.75'),
             ('Two-direction mean', two_direction), ('Shortest path: neighborhood', 'ASP_nbhd'),
             ('Shortest path: targets', 'ASP_targs')]
#the shortest-path variant is compared with the other shortest path, not with the reference
variant = ('Shortest path variant (targets - neighborhood)', 'ASP_targs', 'ASP_nbhd')
partials = [(reference, 'ASP_nbhd'), (reference, 'ASP_targs'), ('ASP_nbhd', reference), ('ASP_targs', reference)]
#the metric pairs that differ in exactly one feature; the option named first is the one the effect is reported for
at_alpha = lambda direction, alphaD: '%s@%s' % (direction, alphaD)
feature_pairs = {
    'Direction: 1\u21922 vs 2\u21921':
        [(at_alpha(x, a), at_alpha(y, a)) for x, y in (('T1_to_T2', 'T2_to_T1'), ('T1_to_N2', 'T2_to_N1'),
                                                       ('N1_to_N2', 'N2_to_N1')) for a in alphas],
    'Start: targets vs neighborhood':
        [(at_alpha(x, a), at_alpha(y, a)) for x, y in (('T2_to_N1', 'N2_to_N1'), ('T1_to_N2', 'N1_to_N2')) for a in alphas],
    'Destination: targets vs neighborhood':
        [(at_alpha(x, a), at_alpha(y, a)) for x, y in (('T2_to_T1', 'T2_to_N1'), ('T1_to_T2', 'T1_to_N2')) for a in alphas],
    'Depth: local (0.75) vs global (0.06)': [(at_alpha(d, 0.75), at_alpha(d, 0.06)) for d in directions],
    'Depth: moderate (0.30) vs global (0.06)': [(at_alpha(d, 0.3), at_alpha(d, 0.06)) for d in directions],
    'Depth: moderate (0.30) vs local (0.75)': [(at_alpha(d, 0.3), at_alpha(d, 0.75)) for d in directions]}
#diffusion against each shortest-path metric, and against the two of them averaged
method_pairs = {'Method: diffusion (mean of 36) vs shortest path, neighborhood': ['ASP_nbhd'],
                'Method: diffusion (mean of 36) vs shortest path, targets': ['ASP_targs'],
                'Method: diffusion (mean of 36) vs shortest path, both (mean of 2)': ['ASP_nbhd', 'ASP_targs']}


def tt_pairs(data_dir, screen, dist_file):
    """the screen's targeted x targeted experiments, with the two-direction mean added to the stored distances"""
    pairs = dream_pairs(data_dir, dist_file) if screen == 'DREAM' else screen_pairs(data_dir, screen, dist_file)
    pairs = pairs[pairs.stratum == 'tt'].reset_index(drop=True)
    pairs[two_direction] = (pairs['T2_to_N1@0.75'] + pairs['T1_to_N2@0.75']) / 2
    return pairs


def resample_statistics(bootstrap, pair_counts, metric_names):
    """
        one resample: every metric's rho and the partial correlations, over the synergistic units

        The partials reuse the ranks the correlations are computed from, so a resample's rho and partial rho stay paired.
    """
    statistics = {}
    used, weight, syn_pct = bootstrap.resampled_units(pair_counts, 'pos')
    pct_rank = wrank(syn_pct, weight)
    rank = {m: wrank(bootstrap.unit_dist[m][used], weight) for m in metric_names}
    for metric in metric_names:
        statistics[metric] = wcorr(rank[metric], pct_rank, weight)
    for metric, given in partials:
        between = wcorr(rank[metric], rank[given], weight)
        statistics['partial %s | %s' % (metric, given)] = ((statistics[metric] - between * statistics[given]) /
                                                           np.sqrt((1 - between ** 2) * (1 - statistics[given] ** 2)))
    statistics['n'] = int(used.sum())
    return statistics


def rank_rows(screen, observed, resampled, ranked_metrics):
    """where each metric ranks by rho, observed and across the resamples (rank 1 = the strongest association)"""
    observed_rank = pd.Series({m: observed[m] for m in ranked_metrics}).rank(method='min')
    ranks = np.apply_along_axis(lambda row: rankdata(row, method='min'), 1, resampled)
    rows = []
    for column, metric in enumerate(ranked_metrics):
        rank = ranks[:, column]
        rows.append(dict(screen=screen, metric=metric, rho=observed[metric],
                         observed_rank=int(observed_rank[metric]), median_rank=np.median(rank),
                         rank_lo=np.percentile(rank, 2.5), rank_hi=np.percentile(rank, 97.5),
                         p_rank1=(rank == 1).mean(), p_top5=(rank <= 5).mean(), p_top10=(rank <= 10).mean()))
    return rows


def combined_rank_rows(observed_of_screen, resampled_of_screen, ranked_metrics):
    """
        the same ranking on the two screens' averaged rho

        The screens share no drugs, so there is nothing to pair a DREAM draw with an O'Neil draw on; every pairing of the
        two is used instead of an arbitrary draw-to-draw matching, and the rank distribution is accumulated as counts.
    """
    n_metrics = len(ranked_metrics)
    first, second = (resampled_of_screen[s] for s in screen_names)
    counts = np.zeros((n_metrics, n_metrics), dtype=np.int64)
    for draw in first:
        ranks = rankdata((draw[None, :] + second) / 2, method='min', axis=1).astype(int) - 1
        for column in range(n_metrics):
            counts[column] += np.bincount(ranks[:, column], minlength=n_metrics)
    averaged = {m: np.mean([observed_of_screen[s][m] for s in screen_names]) for m in ranked_metrics}
    observed_rank = pd.Series(averaged).rank(method='min')
    cumulative = np.cumsum(counts, 1) / counts.sum(1)[0]
    rank_values = np.arange(1, n_metrics + 1)
    quantile = lambda column, p: rank_values[np.searchsorted(cumulative[column], p)]
    rows = []
    for column, metric in enumerate(ranked_metrics):
        rows.append(dict(screen='Combined', metric=metric, rho=averaged[metric],
                         observed_rank=int(observed_rank[metric]), median_rank=quantile(column, 0.5),
                         rank_lo=quantile(column, 0.025), rank_hi=quantile(column, 0.975),
                         p_rank1=cumulative[column, 0], p_top5=cumulative[column, 4], p_top10=cumulative[column, 9]))
    return rows


def feature_effects(rho, diffusion_metrics):
    """each feature's effect in one resample: the mean difference over the metric pairs that differ only in it"""
    effects = {feature: np.mean([rho[option] - rho[alternative] for option, alternative in pairs])
               for feature, pairs in feature_pairs.items()}
    diffusion = np.mean([rho[m] for m in diffusion_metrics])
    for feature, shortest_path in method_pairs.items():
        effects[feature] = diffusion - np.mean([rho[m] for m in shortest_path])
    return effects


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--screens', metavar='name', nargs='+', choices=screen_names, default=screen_names)
    parser.add_argument('--B', metavar='n', type=int, default=1000)
    parser.add_argument('--seed', metavar='n', type=int, default=None)
    parser.add_argument('--dist_dir', metavar='dir', default=os.path.join(repo, 'results', 'distances'))
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure5'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    out_files = {section: os.path.join(args.out_dir, section + '.csv') for section in args.sections}
    for path in out_files.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)
    os.makedirs(args.out_dir, exist_ok=True)
    #one generator per section, drawn on across the screens, as the paper ran it
    rngs = {section: np.random.default_rng(args.seed if args.seed is not None else section_seeds[section])
            for section in section_names}
    metric_names = metrics + [two_direction]
    diffusion_metrics = [m for m in metrics if not m.startswith('ASP')]        # the 36 the ranks and the method effect use
    rows = {section: [] for section in section_names}
    pairs_of_screen, ranks_of_screen, effects_of_screen = {}, {}, {}

    for screen in args.screens:
        pairs_of_screen[screen] = tt_pairs(args.data_dir, screen, os.path.join(
            args.dist_dir, screen, 'multi_targ_38_dist_metric_dicts.pkl'))
    shared = [s for s in ('metric_contrasts', 'partial_correlations') if s in args.sections]

    for screen, pairs in (pairs_of_screen if shared else {}).items():
        bootstrap = drug_level_bootstrap(pairs, metric_names)
        rng = rngs['metric_contrasts']
        observed = resample_statistics(bootstrap, np.ones(len(pairs)), metric_names)
        resampled = pd.DataFrame([resample_statistics(bootstrap, counts, metric_names)
                                  for counts in bootstrap.draws(rng, args.B)])
        print('%s tt: experiments %d | drugs %d | lines %d | units %d (synergistic %d) | %s %+.3f'
              % (screen, len(pairs), len(set(pairs.a) | set(pairs.b)), pairs.cl.nunique(),
                 len(bootstrap.n_pairs), observed['n'], reference, observed[reference]), flush=True)

        rows['metric_contrasts'].append(dict(screen=screen, feature='Reference', metric=reference,
                                             rho=observed[reference], lo=ci(resampled[reference])[0],
                                             hi=ci(resampled[reference])[1], n_units=observed['n'],
                                             n_drugs=bootstrap.n_drugs))
        for feature, metric, against in [(f, m, reference) for f, m in contrasts] + [variant]:
            difference = resampled[metric] - resampled[against]
            rows['metric_contrasts'].append(dict(screen=screen, feature=feature, metric=metric, rho=observed[metric],
                                                 lo=ci(resampled[metric])[0], hi=ci(resampled[metric])[1],
                                                 difference=observed[metric] - observed[against],
                                                 difference_lo=ci(difference)[0], difference_hi=ci(difference)[1],
                                                 vs=against, n_units=observed['n'], n_drugs=bootstrap.n_drugs))
        for metric, given in partials:
            key = 'partial %s | %s' % (metric, given)
            rows['partial_correlations'].append(dict(screen=screen, metric=metric, given=given,
                                                     partial_rho=observed[key], lo=ci(resampled[key])[0],
                                                     hi=ci(resampled[key])[1]))
            print('  partial %-13s | %-10s %+.3f [%+.3f, %+.3f]'
                  % (metric, given, observed[key], ci(resampled[key])[0], ci(resampled[key])[1]), flush=True)

    #ranks of the 36 diffusion metrics, one bootstrap of its own
    if 'metric_ranks' in args.sections:
        observed_of_screen = {}
        for screen, pairs in pairs_of_screen.items():
            bootstrap = drug_level_bootstrap(pairs, diffusion_metrics)
            observed = bootstrap.correlations(np.ones(len(pairs)), 'pos')
            resampled = np.array([[rho[m] for m in diffusion_metrics] for rho in
                                  (bootstrap.correlations(counts, 'pos')
                                   for counts in bootstrap.draws(rngs['metric_ranks'], args.B))])
            rows['metric_ranks'] += rank_rows(screen, observed, resampled, diffusion_metrics)
            observed_of_screen[screen], ranks_of_screen[screen] = observed, resampled
            best = min(diffusion_metrics, key=lambda m: observed[m])
            print('metric_ranks %-6s strongest %s %+.3f' % (screen, best, observed[best]), flush=True)
        if len(ranks_of_screen) == len(screen_names):
            rows['metric_ranks'] += combined_rank_rows(observed_of_screen, ranks_of_screen, diffusion_metrics)
            print('metric_ranks Combined done (%d pairings)' % (args.B ** 2), flush=True)

    #one feature at a time, averaged over the metric pairs that differ only in it
    if 'feature_effects' in args.sections:
        for screen, pairs in pairs_of_screen.items():
            bootstrap = drug_level_bootstrap(pairs, metrics)
            observed = feature_effects(bootstrap.correlations(np.ones(len(pairs)), 'pos'), diffusion_metrics)
            resampled = pd.DataFrame([feature_effects(bootstrap.correlations(counts, 'pos'), diffusion_metrics)
                                      for counts in bootstrap.draws(rngs['feature_effects'], args.B)])
            effects_of_screen[screen] = resampled
            for feature, effect in observed.items():
                draws = resampled[feature].values
                rows['feature_effects'].append(dict(screen=screen, feature=feature,
                                                    n_pairs=len(feature_pairs.get(feature, [0])), effect=effect,
                                                    lo=ci(draws)[0], hi=ci(draws)[1],
                                                    p_option_better=np.mean(draws < 0)))
            print('feature_effects %-6s done' % screen, flush=True)
        if len(effects_of_screen) == len(screen_names):
            first, second = (effects_of_screen[s] for s in screen_names)
            for feature in first.columns:
                averaged = ((first[feature].values[:, None] + second[feature].values[None, :]) / 2).ravel()
                effect = np.mean([r['effect'] for r in rows['feature_effects'] if r['feature'] == feature])
                rows['feature_effects'].append(dict(screen='Combined', feature=feature,
                                                    n_pairs=len(feature_pairs.get(feature, [0])), effect=effect,
                                                    lo=ci(averaged)[0], hi=ci(averaged)[1],
                                                    p_option_better=np.mean(averaged < 0)))
            draws_file = os.path.join(args.out_dir, 'feature_effects_draws.csv')
            pd.concat([d.assign(screen=s, draw=np.arange(len(d))) for s, d in effects_of_screen.items()]) \
                .to_csv(draws_file, index=False)
            print('saved', draws_file, flush=True)

    for section, path in out_files.items():
        pd.DataFrame(rows[section]).to_csv(path, index=False)
        print('saved', path, flush=True)


if __name__ == '__main__':
    main()
