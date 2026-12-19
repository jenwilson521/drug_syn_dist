"""
Degree-matched null for the two directions of the cytotoxic x targeted distance (Figure 4F): is the targeted -> cytotoxic
direction stronger than cytotoxic -> targeted by more than randomized target sets give? Statistics: scripts/ch1/lib/stats.py
(null_corr, null_summary), orientation and relabeling: class_direction.py.

Units are the synergistic (synergy >= 0) cytotoxic x targeted (cell line, target-set combination) pairs that have an unambiguous
class direction, synergy ranked within line, pooled over lines - the convention of calc_null_correlations.py. In each of the
randomizations both target sets are replaced by their degree-matched counterparts, the classes keeping their roles, and the
random combination's distance is used with the same synergy values.

No distance is recomputed: t2c and c2t are the stored T1_to_N2 and T2_to_N1, relabeled by which set is the targeted drug's.
For the randomizations the same relabeling is applied to the random distances (calc_rand_distance_metrics.py), whose T1 is the
random set with the larger merged neighborhood (the set whose random key sorts first on ties, the order
calc_rand_distance_metrics.py passed the two sets in),
so this script works out each randomization's T1 from the random target sets and the neighborhood store.

Reported per screen and statistic (T1_to_N2, T2_to_N1, size_diff, t2c, c2t, class_diff): the real correlation, the null mean and
SD, the null's 95% range, z and the two-sided empirical P. The differences are paired within a randomization, so their null is
the null of the difference, not the difference of two nulls.

Out (out_dir):
    class_direction_null.csv          screen, stat, r_real, r_null_mean, r_null_sd, z, p_lower, p_upper, p_two_sided,
                                      n_null, n_units, null_lo, null_hi (the null's 95% range)
    class_direction_null_draws.csv    screen, iteration, one column per statistic

Run: python calc_class_direction_null.py --screen ONeil

Options:
    --screen name               ONeil or NCI_ALMANAC
    --rand_targsets file        the randomizations' real -> random target-set mapping (a list with one dict per randomization)
    --real_dist file            real distances instead of results/distances/<screen>/multi_targ_38_dist_metric_dicts.pkl
    --rand_dist file            random distances instead of results/distances/<screen>/randomizations/rand_multi_targ_38_dist_metrics.npz
    --nbhd_file file            neighborhoods instead of results/neighborhoods/<screen>/PRN_nbhd_opt_alpha.pkl
    --n_iter n                  use only the first n randomizations (default all)
    --data_dir dir              read the screen files from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/null_correlations/<screen>/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import numpy as np, pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from stats import null_corr, null_summary
from class_direction import direction_stats, nbhd_size, orient_by_class, targeted_set, targset_classes
from fig4_analyses import screen_pairs, reference

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
size_metrics = ['T1_to_N2@0.75', reference]                        # the two stored distances t2c and c2t are relabeled from


def random_targsets(path, n_iter=None):
    """the randomizations' {real target-set key: its random target-set key}, as calc_rand_distance_metrics.py read them"""
    saved = pickle.load(open(path, 'rb'))
    if isinstance(saved, dict):                                    # rand_targsets.pkl written by calc_rand_distance_metrics.py
        saved = [{key: '_'.join(sorted(genes)) for key, genes in rand.items()} for rand in saved['rand_targsets']]
    return saved[:n_iter] if n_iter else saved


def t1_of_randomization(combo, rand_targset, size):
    """
        which of the combination's two real target sets is T1 in this randomization

        T1 as distances.order_sets defines it, the RANDOM set with the larger merged neighborhood; on ties the set
        whose random key sorts first.
    """
    first, second = combo.split('__')
    key = lambda genes: genes if isinstance(genes, str) else '_'.join(sorted(genes))
    first_size, second_size = size(key(rand_targset[first])), size(key(rand_targset[second]))
    if first_size != second_size:
        return first if first_size > second_size else second
    return first if key(rand_targset[first]) <= key(rand_targset[second]) else second


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--screen', metavar='name', required=True, choices=['ONeil', 'NCI_ALMANAC'])
    parser.add_argument('--rand_targsets', metavar='file', required=True)
    parser.add_argument('--real_dist', metavar='file', default=None)
    parser.add_argument('--rand_dist', metavar='file', default=None)
    parser.add_argument('--nbhd_file', metavar='file', default=None)
    parser.add_argument('--n_iter', metavar='n', type=int, default=None)
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=None)
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    screen = args.screen
    real_dist = args.real_dist or os.path.join(repo, 'results', 'distances', screen, 'multi_targ_38_dist_metric_dicts.pkl')
    rand_dist = args.rand_dist or os.path.join(repo, 'results', 'distances', screen, 'randomizations', 'rand_multi_targ_38_dist_metrics.npz')
    nbhd_file = args.nbhd_file or os.path.join(repo, 'results', 'neighborhoods', screen, 'PRN_nbhd_opt_alpha.pkl')
    out_dir = args.out_dir or os.path.join(repo, 'results', 'null_correlations', screen)
    out_files = {f: os.path.join(out_dir, f) for f in ('class_direction_null.csv', 'class_direction_null_draws.csv')}
    for path in out_files.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)
    os.makedirs(out_dir, exist_ok=True)

    #units and the real distances: the cytotoxic x targeted pairs with a direction
    ct_pairs = orient_by_class(screen_pairs(args.data_dir, screen, real_dist), args.data_dir, screen, nbhd_file,
                               metrics=size_metrics)
    synergy = ct_pairs.groupby(['cl', 'combo']).s.mean()
    units = {}
    for (cl, combo), s in synergy[synergy >= 0].items():
        units.setdefault(cl, {})[combo] = s
    targeted_is_t1 = dict(zip(ct_pairs.combo, ct_pairs.targeted_is_T1))
    combos = sorted(targeted_is_t1)
    real = {stat: ct_pairs.drop_duplicates('combo').set_index('combo')[column].to_dict()
            for stat, column in (('T1_to_N2', size_metrics[0]), ('T2_to_N1', size_metrics[1]), ('t2c', 't2c'), ('c2t', 'c2t'))}

    #the random distances, relabeled per randomization
    stored = np.load(rand_dist)
    column_of_pair = {pair: i for i, pair in enumerate(stored['pairs'])}
    metric_index = {metric: i for i, metric in enumerate(stored['metrics'])}
    rand_targsets = random_targsets(args.rand_targsets, args.n_iter)
    columns = np.array([column_of_pair[combo] for combo in combos])
    t1_to_n2 = stored['dist'][:len(rand_targsets), columns, metric_index[size_metrics[0]]]
    t2_to_n1 = stored['dist'][:len(rand_targsets), columns, metric_index[size_metrics[1]]]
    #the pair key is the two target sets sorted, not T1 first, so the randomization's first set is compared with the
    #targeted drug's own target set
    classes_of_targset = targset_classes(args.data_dir, screen)
    targeted_key = {combo: targeted_set(combo, classes_of_targset) for combo in combos}
    size, cached_size = nbhd_size(nbhd_file), {}
    size_of = lambda key: cached_size.setdefault(key, size(key))
    targeted_t1 = np.array([[t1_of_randomization(combo, rand, size_of) == targeted_key[combo]
                             for combo in combos] for rand in rand_targsets])
    rand = {'T1_to_N2': t1_to_n2, 'T2_to_N1': t2_to_n1,
            't2c': np.where(targeted_t1, t1_to_n2, t2_to_n1), 'c2t': np.where(targeted_t1, t2_to_n1, t1_to_n2)}
    print('%s: units %d in %d lines, combinations %d | randomizations %d | targeted set is T1 in %.1f%% of the randomized '
          'combinations (%.1f%% of the real ones)'
          % (screen, sum(len(u) for u in units.values()), len(units), len(combos), len(rand_targsets),
             100 * targeted_t1.mean(), 100 * np.mean([targeted_is_t1[c] for c in combos])), flush=True)

    #real and null correlations, the differences paired within a randomization
    pair_keys = np.array(combos)
    rho_real, null_draws, n_units = {}, {}, {}
    for stat in ('T1_to_N2', 'T2_to_N1', 't2c', 'c2t'):
        rho_real[stat], n_units[stat], null_draws[stat] = null_corr(units, real[stat], rand[stat], pair_keys, drop_nan=False)
    rho_real['size_diff'] = rho_real['T1_to_N2'] - rho_real['T2_to_N1']
    rho_real['class_diff'] = rho_real['t2c'] - rho_real['c2t']
    null_draws['size_diff'] = null_draws['T1_to_N2'] - null_draws['T2_to_N1']
    null_draws['class_diff'] = null_draws['t2c'] - null_draws['c2t']
    n_units['size_diff'] = n_units['class_diff'] = n_units[reference.split('@')[0]]

    rows = []
    for stat in direction_stats:
        draws = null_draws[stat][np.isfinite(null_draws[stat])]
        rows.append(dict(screen=screen, stat=stat, **null_summary(rho_real[stat], draws), n_units=n_units[stat],
                         null_lo=np.percentile(draws, 2.5), null_hi=np.percentile(draws, 97.5)))
        print('  %-10s real %+.3f | null %+.3f [%+.3f, %+.3f] | z %+.1f | P = %.3f'
              % (stat, rho_real[stat], rows[-1]['r_null_mean'], rows[-1]['null_lo'], rows[-1]['null_hi'], rows[-1]['z'],
                 rows[-1]['p_two_sided']), flush=True)
    pd.DataFrame(rows).to_csv(out_files['class_direction_null.csv'], index=False)
    draws_df = pd.DataFrame({stat: null_draws[stat] for stat in direction_stats})
    draws_df.insert(0, 'iteration', np.arange(len(draws_df)))
    draws_df.insert(0, 'screen', screen)
    draws_df.to_csv(out_files['class_direction_null_draws.csv'], index=False)


if __name__ == '__main__':
    main()
