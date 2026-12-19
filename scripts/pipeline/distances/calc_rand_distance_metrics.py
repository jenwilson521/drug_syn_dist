"""
Degree-matched randomizations of the 38 distance metrics: in each randomization every real target is replaced by a degree-matched
DrugBank-druggable protein (scripts/ch1/lib/degree_matched_randomizations.py), each real target set becomes the set of its targets'
substitutes, and the 38 metrics are recomputed for every pair of target sets (as calc_distance_metrics.py; GI: single genes).
Definitions: scripts/ch1/lib/distances.py. Needs single-target diffusion profiles and neighborhoods of the random proteins
(compute_diffusion_profiles.py / run_PageRank_Nibble.py with --degree_matched_random).

Out (out_dir):
    rand_targsets.pkl                      {'seed', 'real_targsets': {set key: genes}, 'mappings': [{real target: random protein}],
                                            'rand_targsets': [{real set key: random genes, in the order of
                                            its real targets}]} (one entry per randomization)
    rand_multi_targ_38_dist_metrics.npz    dist (randomizations x pairs x metrics), pairs (real pair keys T1set__T2set, sorted),
                                           metrics (T1_to_T2@0.06 ... N2_to_N1@0.75, ASP, SP_targs)

Run: python calc_rand_distance_metrics.py --screens DREAM
     python calc_rand_distance_metrics.py --rand_targsets file --profile_dir dir --nbhd_file file --out_dir dir

Options:
    --screens name [name ...]   target sets of these screens: DREAM, ONeil, NCI_ALMANAC, GI
    --expanded                  also the expanded target mappings
    --n_iter n                  number of randomizations (default 1000)
    --seed n                    random seed (default 33)
    --rand_targsets file        reuse the randomizations in file (rand_targsets.pkl, or a list of {real set key: random set key})
                                instead of drawing new ones
    --alphas a [a ...]          restart probabilities (alphaD; default 0.06 0.15 0.3 0.45 0.6 0.75)
    --profile_dir dir           single-target diffusion profiles in dir instead of
                                results/diffusion_profiles/<label>_with_degree_matched_random/
    --nbhd_file file            neighborhoods instead of results/neighborhoods/<label>_with_degree_matched_random/PRN_nbhd_opt_alpha.pkl
    --data_dir dir              read inputs from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/distances/<label>/randomizations/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import numpy as np
import networkx as nx

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from load_inputs import screen_target_sets, read_interactome
from degree_matched_randomizations import pool_bins, generate_real_to_rand_mappings, rand_targsets_per_iteration
from distances import set_distances, diffusion_metrics, asp_metrics

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
dp_name = 'single_target_RWR_diffusion_profiles_%s_starting_nodes_alphaD_%s.npz'


def read_rand_targsets(path):
    """randomizations saved by this script, or a list of {real set key: random set key} (genes joined by '_')"""
    saved = pickle.load(open(path, 'rb'))
    if isinstance(saved, dict):
        return saved['real_targsets'], saved['rand_targsets'], saved
    real_targsets = {key: key.split('_') for key in sorted(saved[0])}
    rand_targsets = [{key: v.split('_') if isinstance(v, str) else list(v) for key, v in it.items()} for it in saved]
    return real_targsets, rand_targsets, None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--screens', nargs='+', default=[], choices=['DREAM', 'ONeil', 'NCI_ALMANAC', 'GI'])
    parser.add_argument('--expanded', action='store_true')
    parser.add_argument('--n_iter', type=int, default=1000)
    parser.add_argument('--seed', metavar='n', type=int, default=33)
    parser.add_argument('--rand_targsets', metavar='file', default=None)
    parser.add_argument('--alphas', metavar='a', nargs='+', type=float, default=[0.06, 0.15, 0.3, 0.45, 0.6, 0.75])
    parser.add_argument('--profile_dir', metavar='dir', default=None)
    parser.add_argument('--nbhd_file', metavar='file', default=None)
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=None)
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    if not args.screens and not args.rand_targsets:
        parser.error('give --screens or --rand_targsets')
    if args.rand_targsets and not (args.profile_dir and args.nbhd_file and args.out_dir):
        parser.error('--rand_targsets needs --profile_dir, --nbhd_file and --out_dir')
    label = '_'.join(args.screens) + ('_expanded' if args.expanded else '')
    profile_dir = args.profile_dir or os.path.join(repo, 'results', 'diffusion_profiles', label + '_with_degree_matched_random')
    nbhd_file = args.nbhd_file or os.path.join(repo, 'results', 'neighborhoods', label + '_with_degree_matched_random', 'PRN_nbhd_opt_alpha.pkl')
    out_dir = args.out_dir or os.path.join(repo, 'results', 'distances', label, 'randomizations')
    out = {k: os.path.join(out_dir, f) for k, f in (('rand', 'rand_targsets.pkl'), ('dist', 'rand_multi_targ_38_dist_metrics.npz'))}
    for path in out.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)

    int_df, int_nodes = read_interactome(args.data_dir)
    interactome = nx.from_pandas_edgelist(int_df, 'protein1', 'protein2', edge_attr='cost')
    os.makedirs(out_dir, exist_ok=True)

    #randomizations: real target -> degree-matched druggable protein
    if args.rand_targsets:
        real_targsets, rand_targsets, saved = read_rand_targsets(args.rand_targsets)
        print('randomizations read from %s: %d' % (args.rand_targsets, len(rand_targsets)), flush=True)
    else:
        real_targsets = screen_target_sets(args.data_dir, args.screens, args.expanded, int_nodes)
        real_targs = sorted({t for v in real_targsets.values() for t in v})
        degree_df = pool_bins(args.data_dir, real_targs, int_df)
        mappings = generate_real_to_rand_mappings(degree_df, real_targs, list(real_targsets.values()), args.n_iter, seed=args.seed)
        n_distinct = len({tuple(m[t] for t in real_targs) for m in mappings})
        print('%s | real targets %d, target sets %d | distinct mappings %d of %d' % (label, len(real_targs), len(real_targsets), n_distinct, args.n_iter), flush=True)
        rand_targsets = rand_targsets_per_iteration(mappings, real_targsets)
        saved = dict(seed=args.seed, real_targsets=real_targsets, mappings=mappings, rand_targsets=rand_targsets)
    if saved is not None:
        pickle.dump(saved, open(out['rand'], 'wb'))

    keys = list(real_targsets)
    pairs = [(i, j) for i in range(len(keys)) for j in range(i, len(keys))]
    pair_keys = np.array(['__'.join((keys[i], keys[j])) for i, j in pairs])
    metrics = ['%s@%s' % (m, a) for m in diffusion_metrics for a in args.alphas] + asp_metrics
    m_idx = {m: i for i, m in enumerate(metrics)}
    dist = np.full((len(rand_targsets), len(pairs), len(metrics)), np.nan)
    print('pairs %d (same-set pairs included) x randomizations %d' % (len(pairs), len(rand_targsets)), flush=True)

    calc = set_distances(interactome, sorted(int_nodes), pickle.load(open(nbhd_file, 'rb')))
    #ASP metrics do not depend on alphaD
    for it, rand in enumerate(rand_targsets):
        for pi, (i, j) in enumerate(pairs):
            set_a, set_b = rand[keys[i]], rand[keys[j]]
            dist[it, pi, m_idx['ASP']] = calc.calc_asp_dist(set_a, set_b)
            dist[it, pi, m_idx['SP_targs']] = calc.calc_asp_targ_dist(set_a, set_b)
        if it % 100 == 0:
            print('ASP randomization', it, flush=True)
    genes = sorted({t for rand in rand_targsets for v in rand.values() for t in v})
    for alphaD in args.alphas:
        targ_dp, nbhd_dp = [np.load(os.path.join(profile_dir, dp_name % (st, alphaD))) for st in ('targ', 'nbhd')]
        targ_dp_dict = {t: targ_dp[t] for t in genes if t in targ_dp.files}
        nbhd_dp_dict = {t: nbhd_dp[t] for t in genes if t in nbhd_dp.files}
        for it, rand in enumerate(rand_targsets):
            calc.set_profiles(targ_dp_dict, nbhd_dp_dict)    #clears the previous randomization's set profiles
            for pi, (i, j) in enumerate(pairs):
                for m, d in calc.calc_diffusion_dist(rand[keys[i]], rand[keys[j]]).items():
                    dist[it, pi, m_idx['%s@%s' % (m, alphaD)]] = d
        print(alphaD, 'done', flush=True)

    np.savez(out['dist'], dist=dist, pairs=pair_keys, metrics=np.array(metrics))
    print('saved', out['dist'])


if __name__ == '__main__':
    main()
