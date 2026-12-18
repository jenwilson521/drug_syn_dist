"""
The 38 distance metrics (36 diffusion: 6 directions x 6 alphaD; ASP between neighborhoods; ASP between targets) for every pair of
target sets of the chosen screens, same-set pairs included (two drugs can share a target set). GI: every pair of screen genes.
Definitions: scripts/ch1/lib/distances.py. Inputs: single-target diffusion profiles (compute_diffusion_profiles.py) and
PageRank-Nibble neighborhoods (run_PageRank_Nibble.py -> find_opt_prn_alpha.py).

Out (out_dir):
    multi_targ_38_dist_metric_dicts.pkl     {metric: {alphaD: {T1set__T2set: distance}}}; ASP and SP_targs under alphaD key 0.
                                            Pair keys: the two target-set keys, sorted, joined by '__'.

Run: python calc_distance_metrics.py --screens DREAM

Options:
    --screens name [name ...]   target sets of these screens: DREAM, ONeil, NCI_ALMANAC, GI
    --expanded                  also the expanded target mappings
    --alphas a [a ...]          restart probabilities (alphaD; default 0.06 0.15 0.3 0.45 0.6 0.75)
    --profile_dir dir           single-target diffusion profiles in dir instead of results/diffusion_profiles/<label>/
    --nbhd_file file            neighborhoods instead of results/neighborhoods/<label>/PRN_nbhd_opt_alpha.pkl
    --data_dir dir              read inputs from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/distances/<label>/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import numpy as np
import networkx as nx

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from load_inputs import screen_target_sets, read_interactome
from distances import set_distances, diffusion_metrics, asp_metrics

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
dp_name = 'single_target_RWR_diffusion_profiles_%s_starting_nodes_alphaD_%s.npz'


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--screens', nargs='+', required=True, choices=['DREAM', 'ONeil', 'NCI_ALMANAC', 'GI'])
    parser.add_argument('--expanded', action='store_true')
    parser.add_argument('--alphas', metavar='a', nargs='+', type=float, default=[0.06, 0.15, 0.3, 0.45, 0.6, 0.75])
    parser.add_argument('--profile_dir', metavar='dir', default=None)
    parser.add_argument('--nbhd_file', metavar='file', default=None)
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=None)
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    label = '_'.join(args.screens) + ('_expanded' if args.expanded else '')
    profile_dir = args.profile_dir or os.path.join(repo, 'results', 'diffusion_profiles', label)
    nbhd_file = args.nbhd_file or os.path.join(repo, 'results', 'neighborhoods', label, 'PRN_nbhd_opt_alpha.pkl')
    out_dir = args.out_dir or os.path.join(repo, 'results', 'distances', label)
    out = os.path.join(out_dir, 'multi_targ_38_dist_metric_dicts.pkl')
    if os.path.exists(out) and not args.overwrite:
        raise SystemExit('%s exists - pass --overwrite to replace it' % out)

    int_df, int_nodes = read_interactome(args.data_dir)
    interactome = nx.from_pandas_edgelist(int_df, 'protein1', 'protein2', edge_attr='cost')
    targ_sets = screen_target_sets(args.data_dir, args.screens, args.expanded, int_nodes)
    keys = list(targ_sets)
    combos = [(keys[i], keys[j]) for i in range(len(keys)) for j in range(i, len(keys))]
    print('%s | target sets %d | pairs %d (same-set pairs included)' % (label, len(keys), len(combos)), flush=True)

    calc = set_distances(interactome, sorted(int_nodes), pickle.load(open(nbhd_file, 'rb')))
    dist_dict = {m: {} for m in diffusion_metrics + asp_metrics}
    #ASP metrics do not depend on alphaD
    dist_dict['ASP'][0] = {'__'.join((a, b)): calc.calc_asp_dist(targ_sets[a], targ_sets[b]) for a, b in combos}
    dist_dict['SP_targs'][0] = {'__'.join((a, b)): calc.calc_asp_targ_dist(targ_sets[a], targ_sets[b]) for a, b in combos}
    print('ASP done', flush=True)

    for alphaD in args.alphas:
        targ_dp, nbhd_dp = [np.load(os.path.join(profile_dir, dp_name % (st, alphaD))) for st in ('targ', 'nbhd')]
        genes = {t for v in targ_sets.values() for t in v}
        calc.set_profiles({t: targ_dp[t] for t in genes if t in targ_dp.files}, {t: nbhd_dp[t] for t in genes if t in nbhd_dp.files})
        for m in diffusion_metrics:
            dist_dict[m][alphaD] = {}
        for a, b in combos:
            for m, d in calc.calc_diffusion_dist(targ_sets[a], targ_sets[b]).items():
                dist_dict[m][alphaD]['__'.join((a, b))] = d
        print(alphaD, 'done', flush=True)

    os.makedirs(out_dir, exist_ok=True)
    pickle.dump(dist_dict, open(out, 'wb'))
    print('saved', out)


if __name__ == '__main__':
    main()
