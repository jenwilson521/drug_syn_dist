"""
PageRank-Nibble neighborhoods of single targets at 21 restart probabilities (alpha 0.02-0.14 by 0.02, 0.05-0.75 by 0.05).
find_opt_prn_alpha.py then picks one alpha per target.

Targets come from the screens' drug -> target mappings (scripts/ch1/build_inputs/; interactome genes only), from a list of
genes (--targets), or both. --degree_matched_random adds their randomization pool: DrugBank-druggable
proteins in the degree bins of those targets (bins of >= 150 proteins over the pool and the real targets, as in the
degree-matched randomizations).
About 3 minutes per target; split the targets into chunks for array jobs (submit_PageRank_Nibble.sh).

Out (out_dir):
    PageRank_Nibble_nbhds_0.02-0.75_restart_proba[_chunk<i>of<n>].pkl         {alpha: {target: neighborhood proteins}}
    PageRank_Nibble_conductances_0.02-0.75_restart_proba[_chunk<i>of<n>].pkl  {alpha: {target: conductance}}

Run: python run_PageRank_Nibble.py --screens DREAM
     python run_PageRank_Nibble.py --targets AKT1 EGFR --out_dir dir

Options:
    --screens name [name ...]   targets of these screens: DREAM, ONeil, NCI_ALMANAC, GI
    --targets gene [gene ...]   these genes, typed or as a text file with one gene per line (needs --out_dir)
    --expanded                  also the expanded target mappings (DREAM challenge annotation, O'Neil all DrugBank targets)
    --degree_matched_random     also the degree-matched random pool of those targets (for the randomization nulls)
    --existing file [file ...]  reuse targets already in these neighborhood sweep files (conductances read from the matching
                                file; reused targets are copied into the output)
    --n_chunks n, --chunk i     run chunk i (1-based) of n
    --data_dir dir              read inputs from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/neighborhoods/<screens>[_with_degree_matched_random]/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import numpy as np
from collections import defaultdict
from myGraph import MyGraph

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lib'))
from load_inputs import add_target_args, check_target_args, target_label, select_targets, read_interactome, interactome_file

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
#21 values (0.1 is in both ranges); original order kept, since find_opt_prn_alpha.py breaks ties between alphas with the same
#neighborhood by order
restart_probas = list(dict.fromkeys(np.round(np.concatenate((np.arange(0.02, 0.15, 0.02), np.arange(0.05, 0.80, 0.05))), 3)))
sweep_name = 'PageRank_Nibble_%s_0.02-0.75_restart_proba%s.pkl'


def run_prn(restart_proba, interactome_path, all_targs):
    """PageRank-Nibble neighborhood and conductance of each target at one restart probability"""
    my_graph = MyGraph(interactome_path)
    nbhd_dict, conduct_dict = defaultdict(list), dict()
    for i, targ in enumerate(all_targs):
        nbhd, cond = my_graph.local_community_detection_pagerank_nibble({targ}, alpha=restart_proba, epsilon=1e-7, window=3)
        nbhd_dict[targ] = list(nbhd)
        conduct_dict[targ] = cond
        print(i, targ, len(nbhd), flush=True)
    return nbhd_dict, conduct_dict


def main():
    parser = argparse.ArgumentParser()
    add_target_args(parser)
    parser.add_argument('--existing', metavar='file', nargs='+', default=[])
    parser.add_argument('--n_chunks', type=int, default=1)
    parser.add_argument('--chunk', type=int, default=1)
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=None)
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    check_target_args(parser, args)
    label = target_label(args)
    out_dir = args.out_dir or os.path.join(repo, 'results', 'neighborhoods', label)
    suffix = '_chunk%dof%d' % (args.chunk, args.n_chunks) if args.n_chunks > 1 else ''
    out = {k: os.path.join(out_dir, sweep_name % (k, suffix)) for k in ('nbhds', 'conductances')}
    for path in out.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)

    interactome_path = os.path.join(args.data_dir, interactome_file)
    int_df, int_nodes = read_interactome(args.data_dir)
    targs = select_targets(args, int_df, int_nodes)
    targs = np.array_split(targs, args.n_chunks)[args.chunk - 1].tolist()

    #reuse neighborhoods computed before
    nbhds, conducts = defaultdict(dict), defaultdict(dict)
    for f in args.existing:
        old_n, old_c = pickle.load(open(f, 'rb')), pickle.load(open(f.replace('_nbhds_', '_conductances_'), 'rb'))
        for a in restart_probas:
            for t in targs:
                if t in old_n.get(a, {}):
                    nbhds[a][t], conducts[a][t] = old_n[a][t], old_c[a][t]
    done = {t for t in targs if all(t in nbhds[a] for a in restart_probas)}
    to_run = [t for t in targs if t not in done]
    print('%s | targets %d (chunk %d of %d): reused %d, to run %d' % (label, len(targs), args.chunk, args.n_chunks, len(done), len(to_run)), flush=True)

    for rp in restart_probas:
        nbhd_dict, conduct_dict = run_prn(rp, interactome_path, to_run)
        nbhds[rp].update(nbhd_dict)
        conducts[rp].update(conduct_dict)
        print(rp, 'restart probability done', flush=True)

    os.makedirs(out_dir, exist_ok=True)
    pickle.dump({a: dict(v) for a, v in nbhds.items()}, open(out['nbhds'], 'wb'))
    pickle.dump({a: dict(v) for a, v in conducts.items()}, open(out['conductances'], 'wb'))
    print('saved', out['nbhds'], '\nsaved', out['conductances'])


if __name__ == '__main__':
    main()
