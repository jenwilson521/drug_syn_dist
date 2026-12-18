"""
Random walk with restart (RWR) diffusion profiles of single targets, from two starting points:
    targ    the walker restarts at the target
    nbhd    the walker restarts at the proteins of the target's PageRank-Nibble neighborhood (UBC excluded), each with
            probability 1 / neighborhood size. Targets without a neighborhood use their targ profile instead (printed).
Steady state = L1 change between steps < tol (1e-7); transition matrix T = D^(-1)A on the cost-weighted interactome.

Target-set (multi-target) profiles are the mean of their targets' single-target profiles (equal weight per target; by linearity
identical to one walk restarting at all targets). With --target_sets they are also saved for the drugs of the chosen screens.

Targets are chosen with the same options as run_PageRank_Nibble.py.

Out (out_dir), one file per starting point and alphaD, profiles ordered by sorted interactome node:
    single_target_RWR_diffusion_profiles_<start>_starting_nodes_alphaD_<alphaD>.npz   {target: profile}
    multi_target_RWR_diffusion_profiles_<start>_starting_nodes_alphaD_<alphaD>.npz    {T1_T2_...: profile}

Run: python compute_diffusion_profiles.py --screens DREAM --target_sets
     python compute_diffusion_profiles.py --targets AKT1 EGFR --nbhd_file file --out_dir dir

Options:
    --screens name [name ...]   targets of these screens: DREAM, ONeil, NCI_ALMANAC, GI
    --targets gene [gene ...]   these genes, typed or as a text file with one gene per line (needs --out_dir)
    --expanded                  also the expanded target mappings
    --degree_matched_random     also the degree-matched random pool of those targets
    --start name [name ...]     starting points: targ, nbhd (default both)
    --alphas a [a ...]          restart probabilities (alphaD; default 0.06 0.15 0.3 0.45 0.6 0.75)
    --nbhd_file file            neighborhoods for the nbhd start instead of results/neighborhoods/<label>/PRN_nbhd_opt_alpha.pkl
    --target_sets               also save the target-set profiles of the screens' drugs (--screens only)
    --existing dir [dir ...]    reuse targets already in single-target profile files in these folders (same start and alphaD;
                                reused targets are copied into the output)
    --data_dir dir              read inputs from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/diffusion_profiles/<label>/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from load_inputs import add_target_args, check_target_args, target_label, select_targets, screen_target_sets, read_interactome

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
tol = 1e-7    #tolerance used to determine RWR convergence
dp_name = '%s_target_RWR_diffusion_profiles_%s_starting_nodes_alphaD_%s.npz'


def build_transition_matrix(interactome, int_nodes):
    """
        Builds the interactome's transition matrix (T = D^(-1)A, row normalized), sparse
    """
    A = nx.to_scipy_sparse_array(interactome, nodelist=int_nodes, weight='cost', format='csr').astype(np.float64)
    d = np.asarray(A.sum(axis=0)).ravel()
    return (sp.diags(1 / d) @ A).tocsr()


def rwr(starting_nodes, int_idx, T, alphaD):
    """
        Steady-state RWR probability distribution, the walker restarting at all starting nodes with equal probability
    """
    s = np.zeros(T.shape[0])    #starting position vector (constant for all iterations)
    starting_prob = 1 / len(starting_nodes)
    for n in starting_nodes:
        s[int_idx[n]] = starting_prob

    p_t_1 = s    #p at t - 1 (p(t = 0) = s)
    p = (alphaD * s) + (1 - alphaD) * (p_t_1 @ T)    #RWR standard equation
    #continue the random walk until steady state (L1 norm < tol)
    while np.linalg.norm((p - p_t_1), ord=1) >= tol:
        p_t_1 = p
        p = (alphaD * s) + (1 - alphaD) * (p_t_1 @ T)
    return p


def process_diffusion_profile(targ, starting_nodes_choice, prn_nbhd_dict, int_idx, T, alphaD):
    """
        Diffusion profile of one target from the chosen starting point (targ or nbhd)
    """
    if starting_nodes_choice == 'targ':
        return rwr([targ], int_idx, T, alphaD)
    nbhd = [n for n in prn_nbhd_dict.get(targ, []) if n != 'UBC']
    if len(nbhd) == 0:
        print(targ, 'no neighborhood: nbhd profile = targ profile', flush=True)
        return rwr([targ], int_idx, T, alphaD)
    return rwr(nbhd, int_idx, T, alphaD)


def main():
    parser = argparse.ArgumentParser()
    add_target_args(parser)
    parser.add_argument('--start', metavar='name', nargs='+', default=['targ', 'nbhd'], choices=['targ', 'nbhd'])
    parser.add_argument('--alphas', metavar='a', nargs='+', type=float, default=[0.06, 0.15, 0.3, 0.45, 0.6, 0.75])
    parser.add_argument('--nbhd_file', metavar='file', default=None)
    parser.add_argument('--target_sets', action='store_true')
    parser.add_argument('--existing', metavar='dir', nargs='+', default=[])
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=None)
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    check_target_args(parser, args)
    if args.target_sets and not args.screens:
        parser.error('--target_sets needs --screens')
    label = target_label(args)
    out_dir = args.out_dir or os.path.join(repo, 'results', 'diffusion_profiles', label)
    out = {(st, a, target_type): os.path.join(out_dir, dp_name % (target_type, st, a))
           for st in args.start for a in args.alphas for target_type in (['single', 'multi'] if args.target_sets else ['single'])}
    for path in out.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)

    #interactome
    int_df, int_nodes = read_interactome(args.data_dir)
    int_nodes = sorted(int_nodes)
    int_idx = {n: i for i, n in enumerate(int_nodes)}
    interactome = nx.from_pandas_edgelist(int_df, 'protein1', 'protein2', edge_attr='cost')
    T = build_transition_matrix(interactome, int_nodes)

    #targets
    targs = select_targets(args, int_df, set(int_nodes))
    targ_sets = screen_target_sets(args.data_dir, args.screens, args.expanded, set(int_nodes)) if args.target_sets else {}

    prn_nbhd_dict = {}
    if 'nbhd' in args.start:
        nbhd_file = args.nbhd_file or os.path.join(repo, 'results', 'neighborhoods', label, 'PRN_nbhd_opt_alpha.pkl')
        prn_nbhd_dict = pickle.load(open(nbhd_file, 'rb'))
    print('%s | targets %d | target sets %d' % (label, len(targs), len(targ_sets)), flush=True)

    os.makedirs(out_dir, exist_ok=True)
    for starting_nodes_choice in args.start:
        for alphaD in args.alphas:
            #reuse profiles computed before
            dp_dict = {}
            for d in args.existing:
                f = os.path.join(d, dp_name % ('single', starting_nodes_choice, alphaD))
                if os.path.exists(f):
                    old = np.load(f)
                    for t in set(targs) & set(old.files) - set(dp_dict):
                        dp_dict[t] = old[t]
            to_run = [t for t in targs if t not in dp_dict]
            print('%s alphaD %s: reused %d, to run %d' % (starting_nodes_choice, alphaD, len(dp_dict), len(to_run)), flush=True)
            for t in to_run:
                dp_dict[t] = process_diffusion_profile(t, starting_nodes_choice, prn_nbhd_dict, int_idx, T, alphaD)
            np.savez(out[(starting_nodes_choice, alphaD, 'single')], **{t: dp_dict[t] for t in targs})
            print('saved', out[(starting_nodes_choice, alphaD, 'single')], flush=True)

            if args.target_sets:
                multi_dp_dict = {ts: np.mean([dp_dict[t] for t in ts_targs], axis=0) for ts, ts_targs in targ_sets.items()}
                np.savez(out[(starting_nodes_choice, alphaD, 'multi')], **multi_dp_dict)
                print('saved', out[(starting_nodes_choice, alphaD, 'multi')], flush=True)


if __name__ == '__main__':
    main()
