"""
How large and how well separated are the PageRank-Nibble (PRN) neighborhoods the distances use, next to the obvious
alternative of taking each target's immediate interactome neighbors?

Per target: the size and the conductance of its first-neighbor neighborhood (the target and the proteins it interacts with)
and of its PRN neighborhood at the chosen restart probability, and the same two medians at every restart probability the
hyperparameter runs cover. Conductance is PRN's own sweep definition, cut / min(volume, total - volume) on the cost-weighted
interactome (myGraph.py), computed here for both neighborhood kinds and checked against PRN's stored value.

The chosen neighborhood of each target must be one of its per-alpha neighborhoods, which the script asserts: the per-alpha
files are what make the restart-probability panels, and a mismatch would mean they describe a different run.

Out (out_dir):
    neighborhoods_per_target.csv    screen, target, size_firstn, size_prn, cond_firstn, cond_prn
    neighborhoods_per_alpha.csv     screen, alpha, median_size, median_cond, n_targets

Run: python summarize_neighborhoods.py
     python summarize_neighborhoods.py --screens DREAM

Options:
    --screens name [name ...]   GI, DREAM (default both)
    --nbhd_file file [file ...] the chosen neighborhoods per screen, in the order of --screens, instead of
                                results/neighborhoods/<screen>/PRN_nbhd_opt_alpha.pkl
    --per_alpha file [file ...] PRN neighborhoods per restart probability (the conductances are read from the matching
                                PRN_conduct_alpha / PageRank_Nibble_conductances file); several files are pooled
    --data_dir dir              read the interactome from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/neighborhoods/summary/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, glob, argparse, pickle
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from myGraph import MyGraph

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
interactome_file = '0.5thr_filtered_PathFX_scored_interactome.txt'
screen_names = ['GI', 'DREAM']
#the hyperparameter runs the restart-probability panels pool, several per screen
default_per_alpha = [os.path.expanduser('~/druggable/results/PRN_Hyperparam_Tuning/PathFX_0.5thr_int/GI/PRN_nbhd_alpha_0.02-0.75.pkl'),
                     os.path.expanduser('~/druggable/results/PRN_Hyperparam_Tuning/PathFX_0.5thr_int/DREAM/PRN_nbhd_alpha_0.02-0.75.pkl'),
                     '/u/project/lune/ebozich/results/randomizations/neighborhoods/PathFX_0.5thr_int/all_druggable_proteins/'
                     'PageRank_Nibble_nbhds_0.02-0.75_restart_proba.pkl']


def conductance_of(graph):
    """conductance of a node set, as PRN's sweep defines it: cut / min(volume, total - volume)"""
    adjacency, degree = graph._adjacency_matrix, graph._degree
    node_to_index, total = graph._dict_ori_node_id_to_vir_node_id, graph._degree.sum()

    def conductance(nodes):
        index = np.array([node_to_index[n] for n in nodes])
        in_set = np.zeros(adjacency.shape[0], bool)
        in_set[index] = True
        cut = adjacency[index][:, ~in_set].sum()
        volume = degree[index].sum()
        return cut / min(volume, total - volume)
    return conductance


def per_alpha_neighborhoods(files):
    """{target: {restart probability: its neighborhood}} and the same for the conductances, pooled over the runs"""
    conductance_file = lambda f: f.replace('PRN_nbhd_alpha', 'PRN_conduct_alpha').replace('PageRank_Nibble_nbhds',
                                                                                          'PageRank_Nibble_conductances')
    neighborhoods, conductances = {}, {}
    for file_name in files:
        nbhd_of_alpha = pickle.load(open(file_name, 'rb'))
        cond_of_alpha = pickle.load(open(conductance_file(file_name), 'rb'))
        for alpha in nbhd_of_alpha:
            for target, nbhd in nbhd_of_alpha[alpha].items():
                neighborhoods.setdefault(target, {}).setdefault(round(alpha, 2), set(nbhd))
                conductances.setdefault(target, {}).setdefault(round(alpha, 2), cond_of_alpha[alpha][target])
    return neighborhoods, conductances


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--screens', metavar='name', nargs='+', choices=screen_names, default=screen_names)
    parser.add_argument('--nbhd_file', metavar='file', nargs='+', default=None)
    parser.add_argument('--per_alpha', metavar='file', nargs='+', default=None)
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'results', 'neighborhoods', 'summary'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    out_files = {f: os.path.join(args.out_dir, f) for f in ('neighborhoods_per_target.csv', 'neighborhoods_per_alpha.csv')}
    for path in out_files.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)
    os.makedirs(args.out_dir, exist_ok=True)
    nbhd_files = args.nbhd_file or [os.path.join(repo, 'results', 'neighborhoods', s, 'PRN_nbhd_opt_alpha.pkl')
                                    for s in args.screens]
    per_alpha_files = args.per_alpha or default_per_alpha + sorted(
        glob.glob(os.path.join(repo, 'results', 'neighborhoods', 'PathFX_0.5thr_int', '*', '*PageRank_Nibble_nbhds_0.02-0.75*.pkl')))

    graph = MyGraph(os.path.join(args.data_dir, interactome_file))
    conductance = conductance_of(graph)
    adjacency, node_to_index = graph._adjacency_matrix, graph._dict_ori_node_id_to_vir_node_id
    index_to_node = graph._dict_vir_node_id_to_ori_node_id
    neighborhoods, conductances = per_alpha_neighborhoods(per_alpha_files)
    alphas = sorted({alpha for target in neighborhoods for alpha in neighborhoods[target]})
    print('per-alpha runs: %d targets at %d restart probabilities (%.2f to %.2f)'
          % (len(neighborhoods), len(alphas), alphas[0], alphas[-1]), flush=True)

    target_rows, alpha_rows = [], []
    for screen, nbhd_file in zip(args.screens, nbhd_files):
        chosen = pickle.load(open(nbhd_file, 'rb'))
        for target, nbhd in chosen.items():
            at_alpha = [a for a in alphas if neighborhoods[target][a] == set(nbhd)]
            if len(neighborhoods[target]) != len(alphas) or not at_alpha:
                raise ValueError('%s: the chosen neighborhood is not one of the per-alpha neighborhoods' % target)
            prn_conductance = conductance(nbhd)
            if abs(prn_conductance - conductances[target][at_alpha[0]]) > 1e-6:
                raise ValueError('%s: conductance %.6f does not match PRN\'s stored %.6f'
                                 % (target, prn_conductance, conductances[target][at_alpha[0]]))
            first_neighbors = {target} | {index_to_node[j] for j in adjacency[node_to_index[target]].indices}
            target_rows.append(dict(screen=screen, target=target, size_firstn=len(first_neighbors), size_prn=len(nbhd),
                                    cond_firstn=conductance(first_neighbors), cond_prn=prn_conductance))
        for alpha in alphas:
            alpha_rows.append(dict(screen=screen, alpha=alpha, n_targets=len(chosen),
                                   median_size=np.median([len(neighborhoods[t][alpha]) for t in chosen]),
                                   median_cond=np.median([conductances[t][alpha] for t in chosen])))
    per_target = pd.DataFrame(target_rows)
    per_target.to_csv(out_files['neighborhoods_per_target.csv'], index=False)
    pd.DataFrame(alpha_rows).to_csv(out_files['neighborhoods_per_alpha.csv'], index=False)
    for screen, rows in per_target.groupby('screen'):
        print('%s n = %d | size median first-neighbor %.1f, PRN %.1f (%+.0f%% per target) | conductance %.2f -> %.2f (%+.0f%%)'
              % (screen, len(rows), rows.size_firstn.median(), rows.size_prn.median(),
                 100 * ((rows.size_prn / rows.size_firstn).median() - 1), rows.cond_firstn.median(), rows.cond_prn.median(),
                 100 * ((rows.cond_prn / rows.cond_firstn).median() - 1)), flush=True)


if __name__ == '__main__':
    main()
