"""
Figure 1 analyses (network distance concepts). Sections run with --sections (default all).

sp_through_ubc: shortest-path lengths of random protein pairs and the share of shortest paths routed through UBC. 10,000 random
    interactome pairs and 10,000 random druggable pairs (two distinct proteins, UBC itself excluded). Unweighted interactome, UBC
    kept (as for ASP). A batched breadth-first search gives, per pair, the shortest-path length d(s,t) and the number of shortest
    paths sigma(s,t); UBC lies on a shortest path if d(s,UBC) + d(UBC,t) = d(s,t), and the share of shortest paths through UBC is
    sigma(s,UBC) x sigma(UBC,t) / sigma(s,t).

Out (out_dir):
    sp_random_pairs.csv             per pair: background, a, b, sp, n_shortest_paths, ubc_on_a_shortest_path, frac_shortest_paths_via_ubc
    sp_random_pairs_summary.csv     per background: pairs, median / mean shortest path, share <= 3, share with UBC on a shortest path,
                                    mean share of shortest paths via UBC, disconnected pairs

Run: python fig1_analyses.py --sections sp_through_ubc

Options:
    --sections name [name ...]  sections to run (default all): sp_through_ubc
    --n_pairs n                 random pairs per background (default 10000)
    --seed n                    random seed (default 0)
    --data_dir dir              read the interactome and druggable pool from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/figure1/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse
import numpy as np, pandas as pd, networkx as nx

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from load_inputs import read_interactome
from degree_matched_randomizations import load_pool

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sections = ['sp_through_ubc']


def bfs_counts(adjacency, sources):
    """batched breadth-first search from the source node indices: (distance, number of shortest paths) to every node, nodes x sources"""
    n_nodes, cols = adjacency.shape[0], np.arange(len(sources))
    n_paths = np.zeros((n_nodes, len(sources))); dist = np.full((n_nodes, len(sources)), np.inf)
    n_paths[sources, cols] = 1; dist[sources, cols] = 0
    frontier = n_paths.copy(); level = 0
    while frontier.any():
        level += 1
        reached = adjacency @ frontier                      # shortest paths arriving at each node from the current frontier
        new = np.isinf(dist) & (reached > 0)
        n_paths[new] = reached[new]; dist[new] = level
        frontier = np.where(new, reached, 0.0)
    return dist, n_paths


def sp_through_ubc(data_dir, out_files, n_pairs, seed):
    """shortest paths of random interactome / druggable pairs and the share through UBC"""
    int_df, _ = read_interactome(data_dir)
    graph = nx.from_pandas_edgelist(int_df, 'protein1', 'protein2')
    nodes = sorted(graph.nodes()); node_idx = {n: i for i, n in enumerate(nodes)}
    adjacency = nx.to_scipy_sparse_array(graph, nodelist=nodes, format='csr').astype(float); adjacency.data[:] = 1
    ubc_dist, ubc_paths = (x[:, 0] for x in bfs_counts(adjacency, [node_idx['UBC']]))   # from UBC to every node
    druggable = sorted(set(load_pool(data_dir)) & set(nodes) - {'UBC'})
    rng = np.random.default_rng(seed); pair_rows = []
    for background, proteins in (('interactome', [p for p in nodes if p != 'UBC']), ('druggable', druggable)):
        protein_idx = np.array([node_idx[p] for p in proteins])
        pairs = np.array([rng.choice(protein_idx, 2, replace=False) for _ in range(n_pairs)])
        for start in range(0, n_pairs, 500):                # blocks of 500 sources (memory)
            block = pairs[start:start + 500]; source, target = block[:, 0], block[:, 1]
            dist, n_paths = bfs_counts(adjacency, source)
            cols = np.arange(len(block))
            pair_dist, pair_paths = dist[target, cols], n_paths[target, cols]
            ubc_on_path = np.isfinite(pair_dist) & (ubc_dist[source] + ubc_dist[target] == pair_dist)
            frac_via_ubc = np.where(ubc_on_path, ubc_paths[source] * ubc_paths[target] / np.where(pair_paths > 0, pair_paths, 1), 0.0)
            pair_rows += [dict(background=background, a=nodes[a], b=nodes[b], sp=d, n_shortest_paths=s, ubc_on_a_shortest_path=o,
                               frac_shortest_paths_via_ubc=f) for a, b, d, s, o, f in zip(source, target, pair_dist, pair_paths, ubc_on_path, frac_via_ubc)]
        print('sp_through_ubc: %s pairs done' % background, flush=True)
    pair_df = pd.DataFrame(pair_rows); pair_df.to_csv(out_files['sp_random_pairs'], index=False)
    connected = pair_df[np.isfinite(pair_df.sp)]
    summary = connected.groupby('background').agg(n_pairs=('sp', 'size'), sp_median=('sp', 'median'), sp_mean=('sp', 'mean'),
                                                  frac_sp_le_3=('sp', lambda x: np.mean(x <= 3)),
                                                  frac_pairs_ubc_on_a_sp=('ubc_on_a_shortest_path', 'mean'),
                                                  mean_frac_sps_via_ubc=('frac_shortest_paths_via_ubc', 'mean'))
    summary['n_disconnected'] = pair_df[~np.isfinite(pair_df.sp)].groupby('background').size().reindex(summary.index).fillna(0).astype(int)
    summary.to_csv(out_files['sp_random_pairs_summary'])
    print(summary.round(3).to_string(), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=sections, default=sections)
    parser.add_argument('--n_pairs', metavar='n', type=int, default=10000)
    parser.add_argument('--seed', metavar='n', type=int, default=0)
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure1'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    section_files = {'sp_through_ubc': ['sp_random_pairs', 'sp_random_pairs_summary']}
    out_files = {f: os.path.join(args.out_dir, f + '.csv') for s in args.sections for f in section_files[s]}
    for path in out_files.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)
    os.makedirs(args.out_dir, exist_ok=True)

    if 'sp_through_ubc' in args.sections:
        sp_through_ubc(args.data_dir, out_files, args.n_pairs, args.seed)
    print('saved', ', '.join(out_files.values()))


if __name__ == '__main__':
    main()
