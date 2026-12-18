"""
Figure 1's conceptual panels: the pieces drawn from code, which the final figure assembles in Illustrator.

colorbar: the visitation-probability color bar the diffusion panels share, horizontal and vertical. The mapping is the
    piecewise YlOrRd scale the Cytoscape style uses (handles on log10 p, finer steps between 1 and 1e-5, the tail to 1e-9
    compressed), so a node's fill in the figure and a position on the bar mean the same probability.

toy_network: the small two-module network every panel of the figure shows, and the quantities printed on it. Diffusion runs
    from each start set (T1, T2 and their neighborhoods) at the three depths the figure contrasts, and the distances follow
    the paper's definition, the negative log of the mean visitation probability over the scored nodes. The modules differ in
    size so that T1 is the target with the larger neighborhood, as the figure's convention requires, and the neighborhoods
    are drawn by hand rather than by PageRank-Nibble, which on a network this small returns half of it.

    The network the figure shows is data/figure1/toy_network_edges.csv, the edges as they stand after the layout was tidied
    in Cytoscape, and --edges defaults to it. toy_edges below is the hand-grouped list those edges started from, kept for
    reading: it is 15 edges shorter and 6 longer, so running on it instead (--edges '') gives ASP(T) = 5 rather than the
    figure's 4 and shifts every probability.

    Out (out_dir/toy_network/):
        toy_nodes.tsv       role, degree, neighborhood membership, hops from T1 / T2, and per start set and depth
                            p_<start>_a<alphaD> and log10p_<start>_a<alphaD> (map the fill to log10p)
        toy_edges.tsv       source, target, on_asp_t_path (1 = the edge lies on the T1-T2 shortest path)
        toy_distances.tsv   the six directions at the three depths, with ASP(T) and ASP(N), for the panel labels
        toy_network.cyjs    the network with a starting layout (Cytoscape: File > Import > Network from File)
        toy_network.graphml edges and all node attributes in one file, for when the table import fails
        toy_preview.png     a quick look, not for the figure

Run: python fig1_conceptual_plots.py
     python fig1_conceptual_plots.py --sections toy_network --edges cytoscape_edge_table.csv

Options:
    --sections name [name ...]  colorbar, toy_network (default both)
    --edges file                an edge table exported from Cytoscape (File > Export > Table, edge table, whose 'name'
                                column reads 'A (pp) B') or any table with source and target columns, instead of
                                data/figure1/toy_network_edges.csv; '' falls back to the built-in toy_edges. Node names
                                must stay the same for the re-imported node table to keep the Cytoscape layout.
    --out_dir dir               save the outputs in dir instead of results/figures/figure1/
"""
import os, sys, re, json, argparse
import numpy as np, pandas as pd, networkx as nx
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, LogNorm
from matplotlib.cm import ScalarMappable

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'lib'))
import plot_style as ps

section_names = ['colorbar', 'toy_network']
depths = {'low': 0.06, 'medium': 0.30, 'high': 0.75}
default_edge_file = os.path.join(ps.repo, 'data', 'figure1', 'toy_network_edges.csv')
#the list the figure's network was drawn from, before the edges were tidied in Cytoscape (--edges '' runs on it)
#module 1 (T1 and a1-a8) is the larger of the two, so T1 is the target with the larger neighborhood
toy_edges = [('T1', x) for x in ('a1', 'a2', 'a3', 'a4', 'a5')] + \
            [('a1', 'a2'), ('a2', 'a3'), ('a3', 'a4'), ('a4', 'a5'), ('a1', 'a6'), ('a3', 'a7'), ('a4', 'a7'),
             ('a5', 'a8'), ('a7', 'a8')] + \
            [('T2', x) for x in ('b1', 'b2', 'b3', 'b4')] + \
            [('b1', 'b2'), ('b2', 'b3'), ('b3', 'b4'), ('b4', 'b1'), ('b1', 'b5'), ('b2', 'b5')] + \
            [('a4', 'c1'), ('a7', 'c1'), ('c1', 'c2'), ('c2', 'b4'), ('c1', 'h'), ('h', 'c3'), ('c3', 'b1'),
             ('a8', 'c4'), ('c4', 'h'), ('h', 'c5'), ('c5', 'b3'), ('c2', 'h')] + \
            [('h', 'p1'), ('h', 'p2'), ('h', 'p3'), ('p1', 'p2'), ('a6', 'p4'), ('a2', 'p5'), ('p4', 'p5'),
             ('a8', 'p6'), ('b2', 'p7'), ('b5', 'p8'), ('p7', 'p8'), ('c4', 'p6')]
#the circles drawn in the figure: each target's dense local module, the target included
toy_neighborhoods = {'T1': ['T1', 'a1', 'a2', 'a3', 'a4', 'a5', 'a6'], 'T2': ['T2', 'b1', 'b2', 'b3', 'b4', 'b5']}


def colorbar(out_dir):
    """the visitation-probability color bar, in both orientations"""
    #log10 p handle -> color, the Cytoscape continuous mapping
    handles = [(0, '#8d0026'), (-0.75, '#c00225'), (-1.5, '#e0181d'), (-2.25, '#f54026'), (-3, '#fd7234'),
               (-4, '#fd9d43'), (-5, '#febd57'), (-6, '#fedb7a'), (-7.5, '#ffec9d'), (-9, '#fffbc2')]
    low, high = -9, 0
    stops = sorted(((value - low) / (high - low), color) for value, color in handles)
    scale = ScalarMappable(norm=Normalize(low, high), cmap=LinearSegmentedColormap.from_list('visit_prob', stops, N=512))
    for orientation, size, rect in (('horizontal', ps.mm(32, 9), [0.05, 0.62, 0.9, 0.3]),
                                    ('vertical', ps.mm(14, 30), [0.1, 0.05, 0.22, 0.9])):
        fig = plt.figure(figsize=size)
        bar = fig.colorbar(scale, cax=fig.add_axes(rect), orientation=orientation, ticks=[-9, -6, -3, 0])
        bar.set_ticklabels(['10$^{-9}$', '10$^{-6}$', '10$^{-3}$', '1'])
        bar.set_label('Visitation probability', fontsize=ps.fs_axis)
        bar.outline.set_linewidth(0.4)
        bar.ax.tick_params(width=0.4, length=2, labelsize=ps.fs_tick)
        ps.save(fig, os.path.join(out_dir, 'fig1_colorbar_visitation_prob_' + orientation))
        plt.close(fig)


def read_edges(edge_file):
    """edges from a Cytoscape export, with its edge names when they are there (so the table re-imports onto the network)"""
    table = pd.read_csv(edge_file, sep=None, engine='python')
    if {'source', 'target'} <= set(table.columns):
        return list(zip(table.source.astype(str), table.target.astype(str))), None
    edges = [tuple(re.match(r'^(\S+) \(.*\) (\S+)$', name).groups()) for name in table['name']]
    return edges, {frozenset(e): name for e, name in zip(edges, table['name'])}


def rwr(graph_matrix, node_index, start, alpha, tol=1e-7):
    """random walk with restart from the start set, as compute_diffusion_profiles.py runs it"""
    seed = np.zeros(graph_matrix.shape[0])
    seed[[node_index[n] for n in start]] = 1 / len(start)
    previous = seed
    probability = alpha * seed + (1 - alpha) * previous @ graph_matrix
    while np.abs(probability - previous).sum() >= tol:
        previous = probability
        probability = alpha * seed + (1 - alpha) * previous @ graph_matrix
    return probability


def toy_network(out_dir, edge_file=None):
    """the toy network, its diffusion profiles and distances, as tables the figure's art is built from"""
    out_dir = os.path.join(out_dir, 'toy_network')
    os.makedirs(out_dir, exist_ok=True)
    edges, cytoscape_names = toy_edges, None
    if edge_file:
        edges, cytoscape_names = read_edges(edge_file)
        print('edges from %s: %d' % (edge_file, len(edges)))
    graph = nx.Graph(edges)
    nodes = sorted(graph.nodes(), key=lambda n: (n[0] != 'T', n[0], int(n[1:]) if n[1:].isdigit() else 0))
    node_index = {n: i for i, n in enumerate(nodes)}
    overlap = set(toy_neighborhoods['T1']) & set(toy_neighborhoods['T2'])
    if overlap:
        print('note: neighborhoods overlap in', sorted(overlap))
    start_sets = {'T1': ['T1'], 'T2': ['T2'], 'N1': toy_neighborhoods['T1'], 'N2': toy_neighborhoods['T2']}

    adjacency = nx.to_numpy_array(graph, nodelist=nodes)
    transition = adjacency / adjacency.sum(1, keepdims=True)
    profiles = {(start, depth): rwr(transition, node_index, start_sets[start], alpha)
                for start in start_sets for depth, alpha in depths.items()}

    hops = dict(nx.all_pairs_shortest_path_length(graph))
    asp_path = nx.shortest_path(graph, 'T1', 'T2')
    n_shortest_paths = len(list(nx.all_shortest_paths(graph, 'T1', 'T2')))
    rows = []
    for depth, alpha in depths.items():
        for start, scored in (('T1', 'T2'), ('T2', 'T1'), ('T1', 'N2'), ('T2', 'N1'), ('N1', 'N2'), ('N2', 'N1')):
            mean_probability = np.mean([profiles[(start, depth)][node_index[n]] for n in start_sets[scored]])
            rows.append(dict(metric='%s->%s' % (start, scored), depth=depth, alphaD=alpha,
                             mean_probability=mean_probability, distance=-np.log(mean_probability)))
    rows.append(dict(metric='ASP(T)', distance=hops['T1']['T2']))
    rows.append(dict(metric='ASP(N)',
                     distance=np.mean([hops[u][v] for u in start_sets['N1'] for v in start_sets['N2']])))
    distances = pd.DataFrame(rows)
    distances.to_csv(os.path.join(out_dir, 'toy_distances.tsv'), sep='\t', index=False, float_format='%.4g')

    role = {n: 'target' if n in ('T1', 'T2') else
            'N1' if n in toy_neighborhoods['T1'] and n not in toy_neighborhoods['T2'] else
            'N2' if n in toy_neighborhoods['T2'] and n not in toy_neighborhoods['T1'] else
            'N1+N2' if n in overlap else 'other' for n in nodes}
    node_table = pd.DataFrame(dict(name=nodes, role=[role[n] for n in nodes],
                                   label=[n if n in ('T1', 'T2') else '' for n in nodes],
                                   degree=[graph.degree(n) for n in nodes],
                                   in_N1=[int(n in toy_neighborhoods['T1']) for n in nodes],
                                   in_N2=[int(n in toy_neighborhoods['T2']) for n in nodes],
                                   hops_T1=[hops['T1'][n] for n in nodes], hops_T2=[hops['T2'][n] for n in nodes],
                                   on_asp_t_path=[int(n in asp_path) for n in nodes]))
    for start in start_sets:
        for depth, alpha in depths.items():
            node_table['p_%s_a%.2f' % (start, alpha)] = profiles[(start, depth)]
            node_table['log10p_%s_a%.2f' % (start, alpha)] = np.log10(profiles[(start, depth)])
    node_table.to_csv(os.path.join(out_dir, 'toy_nodes.tsv'), sep='\t', index=False, float_format='%.4g')

    on_path = {frozenset(e) for e in zip(asp_path[:-1], asp_path[1:])}
    edge_table = pd.DataFrame([dict(source=u, target=v, interaction='pp', on_asp_t_path=int(frozenset((u, v)) in on_path))
                               for u, v in graph.edges()])
    if cytoscape_names:
        edge_table.insert(0, 'shared name', [cytoscape_names[frozenset((u, v))]
                                             for u, v in zip(edge_table.source, edge_table.target)])
    edge_table.to_csv(os.path.join(out_dir, 'toy_edges.tsv'), sep='\t', index=False)

    position = nx.kamada_kawai_layout(graph)
    plain = lambda v: v.item() if hasattr(v, 'item') else v
    cytoscape = dict(format_version='1.0', generated_by='fig1_conceptual_plots.py', data=dict(name='toy_interactome'),
                     elements=dict(nodes=[dict(data=dict(id=n, **{k: plain(v) for k, v in node_table.iloc[node_index[n]].items()}),
                                                position=dict(x=float(position[n][0] * 400), y=float(-position[n][1] * 400)))
                                          for n in nodes],
                                   edges=[dict(data=dict(id='%s-%s' % (r.source, r.target), source=r.source, target=r.target,
                                                         interaction='pp', on_asp_t_path=int(r.on_asp_t_path)))
                                          for r in edge_table.itertuples()]))
    json.dump(cytoscape, open(os.path.join(out_dir, 'toy_network.cyjs'), 'w'), indent=1)

    with_attributes = graph.copy()
    for record in node_table.to_dict('records'):
        with_attributes.nodes[record['name']].update({k.replace('.', 'p'): plain(v) for k, v in record.items()})
    for u, v in with_attributes.edges():
        with_attributes.edges[u, v]['on_asp_t_path'] = int(frozenset((u, v)) in on_path)
    nx.write_graphml(with_attributes, os.path.join(out_dir, 'toy_network.graphml'))

    degree = np.array([d for _, d in graph.degree()])
    print('%d nodes, %d edges, mean degree %.1f (max %d, the hub)'
          % (graph.number_of_nodes(), graph.number_of_edges(), degree.mean(), degree.max()))
    print('ASP(T) path (1 of %d shortest paths): %s' % (n_shortest_paths, ' - '.join(asp_path)))
    print(distances.to_string(index=False, float_format=lambda x: '%.3g' % x))

    #preview: diffusion from T1 at each depth, the neighborhoods marked by the node rings
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    norm = LogNorm(1e-4, 1)
    ring = {'target': 'black', 'N1': '#b2182b', 'N2': '#2166ac', 'N1+N2': 'purple', 'other': '#bbbbbb'}
    for ax, (depth, alpha) in zip(axes, depths.items()):
        nx.draw_networkx_edges(graph, position, ax=ax,
                               edge_color=['black' if frozenset(e) in on_path else '#cccccc' for e in graph.edges()],
                               width=[2 if frozenset(e) in on_path else 0.8 for e in graph.edges()])
        nx.draw_networkx_nodes(graph, position, ax=ax, nodelist=nodes,
                               node_size=[220 if n in ('T1', 'T2') else 120 for n in nodes],
                               node_color=[plt.cm.Reds(norm(max(profiles[('T1', depth)][node_index[n]], 1e-4))) for n in nodes],
                               edgecolors=[ring[role[n]] for n in nodes], linewidths=1.6)
        nx.draw_networkx_labels(graph, position, ax=ax, labels={n: n for n in nodes}, font_size=6)
        ax.set_title('start T1, %s diffusion depth (%.2f); rings: red N1, blue N2' % (depth, alpha), fontsize=9)
        ax.axis('off')
    fig.savefig(os.path.join(out_dir, 'toy_preview.png'), dpi=150, bbox_inches='tight')
    plt.close(fig)
    print('saved the toy network tables in', out_dir)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--edges', metavar='file', default=default_edge_file)
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(ps.fig_root, 'figure1'))
    args = parser.parse_args()
    ps.apply()
    os.makedirs(args.out_dir, exist_ok=True)
    if 'colorbar' in args.sections:
        colorbar(args.out_dir)
    if 'toy_network' in args.sections:
        toy_network(args.out_dir, args.edges)


if __name__ == '__main__':
    main()
