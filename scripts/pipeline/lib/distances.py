"""
Network distances between two gene sets (a drug's target set, a single gene, or any other set of interactome genes).

A set's diffusion profile is the mean of its genes' single-gene RWR profiles (equal weight per gene), from the target start
(targ_dp_dict) or the neighborhood start (nbhd_dp_dict). Its neighborhood is the union of its genes' PageRank-Nibble
neighborhoods, UBC excluded.

Diffusion distances (-log of a mean probability; NaN when the probability is 0, i.e. no path), with T1 = the set with the larger merged neighborhood (first set on ties):
    T1_to_T2 / T2_to_T1   target-start profile of one set, averaged over the other set's genes
    T1_to_N2 / T2_to_N1   target-start profile of one set, averaged over the other set's merged neighborhood
    N1_to_N2 / N2_to_N1   neighborhood-start profile of one set, averaged over the other set's merged neighborhood
Average shortest path (ASP) between the merged neighborhoods (ASP) or the genes (SP_targs); pairs without a path count as the
longest observed path + 2 (NaN if no pair has a path).

load_set_distances() builds the class from the stored interactome, neighborhoods and single-gene profiles, for the analyses
that re-form target sets and so cannot read the stored distances.
"""
import os, pickle
import numpy as np
import networkx as nx
from load_inputs import read_interactome

diffusion_metrics = ['T1_to_T2', 'T2_to_T1', 'T1_to_N2', 'T2_to_N1', 'N1_to_N2', 'N2_to_N1']
asp_metrics = ['ASP', 'SP_targs']
neglog = lambda x: -np.log(x) if x > 0 else np.nan    #probability 0 (no path) -> no distance
profile_file = 'single_target_RWR_diffusion_profiles_%s_starting_nodes_alphaD_%s.npz'
#a gene set's key in the synergy and distance files, and whether a combination key holds two different sets
set_key = lambda genes: '_'.join(sorted(genes))
two_sets = lambda combo: combo.split('__')[0] != combo.split('__')[1]


def pool_store_paths(repo, screen):
    """the screen's pool store, which holds the profiles and neighborhoods of its targets and of every substitute a
       degree-matched randomization can draw"""
    label = screen + '_with_degree_matched_random'
    return (os.path.join(repo, 'results', 'neighborhoods', label, 'PRN_nbhd_opt_alpha.pkl'),
            os.path.join(repo, 'results', 'diffusion_profiles', label))


def load_set_distances(data_dir, nbhd_file, profile_dir, alphaD):
    """
        set_distances ready to use: the interactome, one neighborhood store, and the single-gene profiles of one alphaD

        Any analysis that re-forms target sets (another annotation, an expression filter, a randomization) needs this
        rather than the stored distances, since its sets are not the ones the distance files were computed for.
    """
    int_df, int_nodes = read_interactome(data_dir)
    int_nodes = sorted(int_nodes)                                   # the order the profiles are stored in
    interactome = nx.from_pandas_edgelist(int_df, 'protein1', 'protein2', edge_attr='cost')
    calc = set_distances(interactome, int_nodes, pickle.load(open(nbhd_file, 'rb')))
    profiles = [np.load(os.path.join(profile_dir, profile_file % (start, alphaD))) for start in ('targ', 'nbhd')]
    calc.set_profiles(*[{gene: store[gene] for gene in store.files} for store in profiles])
    return calc


class set_distances:
    """distances between gene sets on one interactome; profiles are set per alphaD with set_profiles()"""

    def __init__(self, interactome, int_nodes, prn_nbhd_dict=None):
        self.interactome = interactome
        self.int_nodes = int_nodes    #order of the profile entries
        self.node_to_idx = {n: i for i, n in enumerate(int_nodes)}
        self.prn_nbhd_dict = prn_nbhd_dict or {}
        self.bfs_cache, self.nbhd_cache = {}, {}
        self.targ_dp_dict, self.nbhd_dp_dict, self.profile_cache = {}, {}, {}

    def set_profiles(self, targ_dp_dict, nbhd_dp_dict=None):
        """single-gene profiles of one alphaD ({gene: profile}); clears the set profiles of the previous alphaD"""
        self.targ_dp_dict, self.nbhd_dp_dict, self.profile_cache = targ_dp_dict, nbhd_dp_dict or {}, {}

    def merge_nbhds(self, targs):
        """union of the genes' neighborhoods, UBC excluded"""
        key = tuple(targs)
        if key not in self.nbhd_cache:
            self.nbhd_cache[key] = sorted({n for t in targs for n in self.prn_nbhd_dict.get(t, []) if n != 'UBC'})
        return self.nbhd_cache[key]

    def set_profile(self, targs, starting_nodes_choice):
        """mean of the genes' single-gene profiles (a single gene: its own profile)"""
        key = (tuple(targs), starting_nodes_choice)
        if key not in self.profile_cache:
            dp_dict = self.targ_dp_dict if starting_nodes_choice == 'targ' else self.nbhd_dp_dict
            missing = [t for t in targs if t not in dp_dict]
            if missing:
                raise KeyError('no %s-start diffusion profile for %s (run compute_diffusion_profiles.py)' % (starting_nodes_choice, missing))
            self.profile_cache[key] = np.mean([np.asarray(dp_dict[t], dtype=float) for t in targs], axis=0)
        return self.profile_cache[key]

    def proba_t2t(self, source, target):
        """mean probability of reaching the target set's genes from the source set (target start)"""
        return self.set_profile(source, 'targ')[[self.node_to_idx[t] for t in target]].mean()

    def avg_proba_t2n(self, source, target):
        """mean probability of reaching the target set's merged neighborhood from the source set (target start)"""
        return self.set_profile(source, 'targ')[[self.node_to_idx[n] for n in self.merge_nbhds(target)]].mean()

    def avg_proba_n2n(self, source, target):
        """mean probability of reaching the target set's merged neighborhood from the source set's neighborhood"""
        return self.set_profile(source, 'nbhd')[[self.node_to_idx[n] for n in self.merge_nbhds(target)]].mean()

    def order_sets(self, set_a, set_b):
        """(T1, T2): T1 = the set with the larger merged neighborhood, the set whose key sorts first on ties"""
        size_a, size_b = len(self.merge_nbhds(set_a)), len(self.merge_nbhds(set_b))
        if size_a != size_b:
            return (set_a, set_b) if size_a > size_b else (set_b, set_a)
        return (set_a, set_b) if set_key(set_a) <= set_key(set_b) else (set_b, set_a)

    def calc_diffusion_dist(self, set_a, set_b, nbhd=True):
        """the six diffusion distances (T1_to_N2 ... N2_to_N1 only with nbhd=True)
           takes the -log of the averaged visitation probabilities
        """
        T1, T2 = self.order_sets(set_a, set_b)
        dist = {'T1_to_T2': neglog(self.proba_t2t(T1, T2)), 'T2_to_T1': neglog(self.proba_t2t(T2, T1))}
        if nbhd:
            dist.update({'T1_to_N2': neglog(self.avg_proba_t2n(T1, T2)), 'T2_to_N1': neglog(self.avg_proba_t2n(T2, T1)),
                         'N1_to_N2': neglog(self.avg_proba_n2n(T1, T2)), 'N2_to_N1': neglog(self.avg_proba_n2n(T2, T1))})
        return dist

    def bfs_lookup(self, source):
        """shortest path lengths from source to every node (-1 = no path), cached"""
        if source not in self.bfs_cache:
            row = np.full(len(self.int_nodes), -1, dtype=np.int16)
            for n, d in nx.single_source_shortest_path_length(self.interactome, source).items():
                row[self.node_to_idx[n]] = d
            self.bfs_cache[source] = row
        return self.bfs_cache[source]

    def calc_asp(self, nodes_a, nodes_b):
        """average shortest path between two node sets, no-path pairs = longest observed path + 2"""
        if not nodes_a or not nodes_b:
            return np.nan
        spl = np.stack([self.bfs_lookup(n) for n in nodes_a])[:, [self.node_to_idx[n] for n in nodes_b]].astype(float)
        has_path = spl >= 0
        if not has_path.any():
            return np.nan
        spl[~has_path] = spl[has_path].max() + 2
        return spl.mean()

    def calc_asp_dist(self, set_a, set_b):
        """ASP between the merged neighborhoods (T1's neighborhood as source)"""
        T1, T2 = self.order_sets(set_a, set_b)
        return self.calc_asp(self.merge_nbhds(T1), self.merge_nbhds(T2))

    def calc_asp_targ_dist(self, set_a, set_b):
        """ASP between the sets' genes (UBC excluded)"""
        T1, T2 = self.order_sets(set_a, set_b)
        return self.calc_asp([t for t in T1 if t != 'UBC'], [t for t in T2 if t != 'UBC'])
