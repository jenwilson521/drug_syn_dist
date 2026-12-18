"""
Degree-matched randomizations: DrugBank-druggable proteins binned by interactome degree (consecutive bins of >= 150 proteins over
the druggable pool and the real targets); in each randomization every real target is replaced by a druggable protein of its own bin.
Within a bin the real targets get distinct substitutes (random assignment), never one of their own co-targets (any gene sharing a
target set with them, or the target itself), preferably one not used for that target in an earlier randomization.
"""
import os, pickle
import numpy as np
import pandas as pd
from collections import defaultdict
from scipy.optimize import linear_sum_assignment

pool_file = 'druggable_proteins_in_PathFX_0.5thr_int_db_022825.pkl'


def load_pool(data_dir):
    """DrugBank-druggable interactome proteins (the randomization pool)"""
    return pickle.load(open(os.path.join(data_dir, pool_file), 'rb'))


def degree_table(int_df, proteins):
    """degree of the chosen proteins, in interactome node order (order of first appearance in the edge list, as networkx)"""
    nodes = pd.unique(int_df[['protein1', 'protein2']].values.ravel())
    degree = pd.concat([int_df.protein1, int_df.protein2]).value_counts()
    proteins = set(proteins)
    nodes = [n for n in nodes if n in proteins]
    return pd.DataFrame(dict(protein=nodes, degree=degree.reindex(nodes).values))


def build_min_pool_bins(degree_df, min_pool_size=150):
    """consecutive degree bins of >= min_pool_size proteins (remainder folded into the last bin); proteins of equal degree at a
    bin edge are split by their order in degree_df (interactome node order reproduces the paper's bins)"""
    sorted_df = degree_df.sort_values('degree').reset_index(drop=True)
    bin_ids, current_bin, bin_idx = [], [], 0
    for i in range(len(sorted_df)):
        current_bin.append(i)
        if len(current_bin) >= min_pool_size:
            bin_ids.extend([bin_idx] * len(current_bin))
            current_bin, bin_idx = [], bin_idx + 1
    if current_bin:
        bin_ids.extend([bin_idx - 1 if bin_ids else 0] * len(current_bin))
    sorted_df['degree_bin'] = bin_ids
    return sorted_df


def pool_bins(data_dir, real_targs, int_df):
    """degree bins over the druggable pool and the real targets"""
    return build_min_pool_bins(degree_table(int_df, set(load_pool(data_dir)) | set(real_targs)))


def degree_matched_pool(data_dir, real_targs, int_df):
    """druggable proteins in the degree bins that hold at least one real target"""
    pool = set(load_pool(data_dir))
    bins = pool_bins(data_dir, real_targs, int_df)
    real_bins = set(bins[bins.protein.isin(real_targs)].degree_bin)
    return sorted(bins[bins.degree_bin.isin(real_bins) & bins.protein.isin(pool)].protein)


def generate_real_to_rand_mappings(degree_df, real_targs, real_targsets, num_iterations, seed=None):
    """
        Real target -> degree-matched random protein, one mapping per randomization (iteration)

        :param degree_df: degree bins (pool_bins / build_min_pool_bins)
        :param real_targs: real targets
        :param real_targsets: real target sets (lists of genes), for the co-target constraint
        :param num_iterations: number of randomizations
        :param seed: random seed (None = not reproducible)
        :return all_iterations_mappings: list of {real target: random protein}
    """
    rng = np.random.default_rng(seed)
    co_targets_dict = defaultdict(set)
    for targs in real_targsets:
        for targ in targs:
            co_targets_dict[targ] |= set(targs)

    all_targs_to_bin_dict = dict(zip(degree_df['protein'], degree_df['degree_bin']))
    bin_to_all_targs_dict = degree_df.groupby('degree_bin')['protein'].apply(list).to_dict()
    bin_to_real_targs_dict = defaultdict(list)
    for t in sorted(real_targs):
        bin_to_real_targs_dict[all_targs_to_bin_dict[t]].append(t)

    used_substitutes = defaultdict(set)    #substitutes already used per target, across iterations
    all_iterations_mappings = list()
    for iter_ind in range(num_iterations):
        current_iteration_mapping = {}
        for bin_ind, bin_targs in sorted(bin_to_real_targs_dict.items()):
            available_proteins = bin_to_all_targs_dict[bin_ind]
            #cost matrix = real targets in the bin x available proteins in the bin; random weights give a random assignment
            cost_matrix = rng.random((len(bin_targs), len(available_proteins)))
            for i, targ in enumerate(bin_targs):
                co_targets = co_targets_dict[targ] | {targ}
                already_used = used_substitutes[targ]
                for j, protein in enumerate(available_proteins):
                    if protein in co_targets:
                        cost_matrix[i, j] = 1e9    #never a co-target
                    elif protein in already_used:
                        cost_matrix[i, j] = 1e6 + cost_matrix[i, j]    #used before: disfavored, choice among them still random
            row_ind, col_ind = linear_sum_assignment(cost_matrix)
            if cost_matrix[row_ind, col_ind].max() >= 1e9:
                raise ValueError('constraints too tight in bin %s: no valid mapping' % bin_ind)
            for r, c in zip(row_ind, col_ind):
                current_iteration_mapping[bin_targs[r]] = available_proteins[c]
                used_substitutes[bin_targs[r]].add(available_proteins[c])
        all_iterations_mappings.append(current_iteration_mapping)
    return all_iterations_mappings


def rand_targsets_per_iteration(mappings, real_targsets):
    """random target sets of every iteration: [{real set key: [random genes]}], random gene i = substitute of real target i"""
    return [{key: [mapping[t] for t in targs] for key, targs in real_targsets.items()} for mapping in mappings]
