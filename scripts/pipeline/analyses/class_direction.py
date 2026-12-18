"""
The direction in which distance is measured between a cytotoxic and a targeted drug. Figure 4's class_direction section and
calc_class_direction_null.py both work from these functions, so the orientation is defined once.

The six diffusion distances are oriented by neighborhood size: T1 is the target set with the larger merged PageRank-Nibble
neighborhood (the first set of the sorted combination key on ties), so T1->N2 and T2->N1 each mix the two drug classes.
Relabeling them by drug class gives the two directions Figure 4 compares:
    t2c    from the targeted drug's targets to the cytotoxic drug's neighborhood
    c2t    from the cytotoxic drug's targets to the targeted drug's neighborhood
t2c and c2t ARE the stored T1_to_N2 and T2_to_N1, swapped according to whether the targeted drug's target set is T1 or T2, so no
distance is recomputed here. Their difference separates the class direction from the size direction (T1->N2 - T2->N1), which the
same two numbers give without relabeling.

Target sets that several drugs share can carry both classes (the anthracyclines and dexrazoxane share TOP2A_TOP2B): combinations
whose two sets are not one clearly targeted and one clearly cytotoxic have no direction and are left out. Drugs that are neither
targeted nor cytotoxic never enter, so a target set they share with a cytotoxic or targeted drug keeps that drug's class.
"""
import os, sys, pickle

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from load_inputs import screen_drug_target_sets, screen_drug_classes

#the statistics Figure 4F reports: the two size directions and their difference, the two class directions and theirs
direction_stats = ['T1_to_N2', 'T2_to_N1', 'size_diff', 't2c', 'c2t', 'class_diff']


def targset_classes(data_dir, screen):
    """{target-set key: the drug classes of its drugs}, targeted and cytotoxic drugs only"""
    drug_to_targset = screen_drug_target_sets(data_dir, screen)
    drug_to_class = screen_drug_classes(data_dir, screen)
    classes_of_targset = {}
    for drug, targset in drug_to_targset.items():
        if drug_to_class.get(drug) in ('cytotoxic', 'targeted'):
            classes_of_targset.setdefault(targset, set()).add(drug_to_class[drug])
    return classes_of_targset


def targeted_set(combo, classes_of_targset):
    """the combination's targeted target set, or None when its two sets are not one targeted and one cytotoxic"""
    first, second = combo.split('__')
    classes = (classes_of_targset.get(first, set()), classes_of_targset.get(second, set()))
    if classes == ({'targeted'}, {'cytotoxic'}):
        return first
    if classes == ({'cytotoxic'}, {'targeted'}):
        return second
    return None


def nbhd_size(nbhd_file):
    """merged neighborhood size of a target-set key (UBC excluded, as the distances)"""
    nbhd_of_target = pickle.load(open(nbhd_file, 'rb'))
    return lambda targset: len({n for t in targset.split('_') for n in nbhd_of_target.get(t, []) if n != 'UBC'})


def orientation(data_dir, screen, combos, nbhd_file):
    """
        {combination: is the targeted drug's target set T1?} for the combinations with an unambiguous direction

        T1 as the distances define it: the larger merged neighborhood, the first set of the sorted key on ties.
    """
    classes_of_targset = targset_classes(data_dir, screen)
    size = nbhd_size(nbhd_file)
    targeted_is_t1 = {}
    for combo in combos:
        targeted = targeted_set(combo, classes_of_targset)
        if targeted is None:
            continue
        first, second = combo.split('__')
        targeted_is_t1[combo] = targeted == (first if size(first) >= size(second) else second)
    return targeted_is_t1


def orient_by_class(pairs, data_dir, screen, nbhd_file, metrics=('T1_to_N2@0.75', 'T2_to_N1@0.75')):
    """
        the cytotoxic x targeted pairs that have a direction, with targeted_is_T1 and the relabeled distances t2c and c2t

        :param pairs: the screen's pair table (fig4_analyses.screen_pairs), with the two metric columns
        :param metrics: the T->N distances to relabel, (T1_to_N2, T2_to_N1) at the reference alphaD
    """
    ct_pairs = pairs[pairs.stratum == 'ct']
    targeted_is_t1 = orientation(data_dir, screen, sorted(ct_pairs.combo.unique()), nbhd_file)
    ct_pairs = ct_pairs[ct_pairs.combo.isin(targeted_is_t1)].copy()
    ct_pairs['targeted_is_T1'] = ct_pairs.combo.map(targeted_is_t1)
    t1_to_n2, t2_to_n1 = (ct_pairs[m].values for m in metrics)
    ct_pairs['t2c'] = [a if is_t1 else b for a, b, is_t1 in zip(t1_to_n2, t2_to_n1, ct_pairs.targeted_is_T1)]
    ct_pairs['c2t'] = [b if is_t1 else a for a, b, is_t1 in zip(t1_to_n2, t2_to_n1, ct_pairs.targeted_is_T1)]
    return ct_pairs.reset_index(drop=True)


def with_differences(rho, metrics=('T1_to_N2@0.75', 'T2_to_N1@0.75')):
    """the two directional differences added to a set of correlations: size (T1->N2 - T2->N1) and class (t2c - c2t)"""
    size_direction = rho[metrics[0]] - rho[metrics[1]]
    return {'T1_to_N2': rho[metrics[0]], 'T2_to_N1': rho[metrics[1]], 'size_diff': size_direction,
            't2c': rho['t2c'], 'c2t': rho['c2t'], 'class_diff': rho['t2c'] - rho['c2t']}
