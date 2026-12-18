"""
O'Neil synergy per (cell line, target-set combination). Run map_drugs_to_targets_oneil.py first.

Reads the DeepSynergy Loewe labels, averages pairs listed in both drug orders, replaces each drug with its curated target set
(interactome genes), and averages synergy over drug pairs that share a (cell line, target-set combination). Combinations of two
identical target sets are dropped. Each combination gets a class (tt, ct, cc, or other when a drug is neither targeted nor
cytotoxic), and synergy is also averaged within each class.

Out:
    data/ONeil_inputs/cl_to_targsetcombo_to_syn_gtopdb_all_dict_093026.pkl     {cell line: {combination: mean synergy}}
    data/ONeil_inputs/stratum_to_cl_to_targsetcombo_to_syn_gtopdb_093026.pkl   {all | class | tt | ct | cc | other: {cell line: {combination: mean synergy}}}
    data/ONeil_inputs/targsetcombo_to_stratum_gtopdb_093026.pkl                {combination: majority class}

Run: python read_synergy_data_oneil.py

Options:
    --targets_dir dir   read the target mapping and drug classes from dir instead of data/ONeil_inputs/
    --out_dir dir       save the outputs in dir instead of data/ONeil_inputs/
    --overwrite         replace output files that already exist (by default the script stops instead)
"""
import os, argparse, pickle
import pandas as pd

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
pair_class = {('targeted', 'targeted'): 'tt', ('cytotoxic', 'targeted'): 'ct', ('cytotoxic', 'cytotoxic'): 'cc'}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--targets_dir', metavar='dir', default=os.path.join(repo, 'data', 'ONeil_inputs'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'data', 'ONeil_inputs'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    data_dir = os.path.join(repo, 'data')

    int_df = pd.read_csv(os.path.join(data_dir, '0.5thr_filtered_PathFX_scored_interactome.txt'), sep='\t', na_filter=False)
    int_nodes = set(int_df.protein1) | set(int_df.protein2)
    targets = pickle.load(open(os.path.join(args.targets_dir, 'drug_to_targs_gtopdb_primary_dict_092426.pkl'), 'rb'))
    targset = {d: '_'.join(sorted(g for g in v if g in int_nodes)) for d, v in targets.items()}
    targset = {d: k for d, k in targset.items() if k}
    drug_class = pd.read_csv(os.path.join(args.targets_dir, 'drug_to_ATC_to_stratum_092426.tsv'), sep='\t').set_index('drug_name').stratum.to_dict()

    syn_df = pd.read_csv(os.path.join(data_dir, 'ONeil_inputs', 'deepsynergy_labels_combenefit_loewe.csv'), index_col=0)
    syn_df['a'] = syn_df[['drug_a_name', 'drug_b_name']].min(axis=1)
    syn_df['b'] = syn_df[['drug_a_name', 'drug_b_name']].max(axis=1)
    pairs = syn_df.groupby(['cell_line', 'a', 'b']).synergy.mean().reset_index()
    pairs = pairs[pairs.a.isin(targset) & pairs.b.isin(targset)].copy()
    pairs['stratum'] = [pair_class.get(tuple(sorted([drug_class[a], drug_class[b]])), 'other') for a, b in zip(pairs.a, pairs.b)]
    pairs['combo'] = ['__'.join(sorted([targset[a], targset[b]])) for a, b in zip(pairs.a, pairs.b)]
    pairs = pairs[[c.split('__')[0] != c.split('__')[1] for c in pairs.combo]]

    mean_syn = lambda df: {cl: g.groupby('combo').synergy.mean().to_dict() for cl, g in df.groupby('cell_line')}
    syn = mean_syn(pairs)
    by_stratum = {k: mean_syn(pairs[pairs.stratum == k]) for k in sorted(pairs.stratum.unique())}
    by_stratum['class'] = mean_syn(pairs[pairs.stratum != 'other'])
    by_stratum['all'] = syn
    combo_stratum = pairs.groupby('combo').stratum.agg(lambda v: v.value_counts().index[0]).to_dict()
    print('drug pairs %d %s | cell lines %d | drugs %d | combinations %d %s' % (
        len(pairs), pairs.stratum.value_counts().to_dict(), pairs.cell_line.nunique(), len(set(pairs.a) | set(pairs.b)),
        len(combo_stratum), pd.Series(combo_stratum).value_counts().to_dict()))

    #---- save ----
    outputs = {'cl_to_targsetcombo_to_syn_gtopdb_all_dict_093026.pkl': syn,
               'stratum_to_cl_to_targsetcombo_to_syn_gtopdb_093026.pkl': by_stratum,
               'targsetcombo_to_stratum_gtopdb_093026.pkl': combo_stratum}
    os.makedirs(args.out_dir, exist_ok=True)
    for fname in outputs:
        if os.path.exists(os.path.join(args.out_dir, fname)) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % os.path.join(args.out_dir, fname))
    for fname, obj in outputs.items():
        pickle.dump(obj, open(os.path.join(args.out_dir, fname), 'wb'))
        print('saved', os.path.join(args.out_dir, fname))


if __name__ == '__main__':
    main()
