"""
NCI ALMANAC synergy per (cell line, target-set combination), all 60 NCI-60 lines. Run map_drugs_to_targets_almanac.py first.

ComboScore9 per (cell line, drug pair) = mean SCORE over all valid dose-combination rows of the NSC pairs mapping to that DrugBank
pair, x 9 (3 x 3 dose-matrix scale), pooled across screening sites. Each drug is then replaced with its curated target set
(interactome genes), and synergy is averaged over drug pairs that share a (cell line, target-set combination). Combinations of two
identical target sets are dropped. Each combination gets a class (tt, ct, cc, or other when a drug is neither targeted nor
cytotoxic), and synergy is also averaged within each class.

Out:
    data/NCI_ALMANAC_inputs/almanac_pancancer_cl_to_dbidpair_comboscore9_092626.pkl   {cell line: {DrugBank pair: ComboScore9}}
    data/NCI_ALMANAC_inputs/cl_to_targsetcombo_to_syn_gtopdb_all_dict_102226.pkl      {cell line: {combination: mean synergy}}
    data/NCI_ALMANAC_inputs/stratum_to_cl_to_targsetcombo_to_syn_gtopdb_102226.pkl    {all | class | tt | ct | cc | other: {cell line: {combination: mean synergy}}}
    data/NCI_ALMANAC_inputs/targsetcombo_to_stratum_gtopdb_102226.pkl                 {combination: majority class}
    data/NCI_ALMANAC_inputs/cl_to_tissue_102226.pkl                                   {cell line: NCI-60 panel}

Run: python read_synergy_data_almanac.py   (reads ComboDrugGrowth_Nov2017.csv in chunks to stay under 4 GB of memory)

Options:
    --targets_dir dir   read the target mapping, drug classes and NSC -> DrugBank IDs from dir instead of data/NCI_ALMANAC_inputs/
    --out_dir dir       save the outputs in dir instead of data/NCI_ALMANAC_inputs/
    --overwrite         replace output files that already exist (by default the script stops instead)
"""
import os, argparse, pickle
import pandas as pd

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
pair_class = {('targeted', 'targeted'): 'tt', ('cytotoxic', 'targeted'): 'ct', ('cytotoxic', 'cytotoxic'): 'cc'}


def comboscore9(screen_path, n2d):
    """{cell line: {DrugBank pair: ComboScore9}} and {cell line: panel}, summed chunk by chunk"""
    sums = []
    for ch in pd.read_csv(screen_path, chunksize=150000, usecols=['CELLNAME', 'PANEL', 'NSC1', 'NSC2', 'SCORE', 'VALID'],
                          dtype={'CELLNAME': str, 'PANEL': str, 'VALID': str}):
        ch = ch[(ch.VALID == 'Y') & ch.SCORE.notna()]
        ch = ch.assign(d1=[n2d.get(str(int(x))) for x in ch.NSC1], d2=[n2d.get(str(int(x))) for x in ch.NSC2]).dropna(subset=['d1', 'd2'])
        ch['pair'] = ['__'.join(sorted([x, y])) for x, y in zip(ch.d1, ch.d2)]
        sums.append(ch.groupby(['CELLNAME', 'PANEL', 'pair']).SCORE.agg(['sum', 'count']).reset_index())
    agg = pd.concat(sums).groupby(['CELLNAME', 'PANEL', 'pair'])[['sum', 'count']].sum().reset_index()
    agg['cs9'] = agg['sum'] / agg['count'] * 9
    cs9 = {cl: dict(zip(g.pair, g.cs9)) for cl, g in agg.groupby('CELLNAME')}
    tissue = dict(zip(agg.CELLNAME, agg.PANEL))
    return cs9, tissue


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--targets_dir', metavar='dir', default=os.path.join(repo, 'data', 'NCI_ALMANAC_inputs'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'data', 'NCI_ALMANAC_inputs'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    data_dir = os.path.join(repo, 'data')
    almanac_dir = os.path.join(data_dir, 'NCI_ALMANAC_inputs')
    outputs = ['almanac_pancancer_cl_to_dbidpair_comboscore9_092626.pkl', 'cl_to_targsetcombo_to_syn_gtopdb_all_dict_102226.pkl',
               'stratum_to_cl_to_targsetcombo_to_syn_gtopdb_102226.pkl', 'targsetcombo_to_stratum_gtopdb_102226.pkl', 'cl_to_tissue_102226.pkl']
    for fname in outputs:
        if os.path.exists(os.path.join(args.out_dir, fname)) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % os.path.join(args.out_dir, fname))

    int_df = pd.read_csv(os.path.join(data_dir, '0.5thr_filtered_PathFX_scored_interactome.txt'), sep='\t', na_filter=False)
    int_nodes = set(int_df.protein1) | set(int_df.protein2)
    n2d = pickle.load(open(os.path.join(args.targets_dir, 'almanac_nc_to_dbid_092626.pkl'), 'rb'))
    targets = pickle.load(open(os.path.join(args.targets_dir, 'dbid_to_targs_gtopdb_primary_fallback_dict_092626.pkl'), 'rb'))
    targset = {d: '_'.join(sorted(g for g in v if g in int_nodes)) for d, v in targets.items()}
    targset = {d: k for d, k in targset.items() if k}
    drug_class = pd.read_csv(os.path.join(args.targets_dir, 'drug_to_ATC_to_stratum.tsv'), sep='\t').set_index('DBID').stratum.to_dict()

    cs9, tissue = comboscore9(os.path.join(almanac_dir, 'ComboDrugGrowth_Nov2017.csv'), n2d)
    pairs = pd.DataFrame([(cl, *p.split('__'), s) for cl, dd in cs9.items() for p, s in dd.items()], columns=['cl', 'a', 'b', 's'])
    pairs = pairs[pairs.a.isin(targset) & pairs.b.isin(targset)].copy()
    pairs['stratum'] = [pair_class.get(tuple(sorted([drug_class.get(a), drug_class.get(b)])), 'other') for a, b in zip(pairs.a, pairs.b)]
    pairs['combo'] = ['__'.join(sorted([targset[a], targset[b]])) for a, b in zip(pairs.a, pairs.b)]
    pairs = pairs[[c.split('__')[0] != c.split('__')[1] for c in pairs.combo]]

    mean_syn = lambda df: {cl: g.groupby('combo').s.mean().to_dict() for cl, g in df.groupby('cl')}
    syn = mean_syn(pairs)
    by_stratum = {k: mean_syn(pairs[pairs.stratum == k]) for k in sorted(pairs.stratum.unique())}
    by_stratum['class'] = mean_syn(pairs[pairs.stratum != 'other'])
    by_stratum['all'] = syn
    combo_stratum = pairs.groupby('combo').stratum.agg(lambda v: v.value_counts().index[0]).to_dict()
    print('drug pairs %d %s | cell lines %d | drugs %d | combinations %d %s' % (
        len(pairs), pairs.stratum.value_counts().to_dict(), pairs.cl.nunique(), len(set(pairs.a) | set(pairs.b)),
        len(combo_stratum), pd.Series(combo_stratum).value_counts().to_dict()))

    #---- save ----
    os.makedirs(args.out_dir, exist_ok=True)
    for fname, obj in zip(outputs, [cs9, syn, by_stratum, combo_stratum, {cl: tissue[cl] for cl in syn}]):
        pickle.dump(obj, open(os.path.join(args.out_dir, fname), 'wb'))
        print('saved', os.path.join(args.out_dir, fname))


if __name__ == '__main__':
    main()
