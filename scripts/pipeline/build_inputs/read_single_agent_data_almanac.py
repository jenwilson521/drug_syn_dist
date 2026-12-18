"""
NCI ALMANAC single-agent response: measured percent growth at every tested dose (valid single-drug rows, NSC2 empty), with each
drug's top dose in the combination experiments per screening site and cell line. Run map_drugs_to_targets_almanac.py first.
NSCs with the same DrugBank ID (vemurafenib: 753082, 761431) are one drug, as in the synergy data: the top combination dose is
taken over both, and summaries by DrugBank ID pool their measurements.

Viability at the top combination dose (Figure 4) = median PERCENTGROWTH at the highest single-agent dose <= 1.01 x that top dose,
over all sites (pooled: top dose = maximum over sites) or per site.

Out:
    data/NCI_ALMANAC_inputs/single_agent_response.tsv   site, panel, cell_line, nsc, dbid, conc (M), percent_growth, combo_top_conc
                                                        (one row per measurement; combo_top_conc for that site, line and DrugBank ID)

Run: python read_single_agent_data_almanac.py   (reads ComboDrugGrowth_Nov2017.csv in chunks to stay under 4 GB of memory)

Options:
    --data_dir dir      read the screen file from dir/NCI_ALMANAC_inputs/ instead of data/NCI_ALMANAC_inputs/
    --targets_dir dir   read the NSC -> DrugBank IDs from dir instead of data/NCI_ALMANAC_inputs/
    --out_dir dir       save the output in dir instead of data/NCI_ALMANAC_inputs/
    --overwrite         replace an output file that already exists (by default the script stops instead)
"""
import os, argparse, pickle
import pandas as pd

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--targets_dir', metavar='dir', default=os.path.join(repo, 'data', 'NCI_ALMANAC_inputs'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'data', 'NCI_ALMANAC_inputs'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    out = os.path.join(args.out_dir, 'single_agent_response.tsv')
    if os.path.exists(out) and not args.overwrite:
        raise SystemExit('%s exists - pass --overwrite to replace it' % out)
    n2d = pickle.load(open(os.path.join(args.targets_dir, 'almanac_nc_to_dbid_092626.pkl'), 'rb'))

    mono, tops = [], []
    for ch in pd.read_csv(os.path.join(args.data_dir, 'NCI_ALMANAC_inputs', 'ComboDrugGrowth_Nov2017.csv'), chunksize=150000,
                          usecols=['SCREENER', 'PANEL', 'CELLNAME', 'NSC1', 'CONC1', 'NSC2', 'CONC2', 'PERCENTGROWTH', 'VALID'],
                          dtype={'SCREENER': str, 'PANEL': str, 'CELLNAME': str, 'VALID': str}):
        ch = ch[ch.VALID == 'Y']
        mono.append(ch[ch.NSC2.isna()][['SCREENER', 'PANEL', 'CELLNAME', 'NSC1', 'CONC1', 'PERCENTGROWTH']]
                    .set_axis(['site', 'panel', 'cell_line', 'nsc', 'conc', 'percent_growth'], axis=1))
        k = ch[ch.NSC2.notna()]
        tops.append(pd.concat([k[['SCREENER', 'CELLNAME', 'NSC1', 'CONC1']].set_axis(['site', 'cell_line', 'nsc', 'conc'], axis=1),
                               k[['SCREENER', 'CELLNAME', 'NSC2', 'CONC2']].set_axis(['site', 'cell_line', 'nsc', 'conc'], axis=1)])
                    .groupby(['site', 'cell_line', 'nsc']).conc.max())
    mono = pd.concat(mono, ignore_index=True)
    top = pd.concat(tops).groupby(level=[0, 1, 2]).max().rename('combo_top_conc').reset_index()

    mono['nsc'] = mono.nsc.astype(int)
    mono['dbid'] = mono.nsc.map(lambda n: n2d.get(str(n)))
    top['dbid'] = top.nsc.map(lambda n: n2d.get(str(int(n))))
    top = top.groupby(['site', 'cell_line', 'dbid']).combo_top_conc.max().reset_index()
    mono = mono.merge(top, on=['site', 'cell_line', 'dbid'], how='left')
    mono = mono[['site', 'panel', 'cell_line', 'nsc', 'dbid', 'conc', 'percent_growth', 'combo_top_conc']]
    print('rows %d | sites %d | cell lines %d | NSCs %d -> DrugBank IDs %d | rows without a combination dose %d' % (
        len(mono), mono.site.nunique(), mono.cell_line.nunique(), mono.nsc.nunique(), mono.dbid.nunique(), mono.combo_top_conc.isna().sum()))

    os.makedirs(args.out_dir, exist_ok=True)
    mono.to_csv(out, sep='\t', index=False)
    print('saved', out)


if __name__ == '__main__':
    main()
