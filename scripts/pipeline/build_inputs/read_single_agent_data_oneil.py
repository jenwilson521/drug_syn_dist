"""
O'Neil single-agent response: measured viability at every tested dose, with each drug's top dose in the combination experiments.

Reads the 'single agent response' sheet (O'Neil et al. 2016 supplement; one row per batch, cell line, drug and dose: six replicate
viabilities, mu/muMax and X/X0, all relative to DMSO) and the 'combination response' sheet for the highest concentration each drug
was given in combinations in each cell line. Drug names are upper case, as in the synergy labels.
Viability at the top combination dose (Figure 4) = median X/X0 x 100 over batches at the highest single-agent dose <= 1.05 x that
top dose.

Out:
    data/ONeil_inputs/single_agent_response.tsv   batch, cell_line, drug, conc (uM), viability1-6, mu_mumax, x_x0, combo_top_conc

Run: python read_single_agent_data_oneil.py   (the combination sheet takes about a minute to read)

Options:
    --data_dir dir  read the supplement files from dir/ONeil_inputs/ instead of data/ONeil_inputs/
    --out_dir dir   save the output in dir instead of data/ONeil_inputs/
    --overwrite     replace an output file that already exists (by default the script stops instead)
"""
import os, argparse
import pandas as pd

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
single_file = '15357163mct150843-sup-156849_1_supp_0_w2lh45 (1).xlsx'
combo_file = '15357163mct150843-sup-156849_1_supp_1_w2lrww.xls'


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'data', 'ONeil_inputs'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    out = os.path.join(args.out_dir, 'single_agent_response.tsv')
    if os.path.exists(out) and not args.overwrite:
        raise SystemExit('%s exists - pass --overwrite to replace it' % out)
    oneil_dir = os.path.join(args.data_dir, 'ONeil_inputs')

    sa = pd.read_excel(os.path.join(oneil_dir, single_file), sheet_name='single agent response')
    sa = sa.rename(columns={'BatchID': 'batch', 'drug_name': 'drug', 'Drug_concentration (µM)': 'conc', 'mu/muMax': 'mu_mumax', 'X/X0': 'x_x0'})
    sa['drug'] = sa.drug.str.upper()

    cb = pd.read_excel(os.path.join(oneil_dir, combo_file), sheet_name='combination response')
    top = pd.concat([cb[['cell_line', 'drugA_name', 'drugA Conc (µM)']].set_axis(['cell_line', 'drug', 'conc'], axis=1),
                     cb[['cell_line', 'drugB_name', 'drugB Conc (µM)']].set_axis(['cell_line', 'drug', 'conc'], axis=1)])
    top['drug'] = top.drug.str.upper()
    top = top.groupby(['cell_line', 'drug']).conc.max().rename('combo_top_conc').reset_index()

    sa = sa.merge(top, on=['cell_line', 'drug'], how='left')
    print('rows %d | cell lines %d | drugs %d | (line, drug) %d, without a combination dose %d' % (
        len(sa), sa.cell_line.nunique(), sa.drug.nunique(), sa.groupby(['cell_line', 'drug']).ngroups,
        sa[sa.combo_top_conc.isna()].groupby(['cell_line', 'drug']).ngroups))

    os.makedirs(args.out_dir, exist_ok=True)
    sa.to_csv(out, sep='\t', index=False)
    print('saved', out)


if __name__ == '__main__':
    main()
