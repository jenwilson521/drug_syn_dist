"""
DREAM single-agent response: each combination experiment's own monotherapy fit for both drugs (QA == 1 rows, all cell lines).

The challenge gives no measured single-agent viabilities, only a Hill fit per drug in every combination experiment (MAX_CONC, IC50, H,
Einf). Viability at the top tested dose = Einf + (100 - Einf) / (1 + (MAX_CONC / IC50)^H), % of control, capped at 100. A fit is
low-confidence when the curve is flat (H == 0) or the IC50 is not reached within the tested range (IC50 == MAX_CONC).
Gradients use each experiment's own viabilities; per (cell line, drug) analyses use the median over the drug's experiments.

Out:
    data/DREAM_inputs/single_agent_fits.tsv   one row per combination experiment: cell_line, drug_a, drug_b, then per drug (_a, _b)
                                              max_conc, ic50, h, einf, viability_top, low_confidence

Run: python read_single_agent_data_dream.py

Options:
    --data_dir dir  read the screen file from dir/DREAM_inputs/ instead of data/DREAM_inputs/
    --out_dir dir   save the output in dir instead of data/DREAM_inputs/
    --overwrite     replace an output file that already exists (by default the script stops instead)
"""
import os, argparse
import numpy as np
import pandas as pd

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'data', 'DREAM_inputs'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    out = os.path.join(args.out_dir, 'single_agent_fits.tsv')
    if os.path.exists(out) and not args.overwrite:
        raise SystemExit('%s exists - pass --overwrite to replace it' % out)

    oi = pd.read_csv(os.path.join(args.data_dir, 'DREAM_inputs', 'OI_combinations_synergy_scores_final.txt'), sep='\t')
    oi = oi[oi.QA == 1].replace('Gemcitibine', 'Gemcitabine')

    fits = pd.DataFrame(dict(cell_line=oi.CELL_LINE, drug_a=oi.COMPOUND_A, drug_b=oi.COMPOUND_B)).reset_index(drop=True)
    for x in ('a', 'b'):
        side = x.upper()
        m, i, h, e = (oi[c + side].values for c in ('MAX_CONC_', 'IC50_', 'H_', 'Einf_'))
        fits['max_conc_' + x], fits['ic50_' + x], fits['h_' + x], fits['einf_' + x] = m, i, h, e
        fits['viability_top_' + x] = np.minimum(100, e + (100 - e) / (1 + (m / i) ** h))
        fits['low_confidence_' + x] = (h == 0) | np.isclose(i, m)
    drugs = set(fits.drug_a) | set(fits.drug_b)
    print('combination experiments %d | cell lines %d | drugs %d | low-confidence fits %d of %d' % (
        len(fits), fits.cell_line.nunique(), len(drugs), fits.low_confidence_a.sum() + fits.low_confidence_b.sum(), 2 * len(fits)))

    os.makedirs(args.out_dir, exist_ok=True)
    fits.to_csv(out, sep='\t', index=False)
    print('saved', out)


if __name__ == '__main__':
    main()
