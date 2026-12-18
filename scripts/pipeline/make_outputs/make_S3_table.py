"""
Table S3, GO enrichment of example target neighborhoods: one sheet per target, significant GO terms (BH-corrected P <= 0.05) of its
PageRank-Nibble neighborhood, ordered by aspect, P, then GO term. Read from the output of
scripts/ch1/distances/neighborhoods/targ_nbhd_goea.py.

Out: results/tables/Table_S3.xlsx

Run: python make_S3_table.py

Options:
    --goea_file file            GOEA results to read instead of results/neighborhoods/DREAM/GOEA/GOEA_PRN_opt_alpha.tsv
    --targets gene [gene ...]   example targets instead of ATR, PIK3CG, MAP2K2, BCL2L1, EGFR
    --out_dir dir               save the table in dir instead of results/tables/
"""
import os, argparse
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border
from _table_style import f, thin, title_rows, header, widths

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
table_id = 'S3'
example_targets = ['ATR', 'PIK3CG', 'MAP2K2', 'BCL2L1', 'EGFR']
columns = {'go_term': 'GO term', 'aspect': 'Aspect', 'p_bh': 'BH-corrected P', 'ratio_in_nbhd': 'Ratio of term in neighborhood',
           'ratio_in_interactome': 'Ratio of term in interactome', 'depth': 'Depth', 'name': 'Name',
           'overlapping_proteins': 'Term-neighborhood overlapping proteins'}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--goea_file', metavar='file', default=os.path.join(repo, 'results', 'neighborhoods', 'DREAM', 'GOEA', 'GOEA_PRN_opt_alpha.tsv'))
    parser.add_argument('--targets', metavar='gene', nargs='+', default=example_targets)
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'results', 'tables'))
    args = parser.parse_args()

    goea = pd.read_csv(args.goea_file, sep='\t', keep_default_na=False)
    missing = [t for t in args.targets if t not in set(goea.target)]
    if missing:
        raise SystemExit('no GOEA results in %s for %s' % (args.goea_file, missing))

    wb = Workbook(); wb.remove(wb.active)
    for i, targ in enumerate(args.targets):
        letter = chr(ord('A') + i)
        rows = goea[goea.target == targ].sort_values(['aspect', 'p_bh', 'go_term'])[list(columns)]
        ws = wb.create_sheet('%s %s' % (letter, targ))
        title_rows(ws, 'Table %s%s. GO enrichment of the %s neighborhood.' % (table_id, letter, targ), '', len(columns), height=12)
        r = header(ws, list(columns.values()))
        for x in rows.itertuples(index=False):
            r += 1
            for c, v in enumerate(x, 1):
                cell = ws.cell(r, c, v); cell.font = f(); cell.alignment = Alignment(horizontal='left', vertical='top', wrap_text=True)
            ws.cell(r, 3).number_format = '0.00E+00'
        for c in range(1, len(columns) + 1):
            ws.cell(r, c).border = Border(bottom=thin)
        widths(ws, [12, 8, 13, 14, 14, 7, 40, 60])
        print('%s %s: %d terms' % (letter, targ, len(rows)))
    os.makedirs(args.out_dir, exist_ok=True)
    out = os.path.join(args.out_dir, 'Table_%s.xlsx' % table_id)
    wb.save(out)
    print('saved', out)


if __name__ == '__main__':
    main()
