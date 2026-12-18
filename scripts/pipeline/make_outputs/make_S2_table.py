"""
Table S2, drug-target annotations: one sheet per screen (A DREAM, B O'Neil, C NCI ALMANAC), one row per drug tested.

Columns: class, curated targets and their source, expanded targets (DREAM, O'Neil), and the reason a drug was excluded
(blank = included). All targets are interactome genes. Read from the mapping files written by scripts/ch1/build_inputs/.

Out: results/tables/Table_S2.xlsx

Run: python make_S2_table.py

Options:
    --data_dir dir  read the screen inputs from dir instead of data/
    --out_dir dir   save the table in dir instead of results/tables/
"""
import os, sys, argparse, pickle
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border
from _table_style import f, thin, title_rows, header, widths
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from load_inputs import read_interactome

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
class_label = {'targeted': 'Targeted', 'cytotoxic': 'Cytotoxic', 'other': 'Other', 'unmapped': 'Unmapped'}
source_label = {'GtoPdb primary': 'GtoPdb (primary)', 'GtoPdb all (no primary)': 'GtoPdb (all; no primary)',
                'DrugBank': 'DrugBank (fallback)', 'DrugBank website': 'DrugBank (fallback)'}
dna_known_action_text = 'DNA is the only DrugBank target with established action'
#ALMANAC drugs without a DrugBank protein target: other reasons, and GtoPdb targets noted for transparency
other_reason = {'DB00791': 'No protein target (DrugBank DNA target of unknown action)',
                'DB01143': 'No protein target in the interactome', 'DB14031': 'No DrugBank or GtoPdb target'}
gtopdb_note = {'DB00352': '; GtoPdb lists IMPDH1, IMPDH2 (primary)', 'DB04572': '; GtoPdb lists CYP2B6 (not primary)'}
note = ('Drug-target annotations for (A) DREAM, (B) O\'Neil, and (C) the NCI ALMANAC. Curated targets are those used throughout the study; '
        'targets outside the interactome are dropped from target sets. Expanded targets (A-B) are the annotations compared in Figure 5A-B '
        '(DREAM: challenge-provided annotation; O\'Neil: all DrugBank targets). Class: targeted / cytotoxic / other by ATC code (Methods). '
        'GtoPdb targets are those designated primary, or all GtoPdb targets for drugs without a designated primary target. '
        'Excluded drugs have no protein target or, among drugs with DNA as a DrugBank target of established action, no protein target of '
        'established action.')

protein = lambda v: sorted(t for t in (v or []) if t != 'dna_and/or_rna')
join = lambda v: ', '.join(v)
#O'Neil names are upper case; keep codes (MK-, ABT-, ...) as written
display_name = lambda d: d.capitalize() if (d.isupper() and d[0].isalpha() and not d.startswith(('MK-', 'BEZ-', 'ABT-', 'AZD', 'PD', 'MRK-', 'L778'))) else d


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'results', 'tables'))
    args = parser.parse_args()
    data = args.data_dir
    load = lambda *p: pickle.load(open(os.path.join(data, *p), 'rb'))


    #DrugBank protein targets with their known action, for the exclusion text of drugs left out of the mappings
    int_nodes = read_interactome(data)[1]
    drugbank_df = pd.read_excel(os.path.join(repo, 'resources', 'DrugBank022825.xlsx'))
    dbid_name = dict(zip(drugbank_df.drugbank_id, drugbank_df.name))
    drugbank_df = drugbank_df[(drugbank_df.category == 'target') & (drugbank_df.gene_symbol != 'No mapping')]
    known_action, dbid_targets = {}, {}
    for dbid, genes, ka in zip(drugbank_df.drugbank_id, drugbank_df.gene_symbol, drugbank_df.known_action):
        for g in str(genes).split(','):
            known_action[(dbid, g)] = ka
            dbid_targets.setdefault(dbid, []).append(g)
    drugbank_targs = lambda dbid: sorted(set(dbid_targets.get(dbid, [])) & int_nodes)    #DrugBank targets in the interactome
    def dna_reason(dbid, targets):
        tg = ', '.join('%s (%s)' % (t, known_action.get((dbid, t), 'n/a')) for t in targets) or 'none'
        return dna_known_action_text + '; DrugBank protein targets (known action): ' + tg

    sheets = {}
    #---- A DREAM ----
    curated, expanded = load('DREAM_inputs', 'drug_to_targs_putative_dict_092126.pkl'), load('DREAM_inputs', 'drug_to_targs_challenge_dict_091926.pkl')
    classes = pd.read_csv(os.path.join(data, 'DREAM_inputs', 'drug_to_stratum.tsv'), sep='\t').set_index('drug_name').stratum
    menden = pd.read_excel(os.path.join(data, 'DREAM_inputs', '41467_2019_9799_MOESM3_ESM (1).xlsx'), sheet_name='Drug portfolio', header=16)
    pathway = dict(zip(menden['Challenge drug name'], menden['Pathway']))
    pathway['CHK1'] = pathway['CHEK1']   #DREAM 'CHK1' = Menden 'CHEK1'
    rows = []
    for d in sorted(classes.index, key=str.lower):
        rows.append([d, class_label[classes[d]], pathway.get(d, ''), join(protein(curated.get(d))), join(protein(expanded.get(d))),
                     '' if d in curated else 'No protein target (DNA only)'])
    sheets['A DREAM'] = (['Drug', 'Class', 'Pathway (Menden et al.)', 'Curated targets', 'Expanded targets (challenge annotation)',
                          'Exclusion reason'], rows, [16, 11, 20, 36, 44, 26])

    #---- B O'Neil ----
    curated, expanded = load('ONeil_inputs', 'drug_to_targs_gtopdb_primary_dict_092426.pkl'), load('ONeil_inputs', 'drug_to_targs_drugbank_raw_092426.pkl')
    source = load('ONeil_inputs', 'drug_to_curated_source_092426.pkl')
    classes = pd.read_csv(os.path.join(data, 'ONeil_inputs', 'drug_to_ATC_to_stratum_092426.tsv'), sep='\t').set_index('drug_name')
    rows = []
    for d in sorted(classes.index, key=str.lower):
        dbid, inc = classes.loc[d, 'DBID'], d in curated
        targs = protein(expanded[d]) if d in expanded else drugbank_targs(dbid)
        rows.append([display_name(d), dbid, class_label[classes.loc[d, 'stratum']], join(protein(curated.get(d))), source_label.get(source.get(d), ''),
                     join(targs), '' if inc else dna_reason(dbid, targs)])
    sheets["B O'Neil"] = (['Drug', 'DrugBank ID', 'Class', 'Curated targets', 'Curated source', 'Expanded targets (all DrugBank targets)',
                           'Exclusion reason'], rows, [14, 11, 11, 30, 15, 40, 30])

    #---- C NCI ALMANAC ----
    curated, drugbank = load('NCI_ALMANAC_inputs', 'dbid_to_targs_gtopdb_primary_fallback_dict_092626.pkl'), load('NCI_ALMANAC_inputs', 'target_sources', 'almanac_dbid_to_targs_drugbank_raw.pkl')
    source = load('NCI_ALMANAC_inputs', 'dbid_to_curated_source_092626.pkl')
    screened = set(load('NCI_ALMANAC_inputs', 'almanac_nc_to_dbid_092626.pkl').values())
    classes = pd.read_csv(os.path.join(data, 'NCI_ALMANAC_inputs', 'drug_to_ATC_to_stratum.tsv'), sep='\t').set_index('DBID')
    rows = []
    for d in drugbank:
        inc = d in curated
        rows.append([classes.loc[d, 'drug_name'], d, class_label[classes.loc[d, 'stratum']], join(sorted(curated[d])) if inc else '',
                     source_label.get(source.get(d), ''), '' if inc else dna_reason(d, drugbank[d])])
    #drugs without a DrugBank protein target in the interactome
    for d in screened - set(drugbank):
        tg = sorted(set(dbid_targets.get(d, [])))
        reason = other_reason.get(d) or dna_reason(d, tg) + gtopdb_note.get(d, '')
        rows.append([dbid_name[d], d, '', '', '', reason])
    rows.sort(key=lambda x: x[0].lower())
    sheets['C NCI ALMANAC'] = (['Drug', 'DrugBank ID', 'Class', 'Curated targets', 'Curated source', 'Exclusion reason'],
                               rows, [30, 11, 11, 36, 18, 34])

    #---- write ----
    wb = Workbook(); wb.remove(wb.active)
    for sheet, (hdr, rows, wd) in sheets.items():
        ws = wb.create_sheet(sheet)
        title_rows(ws, 'Table S2%s. Drug-target annotations (%s).' % (sheet[0], sheet[2:]), note, len(hdr), height=64)
        r = header(ws, hdr)
        for x in rows:
            r += 1
            for c, v in enumerate(x, 1):
                cell = ws.cell(r, c, v); cell.font = f(); cell.alignment = Alignment(horizontal='left', vertical='top', wrap_text=True)
        for c in range(1, len(hdr) + 1):
            ws.cell(r, c).border = Border(bottom=thin)
        widths(ws, wd)
        print('%s: %d drugs, %d included' % (sheet, len(rows), sum(x[-1] == '' for x in rows)))
    os.makedirs(args.out_dir, exist_ok=True)
    out = os.path.join(args.out_dir, 'Table_S2.xlsx')
    wb.save(out)
    print('saved', out)


if __name__ == '__main__':
    main()
