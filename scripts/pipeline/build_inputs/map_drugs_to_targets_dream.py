"""
DREAM drug -> target mappings and drug classes (79 drugs screened in BT-474, BT-20, CAMA-1, MCF7 and MDA-MB-157).

curated  : Menden et al. 2019 'Putative target' column, translated to genes by the rules below.
expanded : targets inferred from the challenge drug name alone (gene symbols as written, family labels -> all HGNC
           group members, real drug names -> DrugBank targets).
class    : the named chemotherapies are cytotoxic, every other drug targeted (most drugs are anonymized, so no ATC codes).

Both keep interactome genes only.

Out:
    data/DREAM_inputs/drug_to_targs_putative_dict_092126.pkl    (curated)
    data/DREAM_inputs/drug_to_targs_challenge_dict_091926.pkl   (expanded)
    data/DREAM_inputs/drug_to_stratum.tsv                       (class)

Run: python map_drugs_to_targets_dream.py

Options:
    --out_dir dir   save the outputs in dir instead of data/DREAM_inputs/
    --overwrite     replace output files that already exist (by default the script stops instead)
"""
import os, argparse, pickle
import pandas as pd

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
cell_lines = ['BT-474', 'BT-20', 'CAMA-1', 'MCF7', 'MDA-MB-157']
#---- class ----
cytotoxic_drugs = {'Azacytidine', 'CarboTaxol', 'Carboplatin', 'Gemcitabine'}

#---- curated (putative): rules for translating Menden's 'Putative target' ----
#family wildcards ('AKT*', ...) -> members the compound inhibits; the full family when selectivity is unclear
family_expansion = {
    'AKT':    ['AKT1', 'AKT2', 'AKT3'],
    'ERBB':   ['ERBB2', 'ERBB4'],                       #ERBB3 is a pseudokinase; EGFR is listed separately
    'HDAC':   ['HDAC%d' % i for i in range(1, 12)],     #vorinostat, pan-HDAC
    'IAP':    ['NAIP', 'XIAP', 'BIRC2', 'BIRC3'],       #AZD5582's targets
    'IKBK':   ['IKBKB', 'IKBKE'],                       #IKBKG (NEMO) has no kinase domain
    'JAK':    ['JAK1', 'JAK2', 'JAK3'],
    'MAP2K':  ['MAP2K1', 'MAP2K2'],                     #MEK inhibitors are MAP2K1/2-specific
    'PDGFR':  ['PDGFRA', 'PDGFRB'],
    'PIK3C':  ['PIK3CA', 'PIK3CB', 'PIK3CD', 'PIK3CG'], #pan-class I inhibitors
    'PIP5K1': ['PIP5K1A', 'PIP5K1B', 'PIP5K1C'],
    'PRKC':   ['PRKCA', 'PRKCB', 'PRKCD', 'PRKCE', 'PRKCG', 'PRKCH', 'PRKCI', 'PRKCQ', 'PRKCZ'],   #enzastaurin, selectivity unclear
    'PTK2':   ['PTK2', 'PTK2B'],
    'SGK':    ['SGK1', 'SGK2', 'SGK3'],
    'TOP':    ['TOP1', 'TOP1MT', 'TOP2A', 'TOP2B'],
    'TOP2':   ['TOP2A', 'TOP2B'],
    'WNT':    ['WNT%s' % s for s in ['1', '10A', '10B', '11', '16', '2', '2B', '3', '3A', '4', '5A', '5B', '6', '7A', '7B', '8A', '8B', '9A', '9B']],
}
#'*' in the middle of the label
literal_overrides = {'IGF*R': ['IGF1R']}
#common names -> HGNC symbols
alias_to_symbol = {'cMET': 'MET', 'TIE2': 'TEK', 'VEGFR2': 'KDR', 'TNFA': 'TNF', 'NIAP': 'NAIP', 'PI3KCD': 'PIK3CD', 'CHK1': 'CHEK1',
                   'NAE2': 'UBA3', 'IGFR': 'IGF1R'}
#functional descriptions -> genes
functional_overrides = {
    'DNA':             ['dna_and/or_rna'],
    'Proteasome':      ['PSMB5'],                                       #bortezomib / carfilzomib site
    'Methylation':     ['DNMT1', 'DNMT3A', 'DNMT3B'],
    'CD19 antibody':   ['CD19'],
    'Gamma secretase': ['APH1A', 'APH1B', 'NCSTN', 'PSEN1', 'PSENEN'],
    'microtubule':     ['TUBB'],
    'BRAF_mut':        ['BRAF'], 'BRAF_V600E': ['BRAF'],
}
#chloroquine's entry ('Thiamine') is an error -> DrugBank targets
drugbank_fallback = {'Chloroquine'}
#drugs missing from Menden's table
missing_from_menden = {'CHK1': ['CHEK1']}

#---- expanded (challenge): rules for reading targets from the challenge drug name ----
#family / complex labels -> HGNC gene group IDs (all members kept)
hgnc_groups = {
    'AKT':    [1900],                  #AKT kinase family
    'ERBB':   [1096],                  #Erb-b2 receptor tyrosine kinases
    'FGFR':   [3856],                  #Fibroblast growth factor receptor family
    'HDAC':   [989, 992, 993, 991],    #Histone deacetylases, class I, IIA, IIB, IV
    'HSP90':  [586],                   #Heat shock 90kDa proteins
    'IAP':    [419],                   #Baculoviral IAP repeat containing
    'IGFR':   [3555],                  #Insulin receptor family
    'IKBK':   [1802, 1817],            #I kappa B kinase family + IKK complex
    'JAK':    [1459],                  #Jak family tyrosine kinases
    'MAP2K':  [653],                   #Mitogen-activated protein kinase kinases
    'PDGFR':  [3864],                  #Platelet derived growth factor receptor family
    'PIK3C':  [831],                   #Phosphatidylinositol 3-kinase family
    'PIP5K1': [3589],                  #Phosphatidylinositol-4-phosphate 5-kinase type 1 family
    'PRKC':   [3523],                  #Protein kinase C family
    'RAF':    [1157],                  #RAF family
    'SGK':    [3485],                  #Serum/glucocorticoid regulated kinase family
    'WNT':    [360],                   #Wnt family
    'gSEC':   [3620],                  #Gamma-secretase complex subunits
}
#complex with no HGNC group of its own
challenge_complexes = {'NAE': ['NAE1', 'UBA3']}    #NEDD8-activating enzyme
#label parts that are not targets (numeric suffixes are skipped too)
challenge_suffixes = {'M2', 'Ab'}                  #BRAF_M2, PDGFR_Ab
#common names -> HGNC symbols
challenge_aliases = {'VEGFR2': 'KDR', 'CHK1': 'CHEK1', 'PI3KCD': 'PIK3CD'}
#real drug names -> DrugBank names
challenge_named_drugs = {'Azacytidine': ['Azacitidine'], 'Carboplatin': ['Carboplatin'], 'CarboTaxol': ['Carboplatin', 'Paclitaxel'],
                         'Chloroquine': ['Chloroquine'], 'Gemcitabine': ['Gemcitabine']}
#from the DrugBank website (the bulk export lists DNMT1 only)
drugbank_website_targets = {'Azacitidine': ['DNMT1', 'DNMT3A', 'PARP1', 'dna_and/or_rna']}
#labels too broad to map
challenge_unmappable = {'Proteasome', 'Proteasome_2', 'TKI', 'TKI_2'}


def translate_putative(entry):
    """one 'Putative target' cell -> gene list (before interactome filtering)"""
    if entry in functional_overrides:
        return list(functional_overrides[entry])
    if entry in literal_overrides:
        return list(literal_overrides[entry])
    genes = []
    for tok in (t.strip() for t in entry.split(';')):
        if tok.endswith('*') and tok[:-1] in family_expansion:
            genes += family_expansion[tok[:-1]]
        elif tok in functional_overrides:
            genes += functional_overrides[tok]
        elif tok in literal_overrides:
            genes += literal_overrides[tok]
        elif tok in alias_to_symbol:
            genes.append(alias_to_symbol[tok])
        else:
            genes.append(tok)
    return genes


def drugbank_targets(drugbank_df, name):
    """DrugBank 'target' rows -> genes; 'No mapping' rows (non-protein targets, here DNA/RNA) -> 'dna_and/or_rna'"""
    if name in drugbank_website_targets:
        return list(drugbank_website_targets[name])
    rows = drugbank_df[(drugbank_df['name'] == name) & (drugbank_df['category'] == 'target')]
    genes = [g for g in rows.gene_symbol if g != 'No mapping']
    if (rows.gene_symbol == 'No mapping').any():
        genes.append('dna_and/or_rna')
    return genes


def translate_challenge(label, group_genes, drugbank_df):
    """one challenge drug name -> gene list (before interactome filtering)"""
    if label in challenge_named_drugs:
        return [g for name in challenge_named_drugs[label] for g in drugbank_targets(drugbank_df, name)]
    genes = []
    for tok in label.split('_'):
        if tok.isdigit() or tok in challenge_suffixes:
            continue
        if tok in hgnc_groups:
            genes += [g for gid in hgnc_groups[tok] for g in group_genes[gid]]
        elif tok in challenge_complexes:
            genes += challenge_complexes[tok]
        else:
            genes.append(challenge_aliases.get(tok, tok))
    return genes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--resources_dir', metavar='dir', default=os.path.join(repo, 'resources'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'data', 'DREAM_inputs'))
    parser.add_argument('--overwrite', action='store_true', help='replace existing output files')
    args = parser.parse_args()
    dream_dir = os.path.join(args.data_dir, 'DREAM_inputs')

    #interactome genes
    int_df = pd.read_csv(os.path.join(args.data_dir, '0.5thr_filtered_PathFX_scored_interactome.txt'), sep='\t', na_filter=False)
    int_nodes = set(int_df.protein1) | set(int_df.protein2)

    #panel = drugs screened in the 5 breast lines
    syn_df = pd.read_csv(os.path.join(dream_dir, 'OI_combinations_synergy_scores_final.txt'), sep='\t')
    syn_df = syn_df[(syn_df.QA == 1) & syn_df.CELL_LINE.isin(cell_lines)].replace('Gemcitibine', 'Gemcitabine')
    panel = sorted(set(syn_df.COMPOUND_A) | set(syn_df.COMPOUND_B))

    #---- curated (putative): Menden et al. 2019 'Putative target' ----
    menden_df = pd.read_excel(os.path.join(dream_dir, '41467_2019_9799_MOESM3_ESM (1).xlsx'), sheet_name='Drug portfolio', header=16)
    menden_df = menden_df.dropna(subset=['Challenge drug name'])
    drug_to_putative = dict(zip(menden_df['Challenge drug name'], menden_df['Putative target']))
    drugbank_df = pd.read_excel(os.path.join(args.resources_dir, 'DrugBank022825.xlsx'))

    curated = {}
    for drug in panel:
        if drug in missing_from_menden:
            genes = missing_from_menden[drug]
        elif drug in drugbank_fallback:
            rows = drugbank_df[(drugbank_df['name'] == drug) & (drugbank_df['category'] == 'target')]
            genes = [g for g in rows.gene_symbol if g != 'No mapping']
        else:
            genes = translate_putative(str(drug_to_putative[drug]))
        genes = sorted({g for g in genes if g in int_nodes})    #interactome filter; also drops 'dna_and/or_rna'
        if genes:
            curated[drug] = genes

    #---- expanded (challenge): read from the challenge drug name ----
    hgnc_df = pd.read_csv(os.path.join(args.resources_dir, 'HGNC', 'hgnc_complete_set_120726.txt'), sep='\t', dtype=str, low_memory=False)
    hgnc_df = hgnc_df[(hgnc_df.status == 'Approved') & hgnc_df.gene_group_id.notna()]
    group_genes = {}
    for sym, gids in zip(hgnc_df.symbol, hgnc_df.gene_group_id):
        for gid in gids.split('|'):
            group_genes.setdefault(int(gid), []).append(sym)

    expanded = {}
    for drug in panel:
        if drug in challenge_unmappable:
            continue
        genes = translate_challenge(drug, group_genes, drugbank_df)
        genes = sorted({g for g in genes if g in int_nodes})    #interactome filter; also drops 'dna_and/or_rna'
        if genes:
            expanded[drug] = genes

    print('panel drugs: %d' % len(panel))
    for name, mp in (('curated (putative)', curated), ('expanded (challenge)', expanded)):
        print('%-21s %d drugs mapped | excluded: %s' % (name, len(mp), sorted(set(panel) - set(mp))))

    #---- save ----
    class_df = pd.DataFrame(dict(drug_name=panel, stratum=['cytotoxic' if d in cytotoxic_drugs else 'targeted' for d in panel]))
    print('classes:', class_df.stratum.value_counts().to_dict())
    outputs = {'drug_to_targs_putative_dict_092126.pkl': curated, 'drug_to_targs_challenge_dict_091926.pkl': expanded, 'drug_to_stratum.tsv': class_df}
    for fname in outputs:
        if os.path.exists(os.path.join(args.out_dir, fname)) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % os.path.join(args.out_dir, fname))
    os.makedirs(args.out_dir, exist_ok=True)
    for fname, obj in outputs.items():
        path = os.path.join(args.out_dir, fname)
        if fname.endswith('.pkl'):
            pickle.dump(obj, open(path, 'wb'))
        else:
            obj.to_csv(path, sep='\t', index=False)
        print('saved', path)


if __name__ == '__main__':
    main()
