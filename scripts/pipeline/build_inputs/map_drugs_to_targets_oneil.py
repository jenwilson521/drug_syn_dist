"""
O'Neil drug -> target mappings and drug classes (38 drugs in the DeepSynergy release of O'Neil et al. 2016).

curated  : GtoPdb targets (primary, else all). Drugs without GtoPdb data fall back to the expanded set.
expanded : all DrugBank targets. Two drugs have targets on the DrugBank website only, which are written into the script.

Both keep interactome genes only.
class    : targeted / cytotoxic from DrugBank ATC codes, set by hand for drugs without an informative code.

Drugs with no target in the interactome, or whose DrugBank targets of known action are all DNA, are left out of the mapping.

Out:
    data/ONeil_inputs/drug_to_targs_gtopdb_primary_dict_092426.pkl   (curated)
    data/ONeil_inputs/drug_to_targs_drugbank_raw_092426.pkl          (expanded)
    data/ONeil_inputs/drug_to_ATC_to_stratum_092426.tsv               (class)
    data/ONeil_inputs/drug_to_curated_source_092426.pkl               {drug: GtoPdb primary | GtoPdb all (no primary) | DrugBank | DrugBank website}

Run: python map_drugs_to_targets_oneil.py

Options:
    --out_dir dir   save the outputs in dir instead of data/ONeil_inputs/
    --overwrite     replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import pandas as pd
from gtopdb_targets import load_gtopdb, find_ligands, gtopdb_interactions, pick_targets
from drug_classes import atc_codes, class_table
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from load_inputs import dna_known_action_drugs

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

#---- identification: drug name -> DrugBank ID ----
#names DrugBank does not resolve
manual_dbids = {'ABT-888': 'DB07232', 'AZD1775': 'DB11740', 'BEZ-235': 'DB11651', 'MK-4827': 'DB11793', 'MK-8669': 'DB06233',
                'PD325901': 'DB07101', 'ZOLINZA': 'DB02546', 'MITOMYCINE': 'DB00305', 'MK-4541': 'DB17016', 'MRK-003': 'DB17015',
                'L778123': 'DB07227'}
#extra names to search in GtoPdb
gtopdb_aliases = {'ZOLINZA': ['vorinostat'], 'PD325901': ['mirdametinib'], '5-FU': ['fluorouracil'], 'MITOMYCINE': ['mitomycin']}

#---- expanded ----
#from the DrugBank website (the 02/2025 bulk export has no target rows for these)
drugbank_website_targets = {'MK-4541': ['AR', 'SRD5A1', 'SRD5A2', 'SRD5A3'], 'MRK-003': ['PSEN1']}

#---- class ----
#drugs without an informative ATC code
manual_class = {'AZD1775': ('targeted', 'WEE1 inhibitor (adavosertib)'), 'BEZ-235': ('targeted', 'PI3K/mTOR inhibitor (dactolisib)'),
                'DINACICLIB': ('targeted', 'CDK1/2/5/9 inhibitor'), 'GELDANAMYCIN': ('targeted', 'HSP90 inhibitor'),
                'L778123': ('targeted', 'farnesyltransferase / GGTase-I inhibitor'), 'MK-2206': ('targeted', 'allosteric AKT inhibitor'),
                'MK-4541': ('targeted', 'SARM / 5-alpha-reductase inhibitor (hormonal, L02-like)'), 'MK-5108': ('targeted', 'Aurora A inhibitor'),
                'MK-8776': ('targeted', 'CHK1 inhibitor'), 'MRK-003': ('targeted', 'gamma-secretase (Notch) inhibitor'),
                'PD325901': ('targeted', 'MEK inhibitor (mirdametinib)'),
                'SN-38': ('cytotoxic', 'active metabolite of irinotecan (L01CE02), topoisomerase I inhibitor; as ALMANAC'),
                'DEXAMETHASONE': ('other', 'corticosteroid (H02AB02); supportive'), 'METFORMIN': ('other', 'antidiabetic biguanide (A10BA02)')}


def drugbank_ids(drugs, drugbank_df, vocab_df):
    """drug name -> DrugBank ID: DrugBank name, else common name / synonym (case-insensitive), else manual_dbids"""
    name2id = dict(zip(drugbank_df['name'], drugbank_df['drugbank_id']))
    syn2id = {}
    for dbid, cn, syns in zip(vocab_df['DrugBank ID'], vocab_df['Common name'], vocab_df['Synonyms']):
        syn2id[cn.lower()] = dbid
        if syns != 'none':
            for s in syns.split(' | '):
                syn2id[s.lower()] = dbid
    n2d = {d: name2id.get(d, syn2id.get(d.lower())) for d in drugs}
    n2d.update(manual_dbids)
    return n2d


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'data', 'ONeil_inputs'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    data_dir, resources_dir = os.path.join(repo, 'data'), os.path.join(repo, 'resources')

    int_df = pd.read_csv(os.path.join(data_dir, '0.5thr_filtered_PathFX_scored_interactome.txt'), sep='\t', na_filter=False)
    int_nodes = set(int_df.protein1) | set(int_df.protein2)
    syn_df = pd.read_csv(os.path.join(data_dir, 'ONeil_inputs', 'deepsynergy_labels_combenefit_loewe.csv'), index_col=0)
    drugs = sorted(pd.unique(syn_df[['drug_a_name', 'drug_b_name']].values.ravel()))

    drugbank_df = pd.read_excel(os.path.join(resources_dir, 'DrugBank022825.xlsx'))
    vocab_df = pd.read_csv(os.path.join(resources_dir, 'drugbank_vocabulary.csv')).fillna('none')
    n2d = drugbank_ids(drugs, drugbank_df, vocab_df)

    #---- expanded: DrugBank 'target' rows ('No mapping' = DNA / RNA) ----
    expanded_all = {}
    for d in drugs:
        rows = drugbank_df[(drugbank_df.drugbank_id == n2d.get(d)) & (drugbank_df.category == 'target')]
        genes = {g for s in rows.gene_symbol for g in ('dna_and/or_rna' if s == 'No mapping' else str(s)).split(',')}
        if genes:
            expanded_all[d] = sorted(genes)
    expanded_all.update(drugbank_website_targets)

    #---- curated: GtoPdb, else expanded ----
    inter_df, name2lig, key2lig = load_gtopdb(os.path.join(resources_dir, 'GtoPdb'))
    inchikey = vocab_df.set_index('DrugBank ID')['Standard InChI Key'].to_dict()
    curated_all, source = {}, {}
    for d in drugs:
        ligs = find_ligands([d] + gtopdb_aliases.get(d, []), inchikey.get(n2d.get(d)), name2lig, key2lig)
        gene_to_prim = gtopdb_interactions(ligs, inter_df)
        genes, rule = pick_targets(gene_to_prim) if gene_to_prim else ([], None)
        genes = [g for g in genes if g in int_nodes]
        if genes:
            curated_all[d], source[d] = genes, rule
        elif d in expanded_all:
            curated_all[d], source[d] = expanded_all[d], 'DrugBank website' if d in drugbank_website_targets else 'DrugBank'

    #interactome genes only (drops DNA); drugs left without a gene, or whose targets of known action are all DNA, have no target set
    dna_known_action = {d for d in drugs if n2d.get(d) in dna_known_action_drugs(drugbank_df)}
    in_network = lambda genes: [g for g in genes if g in int_nodes]
    curated = {d: in_network(v) for d, v in curated_all.items() if in_network(v) and d not in dna_known_action}
    expanded = {d: in_network(v) for d, v in sorted(expanded_all.items()) if in_network(v) and d not in dna_known_action}
    print('DNA known action only:', sorted(dna_known_action))
    print('drugs %d | curated %d %s | expanded %d | no target set: %s' % (len(drugs), len(curated), pd.Series(
        [source[d] for d in curated]).value_counts().to_dict(), len(expanded), sorted(set(drugs) - set(curated))))

    #---- class ----
    atc = atc_codes(os.path.join(resources_dir, 'DrugBank.xml'), {v for v in n2d.values() if v})
    class_df = pd.DataFrame(class_table({d: n2d.get(d) for d in drugs}, atc, manual_class))
    print('classes:', class_df.stratum.value_counts().to_dict())


    #---- save ----
    outputs = {'drug_to_targs_gtopdb_primary_dict_092426.pkl': curated, 'drug_to_targs_drugbank_raw_092426.pkl': expanded,
               'drug_to_ATC_to_stratum_092426.tsv': class_df, 'drug_to_curated_source_092426.pkl': {d: source[d] for d in curated}}
    for fname, obj in outputs.items():
        path = os.path.join(args.out_dir, fname)
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)
    for fname, obj in outputs.items():
        path = os.path.join(args.out_dir, fname)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        if fname.endswith('.pkl'):
            pickle.dump(obj, open(path, 'wb'))
        else:
            obj.to_csv(path, sep='\t' if fname.endswith('.tsv') else ',', index=False)
        print('saved', path)


if __name__ == '__main__':
    main()
