"""
NCI ALMANAC drug -> target mapping (105 compounds, NSC IDs -> DrugBank IDs).

curated : GtoPdb targets (primary, else all; interactome genes only). Drugs without GtoPdb data fall back to their DrugBank targets.
          Only drugs with at least one DrugBank target in the interactome are mapped, except drugs whose DrugBank
          targets of known action are all DNA (79 mapped).
class   : targeted / cytotoxic / other from DrugBank ATC codes, set by hand for drugs without an informative code.

Out:
    data/NCI_ALMANAC_inputs/almanac_nc_to_dbid_092626.pkl                          {NSC: DrugBank ID}
    data/NCI_ALMANAC_inputs/dbid_to_targs_gtopdb_primary_fallback_dict_092626.pkl   (curated)
    data/NCI_ALMANAC_inputs/target_sources/almanac_dbid_to_targs_drugbank_raw.pkl   (DrugBank targets in the interactome, all 86 drugs)
    data/NCI_ALMANAC_inputs/drug_to_ATC_to_stratum.tsv                              (class)
    data/NCI_ALMANAC_inputs/dbid_to_curated_source_092626.pkl                       {DrugBank ID: GtoPdb primary | GtoPdb all (no primary) | DrugBank}

Run: python map_drugs_to_targets_almanac.py

Options:
    --out_dir dir   save the outputs in dir instead of data/NCI_ALMANAC_inputs/
    --overwrite     replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import pandas as pd
from gtopdb_targets import load_gtopdb, find_ligands, gtopdb_interactions, pick_targets
from drug_classes import atc_codes, class_table
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from load_inputs import dna_known_action_drugs

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

#NSC IDs whose names DrugBank does not resolve
manual_dbids = {'63878': 'DB00987', '138783': 'DB06769', '256439': 'DB01177', '702294': 'DB01196', '750690': 'DB01268',
                '707389': 'DB08871', '737754': 'DB06589', '753082': 'DB08881', '763371': 'DB08877'}
#drugs without an informative ATC code
manual_class = {'Megestrol acetate': ('targeted', 'no ATC in DrugBank XML; progestin, clinically L02AB01 (hormonal); not in GtoPdb'),
                'Lenalidomide': ('other', 'L04AX; cereblon modulator, immunomodulatory (myeloma-specific)'),
                'Raloxifene': ('targeted', 'G03XC01; SERM (same rule as tamoxifen/fulvestrant)'),
                'Celecoxib': ('other', 'COX-2 inhibitor (NSAID)'),
                'Pentostatin': ('cytotoxic', 'L01XX; purine antimetabolite (ADA inhibitor)'),
                'Mitotane': ('other', 'L01XX23; adrenolytic, mechanism not fully resolved'),
                'Tretinoin': ('targeted', 'L01XF01; retinoic acid receptor agonist (specific receptor, same rule as SERMs)'),
                'Hydroxyurea': ('cytotoxic', 'L01XX; ribonucleotide-reductase antimetabolite'),
                'Thalidomide': ('other', 'L04AX; cereblon modulator, immunomodulatory'),
                'Procarbazine': ('cytotoxic', 'L01XB methylhydrazine; DNA alkylating agent'),
                'Arsenic trioxide': ('other', 'L01XX27; mixed/unclear mechanism; not in GtoPdb'),
                'Estramustine': ('cytotoxic', 'L01XX; DNA alkylating (estradiol-nitrogen mustard)'),
                '7-ethyl-10-hydroxycamptothecin': ('cytotoxic', 'no ATC in DrugBank; SN-38 = active metabolite of irinotecan (L01CE02), topoisomerase I inhibitor; not in GtoPdb'),
                'Vismodegib': ('targeted', 'L01XJ01; SMO / hedgehog pathway inhibitor'),
                'Eribulin': ('cytotoxic', 'L01XX; microtubule inhibitor')}

def nsc_to_dbid(names_path, vocab_df):
    """NSC -> DrugBank ID: first of the NSC's compound names that matches a DrugBank common name / synonym, else manual_dbids"""
    nsc_names = {}
    for line in (l.strip() for l in open(names_path)):
        if '\t' in line:
            nsc, name = line.split('\t')
        elif '   ' in line:
            nsc, name = line.split('   ')
        elif '  ' in line:
            nsc, name = line.split('  ')
        elif ' ' in line:
            nsc = line.split(' ')[0]; name = line.replace(nsc + ' ', '')
        else:
            continue
        nsc_names.setdefault(nsc, []).append(name)
    syn2id = {}
    for dbid, cn, syns in zip(vocab_df['DrugBank ID'], vocab_df['Common name'], vocab_df['Synonyms']):
        syn2id[cn.lower()] = dbid
        if syns != 'none':
            for s in syns.split(' | '):
                syn2id[s.lower()] = dbid
    n2d = {}
    for nsc, names in nsc_names.items():
        for name in names:
            if name.lower() in syn2id:
                n2d[nsc] = syn2id[name.lower()]
                break
    n2d.update(manual_dbids)
    return n2d


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'data', 'NCI_ALMANAC_inputs'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    data_dir, resources_dir = os.path.join(repo, 'data'), os.path.join(repo, 'resources')
    almanac_dir = os.path.join(data_dir, 'NCI_ALMANAC_inputs')

    int_df = pd.read_csv(os.path.join(data_dir, '0.5thr_filtered_PathFX_scored_interactome.txt'), sep='\t', na_filter=False)
    int_nodes = set(int_df.protein1) | set(int_df.protein2)
    vocab_df = pd.read_csv(os.path.join(resources_dir, 'drugbank_vocabulary.csv')).fillna('none')
    n2d = nsc_to_dbid(os.path.join(almanac_dir, 'ComboCompoundNames_all.txt'), vocab_df)

    #---- DrugBank targets in the interactome ('No mapping' = DNA / RNA, dropped) ----
    drugbank_df = pd.read_excel(os.path.join(resources_dir, 'DrugBank022825.xlsx'))
    raw = {}
    for dbid in sorted(set(n2d.values())):
        rows = drugbank_df[(drugbank_df.drugbank_id == dbid) & (drugbank_df.category == 'target')]
        genes = sorted({g for s in rows.gene_symbol if s != 'No mapping' for g in s.split(',') if g in int_nodes})
        if genes:
            raw[dbid] = genes

    vocab = vocab_df.set_index('DrugBank ID')

    #---- class ----
    atc = atc_codes(os.path.join(resources_dir, 'DrugBank.xml'), set(raw))
    class_df = pd.DataFrame(class_table({vocab.loc[d, 'Common name']: d for d in raw}, atc, manual_class))
    print('classes:', class_df.stratum.value_counts().to_dict())

    #---- curated: GtoPdb (DrugBank common name, else synonyms, else InChIKey), else DrugBank ----
    inter_df, name2lig, key2lig = load_gtopdb(os.path.join(resources_dir, 'GtoPdb'))

    dna_known_action = dna_known_action_drugs(drugbank_df) & set(raw)
    print('DNA known action only:', sorted(dna_known_action))
    curated, source = {}, {}
    for dbid in raw:
        if dbid in dna_known_action:
            continue
        names = [vocab.loc[dbid, 'Common name']] + [s for s in vocab.loc[dbid, 'Synonyms'].split(' | ') if s != 'none']
        ligs = find_ligands(names, vocab.loc[dbid, 'Standard InChI Key'], name2lig, key2lig)
        gene_to_prim = gtopdb_interactions(ligs, inter_df) if ligs else None
        genes, rule = pick_targets(gene_to_prim) if gene_to_prim else ([], None)
        genes = [g for g in genes if g in int_nodes]
        curated[dbid], source[dbid] = (genes, rule) if genes else (raw[dbid], 'DrugBank')
    print('NSCs %d -> DrugBank IDs %d | with a DrugBank target in the interactome %d | mapped %d | curated source %s' % (
        len(n2d), len(set(n2d.values())), len(raw), len(curated), pd.Series(source).value_counts().to_dict()))

    #---- save ----
    outputs = {'almanac_nc_to_dbid_092626.pkl': n2d, 'dbid_to_targs_gtopdb_primary_fallback_dict_092626.pkl': curated,
               os.path.join('target_sources', 'almanac_dbid_to_targs_drugbank_raw.pkl'): raw, 'drug_to_ATC_to_stratum.tsv': class_df,
               'dbid_to_curated_source_092626.pkl': source}
    for fname in outputs:
        if os.path.exists(os.path.join(args.out_dir, fname)) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % os.path.join(args.out_dir, fname))
    os.makedirs(os.path.join(args.out_dir, 'target_sources'), exist_ok=True)
    for fname, obj in outputs.items():
        path = os.path.join(args.out_dir, fname)
        if fname.endswith('.pkl'):
            pickle.dump(obj, open(path, 'wb'))
        else:
            obj.to_csv(path, sep='\t', index=False)
        print('saved', path)

if __name__ == '__main__':
    main()
