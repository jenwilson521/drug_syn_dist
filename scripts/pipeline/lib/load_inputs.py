"""
Shared input readers: interactome, screen targets and drug target sets (from the mappings written by scripts/ch1/build_inputs/),
the screens' drug-pair tables with their single-drug response, and the target options shared by the pipeline scripts
(--screens, --targets, --expanded, --degree_matched_random).
"""
import os, pickle
import pandas as pd
from degree_matched_randomizations import degree_matched_pool

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
interactome_file = '0.5thr_filtered_PathFX_scored_interactome.txt'
dream_cell_lines = ['BT-474', 'BT-20', 'CAMA-1', 'MCF7', 'MDA-MB-157']
target_files = {'DREAM': [('DREAM_inputs', 'drug_to_targs_putative_dict_092126.pkl')],
                'ONeil': [('ONeil_inputs', 'drug_to_targs_gtopdb_primary_dict_092426.pkl')],
                'NCI_ALMANAC': [('NCI_ALMANAC_inputs', 'dbid_to_targs_gtopdb_primary_fallback_dict_092626.pkl')]}
expanded_files = {'DREAM': [('DREAM_inputs', 'drug_to_targs_challenge_dict_091926.pkl')],
                  'ONeil': [('ONeil_inputs', 'drug_to_targs_drugbank_raw_092426.pkl')]}


def dna_known_action_drugs(drugbank_df):
    """
        DrugBank IDs whose targets of known action are all non-protein ('No mapping', i.e. DNA): these drugs have no
        protein target of known action and are left out of the target mappings

        :param drugbank_df: resources/DrugBank022825.xlsx
    """
    known = drugbank_df[drugbank_df.known_action.astype(str).str.lower() == 'yes']
    return set(known.groupby('drugbank_id').gene_symbol.apply(lambda g: (g.astype(str) == 'No mapping').all()).loc[lambda x: x].index)


def read_interactome(data_dir):
    """interactome edge table and its nodes"""
    int_df = pd.read_csv(os.path.join(data_dir, interactome_file), sep='\t', na_filter=False)
    return int_df, set(int_df.protein1) | set(int_df.protein2)


def screen_targets(data_dir, screens, expanded, int_nodes):
    """interactome genes targeted in the chosen screens (GI: genes of the gene pairs), sorted"""
    targs = set()
    for s in screens:
        if s == 'GI':
            gi_df = pd.read_excel(os.path.join(data_dir, 'GI_inputs', 'Han_et_al_GI_Scores.xlsx'))
            targs |= {g for pair in gi_df.Gene_Pair for g in pair.split('__')}
            continue
        for sub, fname in target_files[s] + (expanded_files.get(s, []) if expanded else []):
            targs |= {t for v in pickle.load(open(os.path.join(data_dir, sub, fname), 'rb')).values() for t in v}
    return sorted(targs & int_nodes)


def screen_target_sets(data_dir, screens, expanded, int_nodes):
    """target sets of the screens' drugs (GI: single genes): {T1_T2_...: [T1, T2, ...]} (interactome genes, sorted)"""
    targ_sets = {}
    for s in screens:
        if s == 'GI':    #each gene is a set of size 1
            targ_sets.update({g: [g] for g in screen_targets(data_dir, ['GI'], False, int_nodes)})
            continue
        for sub, fname in target_files.get(s, []) + (expanded_files.get(s, []) if expanded else []):
            for v in pickle.load(open(os.path.join(data_dir, sub, fname), 'rb')).values():
                targs = sorted(set(v) & int_nodes)
                if targs:
                    targ_sets['_'.join(targs)] = targs
    return dict(sorted(targ_sets.items()))


def add_target_args(parser):
    """the target options shared by the pipeline scripts"""
    parser.add_argument('--screens', nargs='+', default=[], choices=['DREAM', 'ONeil', 'NCI_ALMANAC', 'GI'])
    parser.add_argument('--targets', metavar='gene', nargs='+', default=[])
    parser.add_argument('--expanded', action='store_true')
    parser.add_argument('--degree_matched_random', action='store_true')


def check_target_args(parser, args):
    """stop if no targets are chosen, or custom targets have no output folder"""
    if not args.screens and not args.targets:
        parser.error('give --screens, --targets, or both')
    if args.targets and not args.out_dir:
        parser.error('--targets needs --out_dir')


def target_label(args):
    """run label used for the default output folders, e.g. DREAM, ONeil_expanded, DREAM_with_degree_matched_random"""
    return '_'.join(args.screens + (['custom'] if args.targets else [])) + ('_expanded' if args.expanded else '') + \
        ('_with_degree_matched_random' if args.degree_matched_random else '')


def select_targets(args, int_df, int_nodes):
    """sorted targets chosen by the target options (genes outside the interactome reported and skipped)"""
    targs = screen_targets(args.data_dir, args.screens, args.expanded, int_nodes)
    if args.targets:
        genes = open(args.targets[0]).read().split() if len(args.targets) == 1 and os.path.isfile(args.targets[0]) else args.targets
        missing = sorted(set(genes) - int_nodes)
        if missing:
            print('not in the interactome, skipped:', missing)
        targs = sorted(set(targs) | (set(genes) & int_nodes))
    if args.degree_matched_random:
        pool = degree_matched_pool(args.data_dir, targs, int_df)
        print('real targets %d | degree-matched pool %d | together %d' % (len(targs), len(pool), len(set(targs) | set(pool))))
        targs = sorted(set(targs) | set(pool))
    return targs


def dream_drug_target_sets(data_dir):
    """{DREAM drug: its target-set key T1_T2_...}, the key used by the synergy and distance files (drugs without one left out)"""
    drug_to_targs = pickle.load(open(os.path.join(data_dir, 'DREAM_inputs', target_files['DREAM'][0][1]), 'rb'))
    drug_to_targset = {}
    for drug, targs in drug_to_targs.items():
        genes = sorted(t for t in targs if t != 'dna_and/or_rna')
        if genes:
            drug_to_targset[drug] = '_'.join(genes)
    return drug_to_targset


#the DREAM drugs with no protein target of their own, as map_drugs_to_targets_dream.py classes them
dream_cytotoxic_drugs = {'Azacytidine', 'CarboTaxol', 'Carboplatin', 'Gemcitabine'}


def dream_drug_pairs(data_dir, cell_lines=None):
    """
        one row per DREAM combination experiment (QA == 1) of the breast lines: cl, the two drugs (a, b), synergy (s), their
        target-set combination (combo), stratum (tt, ct or cc, from the drug classes), each drug's single-agent viability at
        the top tested dose and low_confidence (either drug's fit flat or its IC50 not reached). Drugs without a protein
        target are left out, as in the synergy file.

        Viabilities come from read_single_agent_data_dream.py, which writes the QA == 1 rows in file order: its rows line up
        with the synergy file's, which is checked here.
    """
    dream_dir = os.path.join(data_dir, 'DREAM_inputs')
    syn_df = pd.read_csv(os.path.join(dream_dir, 'OI_combinations_synergy_scores_final.txt'), sep='\t')
    syn_df = syn_df[syn_df.QA == 1].reset_index(drop=True).replace('Gemcitibine', 'Gemcitabine')
    fits = pd.read_csv(os.path.join(dream_dir, 'single_agent_fits.tsv'), sep='\t')
    if not (len(fits) == len(syn_df) and (fits.cell_line.values == syn_df.CELL_LINE.values).all()
            and (fits.drug_a.values == syn_df.COMPOUND_A.values).all() and (fits.drug_b.values == syn_df.COMPOUND_B.values).all()):
        raise ValueError('single_agent_fits.tsv does not line up with the synergy rows: rerun read_single_agent_data_dream.py')
    drug_to_targset = dream_drug_target_sets(data_dir)
    pairs = pd.DataFrame(dict(cl=syn_df.CELL_LINE.values, a=syn_df.COMPOUND_A.values, b=syn_df.COMPOUND_B.values,
                              s=syn_df.SYNERGY_SCORE.values, viability_a=fits.viability_top_a.values,
                              viability_b=fits.viability_top_b.values,
                              low_confidence=(fits.low_confidence_a | fits.low_confidence_b).values))
    pairs = pairs[pairs.cl.isin(cell_lines or dream_cell_lines)]
    pairs = pairs[pairs.a.isin(drug_to_targset) & pairs.b.isin(drug_to_targset)].reset_index(drop=True)
    pairs['combo'] = ['__'.join(sorted([drug_to_targset[a], drug_to_targset[b]])) for a, b in zip(pairs.a, pairs.b)]
    pairs['stratum'] = [stratum_of_classes[tuple(sorted(['cytotoxic' if d in dream_cytotoxic_drugs else 'targeted'
                                                         for d in (a, b)]))] for a, b in zip(pairs.a, pairs.b)]
    return pairs


#drugs whose only targets of known action are DNA (DrugBank rule), left out of the analysis
dna_rule_drugs = {'ONeil': ('CYCLOPHOSPHAMIDE',),
                  'NCI_ALMANAC': ('DB00531', 'DB01181', 'DB00428', 'DB00515', 'DB00851', 'DB00290', 'DB00970')}
#drug class per screen: file, the column holding the drug identifier
drug_class_files = {'ONeil': ('ONeil_inputs', 'drug_to_ATC_to_stratum_092426.tsv', 'drug_name'),
                    'NCI_ALMANAC': ('NCI_ALMANAC_inputs', 'drug_to_ATC_to_stratum.tsv', 'DBID')}
#the pair's stratum from its two drugs' classes ('other' whenever a drug is neither targeted nor cytotoxic)
stratum_of_classes = {('targeted', 'targeted'): 'tt', ('cytotoxic', 'targeted'): 'ct', ('cytotoxic', 'cytotoxic'): 'cc'}
#response at the highest single-agent concentration within this factor of the drug's top combination concentration
response_conc_tolerance = {'ONeil': 1.05, 'NCI_ALMANAC': 1.01}


def screen_drug_target_sets(data_dir, screen, int_nodes=None):
    """{drug: its target-set key T1_T2_...} for O'Neil or the NCI ALMANAC, DNA-rule drugs and non-interactome targets left out"""
    folder, file_name = target_files[screen][0]
    drug_to_targs = pickle.load(open(os.path.join(data_dir, folder, file_name), 'rb'))
    if int_nodes is None:
        int_nodes = read_interactome(data_dir)[1]
    drug_to_targset = {}
    for drug, targs in drug_to_targs.items():
        if drug in dna_rule_drugs[screen]:
            continue
        targs = targs if isinstance(targs, (list, tuple, set)) else str(targs).split('_')
        genes = sorted(t for t in targs if t != 'dna_and/or_rna' and t in int_nodes)
        if genes:
            drug_to_targset[drug] = '_'.join(genes)
    return drug_to_targset


def screen_drug_classes(data_dir, screen):
    """{drug: targeted, cytotoxic or other}, assigned by ATC code"""
    folder, file_name, id_column = drug_class_files[screen]
    classes = pd.read_csv(os.path.join(data_dir, folder, file_name), sep='\t')
    return classes.set_index(id_column).stratum.to_dict()


def screen_single_drug_response(data_dir, screen, per_site=False):
    """
        single-drug response of each (cell line, drug) at the drug's top combination concentration: O'Neil cell viability
        relative to the control in %, NCI ALMANAC percent growth (negative values = cell loss). Replicate measurements of a
        concentration are averaged by their median, and the reported concentration is the highest one tested as a single agent
        that does not exceed the drug's top combination concentration in that line (within response_conc_tolerance).

        :param per_site: NCI ALMANAC only - one row per screening site with that site's own top combination concentration,
            instead of pooling the sites as ComboScore does
        :return: site, cl, drug, response, conc
    """
    tolerance = response_conc_tolerance[screen]
    if screen == 'ONeil':
        response = pd.read_csv(os.path.join(data_dir, 'ONeil_inputs', 'single_agent_response.tsv'), sep='\t')
        response = response.rename(columns={'cell_line': 'cl'}).assign(response=lambda x: 100 * x.x_x0, site='pooled')
        group = ['site', 'cl', 'drug']
    else:
        response = pd.read_csv(os.path.join(data_dir, 'NCI_ALMANAC_inputs', 'single_agent_response.tsv'), sep='\t')
        response = response.rename(columns={'cell_line': 'cl', 'dbid': 'drug', 'percent_growth': 'response'})
        group = ['site', 'cl', 'drug'] if per_site else ['cl', 'drug']
        if not per_site:
            response = response.assign(site='pooled')
            #pooled: the top combination concentration over all sites, as ComboScore pools them
            response['combo_top_conc'] = response.groupby(group).combo_top_conc.transform('max')
    at_conc = response.groupby(group + ['conc']).agg(response=('response', 'median'),
                                                     combo_top_conc=('combo_top_conc', 'max')).reset_index()
    at_conc = at_conc[at_conc.conc <= at_conc.combo_top_conc * tolerance]
    at_conc = at_conc.loc[at_conc.groupby(group).conc.idxmax()]
    if 'site' not in at_conc:
        at_conc['site'] = 'pooled'
    return at_conc[['site', 'cl', 'drug', 'response', 'conc']].sort_values(['site', 'cl', 'drug']).reset_index(drop=True)


def screen_drug_pairs(data_dir, screen):
    """
        one row per O'Neil or NCI ALMANAC combination experiment: cl, tissue, the two drugs (a, b), synergy (s), their drug-class
        stratum (tt, ct, cc, other), their target-set combination (combo) and each drug's single-drug response. Drugs without an
        interactome target and combinations of two identical target sets are left out.
    """
    drug_to_targset = screen_drug_target_sets(data_dir, screen)
    if screen == 'ONeil':
        oneil_dir = os.path.join(data_dir, 'ONeil_inputs')
        synergy = pd.read_csv(os.path.join(oneil_dir, 'deepsynergy_labels_combenefit_loewe.csv'), index_col=0)
        synergy['a'] = synergy[['drug_a_name', 'drug_b_name']].min(axis=1)
        synergy['b'] = synergy[['drug_a_name', 'drug_b_name']].max(axis=1)
        pairs = synergy.groupby(['cell_line', 'a', 'b']).synergy.mean().reset_index()
        pairs = pairs.rename(columns={'cell_line': 'cl', 'synergy': 's'})
        tissues = pd.read_csv(os.path.join(oneil_dir, 'ONeil_cell_line_to_tissue.csv'))
        strip = lambda name: ''.join(c for c in str(name).upper() if c.isalnum())
        cl_to_tissue = dict(zip(tissues['Cell line'].map(strip), tissues.Indication))
        pairs['tissue'] = pairs.cl.map(lambda cl: cl_to_tissue.get(strip(cl)))
    else:
        almanac_dir = os.path.join(data_dir, 'NCI_ALMANAC_inputs')
        synergy = pickle.load(open(os.path.join(almanac_dir, 'almanac_pancancer_cl_to_dbidpair_comboscore9_092626.pkl'), 'rb'))
        pairs = pd.DataFrame([(cl, *pair.split('__'), s) for cl, x in synergy.items() for pair, s in x.items()],
                             columns=['cl', 'a', 'b', 's'])
        pairs['tissue'] = pairs.cl.map(pickle.load(open(os.path.join(almanac_dir, 'cl_to_tissue_102226.pkl'), 'rb')))
    drug_to_class = screen_drug_classes(data_dir, screen)
    pairs = pairs[pairs.a.isin(drug_to_targset) & pairs.b.isin(drug_to_targset)].copy()
    pairs['stratum'] = [stratum_of_classes.get(tuple(sorted([drug_to_class.get(a), drug_to_class.get(b)])), 'other')
                        for a, b in zip(pairs.a, pairs.b)]
    pairs['combo'] = ['__'.join(sorted([drug_to_targset[a], drug_to_targset[b]])) for a, b in zip(pairs.a, pairs.b)]
    pairs = pairs[[c.split('__')[0] != c.split('__')[1] for c in pairs.combo]].reset_index(drop=True)
    response = screen_single_drug_response(data_dir, screen)
    cl_drug_to_response = dict(zip(zip(response.cl, response.drug), response.response))
    pairs['viability_a'] = [cl_drug_to_response.get((cl, a)) for cl, a in zip(pairs.cl, pairs.a)]
    pairs['viability_b'] = [cl_drug_to_response.get((cl, b)) for cl, b in zip(pairs.cl, pairs.b)]
    return pairs
