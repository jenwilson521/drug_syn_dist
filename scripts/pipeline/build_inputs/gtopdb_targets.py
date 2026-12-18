"""
GtoPdb (Guide to PHARMACOLOGY 2026.3) drug -> target lookup shared by the O'Neil and NCI ALMANAC mapping scripts.

Ligand match: the first of the drug's names that matches a GtoPdb ligand name / INN / synonym, else its InChIKey.
Rule: the human targets GtoPdb flags as primary, or all listed human targets when none is flagged.
Source: the downloadable tables ligands.csv and interactions.csv.
"""
import os, re
import pandas as pd

norm = lambda s: re.sub(r'[^a-z0-9]', '', str(s).lower())


def load_gtopdb(gtopdb_dir):
    """human interaction rows, {normalized ligand name / INN / synonym: {ligand IDs}}, {InChIKey: {ligand IDs}}"""
    lig_df = pd.read_csv(os.path.join(gtopdb_dir, 'ligands.csv'), skiprows=1, low_memory=False)
    inter_df = pd.read_csv(os.path.join(gtopdb_dir, 'interactions.csv'), skiprows=1, low_memory=False)
    inter_df = inter_df[inter_df['Target Species'] == 'Human'].copy()
    inter_df['prim'] = inter_df['Primary Target'].astype(str).str.lower() == 'true'
    name2lig, key2lig = {}, {}
    for name, inn, syns, key, lig_id in zip(lig_df['Name'], lig_df['INN'], lig_df['Synonyms'], lig_df['InChIKey'], lig_df['Ligand ID']):
        for n in [name, inn] + str(syns).split('|'):
            if isinstance(n, str) and n.strip() and n != 'nan':
                name2lig.setdefault(norm(re.sub(r'<[^>]+>', '', n)), set()).add(int(lig_id))
        if isinstance(key, str):
            key2lig.setdefault(key, set()).add(int(lig_id))
    return inter_df, name2lig, key2lig


def find_ligands(names, inchikey, name2lig, key2lig):
    """GtoPdb ligand IDs of the first name that matches, else of the InChIKey; empty set if GtoPdb has no entry"""
    for n in names:
        if name2lig.get(norm(n)):
            return name2lig[norm(n)]
    return key2lig.get(inchikey, set()) if isinstance(inchikey, str) else set()


def gtopdb_interactions(ligs, inter_df):
    """{target gene: flagged primary} for the ligands; None if GtoPdb has no human interaction data"""
    rows = inter_df[inter_df['Ligand ID'].isin(ligs)]
    gene_to_prim = {}
    for genes, prim in zip(rows['Target Gene Symbol'], rows.prim):
        for g in str(genes).split('|'):
            if g != 'nan':
                gene_to_prim[g] = gene_to_prim.get(g, False) or prim
    return gene_to_prim if gene_to_prim else None


def pick_targets(gene_to_prim):
    """(sorted primary targets, 'GtoPdb primary'), or (all targets, 'GtoPdb all (no primary)') when none is flagged"""
    primary = sorted(g for g, p in gene_to_prim.items() if p)
    return (primary, 'GtoPdb primary') if primary else (sorted(gene_to_prim), 'GtoPdb all (no primary)')
