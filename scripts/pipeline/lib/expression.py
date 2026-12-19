"""
Per-cell-line gene expression calls and expression filtering of drug target sets, shared by the figure analyses and chapter 2.

Expression comes from the DepMap table OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv (log2(TPM + 1), default entry per
model), which is kept in data/depmap_expression/ rather than in version control; pass expression_file to use another copy.
A gene counts as expressed in a cell line when
    zfpkm   its zFPKM >= -3 (Hart et al. 2013 BMC Genomics): log2 TPM centered on the density peak of the active genes, with the
            sd taken from the half-Gaussian to its right, so the threshold adapts to each sample's distribution
    tpm1    its TPM >= 1 (the Human Protein Atlas calls below 1 nTPM 'not detected') - the sensitivity threshold
Genes with no expression data count as expressed, and so does every gene of a cell line with no expression profile: neither is
evidence of absence. A ligand drug is judged by its receptors, since the ligand itself is added to the culture.
"""
import os
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
depmap_expression_file = os.path.join(repo, 'data', 'depmap_expression',
                                      'OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv')
dream_depmap_ids = {'BT-20': 'ACH-000536', 'BT-474': 'ACH-000927', 'CAMA-1': 'ACH-000783',
                    'MCF7': 'ACH-000019', 'MDA-MB-157': 'ACH-000621'}       # checked against Cellosaurus 2026-09-22
receptor_of = {'TNFSF10': ['TNFRSF10A', 'TNFRSF10B']}                       # TRAIL is added to the culture: judge its receptors


def expressed_genes(cl_to_depmap, expression_file=depmap_expression_file, threshold='zfpkm'):
    """
        the genes called expressed in each cell line

        :param cl_to_depmap: {cell line: DepMap model id}; lines without a profile are left out and stay unfiltered
        :param threshold: 'zfpkm' (zFPKM >= -3) or 'tpm1' (TPM >= 1)
        :return: {cell line: set of expressed genes}, the genes the table covers
    """
    expr_df = pd.read_csv(expression_file, usecols=lambda c: c in ('ModelID', 'IsDefaultEntryForModel') or '(' in c)
    expr_df = expr_df[(expr_df.IsDefaultEntryForModel == 'Yes') & expr_df.ModelID.isin([m for m in cl_to_depmap.values() if m])]
    expr_df = expr_df.set_index('ModelID').drop(columns='IsDefaultEntryForModel')
    expr_df.columns = [c.split(' (')[0] for c in expr_df.columns]           # 'TP53 (7157)' -> 'TP53'
    tpm = 2 ** expr_df.T.groupby(level=0).max().T - 1                       # back to TPM, one column per gene symbol
    expressed = {}
    for cl, model_id in cl_to_depmap.items():
        if model_id not in tpm.index:
            continue
        gene_tpm = tpm.loc[model_id]
        if threshold == 'tpm1':
            expressed[cl] = set(gene_tpm.index[gene_tpm >= 1])
            continue
        log_tpm = np.log2(gene_tpm[gene_tpm > 0])
        grid = np.linspace(log_tpm.min(), log_tpm.max(), 2000)
        peak = grid[np.argmax(gaussian_kde(log_tpm)(grid))]                 # the active genes' mode
        sd = (log_tpm[log_tpm > peak].mean() - peak) * np.sqrt(np.pi / 2)   # sd of the half-Gaussian above the peak
        expressed[cl] = set(log_tpm.index[(log_tpm - peak) / sd >= -3])
    return expressed, set(tpm.columns)


def is_expressed(gene, cl, expressed, genes_with_data):
    """is the gene (a ligand's receptors) expressed in that line? genes without data and lines without a profile count as yes"""
    if cl not in expressed:
        return True
    return any(g in expressed[cl] or g not in genes_with_data for g in receptor_of.get(gene, [gene]))


def filter_target_sets(drug_to_targets, cl, expressed, genes_with_data, trim=False):
    """
        target sets of one cell line: a drug with no expressed target is dropped, as it has nothing to act on there

        :param drug_to_targets: {drug: [targets]} (non-protein targets are left out)
        :param trim: also trim each kept drug's set to its expressed targets
        :return: {drug: [targets]}
    """
    filtered = {}
    for drug, targets in drug_to_targets.items():
        protein_targets = [t for t in targets if t != 'dna_and/or_rna']
        expressed_targets = [t for t in protein_targets if is_expressed(t, cl, expressed, genes_with_data)]
        if expressed_targets:
            filtered[drug] = expressed_targets if trim else protein_targets
    return filtered
