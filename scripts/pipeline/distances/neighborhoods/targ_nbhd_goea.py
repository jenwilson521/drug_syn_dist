"""
GO enrichment (GOEA) of single-target neighborhoods: each target's PageRank-Nibble neighborhood (find_opt_prn_alpha.py) and
its first-neighbor neighborhood (target + interactome neighbors). Rows ordered by target, aspect, P, GO term.
Population = interactome genes with an NCBI Gene ID; GO annotations without propagation; Benjamini-Hochberg FDR across terms
within each neighborhood; terms with BH-corrected P <= 0.05 kept.
GO files (resources/GO/): go-basic.obo (release 2023-05-10), NCBI gene2go (downloaded 06/2023; human only),
0.5thr_PathFX_int_GeneSymbol2GeneID.csv (interactome gene symbol -> NCBI Gene ID).
Needs goatools (installed in /u/project/lune/ebozich/python_pkgs/goatools; added to the path below).

Targets are chosen with the same options as run_PageRank_Nibble.py, and the neighborhoods are read from that run's folder.

Out (out_dir):
    GOEA_PRN_opt_alpha.tsv       significant terms of every PageRank-Nibble neighborhood (one row per target x term)
    GOEA_first_neighbors.tsv     same for the first-neighbor neighborhoods

Run: python targ_nbhd_goea.py --screens DREAM
     python targ_nbhd_goea.py --targets ATR EGFR --nbhd_file file --out_dir dir

Options:
    --screens name [name ...]   targets of these screens: DREAM, ONeil, NCI_ALMANAC, GI
    --targets gene [gene ...]   these genes, typed or as a text file with one gene per line (needs --out_dir)
    --expanded                  also the expanded target mappings
    --degree_matched_random     also the degree-matched random pool of those targets
    --nbhd_file file            neighborhoods to test instead of results/neighborhoods/<label>/PRN_nbhd_opt_alpha.pkl
    --go_dir dir                read the GO files from dir instead of resources/GO/
    --data_dir dir              read inputs from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/neighborhoods/<label>/GOEA/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, sys, argparse, pickle
import pandas as pd

sys.path.insert(0, '/u/project/lune/ebozich/python_pkgs/goatools')
from goatools.obo_parser import GODag
from goatools.anno.genetogo_reader import Gene2GoReader
from goatools.goea.go_enrichment_ns import GOEnrichmentStudyNS

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lib'))
from load_inputs import add_target_args, check_target_args, target_label, select_targets, read_interactome

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
columns = ['target', 'go_term', 'aspect', 'p_bh', 'ratio_in_nbhd', 'ratio_in_interactome', 'depth', 'name', 'overlapping_proteins']


def load_goea(go_dir):
    """GOEA object over the interactome population, and the Gene ID -> symbol map"""
    sym2id_df = pd.read_csv(os.path.join(go_dir, '0.5thr_PathFX_int_GeneSymbol2GeneID.csv'))
    id2sym = {int(r.converted_alias): r.initial_alias for r in sym2id_df.itertuples() if r.converted_alias != 'None'}
    obodag = GODag(os.path.join(go_dir, 'go-basic.obo'))
    ns2assoc = Gene2GoReader(os.path.join(go_dir, 'gene2go'), taxids=[9606]).get_ns2assc()
    goeaobj = GOEnrichmentStudyNS(id2sym.keys(), ns2assoc, obodag, propagate_counts=False, alpha=0.05, methods=['fdr_bh'])
    return goeaobj, id2sym


def goea_rows(goeaobj, id2sym, targ, nbhd):
    """significant GO terms (BH-corrected P <= 0.05) of one neighborhood"""
    study_ids = [i for i, sym in id2sym.items() if sym in nbhd]
    rows = []
    for r in goeaobj.run_study(study_ids, prt=None):
        if r.p_fdr_bh <= 0.05:
            overlap = ','.join(sym for i, sym in id2sym.items() if i in r.study_items)
            rows.append([targ, r.GO, r.NS, r.p_fdr_bh, '%d/%d' % r.ratio_in_study, '%d/%d' % r.ratio_in_pop, r.depth, r.name, overlap])
    return rows


def main():
    parser = argparse.ArgumentParser()
    add_target_args(parser)
    parser.add_argument('--nbhd_file', metavar='file', default=None)
    parser.add_argument('--go_dir', metavar='dir', default=os.path.join(repo, 'resources', 'GO'))
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=None)
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    check_target_args(parser, args)
    label = target_label(args)
    nbhd_file = args.nbhd_file or os.path.join(repo, 'results', 'neighborhoods', label, 'PRN_nbhd_opt_alpha.pkl')
    out_dir = args.out_dir or os.path.join(repo, 'results', 'neighborhoods', label, 'GOEA')
    out = {k: os.path.join(out_dir, 'GOEA_%s.tsv' % k) for k in ('PRN_opt_alpha', 'first_neighbors')}
    for path in out.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)

    int_df, int_nodes = read_interactome(args.data_dir)
    targs = select_targets(args, int_df, int_nodes)

    prn = pickle.load(open(nbhd_file, 'rb'))
    no_nbhd = [t for t in targs if len(prn.get(t, [])) == 0]
    if no_nbhd:
        print('no PageRank-Nibble neighborhood in %s, skipped: %s' % (nbhd_file, no_nbhd))
    targs = [t for t in targs if t not in no_nbhd]
    neighbors = pd.concat([int_df[['protein1', 'protein2']], int_df[['protein2', 'protein1']].set_axis(['protein1', 'protein2'], axis=1)])
    neighbors = neighbors[neighbors.protein1.isin(targs)].groupby('protein1').protein2.apply(set)
    nbhds = {'PRN_opt_alpha': {t: set(prn[t]) for t in targs},
             'first_neighbors': {t: {t} | neighbors.get(t, set()) for t in targs}}
    print('%s | targets %d' % (label, len(targs)), flush=True)

    goeaobj, id2sym = load_goea(args.go_dir)
    os.makedirs(out_dir, exist_ok=True)
    for kind, nbhd_dict in nbhds.items():
        rows = []
        for i, t in enumerate(targs):
            rows += goea_rows(goeaobj, id2sym, t, nbhd_dict[t])
            print(kind, i, t, flush=True)
        #goatools orders terms with equal P differently between runs: sort for reproducible output
        goea_df = pd.DataFrame(rows, columns=columns)
        goea_df['order'] = goea_df.target.map({t: i for i, t in enumerate(targs)})
        goea_df = goea_df.sort_values(['order', 'aspect', 'p_bh', 'go_term']).drop(columns='order')
        goea_df.to_csv(out[kind], sep='\t', index=False)
        print('saved', out[kind])


if __name__ == '__main__':
    main()
