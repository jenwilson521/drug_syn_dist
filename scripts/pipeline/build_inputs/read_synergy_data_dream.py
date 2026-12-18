"""
DREAM synergy per (cell line, target-set combination). Run map_drugs_to_targets_dream.py first.

Reads OI_combinations_synergy_scores_final.txt (QA == 1 rows), replaces each drug with its curated target set, and averages
synergy over drug pairs that share a (cell line, target-set combination).

Out:
    data/DREAM_inputs/cl_to_targsetcombo_to_syn_putative_dict_092126.pkl   {cell line: {target-set combination: mean synergy}}

Run: python read_synergy_data_dream.py

Options:
    --targets_dir dir   read the target mapping from dir instead of data/DREAM_inputs/
    --out_dir dir       save the output in dir instead of data/DREAM_inputs/
    --overwrite         replace an output file that already exists (by default the script stops instead)
"""
import os, argparse, pickle
from collections import defaultdict
import numpy as np
import pandas as pd

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
cell_lines = ['BT-474', 'BT-20', 'CAMA-1', 'MCF7', 'MDA-MB-157']


def targset_key(targs):
    genes = sorted(t for t in targs if t != 'dna_and/or_rna')
    return '_'.join(genes) if genes else None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--targets_dir', metavar='dir', default=None, help='folder holding the target mapping (default: data_dir/DREAM_inputs)')
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'data', 'DREAM_inputs'))
    parser.add_argument('--overwrite', action='store_true', help='replace existing output files')
    args = parser.parse_args()
    dream_dir = os.path.join(args.data_dir, 'DREAM_inputs')
    targets_dir = args.targets_dir or dream_dir

    drug_to_targs = pickle.load(open(os.path.join(targets_dir, 'drug_to_targs_putative_dict_092126.pkl'), 'rb'))
    drug_to_targset = {d: targset_key(t) for d, t in drug_to_targs.items() if targset_key(t)}

    syn_df = pd.read_csv(os.path.join(dream_dir, 'OI_combinations_synergy_scores_final.txt'), sep='\t')
    syn_df = syn_df[syn_df.QA == 1].reset_index(drop=True).replace('Gemcitibine', 'Gemcitabine')

    vals = defaultdict(lambda: defaultdict(list))
    for cl in cell_lines:
        cl_df = syn_df[syn_df.CELL_LINE == cl]
        for drug_a, drug_b, s in zip(cl_df.COMPOUND_A, cl_df.COMPOUND_B, cl_df.SYNERGY_SCORE):
            ts_a, ts_b = drug_to_targset.get(drug_a), drug_to_targset.get(drug_b)
            if ts_a and ts_b:
                vals[cl]['__'.join(sorted([ts_a, ts_b]))].append(s)
    cl_to_targsetcombo_to_syn = {cl: {combo: np.mean(v) for combo, v in combos.items()} for cl, combos in vals.items()}

    for cl in cell_lines:
        combos = cl_to_targsetcombo_to_syn.get(cl, {})
        print('%-10s %4d target-set combinations (%3d synergistic)' % (cl, len(combos), sum(v > 0 for v in combos.values())))

    os.makedirs(args.out_dir, exist_ok=True)
    path = os.path.join(args.out_dir, 'cl_to_targsetcombo_to_syn_putative_dict_092126.pkl')
    if os.path.exists(path) and not args.overwrite:
        raise SystemExit('%s exists - pass --overwrite to replace it' % path)
    pickle.dump(cl_to_targsetcombo_to_syn, open(path, 'wb'))
    print('saved', path)


if __name__ == '__main__':
    main()
