"""
KEGG pathway sets for the distance vs pathway concordance check (distance_vs_kegg_concordance.py).

KEGG_2021_Human (Enrichr library, via gseapy) filtered with the KEGG BRITE pathway classification (br08901): pathways in Human
Diseases (disease-level maps such as "Pathways in cancer", which two cancer drugs share trivially), Drug Development, and the
Metabolism "Global and overview maps" are dropped, as are pathways missing from the classification. Pathways renamed, split or
retired since 2021 are matched to their current BRITE entry by KEGG map id (renamed_2021, retired_2021).

Out:
    data/KEGG_inputs/gene_to_kegg_pathways.pkl     {gene: set of filtered KEGG pathways}

Run: python kegg_pathway_sets.py

Options:
    --kegg_dir dir      KEGG_2021_Human.pkl and kegg_br08901.txt in dir instead of results/cache/ (downloaded there if missing)
    --out_dir dir       save the output in dir instead of data/KEGG_inputs/
    --overwrite         replace an output file that already exists (by default the script stops instead)
"""
import os, argparse, pickle, urllib.request

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

#KEGG_2021_Human names renamed / split / retired in the current BRITE tree, matched by KEGG map id (Enrichr merges split variants
#under one name; all variants share one category). Ketone bodies (00072) is no longer in the tree -> its former category.
renamed_2021 = {'autophagy': 'autophagy - animal', 'mitophagy': 'mitophagy - animal', 'lysosome': 'lysosome biogenesis',
                'phagosome': 'phagocytosis', 'cell adhesion molecules': 'cell adhesion molecule (cam) interaction',
                'fc gamma r-mediated phagocytosis': 'fc gamma r-mediated phagosome formation',
                'rna transport': 'nucleocytoplasmic transport', 'drug metabolism': 'drug metabolism - cytochrome p450',
                'glycosaminoglycan biosynthesis': 'glycosaminoglycan biosynthesis - heparan sulfate / heparin',
                'glycosphingolipid biosynthesis': 'glycosphingolipid biosynthesis - ganglio series',
                'porphyrin and chlorophyll metabolism': 'porphyrin metabolism',
                'd-glutamine and d-glutamate metabolism': 'd-amino acid metabolism',
                'chemical carcinogenesis': 'chemical carcinogenesis - dna adducts',
                'pathways of neurodegeneration': 'pathways of neurodegeneration - multiple diseases'}
retired_2021 = {'synthesis and degradation of ketone bodies': ('Metabolism', 'Lipid metabolism')}


def load_kegg_library(kegg_dir):
    """{pathway: genes} of KEGG_2021_Human"""
    path = os.path.join(kegg_dir, 'KEGG_2021_Human.pkl')
    if not os.path.exists(path):
        import gseapy    #only needed for the download
        pickle.dump(gseapy.get_library(name='KEGG_2021_Human', organism='Human'), open(path, 'wb'))
    return pickle.load(open(path, 'rb'))


def load_kegg_categories(kegg_dir):
    """{pathway name (lowercase): (category, subcategory)} from BRITE br08901"""
    path = os.path.join(kegg_dir, 'kegg_br08901.txt')
    if not os.path.exists(path):
        open(path, 'w').write(urllib.request.urlopen('https://rest.kegg.jp/get/br:br08901').read().decode())
    pathway_categories, category_a, category_b = {}, None, None
    for line in open(path):
        if line.startswith('A'):
            category_a = line[1:].strip()
        elif line.startswith('B'):
            category_b = line[1:].strip()
        elif line.startswith('C'):
            name = line[1:].strip().split(None, 1)[1].strip()    #drop the 5-digit map id
            pathway_categories[name.lower()] = (category_a, category_b)
    return pathway_categories


def filtered_pathways(kegg, pathway_categories):
    """pathways kept after the category filter, and the number dropped per reason"""
    keep, dropped = {}, {'Human Diseases': 0, 'Drug Development': 0, 'Global and overview maps': 0, 'not in BRITE': 0}
    for pathway, genes in kegg.items():
        cats = pathway_categories.get(renamed_2021.get(pathway.lower(), pathway.lower()), retired_2021.get(pathway.lower()))
        if cats is None:
            dropped['not in BRITE'] += 1
        elif cats[0] in ('Human Diseases', 'Drug Development'):
            dropped[cats[0]] += 1
        elif cats[1] == 'Global and overview maps':
            dropped['Global and overview maps'] += 1
        else:
            keep[pathway] = genes
    return keep, dropped


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--kegg_dir', metavar='dir', default=os.path.join(repo, 'results', 'cache'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'data', 'KEGG_inputs'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    out = os.path.join(args.out_dir, 'gene_to_kegg_pathways.pkl')
    if os.path.exists(out) and not args.overwrite:
        raise SystemExit('%s exists - pass --overwrite to replace it' % out)

    kegg = load_kegg_library(args.kegg_dir)
    keep, dropped = filtered_pathways(kegg, load_kegg_categories(args.kegg_dir))
    gene_to_pw = {}
    for pathway, genes in keep.items():
        for g in genes:
            gene_to_pw.setdefault(g, set()).add(pathway)
    print('KEGG_2021_Human: %d pathways -> %d kept (dropped: %s); %d genes' % (len(kegg), len(keep),
          ', '.join('%s %d' % (k, v) for k, v in dropped.items()), len(gene_to_pw)))
    os.makedirs(args.out_dir, exist_ok=True)
    pickle.dump(gene_to_pw, open(out, 'wb'))
    print('saved', out)


if __name__ == '__main__':
    main()
