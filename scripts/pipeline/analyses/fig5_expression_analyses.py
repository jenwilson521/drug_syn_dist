"""
Figure 5C: does it help to keep only the targets a cell line expresses? Target sets are made cell-line-specific and the
association is recomputed, so each combination keeps only the targets its own line expresses.

Filtering runs per (line, drug) and removes a target only when it is MEASURED and below the threshold, since neither a gene
without data nor a line without an expression profile is evidence of absence. It splits into two steps, kept apart because
they do different things:
    removed   a drug x line whose targets are none of them expressed drops out, every other set unchanged
    filtered  the drugs that remain keep only their expressed targets (removed + trimming)
Lines without expression data are out of every variant, so the three variants are compared on the same lines, and a pair
whose two sets coincide after filtering has no distance and drops.

expression_points: the association under each variant with its step differences, and what filtering did to each
    (line, drug) - unchanged, trimmed, or removed.

expression_null: is the gain the expressed targets, or would removing any targets do? In each randomization every
    unexpressed target of a line is replaced by a random EXPRESSED target of that line's kept drugs, matched on degree bin
    and on how many drugs carry it, and removed from every drug carrying it. A gene is only taken when removing it leaves
    every kept drug of the line with a target, and the match relaxes to frequency alone, then to any gene, when no
    candidate passes. Reported against the unfiltered association, two-sided and +1 corrected, with the paired bootstrap
    of filtered minus unfiltered beside it. --exclude_tissue repeats it with one tissue held out.

decomposition: which drugs carry the trimming step. The association with only one drug's targets filtered and with every
    drug but that one filtered, and the per-drug contribution measured from the unfiltered baseline.

removed_targets: the targets filtering removed, per affected drug, for the supplementary table. Genes are listed by how
    many lines lost them and alphabetically within a count, where the published table left ties in an arbitrary order.

Out (out_dir):
    expression_points.csv       threshold, screen, metric, rho / CI / n per variant, the three step differences with CIs
    expression_categories.csv   threshold, screen, cl, drug, n_all, n_expressed, category
    expression_null_summary<s>.csv  screen, threshold, metric, rho per variant, delta_filtered, null delta mean / sd /
                                CI, z, P one- and two-sided, draw and unit counts
    expression_null_draws<s>.csv     screen, threshold, draw, n_units, one column per direction
    expression_null_boot_draws<s>.csv  screen, threshold, draw, filtered minus unfiltered per direction
    decomposition.csv           screen, variant, drug, n_units, one column per direction
    removed_targets.csv         screen, drug, targets, lines tested / trimmed / without an expressed target, removed
                                targets with the number of lines
    <s> = _tpm1 when the threshold is not zFPKM, _loto_<tissue> when a tissue is held out

Run: python fig5_expression_analyses.py --sections expression_points

Options:
    --sections name [name ...]  expression_points, expression_null, decomposition, removed_targets (default all)
    --screens name [name ...]   DREAM, ONeil (default both)
    --thresholds name [name ...]  expression_points runs each of zfpkm, tpm1 (default both)
    --threshold name            the threshold of the other three sections (default zfpkm)
    --exclude_tissue name       expression_null only: hold out one O'Neil tissue, as the Indication column spells it
    --B n                       randomizations of the null, and resamples of the other sections (default 1000)
    --B_boot n                  resamples of the null's paired bootstrap (default 1000)
    --seed n                    one seed for every section, instead of the per-section seeds used for the paper
    --alphaD x                  restart probability of the diffusion profiles (default 0.75, the reference)
    --expression_file file      DepMap expression table, instead of the copy in project space
    --profile_dir dir           single-gene diffusion profiles, instead of the screen's pool store
    --nbhd_file file            neighborhood store, instead of the screen's pool store
    --dist_dir dir              screen distances, read only to build the pair table
    --data_dir dir              read the screen files from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/figure5/
    --overwrite                 replace an output file that already exists
"""
import os, sys, json, argparse
import numpy as np, pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'lib'))
from stats import ci, drug_level_bootstrap
from expression import expressed_genes, is_expressed, dream_depmap_ids, depmap_expression_file
from load_inputs import read_interactome, dream_drug_target_sets, screen_drug_target_sets
from distances import diffusion_metrics, load_set_distances, pool_store_paths, set_key, two_sets
from fig5_analyses import screen_names, tt_pairs

repo = os.path.dirname(os.path.dirname(os.path.dirname(here)))
section_names = ['expression_points', 'expression_null', 'decomposition', 'removed_targets']
#the seed each section ran with for the paper (the null draws its randomizations and its resamples separately)
section_seeds = {'expression_points': 31, 'expression_null': (7, 31), 'decomposition': None, 'removed_targets': None}
reference = 'T2_to_N1@0.75'
degree_bin_edges = [11, 26, 51, 101, 201]
oneil_depmap_file = 'ONeil_inputs/oneil_cell_line_to_depmap_id_092426.json'
oneil_tissue_file = 'ONeil_inputs/ONeil_cell_line_to_tissue.csv'


def distance_engine(args, screen):
    """the screen's engine, from its pool store unless another store is named"""
    nbhd_file, profile_dir = pool_store_paths(repo, screen)
    return load_set_distances(args.data_dir, args.nbhd_file or nbhd_file, args.profile_dir or profile_dir, args.alphaD)


def metric_names(alphaD):
    """the six directions at one restart probability, named as the stored distances are"""
    return ['%s@%s' % (direction, alphaD) for direction in diffusion_metrics]


def depmap_ids(args, screen):
    """{cell line: DepMap model id} of the screen's lines that have one"""
    if screen == 'DREAM':
        return dream_depmap_ids
    ids = json.load(open(os.path.join(args.data_dir, oneil_depmap_file)))
    return {line: model for line, model in ids.items() if model}


def target_sets_of_drug(args, screen, int_nodes):
    """{drug: its targets}, the curated sets the rest of the paper uses"""
    keys = (dream_drug_target_sets(args.data_dir) if screen == 'DREAM'
            else screen_drug_target_sets(args.data_dir, screen, int_nodes))
    return {drug: key.split('_') for drug, key in keys.items()}


def with_combos(pairs, sets_a, sets_b):
    """the pair table keyed by the two per-row target sets, pairs of identical sets dropped"""
    pairs = pairs.copy()
    pairs['combo'] = ['__'.join(sorted([set_key(a), set_key(b)])) for a, b in zip(sets_a, sets_b)]
    return pairs[pairs.combo.map(two_sets)].reset_index(drop=True)


def with_distances(calc, pairs, metrics, alphaD):
    """the pair table with the six distances of its combinations"""
    pairs = pairs.reset_index(drop=True).copy()
    distance_of = {}
    for combo in pairs.combo.unique():
        set_a, set_b = [side.split('_') for side in combo.split('__')]
        distance_of[combo] = calc.calc_diffusion_dist(set_a, set_b)
    for direction, metric in zip(diffusion_metrics, metrics):
        pairs[metric] = pairs.combo.map(lambda c: distance_of[c][direction])
    calc.profile_cache.clear(), calc.nbhd_cache.clear()      # the filtered sets would fill them
    return pairs


def correlations(calc, pairs, metrics, alphaD):
    """the pooled association of one variant, over its synergistic units"""
    with_dist = with_distances(calc, pairs, metrics, alphaD)
    return drug_level_bootstrap(with_dist, metrics).correlations(np.ones(len(with_dist)), 'pos')


def expression_setup(args, screen, threshold, pairs=None):
    """
        the screen's lines that have expression data, with the full and the expressed target sets of each (line, drug)

        :return: pairs on those lines, {(line, drug): targets}, the expressed ones, and the pairs whose two drugs each
                 keep a target
    """
    expressed, genes_with_data = expressed_genes(depmap_ids(args, screen), args.expression_file, threshold)
    if pairs is None:
        pairs = tt_pairs(args.data_dir, screen, os.path.join(args.dist_dir, screen,
                                                             'multi_targ_38_dist_metric_dicts.pkl'))
    pairs = pairs[pairs.cl.isin(list(expressed))].reset_index(drop=True)
    int_nodes = read_interactome(args.data_dir)[1]
    targets_of_drug = target_sets_of_drug(args, screen, int_nodes)
    full = {(line, drug): list(targets_of_drug[drug])
            for line, drug in set(zip(pairs.cl, pairs.a)) | set(zip(pairs.cl, pairs.b))}
    kept_targets = {unit: [t for t in targets if is_expressed(t, unit[0], expressed, genes_with_data)]
                    for unit, targets in full.items()}
    both_keep = np.array([bool(kept_targets[(line, a)]) and bool(kept_targets[(line, b)])
                          for line, a, b in zip(pairs.cl, pairs.a, pairs.b)])
    return pairs, full, kept_targets, pairs[both_keep].reset_index(drop=True)


def variant_pairs(pairs, sets_of_unit):
    """one variant's pair table: each row keyed by its two drugs' sets in that variant"""
    return with_combos(pairs, [sets_of_unit[(line, a)] for line, a in zip(pairs.cl, pairs.a)],
                       [sets_of_unit[(line, b)] for line, b in zip(pairs.cl, pairs.b)])


def shared_drug_draws(variants, rng, n_draws):
    """
        the same drug resample applied to every variant

        The variants hold different combinations, so each has its own pair table, but a resample has to draw the drugs
        once and weight all three tables with it for their differences to be paired.
    """
    drugs = sorted(set(variants['unfiltered'].a) | set(variants['unfiltered'].b))
    index_of = {drug: i for i, drug in enumerate(drugs)}
    pair_index = {name: (table.a.map(index_of).values, table.b.map(index_of).values)
                  for name, table in variants.items()}
    for _ in range(n_draws):
        drawn = np.bincount(rng.integers(0, len(drugs), len(drugs)), minlength=len(drugs)).astype(float)
        yield {name: drawn[a_index] * drawn[b_index] for name, (a_index, b_index) in pair_index.items()}


def filtering_categories(screen, threshold, full, kept_targets):
    """what filtering did to each (line, drug)"""
    rows = []
    for (line, drug), targets in sorted(full.items()):
        kept = kept_targets[(line, drug)]
        rows.append(dict(threshold=threshold, screen=screen, cl=line, drug=drug, n_all=len(targets),
                         n_expressed=len(kept),
                         category='removed' if not kept else ('trimmed' if len(kept) < len(targets) else 'unchanged')))
    return rows


def expression_points(args, screen, calc, threshold, rng):
    """the association under each variant, with the difference each filtering step makes"""
    metrics = metric_names(args.alphaD)
    pairs, full, kept_targets, kept_pairs = expression_setup(args, screen, threshold)
    variants = {'unfiltered': variant_pairs(pairs, full), 'removed': variant_pairs(kept_pairs, full),
                'filtered': variant_pairs(kept_pairs, kept_targets)}
    variants = {name: with_distances(calc, table, metrics, args.alphaD) for name, table in variants.items()}
    bootstraps = {name: drug_level_bootstrap(table, metrics) for name, table in variants.items()}
    observed = {name: bootstraps[name].correlations(np.ones(len(variants[name])), 'pos') for name in variants}
    resampled = {name: [] for name in variants}
    for weights in shared_drug_draws(variants, rng, args.B):
        for name in variants:
            resampled[name].append(bootstraps[name].correlations(weights[name], 'pos'))
    rows = []
    for metric in metrics:
        of_variant = {name: np.array([r[metric] for r in resampled[name]]) for name in variants}
        row = dict(threshold=threshold, screen=screen, metric=metric)
        for name in variants:
            row.update({'rho_' + name: observed[name][metric], 'lo_' + name: ci(of_variant[name])[0],
                        'hi_' + name: ci(of_variant[name])[1], 'n_' + name: observed[name]['n']})
        for later, earlier in (('removed', 'unfiltered'), ('filtered', 'removed'), ('filtered', 'unfiltered')):
            name = '%s_minus_%s' % (later, earlier)
            difference = of_variant[later] - of_variant[earlier]
            row.update({name: observed[later][metric] - observed[earlier][metric],
                        name + '_lo': ci(difference)[0], name + '_hi': ci(difference)[1]})
        rows.append(row)
    shown = [r for r in rows if r['metric'] == reference][0]
    print('expression_points %-6s %-5s unfiltered %+.3f (n %d) | removed %+.3f (n %d) | filtered %+.3f (n %d)'
          % (screen, threshold, shown['rho_unfiltered'], shown['n_unfiltered'], shown['rho_removed'],
             shown['n_removed'], shown['rho_filtered'], shown['n_filtered']), flush=True)
    return {'expression_points': rows,
            'expression_categories': filtering_categories(screen, threshold, full, kept_targets)}


def gene_matched_removal(calc, line_setup, full, rng):
    """
        one randomization: per line, a random expressed gene stands in for each unexpressed one

        Each substitute is matched on degree bin and on how many of the line's kept drugs carry it, is taken only when
        removing it leaves every one of those drugs a target, and is then removed from every drug carrying it. The match
        relaxes to frequency alone and then to any gene when nothing passes, which the counts record.
    """
    randomized, relaxation, matched = dict(full), {'exact': 0, 'freq_only': 0, 'any': 0, 'unmatched': 0}, []
    for line, (drugs, frequency, unexpressed, candidates) in line_setup.items():
        pool, removed = list(candidates), set()
        carriers = {gene: [d for d in drugs if gene in full[(line, d)]] for gene in pool}
        leaves_a_target = lambda gene: all(any(other not in removed and other != gene and other in calc.node_to_idx
                                               for other in full[(line, drug)]) for drug in carriers[gene])
        degree_bin = lambda gene: int(np.digitize(calc.interactome.degree.get(gene, 0), degree_bin_edges))
        frequency_bin = lambda gene: min(frequency[gene], 3)
        picked = []
        for gene in unexpressed:
            for level, matches in (('exact', lambda t: degree_bin(t) == degree_bin(gene)
                                    and frequency_bin(t) == frequency_bin(gene)),
                                   ('freq_only', lambda t: frequency_bin(t) == frequency_bin(gene)),
                                   ('any', lambda t: True)):
                allowed = [t for t in pool if matches(t) and leaves_a_target(t)]
                if allowed:
                    pick = allowed[rng.integers(len(allowed))]
                    picked.append(pick), removed.add(pick), pool.remove(pick)
                    relaxation[level] += 1
                    break
            else:
                relaxation['unmatched'] += 1
        for drug in drugs:
            randomized[(line, drug)] = [t for t in full[(line, drug)] if t not in removed]
        degree = lambda genes: np.median([calc.interactome.degree.get(g, 0) for g in genes]) if len(genes) else np.nan
        carried_by = lambda genes: np.mean([frequency[g] for g in genes]) if len(genes) else np.nan
        matched.append(dict(cl=line, degree_real=degree(unexpressed), degree_null=degree(picked),
                            carried_real=carried_by(unexpressed), carried_null=carried_by(picked)))
    return randomized, relaxation, matched


def expression_null(args, screen, calc, threshold, rng_null, rng_boot):
    """the filtering gain against removing gene-matched expressed targets instead"""
    metrics = metric_names(args.alphaD)
    pairs = None
    if args.exclude_tissue:
        tissues = pd.read_csv(os.path.join(args.data_dir, oneil_tissue_file))
        spelled = lambda name: str(name).upper().replace('-', '').replace(' ', '')
        held_out = {spelled(line) for line in tissues[tissues['Indication'] == args.exclude_tissue]['Cell line']}
        pairs = tt_pairs(args.data_dir, screen, os.path.join(args.dist_dir, screen,
                                                             'multi_targ_38_dist_metric_dicts.pkl'))
        keep = ~pairs.cl.map(spelled).isin(held_out)
        assert (~keep).sum() > 0, 'no %s line to hold out' % args.exclude_tissue
        print('expression_null holding out %s (%d lines, %d pairs)'
              % (args.exclude_tissue, pairs[~keep].cl.nunique(), (~keep).sum()), flush=True)
        pairs = pairs[keep].reset_index(drop=True)
    pairs, full, kept_targets, kept_pairs = expression_setup(args, screen, threshold, pairs)
    unfiltered = correlations(calc, variant_pairs(pairs, full), metrics, args.alphaD)
    filtered = correlations(calc, variant_pairs(kept_pairs, kept_targets), metrics, args.alphaD)
    drop_only = correlations(calc, variant_pairs(kept_pairs, full), metrics, args.alphaD)
    trimmed = {unit: len(full[unit]) - len(kept) for unit, kept in kept_targets.items()
               if kept and len(kept) < len(full[unit])}
    print('expression_null %-6s %-5s lines %d | drug x lines trimmed %d (targets removed %d) | unfiltered %+.3f (n %d) | drop-only %+.3f | filtered %+.3f (n %d)'
          % (screen, threshold, pairs.cl.nunique(), len(trimmed), sum(trimmed.values()), unfiltered[reference],
             unfiltered['n'], drop_only[reference], filtered[reference], filtered['n']), flush=True)
    #the paired bootstrap of filtered minus unfiltered, both variants weighted by the same drug resample
    paired = {'unfiltered': with_distances(calc, variant_pairs(pairs, full), metrics, args.alphaD),
              'filtered': with_distances(calc, variant_pairs(kept_pairs, kept_targets), metrics, args.alphaD)}
    paired_bootstrap = {name: drug_level_bootstrap(table, metrics) for name, table in paired.items()}
    boot_rows = []
    for draw, weights in enumerate(shared_drug_draws(paired, rng_boot, args.B_boot)):
        of_variant = {name: paired_bootstrap[name].correlations(weights[name], 'pos') for name in paired}
        boot_rows.append(dict(screen=screen, threshold=threshold, draw=draw,
                              **{m: of_variant['filtered'][m] - of_variant['unfiltered'][m] for m in metrics}))
    #per line: its kept drugs, how many of them carry each target, the unexpressed targets and the expressed candidates
    line_setup = {}
    for line in sorted(kept_pairs.cl.unique()):
        of_line = kept_pairs[kept_pairs.cl == line]
        drugs = sorted(set(of_line.a) | set(of_line.b))
        frequency = pd.Series([t for drug in drugs for t in full[(line, drug)]]).value_counts()
        unexpressed = sorted({t for drug in drugs for t in full[(line, drug)]
                              if t not in kept_targets[(line, drug)]})
        line_setup[line] = (drugs, frequency, unexpressed,
                            sorted(t for t in frequency.index if t not in unexpressed))
    draw_rows, relaxations, matches = [], [], []
    for draw in range(args.B):
        randomized, relaxation, matched = gene_matched_removal(calc, line_setup, full, rng_null)
        of_draw = correlations(calc, variant_pairs(kept_pairs, randomized), metrics, args.alphaD)
        draw_rows.append(dict(screen=screen, threshold=threshold, draw=draw, n_units=of_draw['n'],
                              **{m: of_draw[m] for m in metrics}))
        relaxations.append(relaxation), matches.extend(matched)
        if (draw + 1) % 50 == 0:
            print('  %s draw %d / %d' % (screen, draw + 1, args.B), flush=True)
    counted = {level: sum(r[level] for r in relaxations) for level in relaxations[0]}
    matched = pd.DataFrame(matches)
    print('  gene-matched null %s: genes matched exact %d / degree relaxed %d / any %d / unmatched %d | median degree real %.0f vs null %.0f; mean drugs per gene real %.2f vs null %.2f'
          % (screen, counted['exact'], counted['freq_only'], counted['any'], counted['unmatched'],
             matched.degree_real.median(), matched.degree_null.median(), matched.carried_real.mean(),
             matched.carried_null.mean()), flush=True)
    of_draws = pd.DataFrame(draw_rows)
    rows = []
    for metric in metrics:
        null = of_draws[metric].values - unfiltered[metric]
        observed = filtered[metric] - unfiltered[metric]
        p_lower = (1 + np.sum(null <= observed)) / (len(null) + 1)
        p_upper = (1 + np.sum(null >= observed)) / (len(null) + 1)
        rows.append(dict(screen=screen, threshold=threshold, metric=metric, rho_unfiltered=unfiltered[metric],
                         rho_drop_only=drop_only[metric], rho_filtered=filtered[metric], delta_filtered=observed,
                         null_delta_mean=null.mean(), null_delta_sd=null.std(),
                         null_delta_lo=np.percentile(null, 2.5), null_delta_hi=np.percentile(null, 97.5),
                         z=(observed - null.mean()) / null.std(), p_one_sided=p_lower,
                         p_two_sided=min(1, 2 * min(p_lower, p_upper)), n_draws=len(null),
                         n_units_unfiltered=unfiltered['n'], n_units_filtered=filtered['n'],
                         n_units_null_median=int(of_draws.n_units.median())))
    return {'expression_null_summary': rows, 'expression_null_draws': draw_rows,
            'expression_null_boot_draws': boot_rows}


def decomposition(args, screen, calc, threshold):
    """which drugs carry the trimming step"""
    metrics = metric_names(args.alphaD)
    pairs, full, kept_targets, kept_pairs = expression_setup(args, screen, threshold)
    rows = []

    def association(sets_of, table=None):
        table = kept_pairs if table is None else table
        return correlations(calc, with_combos(table, [sets_of(line, a) for line, a in zip(table.cl, table.a)],
                                              [sets_of(line, b) for line, b in zip(table.cl, table.b)]),
                            metrics, args.alphaD)

    def record(variant, values, drug=''):
        rows.append(dict(screen=screen, variant=variant, drug=drug, n_units=values['n'],
                         **{m: values[m] for m in metrics}))

    all_targets = lambda line, drug: full[(line, drug)]
    expressed_only = lambda line, drug: kept_targets[(line, drug)]
    unfiltered = association(all_targets, pairs)
    drop_only, filtered = association(all_targets), association(expressed_only)
    record('unfiltered', unfiltered), record('drop-only', drop_only)
    record('filtered (all trimmed drugs)', filtered)
    trimmed_drugs = sorted({drug for (line, drug), kept in kept_targets.items()
                            if kept and len(kept) < len(full[(line, drug)])})
    print('decomposition %-6s unfiltered %+.3f | drop-only %+.3f | filtered %+.3f | trimmed drugs %d'
          % (screen, unfiltered[reference], drop_only[reference], filtered[reference], len(trimmed_drugs)), flush=True)
    for only in trimmed_drugs:
        record('ONLY d', association(lambda line, drug: kept_targets[(line, drug)] if drug == only
                                     else full[(line, drug)]), only)
        record('ALL BUT d', association(lambda line, drug: full[(line, drug)] if drug == only
                                        else kept_targets[(line, drug)]), only)
    #each affected drug's own contribution, measured from the unfiltered baseline: only that drug is filtered, and its
    #lines without an expressed target drop with it
    affected = sorted({drug for (line, drug), kept in kept_targets.items() if len(kept) < len(full[(line, drug)])})
    for only in affected:
        keeps_its_lines = np.array([not ((a == only and not kept_targets[(line, a)])
                                         or (b == only and not kept_targets[(line, b)]))
                                    for line, a, b in zip(pairs.cl, pairs.a, pairs.b)])
        record('ONLY d, from unfiltered',
               association(lambda line, drug: kept_targets[(line, drug)] if drug == only else full[(line, drug)],
                           pairs[keeps_its_lines].reset_index(drop=True)), only)
    print('decomposition %-6s from unfiltered, %d affected drugs' % (screen, len(affected)), flush=True)
    return {'decomposition': rows}


def removed_targets(args, screen, calc, threshold):
    """the targets filtering removed, per affected drug"""
    pairs, full, kept_targets, kept_pairs = expression_setup(args, screen, threshold)
    of_drug = {}
    for (line, drug), targets in full.items():
        of_drug.setdefault(drug, []).append((line, targets, kept_targets[(line, drug)]))
    rows = []
    for drug, lines in sorted(of_drug.items()):
        n_trimmed = sum(1 for _, targets, kept in lines if kept and len(kept) < len(targets))
        n_removed = sum(1 for _, targets, kept in lines if not kept)
        if not (n_trimmed or n_removed):
            continue
        removed = pd.Series([t for _, targets, kept in lines for t in targets if t not in kept]).value_counts()
        removed = removed.sort_index().sort_values(ascending=False, kind='mergesort')   # alphabetical within equal counts
        rows.append(dict(screen=screen, drug=drug, targets=';'.join(sorted(set(lines[0][1]))),
                         n_lines_tested=len(lines), n_lines_trimmed=n_trimmed,
                         n_lines_no_expressed_target=n_removed,
                         removed_targets_lines='; '.join('%s (%d)' % (t, n) for t, n in removed.items())))
    print('removed_targets %-6s %d affected drugs' % (screen, len(rows)), flush=True)
    return {'removed_targets': rows}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--screens', metavar='name', nargs='+', choices=screen_names, default=screen_names)
    parser.add_argument('--thresholds', metavar='name', nargs='+', default=['zfpkm', 'tpm1'])
    parser.add_argument('--threshold', metavar='name', default='zfpkm')
    parser.add_argument('--exclude_tissue', metavar='name', default='')
    parser.add_argument('--B', metavar='n', type=int, default=1000)
    parser.add_argument('--B_boot', metavar='n', type=int, default=1000)
    parser.add_argument('--seed', metavar='n', type=int, default=None)
    parser.add_argument('--alphaD', metavar='x', type=float, default=0.75)
    parser.add_argument('--expression_file', metavar='file', default=depmap_expression_file)
    parser.add_argument('--profile_dir', metavar='dir', default=None)
    parser.add_argument('--nbhd_file', metavar='file', default=None)
    parser.add_argument('--dist_dir', metavar='dir', default=os.path.join(repo, 'results', 'distances'))
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure5'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    #the null's files carry the threshold and the held-out tissue, since each run is one of a set
    suffix = ('' if args.threshold == 'zfpkm' else '_' + args.threshold) \
        + ('_loto_' + args.exclude_tissue.lower() if args.exclude_tissue else '')
    named = lambda name: name + (suffix if name.startswith('expression_null') else '')
    rows, engine_of_screen = {}, {}
    for section in args.sections:
        seed = section_seeds[section] if args.seed is None else args.seed
        for screen in args.screens:
            if screen not in engine_of_screen:
                engine_of_screen[screen] = distance_engine(args, screen)
            calc = engine_of_screen[screen]
            #a generator per screen, as the paper ran these (one job per screen)
            generators = [np.random.default_rng(s) for s in (seed if isinstance(seed, tuple) else (seed,))
                          ] if seed is not None else []
            if section == 'expression_points':
                produced = {}
                for threshold in args.thresholds:
                    for name, section_rows in expression_points(args, screen, calc, threshold,
                                                                np.random.default_rng(seed)).items():
                        produced.setdefault(name, []).extend(section_rows)
            elif section == 'expression_null':
                produced = expression_null(args, screen, calc, args.threshold, *generators)
            else:
                produced = globals()[section](args, screen, calc, args.threshold)
            for name, section_rows in produced.items():
                rows.setdefault(name, []).extend(section_rows)
    os.makedirs(args.out_dir, exist_ok=True)
    for name, section_rows in rows.items():
        path = os.path.join(args.out_dir, named(name) + '.csv')
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)
        pd.DataFrame(section_rows).to_csv(path, index=False)
        print('saved', path, flush=True)


if __name__ == '__main__':
    main()
