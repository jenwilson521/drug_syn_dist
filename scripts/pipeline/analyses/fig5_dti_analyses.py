"""
Figure 5A-B: does the drug-target annotation carry the association? Curated target sets against the expanded annotation each
screen started from, on the same drug pairs.

    DREAM : curated putative targets against the challenge-distributed annotation, whose family-level labels are mapped to
            every member of the family
    O'Neil: GtoPdb primary targets with a DrugBank fallback against the raw DrugBank target rows

Units are targeted x targeted DRUG PAIRS (line, pair) rather than target-set combinations, since the combinations regroup
differently under the two annotations, and drugs need targets under both. A pair whose two target sets coincide under an
annotation has no distance and is dropped. Target sets are restricted to interactome genes before a drug is called changed,
so a target the interactome does not carry cannot make a set look trimmed. A changed drug's curated set is either smaller
(trimmed) or not (corrected: targets added or replaced).

dti_source: rho under each annotation and their difference, over all pairs and over the changed pairs, for the reference
    direction and the two shortest paths, with the per-drug target sets.

trimming_null: is the gain the curated targets, or would dropping any targets do? Against a baseline that keeps the curated
    sets only of the corrected drugs, each trimmed drug keeps a random subset of its expanded targets of curated size.

replacement_null: is the gain of the corrected drugs specific to the targets curation put there? Each curated target is
    replaced by a random protein of the same degree bin.

combined_null: one null for the whole expanded to curated comparison, corrected drugs randomized as in replacement_null and
    trimmed drugs as in trimming_null.

target_identity_partial: does the distance carry anything beyond which target sets a combination holds, i.e. beyond some
    target sets simply synergizing with any partner? A set's propensity is the mean synergy percentile of its OTHER
    combinations in the same line, so a combination's own synergy never enters its control, and the covariate is the two
    sets' propensities. Reported as the correlation with and without that control. This section reads stored distances
    rather than recomputing them, and so needs neither the profiles nor the neighborhoods.

The nulls randomize at the drug level, so a drug carries the same random set in every line, and they use the degree bins and
substitution rules of the main degree-matched randomizations. Their P values are two-sided and +1 corrected.

Out (out_dir):
    dti_source.csv            screen, units, metric, rho_curated / rho_expanded + CIs, difference + CI, p_curated_stronger
    dti_source_drugs.csv      screen, drug, curated, expanded, n_curated, n_expanded, jaccard, changed,
                              in_analyzed_combination (a drug in no synergistic unit moves no analyzed distance,
                              so the figures' trimmed / corrected counts leave it out)
    dti_source_draws.csv      screen, units, resample, difference in the reference direction
    <null>.csv                screen, units, n_pairs, rho per annotation, observed_delta, null_mean / lo / hi, P
    <null>_draws.csv          screen, units, draw, null_delta
    target_identity_partial.csv  screen, metric, rho_dist_syn, rho_prop_syn, rho_dist_prop, partial_rho,
                              partial_minus_raw, each with its CI, n_units

Run: python fig5_dti_analyses.py --sections dti_source

Options:
    --sections name [name ...]  dti_source, trimming_null, replacement_null, combined_null,
                                target_identity_partial (default all)
    --screens name [name ...]   DREAM, ONeil (default both; replacement_null is O'Neil unless a screen is named)
    --B n                       bootstrap resamples (default 1000)
    --draws n                   randomizations per null (default 10000, as the paper ran them)
    --seed n                    one seed for every section, instead of the per-section seeds used for the paper
    --alphaD x                  restart probability of the diffusion profiles (default 0.75, the reference)
    --metrics name [name ...]   metrics target_identity_partial reports (default the reference)
    --profile_dir dir           single-gene diffusion profiles, instead of the screen's pool store in
                                results/diffusion_profiles/<screen>_with_degree_matched_random/
    --nbhd_file file            neighborhood store, instead of the screen's pool store
    --data_dir dir              read the screen files from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/figure5/
    --overwrite                 replace an output file that already exists
"""
import os, sys, pickle, argparse
import numpy as np, pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'lib'))
from stats import ci, wrank, wcorr, drug_level_bootstrap
from distances import load_set_distances, pool_store_paths, set_key, two_sets
import degree_matched_randomizations as randomizations
from fig5_analyses import reference, screen_names, tt_pairs

repo = os.path.dirname(os.path.dirname(os.path.dirname(here)))
section_names = ['dti_source', 'trimming_null', 'replacement_null', 'combined_null', 'target_identity_partial']
#the seed each section ran with for the paper (the nulls draw the resamples and the randomizations from separate generators)
section_seeds = {'dti_source': 17, 'trimming_null': (17, 23), 'replacement_null': 29, 'combined_null': 31,
                 'target_identity_partial': 0}
#the DTI sections ran as one job over both screens, so their generator is drawn on across the screens; the identity
#partial ran as a job per screen, so its generator restarts
per_screen_generator = {'target_identity_partial'}
metrics = ['T2_to_N1', 'ASP_nbhd', 'ASP_targs']
#the two annotations of each screen, curated first
target_files = {'DREAM': ('putative (curated)', 'DREAM_inputs/drug_to_targs_putative_dict_092126.pkl',
                          'challenge (expanded)', 'DREAM_inputs/drug_to_targs_challenge_dict_091926.pkl'),
                'ONeil': ('GtoPdb (curated)', 'ONeil_inputs/drug_to_targs_gtopdb_primary_dict_092426.pkl',
                          'raw DrugBank (expanded)', 'ONeil_inputs/drug_to_targs_drugbank_raw_092426.pkl')}
#the synergy dict of the screen's main run, whose in-network targets join the druggable proteins in the degree bins
main_synergy_files = {'DREAM': 'DREAM_inputs/cl_to_targsetcombo_to_syn_putative_dict_092126.pkl',
                      'ONeil': 'ONeil_inputs/cl_to_targsetcombo_to_syn_gtopdb_all_dict_093026.pkl'}
druggable_file = 'druggable_proteins_in_PathFX_0.5thr_int_db_022825.pkl'



def distance_engine(args, screen):
    """the screen's engine, from its pool store unless another store is named"""
    nbhd_file, profile_dir = pool_store_paths(repo, screen)
    return load_set_distances(args.data_dir, args.nbhd_file or nbhd_file, args.profile_dir or profile_dir, args.alphaD)


def combo_distances(calc, combo, with_asp=False):
    """the distances of one combination key, the reference direction and on request the two shortest paths"""
    set_a, set_b = [side.split('_') for side in combo.split('__')]
    values = {'T2_to_N1': calc.calc_diffusion_dist(set_a, set_b)['T2_to_N1']}
    if with_asp:
        values['ASP_nbhd'] = calc.calc_asp_dist(set_a, set_b)
        values['ASP_targs'] = calc.calc_asp_targ_dist(set_a, set_b)
    return values


def annotations(args, screen, calc):
    """both target dictionaries of the screen, restricted to interactome genes"""
    in_network = lambda targets: sorted(t for t in targets if t != 'dna_and/or_rna' and t in calc.node_to_idx)
    read = lambda name: {str(drug): in_network(targets if isinstance(targets, (list, tuple, set))
                                               else str(targets).split('_'))
                         for drug, targets in pickle.load(open(os.path.join(args.data_dir, name), 'rb')).items()}
    curated_label, curated_file, expanded_label, expanded_file = target_files[screen]
    curated, expanded = read(curated_file), read(expanded_file)
    if screen == 'ONeil':                                           # the pair table spells the drugs in upper case
        curated = {str(d).upper(): v for d, v in curated.items()}
        expanded = {str(d).upper(): v for d, v in expanded.items()}
    return curated_label, curated, expanded_label, expanded


def dti_pairs(args, screen, calc):
    """
        the screen's targeted x targeted drug pairs under both annotations

        Kept: pairs of drugs that have targets under both, whose two target sets differ under both (a pair of identical
        sets has no distance).
    """
    curated_label, curated, expanded_label, expanded = annotations(args, screen, calc)
    pairs = tt_pairs(args.data_dir, screen, os.path.join(args.dist_dir, screen,
                                                         'multi_targ_38_dist_metric_dicts.pkl')).copy()
    name = (lambda drug: str(drug).upper()) if screen == 'ONeil' else str
    pairs['A'], pairs['B'] = pairs.a.map(name), pairs.b.map(name)
    has_both = lambda drug: bool(curated.get(drug)) and bool(expanded.get(drug))
    pairs = pairs[pairs.A.map(has_both) & pairs.B.map(has_both)].reset_index(drop=True)
    for which, mapping in (('curated', curated), ('expanded', expanded)):
        pairs['combo_' + which] = ['__'.join(sorted([set_key(mapping[x]), set_key(mapping[y])]))
                                   for x, y in zip(pairs.A, pairs.B)]
    pairs = pairs[pairs.combo_curated.map(two_sets) & pairs.combo_expanded.map(two_sets)].reset_index(drop=True)
    pairs['pair'] = np.arange(len(pairs))
    return pairs, curated_label, curated, expanded_label, expanded


def changed_drugs(pairs, curated, expanded):
    """the drugs curation changed, split into the corrected ones (set not smaller) and the trimmed ones"""
    drugs = sorted(set(pairs.A) | set(pairs.B))
    changed = {d for d in drugs if sorted(curated[d]) != sorted(expanded[d])}
    corrected = sorted(d for d in changed if len(curated[d]) >= len(expanded[d]))
    return drugs, changed, corrected, sorted(changed - set(corrected))


def degree_bins(args, screen, calc):
    """the degree bins and their members, as the main degree-matched randomizations build them"""
    synergy = pickle.load(open(os.path.join(args.data_dir, main_synergy_files[screen]), 'rb'))
    real = {t for cl in synergy for combo in synergy[cl] for side in combo.split('__') for t in side.split('_')}
    druggable = pickle.load(open(os.path.join(args.data_dir, druggable_file), 'rb'))
    degrees = pd.DataFrame(list(dict(calc.interactome.degree).items()), columns=['protein', 'degree'])
    degrees = randomizations.build_min_pool_bins(degrees[degrees.protein.isin(list(real) + list(druggable))])
    bin_of = dict(zip(degrees.protein, degrees.degree_bin))
    members = degrees.groupby('degree_bin').protein.apply(list).to_dict()
    assert all(t in calc.prn_nbhd_dict and t in calc.targ_dp_dict for t in bin_of), \
        'a bin protein has no cached profile or neighborhood'
    return bin_of, members


def random_substitutes(target_sets, bin_of, members, rng):
    """one protein of the same degree bin per target, distinct, never the target itself or one of its co-targets"""
    targets = sorted({t for targets in target_sets.values() for t in targets if t in bin_of})
    co_targets = {t: {x for targets in target_sets.values() if t in targets for x in targets} for t in targets}
    used, substitute = set(), {}
    for target in rng.permutation(targets):
        allowed = [x for x in members[bin_of[target]] if x not in used and x not in co_targets[target]]
        substitute[target] = allowed[rng.integers(len(allowed))]
        used.add(substitute[target])
    return substitute


def pair_bootstrap(pairs, columns):
    """the paired drug-level bootstrap on (line, drug pair) units, since the combinations regroup under each annotation"""
    return drug_level_bootstrap(pairs, columns, unit=('cl', 'pair'))


def dti_source(args, screen, calc, rng):
    """rho under each annotation, over all pairs and over the changed ones, and the per-drug target sets"""
    pairs, curated_label, curated, expanded_label, expanded = dti_pairs(args, screen, calc)
    distance_of = {combo: combo_distances(calc, combo, with_asp=True)
                   for combo in set(pairs.combo_curated) | set(pairs.combo_expanded)}
    for which in ('curated', 'expanded'):
        for metric in metrics:
            pairs['%s|%s' % (which, metric)] = pairs['combo_' + which].map(lambda c: distance_of[c][metric])
    drugs, changed, corrected, trimmed = changed_drugs(pairs, curated, expanded)
    pairs['changed'] = pairs.A.isin(changed) | pairs.B.isin(changed)
    print('dti_source %s: tt pairs %d (synergistic %d) | drugs %d, changed %d (corrected %s) | pairs with a changed drug %.0f%%'
          % (screen, len(pairs), (pairs.s >= 0).sum(), len(drugs), len(changed), corrected,
             100 * pairs.changed.mean()), flush=True)
    #a drug in no synergistic unit cannot move an analyzed distance, so the panels' trimmed / corrected counts leave it out
    synergistic = pairs[pairs.groupby(['cl', 'combo']).s.transform('mean') >= 0]
    analyzed = set(synergistic.A) | set(synergistic.B)
    drug_rows = [dict(screen=screen, drug=drug, curated=';'.join(sorted(curated[drug])),
                      expanded=';'.join(sorted(expanded[drug])), n_curated=len(curated[drug]),
                      n_expanded=len(expanded[drug]),
                      jaccard=len(set(curated[drug]) & set(expanded[drug])) / len(set(curated[drug]) | set(expanded[drug])),
                      changed=drug in changed, in_analyzed_combination=drug in analyzed) for drug in drugs]
    bootstrap = pair_bootstrap(pairs, ['%s|%s' % (w, m) for w in ('curated', 'expanded') for m in metrics])
    subsets = {'all pairs': np.ones(len(pairs), bool), 'changed pairs only': pairs.changed.values}
    observed = {name: bootstrap.correlations(mask.astype(float), 'pos') for name, mask in subsets.items()}
    resampled = {name: [] for name in subsets}
    for counts in bootstrap.draws(rng, args.B):
        for name, mask in subsets.items():
            resampled[name].append(bootstrap.correlations(counts * mask, 'pos'))
    rows, draw_rows = [], []
    for name in subsets:
        for metric in metrics:
            of_curated = np.array([r['curated|' + metric] for r in resampled[name]])
            of_expanded = np.array([r['expanded|' + metric] for r in resampled[name]])
            difference = of_curated - of_expanded
            rows.append(dict(screen=screen, units=name, metric=metric, curated=curated_label, expanded=expanded_label,
                             rho_curated=observed[name]['curated|' + metric], lo_c=ci(of_curated)[0],
                             hi_c=ci(of_curated)[1], rho_expanded=observed[name]['expanded|' + metric],
                             lo_e=ci(of_expanded)[0], hi_e=ci(of_expanded)[1],
                             difference=observed[name]['curated|' + metric] - observed[name]['expanded|' + metric],
                             difference_lo=ci(difference)[0], difference_hi=ci(difference)[1],
                             p_curated_stronger=np.mean(difference < 0), n_pairs=observed[name]['n'],
                             n_drugs=len(drugs), n_changed_drugs=len(changed)))
        draw_rows += [dict(screen=screen, units=name, resample=i,
                           difference=r['curated|' + metrics[0]] - r['expanded|' + metrics[0]])
                      for i, r in enumerate(resampled[name])]
    return {'dti_source': rows, 'dti_source_drugs': drug_rows, 'dti_source_draws': draw_rows}


def null_distribution(args, calc, pairs, mask, baseline_column, random_annotation):
    """rho(random annotation) - rho(baseline) in each randomization, on the pairs the randomization leaves usable"""
    deltas, randomized = [], pairs.copy()
    for draw in range(args.draws):
        random_of_drug = random_annotation()
        combos = ['__'.join(sorted([set_key(random_of_drug[x]), set_key(random_of_drug[y])]))
                  for x, y in zip(randomized.A, randomized.B)]
        usable = np.array([two_sets(combo) for combo in combos])
        randomized['random|T2_to_N1'] = [combo_distances(calc, combo)['T2_to_N1'] if ok else 0.0
                                         for combo, ok in zip(combos, usable)]
        rho = pair_bootstrap(randomized, ['random|T2_to_N1', baseline_column]) \
            .correlations((mask & usable).astype(float), 'pos')
        deltas.append(rho['random|T2_to_N1'] - rho[baseline_column])
        calc.profile_cache.clear(), calc.nbhd_cache.clear()      # the random sets would fill them
        if (draw + 1) % 100 == 0:
            print('  draw %d' % (draw + 1), flush=True)
    return np.array(deltas)


def null_row(observed, null, **fields):
    """the two-sided, +1 corrected P of an observed difference against its null, as the figures report it"""
    p_lower = (1 + np.sum(null <= observed)) / (len(null) + 1)
    p_upper = (1 + np.sum(null >= observed)) / (len(null) + 1)
    return dict(observed_delta=observed, null_mean=null.mean(), null_lo=np.percentile(null, 2.5),
                null_hi=np.percentile(null, 97.5), p_lower=p_lower, p_upper=p_upper,
                p_two_sided=min(1, 2 * min(p_lower, p_upper)), n_draws=len(null), **fields)


def baseline_annotation(pairs, curated, expanded, corrected):
    """the annotation that keeps the curated sets only of the corrected drugs, and the pairs it leaves usable"""
    baseline = {drug: (curated[drug] if drug in corrected else expanded[drug])
                for drug in sorted(set(pairs.A) | set(pairs.B))}
    pairs = pairs.copy()
    pairs['combo_baseline'] = ['__'.join(sorted([set_key(baseline[x]), set_key(baseline[y])]))
                               for x, y in zip(pairs.A, pairs.B)]
    return baseline, pairs[pairs.combo_baseline.map(two_sets)].reset_index(drop=True)


def trimming_null(args, screen, calc, rng, rng_random):
    """would dropping any targets do what curation's trimming did?"""
    pairs, curated_label, curated, expanded_label, expanded = dti_pairs(args, screen, calc)
    drugs, changed, corrected, trimmed = changed_drugs(pairs, curated, expanded)
    baseline, pairs = baseline_annotation(pairs, curated, expanded, corrected)
    distance_of = {combo: combo_distances(calc, combo)['T2_to_N1'] for combo in
                   set(pairs.combo_curated) | set(pairs.combo_expanded) | set(pairs.combo_baseline)}
    for which in ('curated', 'expanded', 'baseline'):
        pairs[which + '|T2_to_N1'] = pairs['combo_' + which].map(distance_of)
    subsets = {'trimmed pairs': (pairs.A.isin(trimmed) | pairs.B.isin(trimmed)).values,
               'changed pairs': (pairs.A.isin(changed) | pairs.B.isin(changed)).values}
    print('trimming_null %s: changed %d drugs, corrected %s, trimmed %d | pairs: trimmed %d, changed %d'
          % (screen, len(changed), corrected, len(trimmed), subsets['trimmed pairs'].sum(),
             subsets['changed pairs'].sum()), flush=True)
    bootstrap = pair_bootstrap(pairs, ['%s|T2_to_N1' % w for w in ('curated', 'expanded', 'baseline')])
    observed = {name: bootstrap.correlations(mask.astype(float), 'pos') for name, mask in subsets.items()}
    resampled = {name: [] for name in subsets}
    for counts in bootstrap.draws(rng, args.B):
        for name, mask in subsets.items():
            resampled[name].append(bootstrap.correlations(counts * mask, 'pos'))
    #each trimmed drug keeps a random subset of its expanded targets of curated size; the rest keep the baseline
    in_network = {drug: [t for t in expanded[drug] if t in calc.node_to_idx] for drug in trimmed}
    random_annotation = lambda: {
        drug: (sorted(rng_random.choice(in_network[drug], size=min(len(curated[drug]), len(in_network[drug])),
                                        replace=False)) if drug in trimmed and in_network[drug] else baseline[drug])
        for drug in drugs}
    rows, draw_rows = [], []
    for name, mask in subsets.items():
        null = null_distribution(args, calc, pairs, mask, 'baseline|T2_to_N1', random_annotation)
        of = lambda which: observed[name][which + '|T2_to_N1']
        difference = lambda a, b: np.array([r[a + '|T2_to_N1'] - r[b + '|T2_to_N1'] for r in resampled[name]])
        curated_minus_baseline = of('curated') - of('baseline')
        of_baseline = np.array([r['baseline|T2_to_N1'] for r in resampled[name]])
        rows.append(null_row(curated_minus_baseline, null, screen=screen, units=name, n_pairs=observed[name]['n'],
                             corrected=';'.join(corrected), n_trimmed_drugs=len(trimmed),
                             rho_expanded=of('expanded'), rho_baseline=of('baseline'), rho_curated=of('curated'),
                             lo_b=ci(of_baseline)[0], hi_b=ci(of_baseline)[1],
                             cb_lo=ci(difference('curated', 'baseline'))[0],
                             cb_hi=ci(difference('curated', 'baseline'))[1],
                             baseline_minus_expanded=of('baseline') - of('expanded'),
                             be_lo=ci(difference('baseline', 'expanded'))[0],
                             be_hi=ci(difference('baseline', 'expanded'))[1],
                             curated_minus_expanded=of('curated') - of('expanded'),
                             ce_lo=ci(difference('curated', 'expanded'))[0],
                             ce_hi=ci(difference('curated', 'expanded'))[1]))
        draw_rows += [dict(screen=screen, units=name, draw=i, null_delta=v) for i, v in enumerate(null)]
        print('  %s | %s (n %d): expanded %+.3f | baseline %+.3f | curated %+.3f || curated - baseline %+.3f vs null %+.3f, P = %.3f'
              % (screen, name, observed[name]['n'], of('expanded'), of('baseline'), of('curated'),
                 curated_minus_baseline, null.mean(), rows[-1]['p_lower']), flush=True)
    return {'trimming_null': rows, 'trimming_null_draws': draw_rows}


def replacement_null(args, screen, calc, rng_random):
    """is the gain of the corrected drugs specific to the targets curation put there?"""
    pairs, curated_label, curated, expanded_label, expanded = dti_pairs(args, screen, calc)
    drugs, changed, corrected, trimmed = changed_drugs(pairs, curated, expanded)
    baseline, pairs = baseline_annotation(pairs, curated, expanded, corrected)
    distance_of = {combo: combo_distances(calc, combo)['T2_to_N1']
                   for combo in set(pairs.combo_expanded) | set(pairs.combo_baseline)}
    for which in ('expanded', 'baseline'):
        pairs[which + '|T2_to_N1'] = pairs['combo_' + which].map(distance_of)
    mask = (pairs.A.isin(changed) | pairs.B.isin(changed)).values
    rho = pair_bootstrap(pairs, ['baseline|T2_to_N1', 'expanded|T2_to_N1']).correlations(mask.astype(float), 'pos')
    observed = rho['baseline|T2_to_N1'] - rho['expanded|T2_to_N1']
    print('replacement_null %s: added or replaced drugs %s | changed pairs %d | observed delta %+.3f'
          % (screen, corrected, rho['n'], observed), flush=True)
    bin_of, members = degree_bins(args, screen, calc)
    mappings = set()

    def random_annotation():
        substitute = random_substitutes({d: curated[d] for d in corrected}, bin_of, members, rng_random)
        mappings.add(tuple(sorted(substitute.items())))
        return {**expanded, **{d: sorted(substitute.get(t, t) for t in curated[d]) for d in corrected}}

    null = null_distribution(args, calc, pairs, mask, 'expanded|T2_to_N1', random_annotation)
    row = null_row(observed, null, screen=screen, units='changed pairs', n_pairs=rho['n'],
                   n_distinct_mappings=len(mappings), added_replaced=';'.join(corrected),
                   rho_expanded=rho['expanded|T2_to_N1'], rho_baseline=rho['baseline|T2_to_N1'])
    print('  %s: observed %+.3f vs random replacement %+.3f [%+.3f, %+.3f], P two-sided = %.3f'
          % (screen, observed, null.mean(), row['null_lo'], row['null_hi'], row['p_two_sided']), flush=True)
    return {'replacement_null': [row],
            'replacement_null_draws': [dict(screen=screen, units='changed pairs', draw=i, null_delta=v)
                                       for i, v in enumerate(null)]}


def combined_null(args, screen, calc, rng_random):
    """one null for the whole expanded to curated comparison: corrected drugs replaced, trimmed drugs subset"""
    pairs, curated_label, curated, expanded_label, expanded = dti_pairs(args, screen, calc)
    drugs, changed, corrected, trimmed = changed_drugs(pairs, curated, expanded)
    baseline, pairs = baseline_annotation(pairs, curated, expanded, corrected)   # the units of the other two nulls
    distance_of = {combo: combo_distances(calc, combo)['T2_to_N1']
                   for combo in set(pairs.combo_curated) | set(pairs.combo_expanded)}
    for which in ('curated', 'expanded'):
        pairs[which + '|T2_to_N1'] = pairs['combo_' + which].map(distance_of)
    mask = (pairs.A.isin(changed) | pairs.B.isin(changed)).values
    rho = pair_bootstrap(pairs, ['curated|T2_to_N1', 'expanded|T2_to_N1']).correlations(mask.astype(float), 'pos')
    observed = rho['curated|T2_to_N1'] - rho['expanded|T2_to_N1']
    print('combined_null %s: corrected %s | trimmed %d | changed pairs %d | expanded %+.3f curated %+.3f observed delta %+.3f'
          % (screen, corrected, len(trimmed), rho['n'], rho['expanded|T2_to_N1'], rho['curated|T2_to_N1'], observed),
          flush=True)
    bin_of, members = degree_bins(args, screen, calc)
    in_network = {drug: [t for t in expanded[drug] if t in calc.node_to_idx] for drug in trimmed}
    mappings = set()

    def random_annotation():
        substitute = random_substitutes({d: curated[d] for d in corrected}, bin_of, members, rng_random)
        mappings.add(tuple(sorted(substitute.items())))
        random_of_drug = {**expanded, **{d: sorted(substitute.get(t, t) for t in curated[d]) for d in corrected}}
        for drug in trimmed:
            if in_network[drug]:
                random_of_drug[drug] = sorted(rng_random.choice(in_network[drug], replace=False,
                                                                size=min(len(curated[drug]), len(in_network[drug]))))
        return random_of_drug

    null = null_distribution(args, calc, pairs, mask, 'expanded|T2_to_N1', random_annotation)
    row = null_row(observed, null, screen=screen, units='changed pairs', n_pairs=rho['n'],
                   n_distinct_mappings=len(mappings), corrected=';'.join(corrected), n_trimmed_drugs=len(trimmed),
                   rho_expanded=rho['expanded|T2_to_N1'], rho_curated=rho['curated|T2_to_N1'])
    print('  %s: observed %+.3f vs random curation %+.3f [%+.3f, %+.3f], P two-sided = %.3f'
          % (screen, observed, null.mean(), row['null_lo'], row['null_hi'], row['p_two_sided']), flush=True)
    return {'combined_null': [row],
            'combined_null_draws': [dict(screen=screen, units='changed pairs', draw=i, null_delta=v)
                                    for i, v in enumerate(null)]}


def target_set_incidence(pairs, bootstrap):
    """which target sets each unit holds, and how many distinct ones (a combination of one set twice holds one)"""
    first_pair = pd.Series(np.arange(len(pairs))).groupby(bootstrap.unit_of_pair).first().values
    combo_of_unit = pairs.combo.values[first_pair]
    sets = sorted({t for combo in combo_of_unit for t in combo.split('__')})
    column_of_set = {t: i for i, t in enumerate(sets)}
    incidence = np.zeros((len(combo_of_unit), len(sets)))
    for unit, combo in enumerate(combo_of_unit):
        for target_set in set(combo.split('__')):
            incidence[unit, column_of_set[target_set]] = 1
    return incidence, incidence.sum(1)


def leave_one_out_propensity(bootstrap, incidence, n_sets, used, weight, syn_pct):
    """
        each unit's covariate: the propensities of the two target sets it holds

        A set's propensity is the weighted mean synergy percentile of the OTHER units of the same line that hold it, so
        the unit's own synergy is out of its own control. A set with no other unit in the line takes the line's mean, and
        a combination of one target set twice counts that set twice.
    """
    weighted_pct, weights = np.zeros(len(incidence)), np.zeros(len(incidence))
    weighted_pct[used], weights[used] = weight * np.nan_to_num(syn_pct), weight
    propensity, filled = np.full(len(incidence), np.nan), 0
    for line_units in bootstrap.units_of_cl.values():
        of_set = incidence[line_units].T @ weighted_pct[line_units]
        weight_of_set = incidence[line_units].T @ weights[line_units]
        without_own = of_set[None, :] - weighted_pct[line_units][:, None]
        weight_without_own = weight_of_set[None, :] - weights[line_units][:, None]
        has_other = weight_without_own > 1e-12
        line_mean = weighted_pct[line_units].sum() / weights[line_units].sum()
        per_set = np.where(has_other, without_own / np.where(has_other, weight_without_own, 1), line_mean)
        filled += int(((incidence[line_units] > 0) & ~has_other)[used[line_units]].sum())
        of_unit = (incidence[line_units] * per_set).sum(1)
        propensity[line_units] = of_unit + np.where(n_sets[line_units] == 1, of_unit, 0)
    return propensity, filled


def target_identity_partial(args, screen, calc, rng):
    """the correlation with and without the two target sets' propensities partialled out"""
    pairs = tt_pairs(args.data_dir, screen, os.path.join(args.dist_dir, screen,
                                                         'multi_targ_38_dist_metric_dicts.pkl'))
    bootstrap = drug_level_bootstrap(pairs, args.metrics)
    incidence, n_sets = target_set_incidence(pairs, bootstrap)

    def statistics(pair_counts):
        """one resample: the raw correlation, the propensity's own correlation, and the partial"""
        used, weight, syn_pct = bootstrap.resampled_units(pair_counts, 'pos')
        propensity, filled = leave_one_out_propensity(bootstrap, incidence, n_sets, used, weight, syn_pct)
        of_synergy, of_propensity = wrank(syn_pct, weight), wrank(propensity[used], weight)
        prop_syn = wcorr(of_propensity, of_synergy, weight)
        values = {'n': int(used.sum()), 'n_filled': filled, 'prop_syn': prop_syn}
        for metric in args.metrics:
            of_distance = wrank(bootstrap.unit_dist[metric][used], weight)
            dist_syn, dist_prop = wcorr(of_distance, of_synergy, weight), wcorr(of_distance, of_propensity, weight)
            values['dist_syn|' + metric] = dist_syn
            values['dist_prop|' + metric] = dist_prop
            values['partial|' + metric] = ((dist_syn - dist_prop * prop_syn)
                                           / np.sqrt((1 - dist_prop ** 2) * (1 - prop_syn ** 2)))
        return values

    observed = statistics(np.ones(len(pairs)))
    resampled = pd.DataFrame([statistics(counts) for counts in bootstrap.draws(rng, args.B)])
    rows = []
    for metric in args.metrics:
        raw, partial = 'dist_syn|' + metric, 'partial|' + metric
        difference = resampled[partial] - resampled[raw]
        rows.append(dict(screen=screen, metric=metric, n_units=observed['n'], n_filled=observed['n_filled'],
                         rho_dist_syn=observed[raw], dist_syn_lo=ci(resampled[raw])[0],
                         dist_syn_hi=ci(resampled[raw])[1], rho_prop_syn=observed['prop_syn'],
                         prop_syn_lo=ci(resampled.prop_syn)[0], prop_syn_hi=ci(resampled.prop_syn)[1],
                         rho_dist_prop=observed['dist_prop|' + metric],
                         dist_prop_lo=ci(resampled['dist_prop|' + metric])[0],
                         dist_prop_hi=ci(resampled['dist_prop|' + metric])[1], partial_rho=observed[partial],
                         partial_lo=ci(resampled[partial])[0], partial_hi=ci(resampled[partial])[1],
                         partial_minus_raw=observed[partial] - observed[raw],
                         difference_lo=ci(difference)[0], difference_hi=ci(difference)[1]))
        print('target_identity_partial %-6s %-14s rho %+.3f [%+.3f, %+.3f] | partial %+.3f [%+.3f, %+.3f] | propensity vs synergy %+.3f | units %d'
              % (screen, metric, observed[raw], ci(resampled[raw])[0], ci(resampled[raw])[1], observed[partial],
                 ci(resampled[partial])[0], ci(resampled[partial])[1], observed['prop_syn'], observed['n']), flush=True)
    return {'target_identity_partial': rows}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', metavar='name', nargs='+', choices=section_names, default=section_names)
    parser.add_argument('--screens', metavar='name', nargs='+', choices=screen_names, default=None)
    parser.add_argument('--B', metavar='n', type=int, default=1000)
    parser.add_argument('--draws', metavar='n', type=int, default=10000)
    parser.add_argument('--seed', metavar='n', type=int, default=None)
    parser.add_argument('--alphaD', metavar='x', type=float, default=0.75)
    parser.add_argument('--metrics', metavar='name', nargs='+', default=[reference])
    parser.add_argument('--profile_dir', metavar='dir', default=None)
    parser.add_argument('--nbhd_file', metavar='file', default=None)
    parser.add_argument('--dist_dir', metavar='dir', default=os.path.join(repo, 'results', 'distances'))
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=os.path.join(repo, 'results', 'figure5'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    #the replacement null has one added or replaced drug in DREAM and so no gain to test there
    screens = args.screens or (['ONeil'] if args.sections == ['replacement_null'] else screen_names)
    for section in args.sections:
        for name in (section, section + ('_draws' if section.endswith('null') else '')):
            path = os.path.join(args.out_dir, name + '.csv')
            if os.path.exists(path) and not args.overwrite:
                raise SystemExit('%s exists - pass --overwrite to replace it' % path)
    os.makedirs(args.out_dir, exist_ok=True)
    rows, engine_of_screen = {}, {}
    for section in args.sections:
        #the generators each section ran with, over the screens or per screen as the paper ran it
        seed = section_seeds[section] if args.seed is None else args.seed
        new_generators = lambda: [np.random.default_rng(s) for s in (seed if isinstance(seed, tuple) else (seed,))]
        generators = new_generators()
        for screen in screens:
            if section in per_screen_generator:
                generators = new_generators()
            if section != 'target_identity_partial' and screen not in engine_of_screen:
                engine_of_screen[screen] = distance_engine(args, screen)
            produced = globals()[section](args, screen, engine_of_screen.get(screen), *generators)
            for name, section_rows in produced.items():
                rows.setdefault(name, []).extend(section_rows)
    for name, section_rows in rows.items():
        path = os.path.join(args.out_dir, name + '.csv')
        pd.DataFrame(section_rows).to_csv(path, index=False)
        print('saved', path, flush=True)


if __name__ == '__main__':
    main()
