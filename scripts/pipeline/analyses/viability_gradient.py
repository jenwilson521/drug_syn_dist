"""
Distance vs synergy correlation across bins of single-drug response: is the association carried by combinations whose drugs kill
cells on their own? Figure 3 (DREAM) and Figure 4 (O'Neil, NCI ALMANAC) call these functions with their own pair tables, so
nothing here is screen-specific: each screen's pair table arrives in the same shape from lib/load_inputs.py.

Unit = one combination experiment (drug-pair level, not target-set level). Bins hold equal numbers of synergistic pairs and are
cut on the pair's response score: the average of its two drugs ('mean'), the more effective drug ('min') or the less effective
drug ('max'). A lower response means more cell killing (DREAM and O'Neil viability, NCI ALMANAC percent growth).
Each bin is correlated on its own with the drug-level bootstrap (stats.drug_level_bootstrap); one set of resampled drug counts
serves every bin, so the bins' correlations, and the first - last bin difference, come from the same resamples.
"""
import os, sys
import numpy as np, pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from stats import drug_level_bootstrap, ci

pair_score = {'mean': lambda viability_a, viability_b: (viability_a + viability_b) / 2,
              'min': lambda viability_a, viability_b: np.fmin(viability_a, viability_b),     # the more effective drug
              'max': lambda viability_a, viability_b: np.fmax(viability_a, viability_b)}     # the less effective drug


def binned_pairs(pairs_df, n_bins=5, score='mean'):
    """
        synergistic pairs with a single-drug response for both drugs, cut into n_bins equal-sized bins of the pair's score

        :param pairs_df: one row per experiment: cl, a, b, s (synergy), viability_a, viability_b and the distance columns
        :param score: 'mean', 'min' (the more effective drug) or 'max' (the less effective drug)
        :return: those pairs with response, bin (0 = most cell killing) and pair (each experiment is its own unit)
        The cut points come from the synergistic pairs, the population the correlations are computed on.
    """
    binned = pairs_df.dropna(subset=['viability_a', 'viability_b'])
    binned = binned[binned.s >= 0].reset_index(drop=True)
    binned['response'] = pair_score[score](binned.viability_a.values, binned.viability_b.values)
    binned['bin'] = pd.qcut(binned.response.rank(method='first'), n_bins, labels=False)
    binned['pair'] = np.arange(len(binned))
    return binned


def gradient(binned, metrics, rng, B=1000, cell_lines=None, groups=None):
    """
        correlation per bin with drug-level bootstrap CIs, the first - last bin difference, and per-line estimates

        :param binned: binned_pairs() output
        :param metrics: distance columns to correlate with synergy
        :param rng: random generator for the bootstrap
        :param B: resamples; every bin uses the same resampled drug counts, so the first - last difference is paired
        :param cell_lines: lines to estimate per bin as well (point estimates only: a line's bins hold few pairs)
        :param groups: {label: its cell lines} to estimate per bin as well, e.g. the tissues of Figure 4 (point estimates only)
        :return: bin rows, first - last difference rows, per-line rows (or per-group rows, labeled unit)
    """
    drugs = sorted(set(binned.a) | set(binned.b)); drug_index = {drug: i for i, drug in enumerate(drugs)}
    bin_pairs = [binned[binned.bin == b] for b in sorted(binned.bin.unique())]
    bootstraps = [drug_level_bootstrap(pairs, metrics, unit=('cl', 'pair')) for pairs in bin_pairs]
    index_a = [pairs.a.map(drug_index).values for pairs in bin_pairs]
    index_b = [pairs.b.map(drug_index).values for pairs in bin_pairs]
    observed = [bootstrap.correlations(np.ones(len(pairs))) for bootstrap, pairs in zip(bootstraps, bin_pairs)]
    resampled = []
    for _ in range(B):
        counts = np.bincount(rng.integers(0, len(drugs), len(drugs)), minlength=len(drugs)).astype(float)   # drugs resampled once for all bins
        resampled.append([bootstrap.correlations(counts[ia] * counts[ib]) for bootstrap, ia, ib in zip(bootstraps, index_a, index_b)])

    bin_rows, difference_rows, line_rows = [], [], []
    for metric in metrics:
        for k, pairs in enumerate(bin_pairs):
            boot_rho = np.array([draw[k][metric] for draw in resampled])
            bin_rows.append(dict(bin=k + 1, metric=metric, response_median=pairs.response.median(), rho=observed[k][metric],
                                 lo=ci(boot_rho)[0], hi=ci(boot_rho)[1], n_pairs=observed[k]['n'],
                                 n_drugs=len(set(pairs.a) | set(pairs.b))))
        first_last = np.array([draw[0][metric] - draw[-1][metric] for draw in resampled])
        difference_rows.append(dict(contrast='bin 1 - bin %d' % len(bin_pairs), metric=metric,
                                    difference=observed[0][metric] - observed[-1][metric], lo=ci(first_last)[0], hi=ci(first_last)[1],
                                    frac_resamples_below_0=np.nanmean(first_last < 0)))
    #one line, or a group of them (a tissue), estimated on the pooled bins' cut points
    labeled_groups = {cl: [cl] for cl in (cell_lines or [])}
    labeled_groups.update(groups or {})
    for label, lines in labeled_groups.items():
        for k, (bootstrap, pairs) in enumerate(zip(bootstraps, bin_pairs)):
            line_rho = bootstrap.correlations(np.ones(len(pairs)), cl_keep=lines)
            for metric in metrics:
                line_rows.append(dict(cl=label, bin=k + 1, metric=metric,
                                      response_median=pairs.response[pairs.cl.isin(lines)].median(),
                                      rho=line_rho[metric], n_pairs=line_rho['n']))
    return pd.DataFrame(bin_rows), pd.DataFrame(difference_rows), pd.DataFrame(line_rows)
