"""
Shared statistics for the distance vs synergy correlations: the paired drug-level bootstrap (95% CIs), leave-one-out
correlations, the degree-matched null (empirical P), and BH-FDR.

Unit = (cell line, target-set combination), synergy = mean over the combination's drug pairs; synergy percentile within line;
correlation = Spearman(distance, synergy percentile) over all lines' units (pooled) or one line's units.
Non-finite distances (disconnected / no neighborhood): real distances are finite on every metric or on none, so those units are
dropped from every metric; random distances can differ by metric and are dropped per metric (null_corr).
"""
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata


def wrank(x, w):
    """ranks of x where each value counts w times (average rank for ties); integer w = ordinary ranks of the repeated values"""
    u, inv = np.unique(x, return_inverse=True); tot = np.bincount(inv, weights=w)
    return (np.cumsum(tot) - tot / 2 + 0.5)[inv]


def wcorr(rx, ry, w):
    """Pearson correlation where each row counts w times (on wrank ranks = Spearman of the repeated rows)"""
    mx, my = np.average(rx, weights=w), np.average(ry, weights=w)
    den = np.sqrt(np.sum(w * (rx - mx) ** 2) * np.sum(w * (ry - my) ** 2))
    return np.sum(w * (rx - mx) * (ry - my)) / den if den > 0 else np.nan


def wresid(r, rz, w):
    """residuals of r after a linear fit on rz, each row counting w times (partial correlation: wcorr of two residual sets)"""
    mz, mr = np.average(rz, weights=w), np.average(r, weights=w)
    b = np.sum(w * (rz - mz) * (r - mr)) / np.sum(w * (rz - mz) ** 2)
    return r - mr - b * (rz - mz)


ci = lambda x: (np.nanpercentile(x, 2.5), np.nanpercentile(x, 97.5))


def bh(p):
    """Benjamini-Hochberg q values"""
    p = np.asarray(p, float); o = np.argsort(p); q = p[o] * len(p) / (np.arange(len(p)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; r = np.empty_like(q); r[o] = np.minimum(q, 1); return r


def empirical_p(real, null):
    """
        empirical P of the real correlation against its null correlations

        :return: p_lower = (1 + #null <= real) / (n + 1), p_upper = (1 + #null >= real) / (n + 1),
                 p_two_sided = min(1, 2 x min(p_lower, p_upper))
    """
    null = np.asarray(null, float); null = null[~np.isnan(null)]
    lo = (1 + np.sum(null <= real)) / (len(null) + 1); hi = (1 + np.sum(null >= real)) / (len(null) + 1)
    return lo, hi, min(1, 2 * min(lo, hi))


class drug_level_bootstrap:
    """
        paired drug-level bootstrap: drugs are resampled with replacement, every drug pair counts count(a) x count(b) times,
        target-set synergy is re-averaged and the subset filter re-applied in each resample; one resample serves every metric,
        subset and line set (paired)

        Example: drugs A, B, C; a resample draws A, A, C -> counts A = 2, B = 0, C = 1, so drug pair A-C counts 2 x 1 = 2 and
        any pair with B counts 0. A combination tested as drug pairs A-C and B-C (2 real experiments) then has 2 + 0 = 2
        resampled experiments, its synergy = the A-C synergy, and it counts 2 / 2 = 1 time in the percentiles and the correlation.
        With integer counts this equals the Spearman correlation on a table where each combination's row is repeated that many times.

        :param pairs_df: drug-pair table, columns cl, a, b (drugs), s (synergy), combo (target-set combination) and one column per metric
        :param metrics: metric columns
        Use: bt = drug_level_bootstrap(pairs_df, metrics); obs = bt.correlations(np.ones(len(bt.pairs_df)))
             res = [bt.correlations(pair_counts) for pair_counts in bt.draws(np.random.default_rng(seed))]
             lo, hi = ci([r[metric] for r in res])
    """
    def __init__(self, pairs_df, metrics, unit=('cl', 'combo')):
        #set up once: which unit (line, target-set combination) each drug pair belongs to, and each unit's line, size and distances
        self.pairs_df = pairs_df.reset_index(drop=True); self.metrics = metrics
        self.unit_of_pair = pd.factorize(pd.Series(list(zip(*[self.pairs_df[u] for u in unit]))))[0]   # unit index of each drug pair
        first_pair = pd.Series(np.arange(len(self.pairs_df))).groupby(self.unit_of_pair).first().values   # one drug pair per unit (to read unit values)
        self.unit_cl = self.pairs_df.cl.values[first_pair]                                    # line of each unit
        self.n_pairs = np.bincount(self.unit_of_pair)                                         # drug pairs (real experiments) per unit
        self.unit_dist = {m: self.pairs_df[m].values[first_pair].astype(float) for m in metrics}   # distance per unit (same for all its drug pairs)
        self.units_of_cl = {cl: np.where(self.unit_cl == cl)[0] for cl in np.unique(self.unit_cl)}   # unit indices of each line
        #drug index of drug a and drug b in each drug pair (to look up their resampled counts)
        drugs = sorted(set(self.pairs_df.a) | set(self.pairs_df.b)); drug_idx = {x: i for i, x in enumerate(drugs)}
        self.drug_a_idx, self.drug_b_idx = self.pairs_df.a.map(drug_idx).values, self.pairs_df.b.map(drug_idx).values
        self.n_drugs = len(drugs)
        #units with a finite distance, per metric: a target set in a disconnected component of the interactome is non-finite
        #on every metric, while random target sets can be non-finite on some metrics only
        self.finite_units = {m: np.isfinite(self.unit_dist[m]) for m in metrics}
        self.partly_finite = [m for m in metrics if not self.finite_units[m].all()]

    def draws(self, rng, B=1000):
        """step 1, B resamples: drugs drawn with replacement; drug-pair count = count(a) x count(b)"""
        for _ in range(B):
            drug_counts = np.bincount(rng.integers(0, self.n_drugs, self.n_drugs), minlength=self.n_drugs).astype(float)   # times each drug was drawn
            yield drug_counts[self.drug_a_idx] * drug_counts[self.drug_b_idx]   # 0 if either drug was not drawn

    def correlations(self, pair_counts, subset='pos', cl_keep=None):
        """
            steps 2-6 for one resample (or the real data): Spearman(distance, synergy percentile) for every metric

            A metric with non-finite distances is correlated over the units it can use: the others are given zero weight, so
            they leave that metric's correlation and its synergy percentiles, and stay in every other metric's.

            :param pair_counts: drug-pair counts from draws() (ones = real data)
            :param subset: 'pos' (synergy >= 0), 'neg' (< 0) or 'all'
            :param cl_keep: lines to include (default all)
            :return: {metric: rho, 'n': units used by the first metric}
        """
        always_finite = [m for m in self.metrics if m not in self.partly_finite]
        rho_by_metric = self.metric_correlations(pair_counts, subset, cl_keep, always_finite)
        for metric in self.partly_finite:
            finite_pairs = self.finite_units[metric][self.unit_of_pair]
            finite_only = self.metric_correlations(pair_counts * finite_pairs, subset, cl_keep, [metric])
            rho_by_metric[metric] = finite_only[metric]
            if metric == self.metrics[0]:
                rho_by_metric['n'] = finite_only['n']
        return rho_by_metric

    def resampled_units(self, pair_counts, subset='pos', cl_keep=None):
        """
            one resample's units, before any metric is touched

            :return: used (which units the statistics run over), used_weight (how many times each counts),
                     syn_pct (their synergy percentile within their line)
            Correlations, partial correlations and binned means all start here, so a figure that needs its own statistic
            can resample exactly as correlations() does without repeating any of it.
        """
        n_units = len(self.n_pairs)
        #step 2: re-average each unit's synergy over its resampled drug pairs
        resampled_exp = np.bincount(self.unit_of_pair, weights=pair_counts, minlength=n_units)   # per combination: resampled experiments (sum of its drug pairs' counts)
        syn_sum = np.bincount(self.unit_of_pair, weights=pair_counts * self.pairs_df.s.values, minlength=n_units)
        unit_syn = syn_sum / np.where(resampled_exp > 0, resampled_exp, 1)                      # re-averaged synergy (pairs weighted by their counts)
        #step 3: how many times each unit counts in the percentiles and the correlation
        unit_weight = resampled_exp / self.n_pairs                                              # / real experiments (number of drug pairs in that combination); 1 for the real data
        #step 4: keep units with at least one resampled experiment, in the subset (by re-averaged synergy) and the lines asked for
        kept = (resampled_exp > 0) & {'pos': unit_syn >= 0, 'neg': unit_syn < 0, 'all': np.ones(n_units, bool)}[subset]
        if cl_keep is not None:
            kept &= np.isin(self.unit_cl, cl_keep)
        #step 5: synergy percentile within each line, over that line's kept units
        syn_pct = np.full(n_units, np.nan)
        for line_units in self.units_of_cl.values():
            line_kept = line_units[kept[line_units]]
            if len(line_kept):
                syn_pct[line_kept] = wrank(unit_syn[line_kept], unit_weight[line_kept]) / (unit_weight[line_kept].sum() + 1)   # rank / (n + 1), each unit counts unit_weight times
        #step 6: Spearman(distance, synergy percentile) over the kept units of all lines = Pearson on the ranks, each unit counts unit_weight times
        used = kept & (unit_weight > 0)
        return used, unit_weight[used], syn_pct[used]

    def metric_correlations(self, pair_counts, subset='pos', cl_keep=None, metrics=None):
        """one resample over these metrics, every unit kept (correlations() handles the non-finite distances)"""
        metrics = self.metrics if metrics is None else metrics
        used, used_weight, syn_pct = self.resampled_units(pair_counts, subset, cl_keep)
        if used.sum() < 10:
            return {**{m: np.nan for m in metrics}, 'n': int(used.sum())}
        pct_rank = wrank(syn_pct, used_weight)
        rho_by_metric = {m: wcorr(wrank(self.unit_dist[m][used], used_weight), pct_rank, used_weight) for m in metrics}
        rho_by_metric['n'] = int(used.sum())
        return rho_by_metric


def leave_one_out(pairs_df, metrics, removals=None, subset='pos', cl_keep=None):
    """
        leave-one-out correlations: each removal (a drug, a gene, or a set of them) drops every drug pair containing any of
        its drugs, then the remaining pairs are correlated exactly as the real data (target-set synergy re-averaged over the
        remaining drug pairs, percentiles within line, subset filter; drug_level_bootstrap.correlations with every pair counted once)

        :param pairs_df: drug-pair table as for drug_level_bootstrap (columns cl, a, b, s, combo, metrics)
        :param metrics: metric columns
        :param removals: {label: drugs to remove together} (e.g., a pathway's drugs); default each drug alone
        :param subset, cl_keep: as drug_level_bootstrap.correlations
        :return: one row per removal: removed, n_pairs_removed, n (units of the first metric), one column per metric
    """
    if removals is None:
        removals = {drug: {drug} for drug in sorted(set(pairs_df.a) | set(pairs_df.b))}
    rows = []
    for label, drugs in removals.items():
        kept = ~(pairs_df.a.isin(drugs) | pairs_df.b.isin(drugs)).values
        rho_by_metric = drug_level_bootstrap(pairs_df[kept], metrics).correlations(np.ones(kept.sum()), subset, cl_keep)
        rows.append(dict(removed=label, n_pairs_removed=int((~kept).sum()), **rho_by_metric))
    return pd.DataFrame(rows)


def null_corr(units, real, rand, pairs, min_line=5, min_total=10, drop_nan=True):
    """
        real and degree-matched null correlations of one metric: in each randomization every real target set is replaced by its
        random counterpart and the random combination's distance is used with the SAME synergy values

        :param units: {cell line: {target-set combination: synergy}} (lines to pool; already filtered, e.g. synergy >= 0)
        :param real: {target-set combination: real distance}
        :param rand: random distances, randomizations x pairs (rand_multi_targ_38_dist_metrics.npz: dist[:, :, metric index])
        :param pairs: target-set combination of each rand column (rand_multi_targ_38_dist_metrics.npz: pairs)
        :param min_line: lines with fewer kept units are left out
        :param min_total: correlation = NaN with fewer kept units in total
        :param drop_nan: leave out the randomizations whose correlation is NaN; False keeps them, so that several statistics'
            draws stay aligned and can be paired (the direction differences of Figure 4F)
        :return: real rho, number of units, null rhos (one per randomization)
        Kept units: real AND (for the null) random distance finite; percentiles recomputed on the kept units of each line.
    """
    col = {c: i for i, c in enumerate(pairs)}
    #per line: units with a finite real distance -> their rand columns, real distances and synergy
    line_units = []
    for cl, u in units.items():
        cs = [c for c in sorted(u) if c in real and np.isfinite(real[c])]
        line_units.append((np.array([col[c] for c in cs], int), np.array([real[c] for c in cs], float), np.array([u[c] for c in cs], float)))

    def rho(line_dists):
        xs, ys = [], []
        for (_, _, syn), x in zip(line_units, line_dists):
            fin = np.isfinite(x)                                             # non-finite distances dropped from this metric only
            if fin.sum() < min_line:
                continue
            xs.append(x[fin]); ys.append(rankdata(syn[fin]) / (fin.sum() + 1))   # within-line percentile of the kept units
        n = sum(len(x) for x in xs)
        return spearmanr(np.concatenate(xs), np.concatenate(ys))[0] if n >= min_total else np.nan, n

    r_real, n = rho([x for _, x, _ in line_units])
    if np.isnan(r_real):
        return r_real, n, np.array([])
    null = np.array([rho([z[cols] for cols, _, _ in line_units])[0] for z in rand])   # same synergy, random combinations' distances
    return r_real, n, null[~np.isnan(null)] if drop_nan else null


def null_summary(r_real, null):
    """real rho vs its null: null mean / sd, z = (real - null mean) / null sd, empirical P (BH across metrics: bh())"""
    lo, hi, p = empirical_p(r_real, null)
    return dict(r_real=r_real, r_null_mean=null.mean(), r_null_sd=null.std(), z=(r_real - null.mean()) / null.std(),
                p_lower=lo, p_upper=hi, p_two_sided=p, n_null=len(null))
