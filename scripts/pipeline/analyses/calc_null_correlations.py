"""
Degree-matched null for the distance vs synergy correlations: for each of the 38 metrics, the real Spearman correlation of distance
with synergy percentile (synergistic combinations, synergy >= 0) is compared with the correlations obtained when every real target
set is replaced by its random counterpart (calc_rand_distance_metrics.py) and the random combination's distance is used with the
same synergy values. Rule and statistics: scripts/ch1/lib/stats.py (null_corr, null_summary, bh).

Groups: pooled (all lines; synergy percentile within line), each tissue (O'Neil, NCI ALMANAC), each line. Strata: the drug-class
subsets of the synergy file (all, class, tt, ct, cc, other; DREAM: all only). BH-FDR across the metrics within (stratum, group).

Out (out_dir):
    null_summary.csv            stratum, group, metric, n_units, r_real, r_null_mean, r_null_sd, z, p_lower, p_upper, p_two_sided,
                                n_null, q_bh
    null_draws_reference.csv    null rho per randomization of the reference metrics (T2_to_N1@0.75, ASP_nbhd), every stratum x group

Run: python calc_null_correlations.py --screen ONeil

Options:
    --screen name               DREAM, ONeil or NCI_ALMANAC
    --line_metrics m [m ...]    metrics computed per line (default: all 38 for DREAM, T2_to_N1@0.75 and ASP_nbhd otherwise; 'all' = all 38)
    --real_dist file            real distances instead of results/distances/<screen>/multi_targ_38_dist_metric_dicts.pkl
    --rand_dist file            random distances instead of results/distances/<screen>/randomizations/rand_multi_targ_38_dist_metrics.npz
    --data_dir dir              read the synergy and tissue files from dir instead of data/
    --out_dir dir               save the outputs in dir instead of results/null_correlations/<screen>/
    --overwrite                 replace output files that already exist (by default the script stops instead)
"""
import os, re, sys, argparse, pickle
import numpy as np, pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from stats import null_corr, null_summary, bh

repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
syn_files = {'DREAM': ('DREAM_inputs', 'cl_to_targsetcombo_to_syn_putative_dict_092126.pkl'),
             'ONeil': ('ONeil_inputs', 'stratum_to_cl_to_targsetcombo_to_syn_gtopdb_093026.pkl'),
             'NCI_ALMANAC': ('NCI_ALMANAC_inputs', 'stratum_to_cl_to_targsetcombo_to_syn_gtopdb_102226.pkl')}
strata = ['all', 'class', 'tt', 'ct', 'cc', 'other']
refs = ['T2_to_N1@0.75', 'ASP_nbhd']
out_name = {'ASP': 'ASP_nbhd', 'SP_targs': 'ASP_targs'}


def read_tissues(data_dir, screen, lines):
    """{cell line: tissue}; DREAM (all breast): {}"""
    if screen == 'ONeil':
        strip = lambda x: re.sub(r'[^A-Z0-9]', '', str(x).upper())
        tis = pd.read_csv(os.path.join(data_dir, 'ONeil_inputs', 'ONeil_cell_line_to_tissue.csv'))
        t_map = dict(zip(tis['Cell line'].map(strip), tis.Indication))
        return {cl: t_map[strip(cl)] for cl in lines if strip(cl) in t_map}
    if screen == 'NCI_ALMANAC':
        cl_to_tissue = pickle.load(open(os.path.join(data_dir, 'NCI_ALMANAC_inputs', 'cl_to_tissue_102226.pkl'), 'rb'))
        return {cl: t for cl, t in cl_to_tissue.items() if cl in lines and t}
    return {}


def real_metric(real_dist, metric):
    """{combination: distance} of one metric ('T2_to_N1@0.75', 'ASP', 'SP_targs') from the real distance dict"""
    if '@' in metric:
        m, alphaD = metric.split('@')
        return real_dist[m][float(alphaD)]
    return real_dist[metric][0]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--screen', required=True, choices=sorted(syn_files))
    parser.add_argument('--line_metrics', metavar='m', nargs='+', default=None)
    parser.add_argument('--real_dist', metavar='file', default=None)
    parser.add_argument('--rand_dist', metavar='file', default=None)
    parser.add_argument('--data_dir', metavar='dir', default=os.path.join(repo, 'data'))
    parser.add_argument('--out_dir', metavar='dir', default=None)
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    dist_dir = os.path.join(repo, 'results', 'distances', args.screen)
    real_file = args.real_dist or os.path.join(dist_dir, 'multi_targ_38_dist_metric_dicts.pkl')
    rand_file = args.rand_dist or os.path.join(dist_dir, 'randomizations', 'rand_multi_targ_38_dist_metrics.npz')
    out_dir = args.out_dir or os.path.join(repo, 'results', 'null_correlations', args.screen)
    out = {k: os.path.join(out_dir, f) for k, f in (('summary', 'null_summary.csv'), ('draws', 'null_draws_reference.csv'))}
    for path in out.values():
        if os.path.exists(path) and not args.overwrite:
            raise SystemExit('%s exists - pass --overwrite to replace it' % path)

    #synergy {stratum: {cell line: {combination: synergy}}}, synergistic combinations only
    syn = pickle.load(open(os.path.join(args.data_dir, *syn_files[args.screen]), 'rb'))
    if args.screen == 'DREAM':
        syn = {'all': syn}
    syn = {st: {cl: {c: s for c, s in syn[st].get(cl, {}).items() if s >= 0} for cl in syn['all']} for st in strata if st in syn}
    lines = sorted(syn['all'])
    tissue = read_tissues(args.data_dir, args.screen, lines)
    groups = [('pooled', lines)] + [('tissue: %s' % t, [cl for cl in lines if tissue.get(cl) == t]) for t in sorted(set(tissue.values()))] + \
             [('line: %s' % cl, [cl]) for cl in lines]
    print('%s | lines %d, tissues %d | synergistic units per stratum: %s' % (args.screen, len(lines), len(set(tissue.values())),
          {st: sum(len(u) for u in x.values()) for st, x in syn.items()}), flush=True)

    real_dist = pickle.load(open(real_file, 'rb'))
    rand = np.load(rand_file)
    pairs, metrics = list(rand['pairs']), list(rand['metrics'])
    rand_dist = rand['dist']
    print('random distances: %d randomizations x %d pairs x %d metrics' % rand_dist.shape, flush=True)
    names = [out_name.get(m, m) for m in metrics]
    line_metrics = set(names) if args.line_metrics == ['all'] or (args.line_metrics is None and args.screen == 'DREAM') else set(args.line_metrics or refs)

    rows, draws = [], []
    for m, name in zip(metrics, names):
        real = real_metric(real_dist, m)
        z = np.ascontiguousarray(rand_dist[:, :, metrics.index(m)])            # randomizations x pairs, this metric
        for st, units in syn.items():
            for gname, cls in groups:
                if gname.startswith('line') and name not in line_metrics:
                    continue
                r_real, n, null = null_corr({cl: units[cl] for cl in cls}, real, z, pairs)
                if np.isnan(r_real) or not len(null):
                    continue
                rows.append(dict(stratum=st, group=gname, metric=name, n_units=n, **null_summary(r_real, null)))
                if name in refs:
                    draws += [dict(stratum=st, group=gname, metric=name, iteration=i, rho=v) for i, v in enumerate(null)]
        print('done', name, flush=True)

    summary = pd.DataFrame(rows)
    summary['q_bh'] = summary.groupby(['stratum', 'group']).p_two_sided.transform(bh)
    os.makedirs(out_dir, exist_ok=True)
    summary.to_csv(out['summary'], index=False); pd.DataFrame(draws).to_csv(out['draws'], index=False)
    print('saved', out['summary'], out['draws'])


if __name__ == '__main__':
    main()
