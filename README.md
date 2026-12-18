# drug_syn_dist

Code for our framework that relates interactome distance to combination synergy in which we measure the relative positioning of two
perturbations' protein targets in the interactome and test whether that distance tracks how synergistic the combination is.

Distances are computed on a weighted, undirected interactome
(`data/0.5thr_filtered_PathFX_scored_interactome.txt`) from each perturbation's protein targets. The
model needs only an interactome, target annotations and a combination readout, so it applies to any
combination screen that has those three.

## Screens and their inputs

| screen | readout | targets |
|---|---|---|
| GI (Han et al., *Nat Biotechnol* 2017) | genetic interaction score, [Supplementary Table 4](https://www.nature.com/articles/nbt.3834) | the screened genes themselves |
| AstraZeneca–Sanger DREAM, 79 drugs × 5 breast lines | Loewe synergy, `OI_combinations_synergy_scores_final.txt` from [Synapse syn18496666](https://www.synapse.org/Synapse:syn18496666) (on application) | Menden et al. 2019 'Putative target' column |
| O'Neil et al. 2016, 38 drugs | Loewe synergy, DeepSynergy release | GtoPdb primary targets, else all; DrugBank fallback |
| NCI ALMANAC, 105 compounds × NCI-60 | ComboScore9, NCI DTP public release | GtoPdb primary targets, else all; DrugBank fallback |

GtoPdb lookups use the 2026.3 `ligands.csv` and `interactions.csv` downloads. Where a mapping falls
back to DrugBank, that source is licensed and is **not** redistributed here; `build_inputs/` will
regenerate those mappings for anyone with their own DrugBank access.

DREAM and O'Neil also has an *expanded* target annotation used for the curation sensitivity analysis:
challenge-name inference for DREAM, all DrugBank targets for O'Neil.

## Layout

Each directory below is used in the pipeline and every script carries its own usage header.

| directory | what it holds |
|---|---|
| `lib/` | shared modules (distances, inputs, statistics, randomizations, expression, plot style) |
| `build_inputs/` | read each screen's synergy and single-agent data; map drugs to targets, classes and pathways |
| `distances/neighborhoods/` | PageRank-Nibble target neighborhoods and their GO enrichment |
| `distances/` | diffusion profiles, then the distance metrics for real and degree-matched random target sets |
| `analyses/` | the per-figure analyses and their null models |
| `make_outputs/` | the figures and the supplementary tables |

Run them in that order. Analyses and figures are split one file per figure (`fig3_analyses.py` →
`fig3_plots.py`). S2 and S3 Tables are generated in their own scripts and `make_supp_tables.py` writes every remaining supplementary results table. 

## Distances

Each target's diffusion profile is the steady-state visitation distribution of a random walk with
restart, computed at six diffusion depths from two sets of starting nodes — the target (set) itself and
its neighborhood (`compute_diffusion_profiles.py`). From those, `calc_distance_metrics.py` computes
38 metrics per target-set pair: two directions × six depths × three neighborhood inclusions, plus two shortest-path metrics. The reference metric used throughout is `T2_to_N1` at αD = 0.75 — diffusion from the second drug's
targets to the first drug's neighborhood, where drug 1 is the one with the larger merged
neighborhood.

Null models re-run the same distances over degree-matched random target sets
(`calc_rand_distance_metrics.py`, `lib/degree_matched_randomizations.py`).

## Large intermediates

Neighborhoods, diffusion profiles, neighborhoods and distance dictionaries are regenerable but large, so they
are not in this repository; see the data availability statement for the archive. Scripts take their
locations as options (`--profile_dir`, `--nbhd_file`, `--dist_dir`), so point them wherever you keep
them.

## Environment

Python 3.10 with pandas, numpy, scipy, matplotlib, networkx, openpyxl and goatools. On a cluster:

```bash
module load anaconda3
export OMP_NUM_THREADS=1   # the randomizations parallelize over jobs, not threads
```

## Credits

`distances/neighborhoods/myGraph.py` is from
[Jx-Liu-229/PageRank-Nibble](https://github.com/Jx-Liu-229/PageRank-Nibble). The GO enrichment
follows [goatools](https://github.com/tanghaibao/goatools); interactome gene symbols were converted
to gene IDs with [g:Profiler](https://biit.cs.ut.ee/gprofiler/convert), provided at
`data/0.5thr_PathFX_int_GeneSymbol2GeneID.csv`.

## License

MIT (see `LICENSE`). The third-party components noted under Credits keep their own licenses, and the
screen data are obtained from the sources in the table above rather than redistributed here.
