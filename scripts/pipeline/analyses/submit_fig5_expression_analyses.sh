#### submit_fig5_expression_analyses.sh START ####
#!/bin/bash
# fig5_expression_analyses.py as one job. Only expression_null needs one: its 1,000 randomizations each refilter every
# target set and recompute the distances, and the leave-one-tissue-out runs repeat that per held-out tissue. The other
# three sections finish in minutes on a login node.
# Run from scripts/ch1/analyses/: mkdir -p job_out; qsub submit_fig5_expression_analyses.sh "<options>"
#   e.g. qsub submit_fig5_expression_analyses.sh "--sections expression_null --screens ONeil --exclude_tissue Breast"
# One job per screen, as the paper ran these: the null restarts its generators per screen either way, but a run holding a
# tissue out writes its own files (suffix _loto_<tissue>).
#$ -cwd
# error = Merged with joblog
#$ -o job_out/fig5_expression_analyses_$JOB_ID.txt
#$ -j y
#$ -l h_rt=24:00:00,h_data=16G
#$ -pe shared 1
# Email address to notify
#$ -M $USER@mail
# Notify when
#$ -m a

echo "Job $JOB_ID started on:   " `hostname -s` `date`

source /u/local/Modules/default/init/modules.sh
module load anaconda3/2023.03
export OMP_NUM_THREADS=1

python fig5_expression_analyses.py $1
#### submit_fig5_expression_analyses.sh STOP ####
