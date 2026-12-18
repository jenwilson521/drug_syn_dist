#### submit_fig2_analyses.sh START ####
#!/bin/bash
# fig2_analyses.py as one job (the GI randomizations, ~16,000 pairs x 1,000 randomizations x 38 metrics, take ~5 GB in memory).
# Run from scripts/ch1/analyses/: mkdir -p job_out; qsub submit_fig2_analyses.sh "<fig2_analyses.py options>"
#   e.g. qsub submit_fig2_analyses.sh "--sections tested_vs_randomized gi_top_pair_correlations"
#$ -cwd
# error = Merged with joblog
#$ -o job_out/fig2_analyses_$JOB_ID.txt
#$ -j y
#$ -l h_rt=4:00:00,h_data=16G
#$ -pe shared 1
# Email address to notify
#$ -M $USER@mail
# Notify when
#$ -m a

echo "Job $JOB_ID started on:   " `hostname -s` `date`

source /u/local/Modules/default/init/modules.sh
module load anaconda3/2023.03
export OMP_NUM_THREADS=1

python fig2_analyses.py $1
#### submit_fig2_analyses.sh STOP ####
