#### submit_fig5_dti_analyses.sh START ####
#!/bin/bash
# fig5_dti_analyses.py as one job. The nulls recompute distances in every randomization (10,000 of them, as the paper ran
# them), so each section is its own job; dti_source runs in a couple of minutes and needs no job at all.
# Run from scripts/ch1/analyses/: mkdir -p job_out; qsub submit_fig5_dti_analyses.sh "<fig5_dti_analyses.py options>"
#   e.g. qsub submit_fig5_dti_analyses.sh "--sections combined_null --screens DREAM ONeil --out_dir ../../../results/figure5"
# Name the screens in the order the paper ran them (replacement_null: ONeil DREAM; the others: DREAM ONeil): each section
# draws one generator on across the screens, so the order sets the randomizations.
#$ -cwd
# error = Merged with joblog
#$ -o job_out/fig5_dti_analyses_$JOB_ID.txt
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

python fig5_dti_analyses.py $1
#### submit_fig5_dti_analyses.sh STOP ####
