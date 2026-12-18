#### submit_null_correlations.sh START ####
#!/bin/bash
# calc_null_correlations.py as one job, one screen at a time (--screen is required). NCI_ALMANAC is the heavy one: its
# randomization distances are read and correlated screen-wide, so give it the memory below rather than a login node.
# Run from scripts/ch1/analyses/: mkdir -p job_out; qsub submit_null_correlations.sh "<calc_null_correlations.py options>"
#   e.g. qsub submit_null_correlations.sh "--screen NCI_ALMANAC"
# The class-direction null of the same screen has its own script, submit_class_direction_null.sh.
#$ -cwd
# error = Merged with joblog
#$ -o job_out/null_correlations_$JOB_ID.txt
#$ -j y
#$ -l h_rt=8:00:00,h_data=32G
#$ -pe shared 1
# Email address to notify
#$ -M $USER@mail
# Notify when
#$ -m a

echo "Job $JOB_ID started on:   " `hostname -s` `date`

source /u/local/Modules/default/init/modules.sh
module load anaconda3/2023.03
export OMP_NUM_THREADS=1

python calc_null_correlations.py $1
#### submit_null_correlations.sh STOP ####
