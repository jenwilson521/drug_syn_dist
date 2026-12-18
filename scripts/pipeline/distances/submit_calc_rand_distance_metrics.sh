#### submit_calc_rand_distance_metrics.sh START ####
#!/bin/bash
# calc_rand_distance_metrics.py as one job, one screen at a time. The 1,000 randomizations x 38 metrics of a whole screen
# hold every randomization's distances in memory before they are written, which is what the login node cannot do (DREAM
# needs ~40 GB; the npz comes out at 124 MB for O'Neil and 404 MB for NCI_ALMANAC).
# Run from scripts/ch1/distances/: mkdir -p job_out; qsub submit_calc_rand_distance_metrics.sh "<options>"
#   e.g. qsub submit_calc_rand_distance_metrics.sh "--screens DREAM --out_dir /u/project/lune/ebozich/results/distances"
#$ -cwd
# error = Merged with joblog
#$ -o job_out/calc_rand_distance_metrics_$JOB_ID.txt
#$ -j y
#$ -l h_rt=12:00:00,h_data=48G
#$ -pe shared 1
# Email address to notify
#$ -M $USER@mail
# Notify when
#$ -m a

echo "Job $JOB_ID started on:   " `hostname -s` `date`

source /u/local/Modules/default/init/modules.sh
module load anaconda3/2023.03
export OMP_NUM_THREADS=1

python calc_rand_distance_metrics.py $1
#### submit_calc_rand_distance_metrics.sh STOP ####
