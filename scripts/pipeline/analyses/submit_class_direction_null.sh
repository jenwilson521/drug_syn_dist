#### submit_class_direction_null.sh START ####
#!/bin/bash
# calc_class_direction_null.py as one job, one screen at a time. It reads the screen's randomization distances (404 MB for
# NCI_ALMANAC) and re-derives T1 of every randomization, so it wants more memory than a login node allows.
# Run from scripts/ch1/analyses/: mkdir -p job_out; qsub submit_class_direction_null.sh "<options>"
#   e.g. qsub submit_class_direction_null.sh "--screen NCI_ALMANAC"
#$ -cwd
# error = Merged with joblog
#$ -o job_out/class_direction_null_$JOB_ID.txt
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

python calc_class_direction_null.py $1
#### submit_class_direction_null.sh STOP ####
