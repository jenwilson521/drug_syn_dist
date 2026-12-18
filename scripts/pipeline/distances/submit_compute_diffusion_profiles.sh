#### submit_compute_diffusion_profiles.sh START ####
#!/bin/bash
# Diffusion profiles as one job (about 0.5 s per target for both starts and all six alphaD; ~20 min for the druggable pool).
# Run: qsub submit_compute_diffusion_profiles.sh "<compute_diffusion_profiles.py options>"
#   e.g. qsub submit_compute_diffusion_profiles.sh "--screens DREAM --degree_matched_random --target_sets"
#$ -cwd
# error = Merged with joblog
#$ -o job_out/RWR_$JOB_ID.txt
#$ -j y
#$ -l h_rt=2:00:00,h_data=4G
#$ -pe shared 1
# Email address to notify
#$ -M $USER@mail
# Notify when
#$ -m a

echo "Job $JOB_ID started on:   " `hostname -s` `date`

source /u/local/Modules/default/init/modules.sh
module load anaconda3/2023.03
export OMP_NUM_THREADS=1

python compute_diffusion_profiles.py $1
#### submit_compute_diffusion_profiles.sh STOP ####
