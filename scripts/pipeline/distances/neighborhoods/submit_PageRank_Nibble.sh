#### submit_PageRank_Nibble.sh START ####
#!/bin/bash
# PageRank-Nibble sweep as an array job, one chunk of targets per task (about 3 minutes per target).
# Run: qsub -t 1-<n_chunks> submit_PageRank_Nibble.sh "<run_PageRank_Nibble.py options>" <n_chunks>
#   e.g. qsub -t 1-10 submit_PageRank_Nibble.sh "--screens DREAM" 10
# then: python find_opt_prn_alpha.py --prn_dir <out_dir>
#$ -cwd
# error = Merged with joblog
#$ -o job_out/PRN_$JOB_ID.$TASK_ID.txt
#$ -j y
#$ -l h_rt=24:00:00,h_data=8G
#$ -pe shared 1
# Email address to notify
#$ -M $USER@mail
# Notify when
#$ -m a

echo "Job $JOB_ID task $SGE_TASK_ID started on:   " `hostname -s` `date`

source /u/local/Modules/default/init/modules.sh
module load anaconda3/2023.03
export OMP_NUM_THREADS=1

python run_PageRank_Nibble.py $1 --n_chunks $2 --chunk $SGE_TASK_ID
#### submit_PageRank_Nibble.sh STOP ####
