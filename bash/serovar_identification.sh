#!/bin/bash
#SBATCH -J "seqsero2"
#SBATCH -o job-%A_%a.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=0
#SBATCH --partition=bigmem4
#SBATCH -t 1-00:00:00
#SBATCH --array=1-26


taskID=$SLURM_ARRAY_TASK_ID
NAMEFILE=list.txt
FqNAME=`sed -n "${taskID}p" $NAMEFILE`

singularity exec /home/yzz0207/software/seqsero2.sif SeqSero2_package.py -m k -t 4 -i ${FqNAME} -d ${FqNAME%_polished.fasta}_anno_out -p 16
