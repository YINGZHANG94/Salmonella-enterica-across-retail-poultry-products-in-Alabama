#!/bin/bash
#SBATCH -J "amrfinder"
#SBATCH -o job-%A_%a.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=0
#SBATCH --partition=nova_20
#SBATCH -t 1-00:00:00
#SBATCH --array=1-26


taskID=$SLURM_ARRAY_TASK_ID
NAMEFILE=list.txt
FqNAME=`sed -n "${taskID}p" $NAMEFILE`

amrfinder -n ${FqNAME}_polished.fasta -O Salmonella --plus  -o ${FqNAME}_amr.tsv
