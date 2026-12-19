#!/bin/bash
#SBATCH -J "panaroo"
#SBATCH -o job-%A_%a.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=0
#SBATCH --partition=nova_long
#SBATCH --mail-type=start,end
#SBATCH -t 5-00:00:00
#SBATCH --array=1

panaroo -i annotation_gff/*.gff  -o panaroo_results --clean-mode moderate --remove-invalid-genes -t 16
