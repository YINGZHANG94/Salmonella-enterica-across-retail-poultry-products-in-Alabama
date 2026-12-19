#!/bin/bash
#SBATCH -J "parsnp"
#SBATCH -o job-%A_%a.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=0
#SBATCH --partition=nova_28
#SBATCH -t 1-00:00:00
#SBATCH --array=1


parsnp -r Ecoli_GCF_000005845.2_genomic.fna -d ./sal_genome -o sal_ecoli_parsnp_output -p 16

~/software/raxml-ng --moose  --msa sal_core_alignment.fa  --data-type DNA --threads 16 --prefix salmonella_model_raxml

~/software/raxml-ng --all  --msa sal_core_alignment.fa  --model TVM+FO+R2  --tree 'pars{10},rand{10}'  --bs-trees 1000 --threads 4  --prefix salmonella_tree_raxml_TVM
