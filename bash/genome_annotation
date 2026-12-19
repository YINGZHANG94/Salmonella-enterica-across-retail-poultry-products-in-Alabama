#input.yaml

fasta:
    class: File
    location: AUPRs0000009_polished.fasta
submol:
    class: File
    location: submol.yaml

#submol.yaml

organism:
    genus_species: "Salmonella enterica"
authors:
    - author:
        first_name: 'Ying'
        last_name: 'Z'
locus_tag_prefix: "AUPRs0000009"

#!/bin/bash
#SBATCH -J "pgapx"
#SBATCH -o job-%A_%a.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=0
#SBATCH --partition=nova_long
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH -t 5-00:00:00
#SBATCH --array=1-26


taskID=$SLURM_ARRAY_TASK_ID
NAMEFILE=list.txt
FqNAME=`sed -n "${taskID}p" $NAMEFILE`

export PATH=/home/software:$PATH
mkdir -p ~/pgap_sif_cache
mkdir -p ~/pgap_sif_tmp

export SINGULARITY_CACHEDIR=~/pgap_sif_cache
export SINGULARITY_TMPDIR=~/pgap_sif_tmp

python  ~/software/pgap/pgap.py -n -c 24  --container-path ~/pgap_2026-06-18.build8602.sif  -o ./${FqNAME}/${FqNAME}_PGAP ./${FqNAME}/input.yaml
