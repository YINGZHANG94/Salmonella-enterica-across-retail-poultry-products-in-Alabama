for file in *_polished.fasta
do      singularity exec /home/yzz0207/software/mob_suite.sif mob_recon -i ${file} -o ${file%_polished.fasta}_mob_out  -n 16
done
