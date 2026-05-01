#!/usr/bin/bash -l
#SBATCH -p short -c 2 --mem 4gb --out logs/multiqc.log -C cascade

module load multiqc
pushd results
mkdir multiqc
multiqc -d fastqc/16S --outdir multiqc -n 16S --interactive
multiqc -d fastqc/ITS --outdir multiqc -n ITS --interactive

