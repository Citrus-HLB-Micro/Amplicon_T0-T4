#!/usr/bin/bash -l
#SBATCH -p short -c 96 --mem 48gb --out logs/fastqc.log

CPU=2
if [ ! -z ${SLURM_CPUS_ON_NODE} ]; then
	CPU=${SLURM_CPUS_ON_NODE}
fi
module load fastqc
module load parallel

OUTDIR=results/fastqc
mkdir -p $OUTDIR/ITS $OUTDIR/16S

PER=$(expr $CPU / 12)
fastqc --quiet -d $SCRATCH -t $CPU --outdir $OUTDIR/16S 16S/*
fastqc --quiet -d $SCRATCH -t $CPU --outdir $OUTDIR/ITS ITS/*
#parallel -j $CPU 
