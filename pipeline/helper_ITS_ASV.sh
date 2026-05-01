#!/usr/bin/bash -l

#SBATCH --time=4-0:00:00   # walltime
#SBATCH -N 1 -n 1 -c 48
#SBATCH --mem=96gb # memory 
#SBATCH --out logs/ASV_vsearch.%A.log

#QIIME DB
# set the DB later look lower

CPU=$SLURM_CPUS_ON_NODE # set the CPUS dynamically for the job
if [ -z $CPU ]; then # unless this is not really a slurm job
	CPU=2 # set the number of CPUs to 2
fi

module load amptk
module load usearch

if [ -z $RUNNAME ]; then
	BASE=ECDRE_ITS_ASV_$(date +'%Y%m%d')
else
	BASE=$RUNNAME
fi
#Change this to match your data folder name
INPUT=ITS

#Pre-processing steps will use `amptk illumina` command for demultiplexed PE reads
if [ ! -f $BASE.demux.fq.gz ]; then
    amptk illumina -i $INPUT --merge_method vsearch -f ITS1-F -r ITS2 --require_primer off -o $BASE \
	  --usearch usearch9  --rescue_forward on --primer_mismatch 2 -l 250 --cpus $CPU --cleanup
fi

if [ ! -f $BASE.otu_table.txt ]; then
    amptk dada2 -i $BASE.demux.fq.gz -o ${BASE} --uchime_ref ITS --usearch usearch9 -e 0.9 --cpus $CPU
fi

if [ ! -f $BASE.ASVs.taxonomy.txt ]; then
	amptk taxonomy -f $BASE.ASVs.fa -i $BASE.otu_table.txt -d ITS1
	amptk taxonomy -f $BASE.cluster.otus.fa -i $BASE.cluster.otu_table.txt -d ITS1
fi
module unload usearch
module unload amptk


if [ ! -f $BASE.ASV_taxonomy_bayesianclassifier/classification.qza ]; then
    module load qiime2/2025.7-amplicon
    QIIMEDB=/srv/projects/db/UNITE/qiime/2025-02-19
    DBVERSION=ver10_dynamic_19.02.2025_dev

    if [[ ! -f $BASE.ASVs.uc.fa ||
	      $BASE.ASVs.fa -nt $BASE.ASVs.uc.fa ]]; then
	perl -p -e 'tr/a-z/A-Z/' $BASE.ASVs.fa > $BASE.ASVs.uc.fa
    fi
    if [[ ! -f $BASE.cluster.otus.uc.fa ||
	      $BASE.cluster.otus.fa -nt $BASE.cluster.otus.uc.fa ]]; then
	perl -p -e 'tr/a-z/A-Z/' $BASE.cluster.otus.fa > $BASE.cluster.otus.uc.fa
    fi
    if [[ ! -f $BASE.ASVs.qza  || $BASE.ASVs.uc.fa -nt $BASE.ASVs.qza ]]; then
	qiime tools import \
	      --input-path $BASE.ASVs.uc.fa \
	      --output-path $BASE.ASVs.qza \
	      --type 'FeatureData[Sequence]'
    fi
    if [[ ! -f $BASE.cluster.otus.qza  || $BASE.cluster.otus.uc.fa -nt $BASE.cluster.otus.qza ]]; then
	qiime tools import \
	      --input-path $BASE.cluster.otus.uc.fa \
	      --output-path $BASE.cluster.otus.qza \
	      --type 'FeatureData[Sequence]'
    fi
    
    #BAYESIAN CLASSIFIER
    ##ASVs
    
    OUTDIR=./$BASE.ASVs_taxonomy_bayesianclassifier # for now save in the current dir
    if [[ ! -f $OUTDIR/classification.qza ]]; then
	rmdir $OUTDIR
	qiime feature-classifier classify-sklearn \
 	      --i-classifier $QIIMEDB/${DBVERSION}-classifier.qza \
  	      --i-reads $BASE.ASVs.qza \
  	      --output-dir $OUTDIR
    fi
    if [[ ! -f $OUTDIR/export/taxonomy.tsv ]]; then
	qiime tools export \
	      --input-path $OUTDIR/classification.qza \
	      --output-path $OUTDIR/export
    fi
    if [ ! -f $BASE.ASVs.qiime_bayesian_taxonomy ]; then
	module load amptk
	amptk taxonomy -f $BASE.ASVs.fa -i $BASE.otu_table.txt \
	      -t $OUTDIR/export/taxonomy.tsv -o $BASE.ASVs.qiime_bayesian_taxonomy --cpus $CPU --db ITS1
	module unload amptk
    fi

    ##OTUs
    OUTDIR=./$BASE.OTUs_taxonomy_bayesianclassifier # for now save in the current dir
    if [[ ! -f $OUTDIR/classification.qza ]]; then
	    rmdir $OUTDIR
    	qiime feature-classifier classify-sklearn \
 	  --i-classifier $QIIMEDB/${DBVERSION}-classifier.qza \
  	  --i-reads $BASE.cluster.otus.qza \
  	  --output-dir $OUTDIR
    fi
    if [ ! -f $OUTDIR/export/taxonomy.tsv ]; then
	qiime tools export \
	      --input-path $OUTDIR/classification.qza \
	      --output-path $OUTDIR/export
    fi
    if [ ! -f $BASE.cluster.qiime_bayesian_taxonomy ]; then
	module load amptk
	amptk taxonomy -f $BASE.cluster.otus.fa -i $BASE.cluster.otu_table.txt -t $OUTDIR/export/taxonomy.tsv -o $BASE.cluster.qiime_bayesian_taxonomy --cpus $CPU --db ITS1
	module unload amptk
    fi
    
    #BLAST CLASSIFIER
    ##ASVs
    OUTDIR=./$BASE.ASVs_taxonomy_BLAST # for now save in the current dir
    if [ ! -f $OUTDIR/classification.qza ]; then
	rmdir $OUTDIR
	qiime feature-classifier classify-consensus-blast \
	      --i-query $BASE.ASVs.qza \
	      --i-reference-taxonomy "$QIIMEDB/${DBVERSION}-taxonomy.qza" \
	      --i-reference-reads "$QIIMEDB/${DBVERSION}-sequences.qza" \
	      --output-dir $OUTDIR \
	      --p-perc-identity 0.80 \
	      --p-maxaccepts 1 \
	      --p-num-threads $CPU
    fi
    if [ ! -f $OUTDIR/export/taxonomy.tsv ]; then
	qiime tools export \
	      --input-path $OUTDIR/classification.qza \
	      --output-path $OUTDIR/export
    fi
    if [ ! -f $BASE.ASVs.qiime_blast_taxonomy ]; then
	module load amptk
	amptk taxonomy -f $BASE.ASVs.fa -i $BASE.otu_table.txt -t $OUTDIR/export/taxonomy.tsv -o $BASE.ASVs.qiime_blast_taxonomy \
	      --cpus $CPU --db ITS1
	module unload amptk
    fi

    ## OTUs
    OUTDIR=./$BASE.OTUs_taxonomy_BLAST # for now save in the current dir
    if [ ! -f $OUTDIR/classification.qza ]; then
	rmdir $OUTDIR
	qiime feature-classifier classify-consensus-blast \
	      --i-query $BASE.cluster.otus.qza \
	      --i-reference-taxonomy "$QIIMEDB/${DBVERSION}-taxonomy.qza" \
	      --i-reference-reads "$QIIMEDB/${DBVERSION}-sequences.qza" \
	      --output-dir $OUTDIR \
	      --p-perc-identity 0.80 \
	      --p-maxaccepts 1 \
	      --p-num-threads $CPU
    fi
    if [ ! -f $OUTDIR/export/taxonomy.tsv ]; then
	qiime tools export \
	      --input-path $OUTDIR/classification.qza \
	      --output-path $OUTDIR/export
    fi
    if [ ! -f $OUTDIR/$BASE.cluster.qiime_blast_taxonomy ]; then
	module load amptk
	amptk taxonomy -f $BASE.cluster.otus.fa -i $BASE.cluster.otu_table.txt \
	      -t $OUTDIR/export/taxonomy.tsv -o $BASE.cluster.qiime_blast_taxonomy --cpus $CPU --db ITS1
	module unload amptk
    fi
    
fi
