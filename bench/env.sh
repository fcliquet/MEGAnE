# Paths for the SVA benchmark harness. Override any of them in the environment before sourcing.
# Defaults are for the Maestro cluster (Institut Pasteur), where the benchmark runs.
: "${WORK:=/pasteur/appa/scratch/fcliquet/mei_bench}"         # work dir: CRAMs, image, runs, logs
: "${REF:=$WORK/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa}"  # 1000G high-coverage reference
: "${MK:=$WORK/megane_kmer/GRCh38_1kg.mk}"                     # build_kmerset output for REF
: "${SIF:=$WORK/sif/megane_v1.0.0.beta.sif}"                   # docker://shoheikojima/megane:v1.0.0.beta
: "${CRAM_DIR:=$WORK/cram_s3}"                                 # <sample>.final.cram + .crai
: "${TRUTH:=$WORK/MEI_Callset_GRCh38.ALL.20241211.csv.gz}"     # HGSVC3 MEI table (not committed)
: "${CYTOBAND:=$WORK/cytoBand.txt.gz}"                         # UCSC hg38 cytoBand
: "${SLURM_OPTS:=-p ghfc --qos=ghfc}"
export WORK REF MK SIF CRAM_DIR TRUTH CYTOBAND SLURM_OPTS
