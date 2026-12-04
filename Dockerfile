# fcliquet/megane: MEGAnE v1.0.0.beta (shoheikojima/megane:v1.0.0.beta) with this fork's changes:
#  - cpp/convert_rep_to_2bit_k11.cpp: repeat k-mer builder fixed (v1.0.0.beta read freed memory; calls varied
#    from run to run), recompiled here with the image's own g++ 6.3;
#  - Python fixes for steps that depended on thread order (README.md, "Reproducible calls"; -reproducible for the
#    culling BLASTs);
#  - scripts/sva_rescue.py and the VCF writers: SVA rescue (on by default; -no_sva_rescue turns it off).
# The base image provides Python 3.7, samtools 1.14, BLAST 2.12, the compiled htslib-based libraries, the BLAST
# database and RepeatMasker output of GRCh38_full_analysis_set_plus_decoy_hla, and the call_genotype_38 wrapper.
#   docker build --platform linux/amd64 -t fcliquet/megane:1.1.1-1 .
FROM shoheikojima/megane:v1.0.0.beta

# ps, which Nextflow needs to collect task metrics. The base is Debian 9, whose archive's signing keys have
# expired, so it comes from conda-forge, in an environment of its own that leaves MEGAnE's Python untouched.
RUN conda create -y -q -p /opt/procps -c conda-forge --override-channels procps-ng=4.0.1 \
 && conda clean -y -a \
 && ln -s /opt/procps/bin/ps /usr/local/bin/ps

COPY 0_build_kmer_set.py 1_indiv_call_genotype.py 2_joint_calling.py 3_reshape_vcf_for_imputation.py init.py \
     /usr/local/bin/MEGAnE/
COPY scripts/*.py /usr/local/bin/MEGAnE/scripts/
COPY cpp/convert_rep_to_2bit_k11.cpp cpp/*.hpp cpp/*.h /usr/local/bin/MEGAnE/cpp/
RUN cd /usr/local/bin/MEGAnE/cpp \
 && g++ -shared -fPIC -O2 -o convert_rep_to_2bit_k11.so convert_rep_to_2bit_k11.cpp
COPY tests /usr/local/bin/MEGAnE/tests
RUN cd /usr/local/bin/MEGAnE && python -m unittest discover -s tests

LABEL org.opencontainers.image.source="https://github.com/fcliquet/MEGAnE" \
      org.opencontainers.image.version="1.1.1" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.description="MEGAnE v1.0.0.beta with reproducibility fixes and SVA rescue"
