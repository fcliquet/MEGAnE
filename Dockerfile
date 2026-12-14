# fcliquet/megane: MEGAnE v1.0.0.beta (shoheikojima/megane:v1.0.0.beta) with this fork's changes:
#  - cpp/convert_rep_to_2bit_k11.cpp: repeat k-mer builder fixed (v1.0.0.beta read freed memory; calls varied
#    from run to run), recompiled here with the image's own g++ 6.3;
#  - Python fixes for steps that depended on thread order (README.md, "Reproducible calls"; -reproducible for the
#    culling BLASTs);
#  - scripts/sva_rescue.py and the VCF writers: SVA rescue (on by default; -no_sva_rescue turns it off).
#  - v1.2.0: reads of fully unmapped pairs are not searched (-keep_unmapped_pairs searches them).
# The base image provides Python 3.7, samtools 1.14 (replaced here by 1.21, see below), BLAST 2.12, the compiled htslib-based libraries, the BLAST
# database and RepeatMasker output of GRCh38_full_analysis_set_plus_decoy_hla, and the call_genotype_38 wrapper.
#   docker build --platform linux/amd64 -t fcliquet/megane:1.2.0 .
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
# CRAM 3.1 input. Production CRAMs are CRAM 3.1, which the base cannot read at three places:
#  - pysam 0.15.2 (htslib 1.9): "OSError: truncated file" in initial_check.py. pysam 0.21.0 (htslib 1.17) replaces
#    it: the last pysam with a wheel for this Python 3.7 and Debian 9's glibc 2.24; pip 19 cannot see that wheel's
#    tag, hence pip 23.2.1 first; the conda package goes with --force, so nothing depending on it is touched;
#  - the C++ readers extract_discordant.so and extract_unmapped.so, linked to the bundled htslib 1.14, which fails on
#    these files ("Failure to decode slice"): relinked, from the base's own sources, against htslib 1.21;
#  - samtools 1.14, which the wrappers put first on PATH: samtools 1.21 replaces it in the wrappers.
# htslib and samtools 1.21 are built with the image's gcc 6.3 against the system zlib, bz2, lzma and curl.
ARG HTS_VERSION=1.21
RUN python -m pip install -q --no-cache-dir pip==23.2.1 \
 && conda remove -y -q --force pysam \
 && python -m pip install -q --no-cache-dir --only-binary=:all: pysam==0.21.0 \
 && V=${HTS_VERSION} && mkdir -p /tmp/hts && cd /tmp/hts \
 && wget -q https://github.com/samtools/samtools/releases/download/$V/samtools-$V.tar.bz2 \
 && /opt/conda/bin/bzip2 -dc samtools-$V.tar.bz2 | tar -xf - \
 && cd samtools-$V/htslib-$V && ./configure -q --prefix=/opt/htslib-$V && make -s -j4 && make -s install \
 && cd .. && ./configure -q --prefix=/opt/samtools-$V --without-curses --with-htslib=/opt/htslib-$V \
      LDFLAGS="-Wl,-rpath,/opt/htslib-$V/lib" && make -s -j4 && make -s install \
 && cd / && rm -rf /tmp/hts \
 && cd /usr/local/bin/MEGAnE/cpp \
 && for p in extract_discordant extract_unmapped; do \
      g++ -shared -fPIC -I /opt/htslib-$V/include -L /opt/htslib-$V/lib -pthread -O2 -o $p.so $p.cpp -lhts \
        -Wl,-rpath=/opt/htslib-$V/lib; \
    done \
 && sed -i "s#/usr/local/bin/samtools-1.14#/opt/samtools-$V/bin#" /usr/local/bin/build_kmerset /usr/local/bin/call_genotype \
      /usr/local/bin/call_genotype_37 /usr/local/bin/call_genotype_38 /usr/local/bin/joint_calling \
      /usr/local/bin/joint_calling_hs /usr/local/bin/reshape_vcf \
 && ! grep -l samtools-1.14 /usr/local/bin/* 2>/dev/null \
 && python -c "import pysam; assert pysam.__version__ == '0.21.0'" \
 && /opt/samtools-$V/bin/samtools --version | grep -q "^samtools $V" \
 && ldd extract_discordant.so extract_unmapped.so | grep -c "/opt/htslib-$V/lib/libhts" | grep -qx 2

COPY tests /usr/local/bin/MEGAnE/tests
RUN cd /usr/local/bin/MEGAnE && python -m unittest discover -s tests

LABEL org.opencontainers.image.source="https://github.com/fcliquet/MEGAnE" \
      org.opencontainers.image.version="1.2.0" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.description="MEGAnE v1.0.0.beta with reproducibility fixes, SVA rescue, CRAM 3.1 input and fully unmapped pairs skipped"
