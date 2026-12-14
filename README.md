[![DOI](https://zenodo.org/badge/229880456.svg)](https://zenodo.org/badge/latestdoi/229880456)

# MEGAnE
**MEGAnE**, **M**obile **E**lement **G**enotyping **An**alysis **E**nvironment, identifies and genotypes polymorphic mobile elements from short-read whole genome shotgun sequencing data (WGS). The current version does not support whole exome sequencing data nor is it tuned to detect somatic polymorphisms. The initial release of MEGAnE officially supports human and mouse datasets. However, we designed MEGAnE to allow analysis of other species, if the end user provides a repeat library (e.g. consensus sequences from RepBase or Dfam).
  
MEGAnE (眼鏡 in Japanese) is pronounced like "mega" + "ne" as in "net." In Japanese, <i>megane</i> refers to a glass/lens that fine-tunes our vision enabling us to see something more clearly or understand truth.
  
**Currently MEGAnE is beta version. Please use this version at your own risk.**  
  
# This fork (fcliquet/MEGAnE)
Upstream has been inactive since 2023. This fork, from tag v1.0.0.beta (the `shoheikojima/megane:v1.0.0.beta` image), adds:

- **Reproducible calls.** Several steps depended on the order of files written by several threads, so calls, genotypes and hybrid-read counts varied between runs of the same genome:
  - `cpp/convert_rep_to_2bit_k11.cpp` read freed memory, so the repeat 11-mers used to pick unmapped reads for BLAST (about 1% of the expected set) differed from run to run;
  - `scripts/process_mapped_seq.py` kept the first of equally long mate reads; ties now go to the smallest read name;
  - `scripts/parse_blastn_result.py` flipped breakpoint and strand in place across a read's genome hits, kept every hit instead of the best e-value ones (a stale variable), and compared e-values as text; the query file of the culling BLAST is now sorted, since `-culling_limit` hits depend on query order;
  - `scripts/process_distant_read.py` dropped the last partial chunk of hybrid reads.

  On 13 genomes the fixes leave accuracy unchanged and cut run time by about 7% (fewer unmapped reads go to BLAST); six repeat runs on four genomes gave byte-identical calls, filters and genotypes. One source remains: with several threads, the culling BLASTs can keep a different hit among near-equal ones (a few lines out of tens of thousands; in the benchmark, one Alu record's subfamily list in 13 genomes). `-reproducible` removes it with BLAST `-mt_mode 1`, at the cost of 30% to 70% more run time. Record IDs are line numbers of `breakpoint_pairs.txt`, whose read lists are in thread order.
- **SVA rescue**, on by default (`-no_sva_rescue` turns it off; the output is then that of v1.0.0.beta with the fixes above). MEGAnE needs clipped reads aligned to the element at both breakpoints, and BLAST often fails on the 5' end of SVAs, so most SVAs were missed; reference SVAs gave false calls. `scripts/sva_rescue.py` adds one-sided SVA calls and others from MEGAnE's own intermediate files, filters SVA calls in or within 1 kb of a reference SVA (FILTER `RefSVA`), and calls homozygous the SVAs the genotyper leaves undecided. Changed or added records carry INFO `RESCUE=R0`–`R5`; Alu and L1 calls are unchanged except those relabelled SVA (R1).

On nine 1000 Genomes high-coverage genomes not used for tuning, against the HGSVC3 long-read call set, SVA recall rises from 0.25 to 0.77 and precision from 0.65 to 0.89, with 96% of true SVAs genotyped right.

v1.1.1 tightens one rescue rule: calls rebuilt from breakpoint pairs that the read-count filter removed (R4) now also need a hybrid read with its mate in SVA. On 10 parent-child trios from a research cohort, most R4 calls without one were in a child only: in neither parent, not called by MELT and absent from every other genome. The change halves the SVA calls found in a child but in neither parent (13.2 to 8.7 per child) and, on the nine genomes above, moves SVA precision from 0.865 to 0.887 and recall from 0.775 to 0.767. The threshold was chosen after these genomes had been scored, so their figures are no longer a blind test of it. The benchmark is in `bench/` (`bench/README.md`); unit tests run with `python -m unittest discover -s tests`.

v1.1.2 fixes the genotyper's fallback when a genome's depth-ratio density shows a single peak. For each insertion, MEGAnE compares the depth over the target-site duplication with the flanking depth, and fits the distribution of these ratios to place the heterozygous and homozygous peaks. When no valley separates them, v1.0.0.beta set the low outlier cut at `1 + peak × 0.25` instead of `1 + (peak − 1) × 0.25`, about 1.34 instead of 1.09, so most heterozygous calls of that genome were filtered as depth outliers (FILTER `D`). It happens in a few genomes, always the same ones: HG00096 among the benchmark's 21 (389 Alu calls filtered `D`, against at most about 20 in the others) and one of 46 genomes of a research cohort, where 92% of its `D` calls were PASS calls in a parent. In both, only FILTER changes, on heterozygous calls: sites and genotypes stay. HG00096's PASS recall against HGSVC3 rises from 0.636 to 0.889 and its precision from 0.877 to 0.886; it is one of the nine held-out genomes, whose pooled SVA precision and recall become 0.889 and 0.779 (v1.1.1: 0.887 and 0.767), and all classes together 0.886 and 0.888 (0.886 and 0.864). Genomes whose fit finds both peaks are unchanged.

v1.2.0 no longer searches the reads of fully unmapped pairs (neither mate mapped, RNAME `*`) for insertions; `-keep_unmapped_pairs` searches them as before. Unmapped reads whose mate is mapped are still searched. Fully unmapped pairs are mostly contamination: in saliva DNA, oral bacteria can put over 100 M reads there, and BLASTing them against the repeat library took one genome's unmapped-read stage from about 25 minutes to over 5 hours (whole run 6 h 50 min, 1 h 26 min with v1.2.0). On the 13 benchmark genomes, PASS sites, classes and copy numbers are unchanged in 12, and one gains a single Alu call (a false positive); precision, recall and genotypes of the nine held-out genomes are unchanged; run time is 5 to 15% shorter.

```
docker build --platform linux/amd64 -t fcliquet/megane:1.2.0 .   # Dockerfile: the upstream image plus this fork's changes
```

The image adds to MEGAnE `ps`, which Nextflow needs to collect task metrics, and reads CRAM 3.1: pysam 0.21.0, samtools 1.21, and the C++ readers relinked against htslib 1.21 (the base's pysam 0.15.2, samtools 1.14 and htslib 1.14 fail on CRAM 3.1 files written by recent samtools). Earlier images: `1.1.1-1` (v1.1.1 with `ps`), `1.1.1-2` (the same, reading CRAM 3.1).
  
# Citation
Mobile elements in human population-specific genome and phenotype divergence  
Shohei Kojima et al, bioRxiv 2022.03.25.485726; doi: https://doi.org/10.1101/2022.03.25.485726
  
# Quick guide
**Please see our [Wiki](https://github.com/shohei-kojima/MEGAnE/wiki) page for further instruction and details.**  

## Installation
MEGAnE can be available as docker and Singularity containers from [dockerhub](https://hub.docker.com/r/shoheikojima/megane).  
We highly recommend using such containers rather than preparing the required environment by yourself.  
  
```
# build for Singlarity
sudo singularity build MEGAnE.sif docker://shoheikojima/megane:v1.0.0.beta
# or 
singularity build --fakeroot MEGAnE.sif docker://shoheikojima/megane:v1.0.0.beta

# build for Docker
docker pull docker://shoheikojima/megane:v1.0.0.beta
```
  
## Input file
- MEGAnE can take a position-sorted BAM and CRAM file aligned by BWA-MEM and DRAGEN (in the case of DRAGEN, `-skip_unmapped` should be specified).  
- MEGAnE only supports paired-end WGS. Single-end WGS is not compatible. MEGAnE does not support WES.  
- We recommend to analyze WGS of 25x or higher depth, but it can also analyze 15x depth WGS by using the `-lowdep` option.  
- MEGAnE has a best performance with WGS of 150-bp or longer read length. We do not recommend to use WGS of less than 100-bp.  
- For more details, please see our [Wiki](https://github.com/shohei-kojima/MEGAnE/wiki) page.  
  
## In-depth usage
Please see our [Wiki](https://github.com/shohei-kojima/MEGAnE/wiki) page.  
  
## Quick usage for human WGS

### Step 0. Prepare MEGAnE k-mer file
- Before analyzing your BAM/CRAM files, you need to make MEGAnE k-mer files from your human reference genome (e.g. GRCh38DH, hs37d5, etc).  
- Usually, this takes ~10 min and requires ~50GB RAM.  
  
```
sif=/path/to/MEGAnE.sif

singularity exec ${sif} build_kmerset \
-fa /path/to/reference_human_genome.fa \
-prefix reference_human_genome \
-outdir megane_kmer_set
```
  
### Step 1. Call and genotype polymorphic MEs
- MEGAnE can analyze both BAM and CRAM format.  
- MEGAnE supports BAM/CRAM mapping to both GRCh37- and GRCh38-related genomes.  
- One 30x human WGS takes ~1 hour using 4 threads.  
  
```
sif=/path/to/MEGAnE.sif

# In the case of BAM file mapping to GRCh37-related genome (e.g. hs37d5, human_g1k_v37, hg19)
singularity exec ${sif} call_genotype_37 \
-i /path/to/input.bam \
-fa /path/to/reference_human_genome.fa \
-mk /path/to/megane_kmer_set/reference_human_genome.mk \
-outdir MEGAnE_result_test \
-sample_name test_sample \
-p 4

# In the case of CRAM file mapping to GRCh38-related genome (e.g. GRCh38DH, hg38)
singularity exec ${sif} call_genotype_38 \
-i /path/to/input.cram \
-fa /path/to/reference_human_genome.fa \
-mk /path/to/megane_kmer_set/reference_human_genome.mk \
-outdir MEGAnE_result_test \
-sample_name test_sample \
-p 4
```
  
### Step 2. Joint calling
- After analyzing multiple BAM/CRAM files, you can make a joint call.  
- This will take several hours when merging 1000s samples.  
- MEGAnE supports joint calling from massive WGS (e.g. 10s of thousands). For more details, please see the [Wiki](https://github.com/shohei-kojima/MEGAnE/wiki) page.  
  
```
sif=/path/to/MEGAnE.sif

# first, list up samples (output directories from Step 1) you are going to merge
ls -d /path/to/[all_output_directories] > dirlist.txt

# merge non-reference ME insertions
singularity exec ${sif} joint_calling_hs \
-merge_mei \
-f dirlist.txt \
-fa /path/to/reference_human_genome.fa \
-cohort_name test

# merge reference ME polymorphisms
singularity exec ${sif} joint_calling_hs \
-merge_absent_me \
-f dirlist.txt \
-fa /path/to/reference_human_genome.fa \
-cohort_name test
```
  
### (Optional) Step 3. Make a joint call for haplotype phasing
- The step 2 above will generate two VCF files. This step merges the two files generated in the step 2.  
- When merging the two VCF files, MEGAnE removes multi-allelic variants.  
- This is particularly useful when you do haplotype phasing using MEGAnE's results.  
  
```
sif=/path/to/MEGAnE.sif

singularity exec ${sif} reshape_vcf \
-i /path/to/jointcall_out/[cohort_name]_MEI_jointcall.vcf \
-a /path/to/jointcall_out/[cohort_name]_MEA_jointcall.vcf \
-cohort_name test
```
  
### (Optional) Example haplotype phasing of MEGAnE's result  
- Here is one example of how to phase MEGAnE's result.  
- This step requires external softwares.  
  
```
threads=6
memory=30000

# first, generate a SNP VCF
snp_vcf=/path/to/SNP.vcf chr=1
exclude=/path/to/vcf_for_phasing/cohort_name_biallelic.bed.gz
chr=1

plink2 \
--threads ${threads} \
--memory ${memory} \
--vcf ${snp_vcf} \
--make-pgen \
--max-alleles 2 \
--mac 2 \
--hwe 1e-6 \
--chr ${chr} \
--indiv-sort natural \
--exclude bed0 ${exclude} \
--export vcf bgz \
--out SNP


# next, generate a ME VCF
me_vcf=/path/to/vcf_for_phasing/[cohort_name]_biallelic.vcf.gz

plink2 \
--threads ${threads} \
--memory ${memory} \
--vcf ${me_vcf} \
--make-pgen \
--max-alleles 2 \
--mac 2 \
--hwe 1e-6 \
--chr ${chr} \
--indiv-sort natural \
--vcf-half-call missing \
--export vcf bgz \
--out ME


# merge SNP and ME VCFs
cat SNP.vcf.gz > _SNP_ME.vcf.gz
zcat ME.vcf.gz | grep -v '#' | pigz -c >> _SNP_ME.vcf.gz
zcat _SNP_ME.vcf.gz | pigz -c > SNP_ME.vcf.gz
rm  _SNP_ME.vcf.gz

plink2 \
--threads ${threads} \
--memory ${memory} \
--vcf SNP_ME.vcf.gz \
--make-pgen \
--sort-vars \
--vcf-half-call missing \
--out SNP_ME

plink2 \
--threads ${threads} \
--memory ${memory} \
--pfile SNP_ME \
--export vcf bgz \
--out SNP_ME_sorted

tabix SNP_ME_sorted.vcf.gz


# haplotype-phasing
map=/path/to/genetic_map

shapeit4 \
--input SNP_ME_sorted.vcf.gz \
--map ${map} \
--region ${chr} \
--thread ${threads} \
--output SNP_ME.phased.vcf.gz
```

# Acknowledgement
- MEGAnE uses thread-pool in this page: https://github.com/progschj/ThreadPool
- MEGAnE uses htslib: https://github.com/samtools/htslib
- MEGAnE wraps [BLAST](https://blast.ncbi.nlm.nih.gov/Blast.cgi), [samtools](https://www.htslib.org), [bedtools](https://bedtools.readthedocs.io/en/latest/).
- MEGAnE was developed by Shohei Kojima and Nicholas F. Parrish at [RIKEN](https://www.riken.jp/en/research/labs/ims/genom_immunobiol_riken_hakubi/index.html) with great input from Atsushi Takeda and Michiaki Hamada at [Waseda University](https://www.hamadalab.com).
