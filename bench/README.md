# SVA benchmark harness

Scripts to measure and improve how MEGAnE calls SVA insertions, against the HGSVC3 long-read MEI call set,
on public 1000 Genomes high-coverage genomes. Work in progress on the `sva-prototype` branch of this fork.

Starting point (MEGAnE v1.0.0.beta, four genomes HG00731, HG00732, HG00733, NA19240): of 331 true SVAs,
75 PASS, 62 filtered `LC`, 21 called as Alu, 173 not called. Most uncalled SVAs have clipped reads on one
side only, so no breakpoint pair forms. On the same genomes xTea finds 92% of SVAs and MELT 87%.

## Files

| File | Purpose |
|---|---|
| `samples.tsv` | genomes, role (`tune` for development, `heldout` for the final test only), population, MD5, S3 URL of the CRAM |
| `env.sh` | paths (work dir, reference, k-mer set, image, truth); defaults are for the Maestro cluster, override in the environment |
| `submit.sh` | downloads missing CRAMs, then runs MEGAnE with `-keep` per sample (SLURM) |
| `fetch_cram.sh` | chunked, MD5-checked download of a CRAM and its `.crai` |
| `run_megane.sh` | one `call_genotype_38 -keep` run; with `MEGANE_SRC=<checkout>`, the checkout's Python files replace the image's; with `MEGANE_SO=<dir>`, the `.so` files in `<dir>` replace the image's |
| `build_cpp.sh` | compiles this checkout's htslib-free C++ libraries inside the image, for `MEGANE_SO` |
| `check_rep_kmers.py` | checks `convert_rep_to_2bit_k11.so` against an independent count of repeat 11-mers, over several runs |
| `score_mei.py` | precision, recall, genotype agreement per family against HGSVC3 |
| `sva_status.py` | what MEGAnE did with each true SVA, using the final VCF and the intermediate files |
| `sva_funnel.py` | for each true insertion of a family, the last MEGAnE step that still has it (evidence, pair, kept, pooled, filtered, final, PASS) and what failed there; needs the reference RepeatMasker `.out` given to MEGAnE (`-repout`, copied out of the image) |
| `sva_rescue.py` | SVA rescue prototype: `candidates` writes candidate sites with features (and truth labels), `apply` writes MEGAnE's VCF with the SVA calls kept by a rule file |
| `rules/frozen_v1_R5.json` | rule set frozen on the tuning genomes (primary); `frozen_v1.json` is the same without the hybrid-only rule R5 |
| `sva_genotype.py` | genotypes for the SVA calls added by `sva_rescue.py` with MEGAnE's own genotyper: `bed` adds them (`confidence:low`, so MEGAnE's fitted thresholds do not move) to the run's `MEI_final_gaussian.bed`, `merge` copies the copy numbers into the rescued VCF; `--undecided hom` calls undecided (CN 1.5) PASS SVAs homozygous |
| `run_megane_geno.sh` | `call_genotype_38 -only_geno -only_ins` on `$WORK/geno/<label>/<sample>`, with depth and sex from the original run's log |
| `check_rescue_port.py` | runs the in-pipeline rescue (`scripts/sva_rescue.py`) on a kept run and compares its added calls and decisions with the prototype's |
| `compare_vcf.py` | regression check of two MEGAnE insertion VCFs of a genome, record by record (by ID), with the kind of each difference |
| `sva_5prime.py` | for each site of the funnel table, the clipped reads at the SVA 5′ junction: how many, BLAST hits before thresholds, hexamer content, and the class of the 5′ end |

## Reproducibility: the repeat k-mer bug

v1.0.0.beta gives different calls on the same CRAM from run to run (HG00732: 13 calls, some filters and
copy numbers, including SVA PASS calls). The cause is `cpp/convert_rep_to_2bit_k11.cpp`, which builds the
repeat 11-mer set used to choose which unmapped reads go to BLAST: it stored `seq.c_str()` of a string it
then cleared and refilled, and returned `c_str()` of a destroyed local, so it read reused or freed memory.
On `docs/Dfam3.2_human.rep` it kept about 19,000 of the 1,911,538 repeat 11-mers (1%), plus a few hundred
that occur in no repeat, and a different set in every process. The first k-mer of each sequence also
skipped base 10, and the largest k-mer was dropped when duplicated. The fixed builder in this branch gives
exactly the expected set, identical across runs (`check_rep_kmers.py`). Only unmapped reads are screened
with this set (the same check on clipped reads is commented out upstream), so the fix changes the
unmapped-read evidence and the BLAST load, nothing else.

## Inputs not in the repository

In `$WORK` (see `env.sh`):

- reference `GRCh38_full_analysis_set_plus_decoy_hla.fa` (+ `.fai`), as used for the 1000G high-coverage CRAMs;
- the k-mer set from `build_kmerset` on that reference;
- the image `docker://shoheikojima/megane:v1.0.0.beta` as a SIF;
- `MEI_Callset_GRCh38.ALL.20241211.csv.gz` (HGSVC3, Logsdon et al. 2025, supplementary MEI table);
- `cytoBand.txt.gz` (UCSC hg38).

## Usage

```bash
bench/submit.sh baseline tune                     # v1.0.0.beta with -keep on the tuning genomes
MEGANE_SRC=$WORK/MEGAnE bench/submit.sh proto1 tune   # same with this checkout's Python code
bench/build_cpp.sh $WORK/so/kmerfix                   # fixed k-mer builder, compiled in the image
MEGANE_SO=$WORK/so/kmerfix bench/submit.sh kmerfix tune   # image Python + fixed k-mer builder
python3 bench/sva_status.py --truth $TRUTH --cytoband $CYTOBAND --run-dir $WORK/runs/baseline
printf "megane\tHG00731\tPASS\t$WORK/runs/baseline/HG00731/MEI_final_gaussian_genotyped.vcf\n" > calls.tsv
python3 bench/score_mei.py --truth $TRUTH --cytoband $CYTOBAND --calls calls.tsv --out baseline
```

`score_mei.py` reads a whitespace-separated table `tool sample set path`; a set name starting with `PASS`
keeps PASS records only, and one ending in `gt` keeps calls genotyped 0/1 or 1/1. `--trio FATHER,MOTHER,CHILD` (repeatable)
sets the trios of the Mendelian check; `gt_right_of_tp` is the share of true calls with the right genotype. MEGAnE genotypes are read
from `FORMAT/CN` (1 = 0/1, 2 = 1/1).

Do not tune anything on the `heldout` genomes: score them once, with frozen settings.
