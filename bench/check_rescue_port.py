#!/usr/bin/env python3
"""Checks the in-pipeline SVA rescue (scripts/sva_rescue.py) against the bench prototype on a kept run.

    check_rescue_port.py --run-dir $WORK/runs/kmerfix/S --bench-bed $WORK/geno/frozen_v1_R5/S/MEI_final_gaussian.bed \
        --bench-vcf $WORK/rescued/frozen_v1_R5/S.vcf --rep docs/Dfam3.2_human.rep --repout <RepeatMasker .out> \
        --repremove docs/human_non_ME_rep_headers.txt --cytoband $CYTOBAND --workdir /tmp/x \
        --sva-rules bench/rules/frozen_v1_R5.json

Runs sva_rescue.rescue() on the run's intermediate files (gzipped by -keep) and a copy of its
MEI_final_gaussian.bed, then compares the added BED lines with those of sva_genotype.py bed, and the R0, R1 and
R2 decisions with the RESCUE tags of sva_rescue.py apply. The prototype's candidates were built with --truth,
which drops sites near centromeres (score_mei.excluded); differences there are reported apart.
"""
import argparse, logging, os, re, shutil, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import score_mei as S  # noqa: E402
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))  # before bench/: scripts/sva_rescue.py, not the prototype
import log  # noqa: E402
import sva_rescue  # noqa: E402


class NS:
    pass


def added_lines(path, n_orig):
    out = {}
    for i, line in enumerate(open(path)):
        if i >= n_orig:
            f = line.rstrip("\n").split("\t")
            out[f[-1]] = f[:8] + f[9:]  # field 8 (subfamily_pred) differs by design
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("run-dir", "bench-bed", "bench-vcf", "rep", "repout", "repremove", "cytoband", "workdir"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--sva-rules", help="rules JSON; the default rules changed in v1.1.1, so pass "
                    "bench/rules/frozen_v1_R5.json to compare with the prototype")
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    log.logger = logging.getLogger("check")
    os.makedirs(a.workdir, exist_ok=True)
    final = os.path.join(a.workdir, "MEI_final_gaussian.bed")
    shutil.copy(os.path.join(a.run_dir, "MEI_final_gaussian.bed"), final)
    n_orig = sum(1 for _ in open(final))
    fn = NS()
    for k, name in (("overhang_MEI", "overhang_to_MEI_list.txt"), ("overhang_pA", "overhang_pA.txt"),
                    ("additional_pA", "overhang_additional_pA.txt"), ("hybrid", "hybrid_reads.txt"),
                    ("overhang_fa", "overhang.fa"), ("bp_merged_all", "breakpoint_pairs_pooled_all.txt"),
                    ("bp_merged_filt_g", "breakpoint_pairs_pooled_filtered_gaussian.txt")):
        setattr(fn, k, os.path.join(a.run_dir, name))
    fn.bp_final_g = final
    args = NS()
    args.outdir, args.sva_rules, args.rep, args.repout = a.workdir, a.sva_rules, a.rep, a.repout
    args.rep_headers_to_be_removed = {l.strip().replace(" ", "_") for l in open(a.repremove) if l.strip()}
    sva_rescue.rescue(args, None, fn)

    cen = S.centromeres(a.cytoband)
    port = added_lines(final, n_orig)
    bench = added_lines(a.bench_bed, sum(1 for _ in open(os.path.join(a.run_dir, "MEI_final_gaussian.bed"))))
    def report(name, mine, theirs, where):
        only_p = sorted(set(mine) - set(theirs))
        only_b = sorted(set(theirs) - set(mine))
        diff = sorted(k for k in set(mine) & set(theirs) if mine[k] != theirs[k])
        near_cen = [k for k in only_p + only_b if S.excluded(*where(k), cen)]
        print(f"{name}: port {len(mine)}, bench {len(theirs)}, same {len(set(mine) & set(theirs)) - len(diff)}, "
              f"differ {len(diff)}, port only {len(only_p)}, bench only {len(only_b)} "
              f"(of which near centromeres {len(near_cen)})")
        for k in diff[:5]:
            print("  differ", k, mine[k], theirs[k], sep="\n    ")
        for k in [k for k in only_p + only_b if k not in near_cen][:10]:
            print("  only in", "port" if k in mine else "bench", k)
    def site(k):
        m = re.match(r"ID=rescue_R\d_(.+)_(\d+);", k)
        return m.group(1), int(m.group(2))
    report("added BED lines", port, bench, site)

    acts = {}
    for line in open(os.path.join(a.workdir, sva_rescue.ACTIONS_FILE)):
        if not line.startswith("#"):
            f = line.split("\t")
            if f[1] in ("R0", "R1", "R2"):
                acts[f[0]] = (f[1], f[2], int(f[3]))
    bacts = {}
    for line in open(a.bench_vcf):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        m = re.search(r"RESCUE=(R[012])", f[7])
        if m:
            bacts[f[2]] = (m.group(1), f[0], int(f[1]))
    # R0 in the port lists every SVA call near a reference SVA; it is applied only to those that would PASS
    pass_ids = {line.split("\t")[2] for line in open(os.path.join(a.run_dir, "MEI_final_gaussian_genotyped.vcf"))
                if not line.startswith("#") and line.split("\t")[6] == "PASS"}
    acts = {k: v for k, v in acts.items() if v[0] != "R0" or k in pass_ids}
    report("R0/R1/R2 decisions", {k: v[0] for k, v in acts.items()}, {k: v[0] for k, v in bacts.items()},
           lambda k: (acts.get(k) or bacts.get(k))[1:])


if __name__ == "__main__":
    main()
