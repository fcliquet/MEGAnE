#!/usr/bin/env python3
"""Genotypes for the SVA calls added by sva_rescue.py (phase 3 of the SVA plan), with MEGAnE's own genotyper.

    sva_genotype.py bed --rescued-vcf rescued/<set>/S.vcf --candidates cand.tsv --run-dir $WORK/runs/kmerfix \
        --sample S --out $WORK/geno/<set>/S/MEI_final_gaussian.bed
    run_megane_geno.sh S <set>          # call_genotype_38 -only_geno -only_ins on that directory
    sva_genotype.py merge --rescued-vcf rescued/<set>/S.vcf \
        --geno-vcf $WORK/geno/<set>/S/MEI_final_gaussian_genotyped.vcf --out genotyped/<set>/S.vcf [--undecided hom]

bed writes MEGAnE's MEI_final_gaussian.bed of the run with one line added per added SVA record (RESCUE=R3, R4
or R5), with the breakpoints MEGAnE would have written:
  R3  the anchor is the SVA clip cluster; the other breakpoint is the commonest position of clipped reads on
      the other side within 50 bp (overhang.fa). An R clip (mapped part ending at the junction) gives
      MEI_left:ref_pos, an L clip MEI_right:ref_pos, as in MEGAnE's pairs.
  R4  the pooled record (breakpoint_pairs_pooled_all) the call came from.
  R5  no clipped read: both breakpoints at the site.
The added lines are marked confidence:low. MEGAnE fits its genotype thresholds (depth at the target-site
duplication, discordant read counts) on confidence:high calls only, so they do not move the thresholds; only
the median spanning-read count is taken over all calls.

merge copies MEGAnE's copy number (FORMAT/CN) of each added record into the rescued VCF, replacing the
placeholder GT 0/1. With --undecided hom, a PASS SVA record whose CN is 1.5 (MEGAnE undecided: depth at the
target-site duplication says two copies, discordant reads too few) gets CN 2. Discordant reads are those
whose clipped or mate sequence BLAST assigns to the element, and BLAST often fails on SVA, so the discordant
count is a weak witness for SVAs. Other records are left as they are.
"""
import argparse, collections, csv, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sva_rescue as R  # noqa: E402

ADDED = ("R3", "R4", "R5")


def added_records(vcf):
    """IDs rescue_<rule>_<chrom>_<pos> of the added records, in file order."""
    out = []
    for line in open(vcf):
        if line.startswith("#"):
            continue
        f = line.split("\t", 3)
        m = re.match(r"rescue_(R\d)_(.+)_(\d+)$", f[2])
        if m and m.group(1) in ADDED:
            out.append((f[2], m.group(1), m.group(2), int(m.group(3))))
    return out


def opposite_mode(d, wants):
    """wants: {(chrom, side): [anchor positions]} -> {(chrom, side, anchor): commonest clip position within
    TSD distance on that side}, from overhang.fa (clipped reads of any label, or none)."""
    near = collections.defaultdict(collections.Counter)
    srt = {k: sorted(v) for k, v in wants.items()}
    p = R.find(d, "overhang.fa")
    with R.opn(p) as f:
        for head in f:
            next(f)
            for rd in head[1:].rstrip().strip(";").split(";"):
                m = R.CLIP.match(rd)
                if not m:
                    continue
                key = (m.group(1), m.group(4))
                if key not in srt:
                    continue
                q = int(m.group(3)) if m.group(4) == "R" else int(m.group(2))
                for a in srt[key]:
                    if abs(q - a) < R.TSD_GAP:
                        near[(key[0], key[1], a)][q] += 1
    return {k: c.most_common(1)[0][0] for k, c in near.items()}


def ival(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return 0


def cmd_bed(a):
    recs = added_records(a.rescued_vcf)
    cand = {}
    for r in csv.DictReader(open(a.candidates), delimiter="\t"):
        if r["sample"] == a.sample and r["rule"] in ADDED:
            cand[(r["rule"], r["chrom"], int(r["pos"]))] = r
    d = os.path.join(a.run_dir, a.sample)
    # R3: positions of the other breakpoint
    wants = collections.defaultdict(list)
    for rid, rule, c, p in recs:
        if rule == "R3":
            wants[(c, R.other(cand[(rule, c, p)]["side"]))].append(p)
    opp = opposite_mode(d, wants) if wants else {}
    # R4: pooled records by site
    pooled = {}
    if any(rule == "R4" for _, rule, _, _ in recs):
        for line in R.opn(R.find(d, "breakpoint_pairs_pooled_all.txt")):
            f = line.rstrip("\n").split("\t")
            if f[7] == R.SVA:
                pooled[(f[0], (int(f[1]) + int(f[2])) // 2)] = f
    lines = []
    n = collections.Counter()
    for rid, rule, c, p in recs:
        r = cand[(rule, c, p)]
        hl, hr = ival(r.get("hyb_left_plus")), ival(r.get("hyb_right_minus"))
        if rule == "R3":
            side = r["side"]
            q = opp.get((c, R.other(side), p), p)
            n["R3_no_opposite"] += q == p
            if side == "R":
                left, right, cl, cr = p, q, ival(r["sva_clips"]), ival(r["clips_opp_any"])
            else:
                left, right, cl, cr = q, p, ival(r["clips_opp_any"]), ival(r["sva_clips"])
        elif rule == "R4":
            f = pooled[(c, p)]
            left, cl = (int(x) for x in f[3].split(":"))
            right, cr = (int(x) for x in f[4].split(":"))
            hl, hr = ival(f[12]), ival(f[13])
        else:
            left = right = p
            cl = cr = 0
        n[rule] += 1
        lines.append([c, str(min(left, right)), str(max(left, right)), R.SVA,
                      f"MEI_left:ref_pos={left},chimeric={cl},hybrid={hl}",
                      f"MEI_right:ref_pos={right},chimeric={cr},hybrid={hr}",
                      "confidence:low", "unique:yes,50bp_or_longer:yes,orig_conf:low",
                      f"subfamily_pred:status=FAILED,RESCUE={rule}", "3transduction:no", f"ID={rid};"])
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as o:
        for line in open(os.path.join(d, "MEI_final_gaussian.bed")):
            o.write(line)
        for f in lines:
            o.write("\t".join(f) + "\n")
    print(f"{a.sample}: {dict(n)}", file=sys.stderr)


def cmd_merge(a):
    cn = {}
    for line in open(a.geno_vcf):
        if not line.startswith("#"):
            f = line.rstrip("\n").split("\t")
            cn[f[2]] = dict(zip(f[8].split(":"), f[9].split(":"))).get("CN", ".")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    n = collections.Counter()
    with open(a.out, "w") as o:
        for line in open(a.rescued_vcf):
            if line.startswith("#"):
                o.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if f[2].startswith("rescue_"):
                f[8], f[9] = "CN", cn.get(f[2], ".")
                n["added_" + f[9]] += 1
            if a.undecided == "hom" and f[6] == "PASS" and "SVTYPE=" + R.SVA in f[7] and f[8] == "CN" \
                    and f[9] == "1.5":
                f[9] = "2"
                f[7] += ";CN_UNDECIDED=hom"
                n["undecided_to_hom"] += 1
            o.write("\t".join(f) + "\n")
    print(f"{os.path.basename(a.out)}: {dict(n)}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    b = sub.add_parser("bed")
    b.add_argument("--rescued-vcf", required=True)
    b.add_argument("--candidates", required=True)
    b.add_argument("--run-dir", required=True)
    b.add_argument("--sample", required=True)
    b.add_argument("--out", required=True)
    m = sub.add_parser("merge")
    m.add_argument("--rescued-vcf", required=True)
    m.add_argument("--geno-vcf", required=True)
    m.add_argument("--undecided", choices=("keep", "hom"), default="keep")
    m.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.cmd == "bed":
        cmd_bed(a)
    elif a.cmd == "merge":
        cmd_merge(a)
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
