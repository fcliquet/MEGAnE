#!/usr/bin/env python3
"""SVA rescue prototype (phase 2 of the SVA plan): candidate sites with features, then rescued VCFs.

    sva_rescue.py candidates --run-dir $WORK/runs/kmerfix --samples HG00731 ... \
        --rmout ref/GRCh38_full_analysis_set_plus_decoy_hla.fa.out --rep docs/Dfam3.2_human.rep \
        --repremove docs/human_non_ME_rep_headers.txt [--truth T --cytoband C] --out cand.tsv
    sva_rescue.py apply --candidates cand.tsv --rules rules.json --run-dir ... --out-dir rescued/

Reads only MEGAnE's own output and intermediate files (a run with -keep). Candidates, one row per site:
  R3  one-sided: a cluster of clipped reads aligned to SVA (overhang_to_MEI_list) with no MEGAnE call within
      100 bp. Features: clipped reads of any label on the other side within TSD distance (overhang.fa, before
      BLAST), poly-A clips on each side, hybrid reads whose mate is in SVA (hybrid_reads), with their
      orientation, and distance to a reference SVA.
  R5  hybrid-only: a cluster of hybrid reads with an SVA mate and no SVA clipped read and no call nearby.
  R2  an SVA call MEGAnE filtered LC (MEI_final_gaussian.bed): its read counts, e-values, hybrid reads.
  R4  an SVA record pooled but filtered out (breakpoint_pairs_pooled_all minus _filtered_gaussian).
  R1  a non-SVA call (Alu or L1) with hybrid reads whose mate is in SVA.
  R0  an SVA call MEGAnE PASSes; apply demotes the ones that pass the R0 rule (e.g. inside a reference SVA).
With --truth, each row gets a label: new (true SVA within 100 bp not yet called PASS as SVA), called (true SVA
already PASS), other_family (a true Alu or L1 within 100 bp), false (none), plus whether a true SVA of another
HGSVC3 genome lies within 100 bp (pop).
apply keeps the candidates that pass the rules in a JSON file and writes, per sample, MEGAnE's VCF with the
added SVA records (INFO RESCUE=<rule>) and the rescued LC or relabelled records set to PASS.
"""
import argparse, bisect, collections, csv, gzip, json, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score_mei as S  # noqa: E402

SVA = "Retroposon/SVA"
CLIP = re.compile(r"([^:]+):(\d+)-(\d+)/([LR])/")
TSD_GAP = 50          # MEGAnE pairing: -max_breakpoint_gap < l - r < max_TSD_len, both 50
HYB_W = 500           # hybrid_read_range_from_breakpint
NEAR = 100            # call / truth matching window


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def find(d, name):
    for p in (os.path.join(d, name), os.path.join(d, name + ".gz")):
        if os.path.exists(p):
            return p
    return None


def library(rep, repremove):
    drop = {l.strip().replace(" ", "_") for l in open(repremove) if l.strip()}
    out = {}
    for line in open(rep):
        if line.startswith(">"):
            f = line[1:].rstrip("\n").split("\t")
            if len(f) >= 2 and f[1] not in drop:
                out[f[0]] = f[1]
    return out


def ref_sva(rmout):
    """Reference SVA elements from RepeatMasker: chrom -> sorted [(start, end)]."""
    out = collections.defaultdict(list)
    for line in open(rmout):
        f = line.split()
        if len(f) > 10 and f[0].isdigit() and f[10] == SVA:
            out[f[4]].append((int(f[5]), int(f[6])))
    for c in out:
        out[c].sort()
    return out


def dist_to(intervals, p):
    if not intervals:
        return 10 ** 9
    i = bisect.bisect_left(intervals, (p,))
    best = 10 ** 9
    for j in (i - 1, i):
        if 0 <= j < len(intervals):
            s, e = intervals[j]
            best = min(best, 0 if s <= p <= e else min(abs(p - s), abs(p - e)))
    # long elements starting further left may still overlap
    j = i - 2
    while j >= 0 and j >= i - 20:
        s, e = intervals[j]
        if s <= p <= e:
            return 0
        j -= 1
    return best


def count_in(sorted_pos, lo, hi):
    return bisect.bisect_right(sorted_pos, hi) - bisect.bisect_left(sorted_pos, lo)


def cluster(points, gap):
    """points: sorted list of positions -> list of (mode_pos, n, lo, hi)."""
    out, cur = [], []
    for p in points:
        if cur and p - cur[-1] > gap:
            out.append(cur)
            cur = []
        cur.append(p)
    if cur:
        out.append(cur)
    res = []
    for c in out:
        mode = collections.Counter(c).most_common(1)[0][0]
        res.append((mode, len(c), c[0], c[-1]))
    return res


class Sample:
    def __init__(self, d, n2c):
        self.d = d
        self.n2c = n2c
        self.sva_clips = collections.defaultdict(list)    # (chrom, side) -> positions of SVA-aligned clips
        self.clip_classes = collections.defaultdict(collections.Counter)  # (chrom, side, pos) -> classes
        for line in opn(find(d, "overhang_to_MEI_list.txt")):
            f = line.rstrip("\n").split("\t")
            classes = {n2c.get(h.split(",")[0], "") for h in f[1].split(";") if h}
            for rd in f[0].strip(";").split(";"):
                m = CLIP.match(rd)
                if not m:
                    continue
                side = m.group(4)
                pos = int(m.group(3)) if side == "R" else int(m.group(2))
                if SVA in classes:
                    self.sva_clips[(m.group(1), side)].append(pos)
                for cl in classes:
                    self.clip_classes[(m.group(1), side)][(pos, cl)] += 1
        for k in self.sva_clips:
            self.sva_clips[k].sort()
        self.polya = collections.defaultdict(list)
        for n in ("overhang_pA.txt", "overhang_additional_pA.txt"):
            for line in opn(find(d, n)):
                m = CLIP.match(line)
                if m:
                    side = m.group(4)
                    self.polya[(m.group(1), side)].append(int(m.group(3)) if side == "R" else int(m.group(2)))
        for k in self.polya:
            self.polya[k].sort()
        self.hyb = collections.defaultdict(list)  # chrom -> [(start, strand, is_sva)]
        for line in opn(find(d, "hybrid_reads.txt")):
            f = line.rstrip("\n").split("\t")
            self.hyb[f[0]].append((int(f[1]), f[5], n2c.get(f[3], "") == SVA))
        for c in self.hyb:
            self.hyb[c].sort()
        self.final = collections.defaultdict(list)  # chrom -> [(start, end, class, conf, fields)]
        for line in open(find(d, "MEI_final_gaussian.bed")):
            f = line.rstrip("\n").split("\t")
            self.final[f[0]].append((int(f[1]), int(f[2]), f[3], f[6].replace("confidence:", ""), f))
        for c in self.final:
            self.final[c].sort(key=lambda x: x[0])
        self.vcf_filter = {}  # MEGAnE ID (as in the BED's ID=...; column) -> VCF FILTER
        for line in open(find(d, "MEI_final_gaussian_genotyped.vcf")):
            if not line.startswith("#"):
                f = line.split("\t")
                self.vcf_filter[f[2]] = f[6]

    @staticmethod
    def bed_id(f):
        return f[-1].replace("ID=", "").rstrip(";")

    def calls_near(self, c, p, w=NEAR):
        return [x for x in self.final.get(c, []) if x[0] - w <= p <= x[1] + w]

    def hybrid_feats(self, c, p):
        lst = self.hyb.get(c, [])
        i = bisect.bisect_left(lst, (p - HYB_W,))
        n_sva = n_oth = left_plus = right_minus = 0
        for s, strand, is_sva in lst[i:]:
            if s > p + HYB_W:
                break
            if is_sva:
                n_sva += 1
                if s < p and strand == "+":
                    left_plus += 1
                elif s >= p and strand == "-":
                    right_minus += 1
            else:
                n_oth += 1
        return n_sva, n_oth, left_plus, right_minus


def other(side):
    return "L" if side == "R" else "R"


def r3_r5_candidates(smp, refsva):
    rows = []
    # R3: SVA clip clusters with no call nearby
    for (c, side), pos in smp.sva_clips.items():
        for mode, n, lo, hi in cluster(pos, 5):
            if smp.calls_near(c, mode):
                continue
            rows.append(dict(rule="R3", chrom=c, pos=mode, side=side, sva_clips=n,
                             sva_clips_opp=count_in(smp.sva_clips.get((c, other(side)), []), mode - TSD_GAP, mode + TSD_GAP)))
    # one row per site: merge R3 anchors within NEAR bp, keep the one with most SVA clips
    rows.sort(key=lambda r: (r["chrom"], r["pos"]))
    merged = []
    for r in rows:
        if merged and merged[-1]["chrom"] == r["chrom"] and r["pos"] - merged[-1]["pos"] <= NEAR:
            if r["sva_clips"] > merged[-1]["sva_clips"]:
                r["sva_clips_opp"] = max(r["sva_clips_opp"], merged[-1]["sva_clips_opp"])
                merged[-1] = r
            continue
        merged.append(r)
    # R5: clusters of hybrid reads with an SVA mate, no SVA clip and no call nearby
    for c, lst in smp.hyb.items():
        pts = [s for s, _, is_sva in lst if is_sva]
        for mode, n, lo, hi in cluster(pts, 300):
            if n < 3:
                continue
            mid = (lo + hi) // 2
            if smp.calls_near(c, mid, HYB_W) or any(
                    count_in(smp.sva_clips.get((c, sd), []), mid - HYB_W, mid + HYB_W) for sd in "LR"):
                continue
            merged.append(dict(rule="R5", chrom=c, pos=mid, side=".", sva_clips=0, sva_clips_opp=0))
    for r in merged:
        c, p = r["chrom"], r["pos"]
        r["hyb_sva"], r["hyb_other"], r["hyb_left_plus"], r["hyb_right_minus"] = smp.hybrid_feats(c, p)
        sd = r["side"] if r["side"] != "." else "R"
        r["polya_same"] = count_in(smp.polya.get((c, sd), []), p - 10, p + 10) if r["side"] != "." else 0
        r["polya_opp"] = count_in(smp.polya.get((c, other(sd)), []), p - TSD_GAP, p + TSD_GAP) if r["side"] != "." else \
            count_in(smp.polya.get((c, "L"), []), p - HYB_W, p + HYB_W) + count_in(smp.polya.get((c, "R"), []), p - HYB_W, p + HYB_W)
        oth = collections.Counter()
        if r["side"] != ".":
            for (q, cl), k in smp.clip_classes.get((c, other(sd)), {}).items():
                if abs(q - p) < TSD_GAP and cl != SVA:
                    oth[cl] += k
        r["opp_labels"] = ",".join(f"{k.split('/')[-1]}={v}" for k, v in oth.most_common(3)) or "-"
        r["ref_sva_dist"] = dist_to(refsva.get(c, []), p)
        r["clips_opp_any"] = 0  # filled from overhang.fa
    return merged


def fill_opposite_clips(smp, rows):
    """Clipped reads of any label (or none) on the other side within TSD distance, from overhang.fa."""
    want = collections.defaultdict(list)
    for r in rows:
        if r["rule"] == "R3":
            want[(r["chrom"], other(r["side"]))].append(r)
    for k in want:
        want[k].sort(key=lambda r: r["pos"])
    starts = {k: [r["pos"] for r in v] for k, v in want.items()}
    p = find(smp.d, "overhang.fa")
    if p is None:
        return
    with opn(p) as f:
        for head in f:
            next(f)
            for rd in head[1:].rstrip().strip(";").split(";"):
                m = CLIP.match(rd)
                if not m:
                    continue
                key = (m.group(1), m.group(4))
                if key not in want:
                    continue
                q = int(m.group(3)) if m.group(4) == "R" else int(m.group(2))
                ps = starts[key]
                i = bisect.bisect_left(ps, q - TSD_GAP + 1)
                while i < len(ps) and ps[i] < q + TSD_GAP:
                    want[key][i]["clips_opp_any"] += 1
                    i += 1


def call_candidates(smp, d):
    """R2 (LC SVA calls), R4 (pooled SVA records filtered out), R1 (non-SVA calls with SVA hybrid reads)."""
    rows = []
    for c, lst in smp.final.items():
        for s, e, cls, conf, f in lst:
            p = (s + e) // 2
            hs, ho, lp, rm = smp.hybrid_feats(c, p)
            m_l = re.search(r"chimeric=(\d+),hybrid=(\d+)", f[4])
            m_r = re.search(r"chimeric=(\d+),hybrid=(\d+)", f[5])
            base = dict(chrom=c, pos=p, side=".", sva_clips=0, sva_clips_opp=0, hyb_sva=hs, hyb_other=ho,
                        hyb_left_plus=lp, hyb_right_minus=rm, polya_same=0, polya_opp=0, opp_labels="-",
                        clips_opp_any=0, call_class=cls, call_conf=conf,
                        chim_L=m_l.group(1) if m_l else "NA", hyb_L=m_l.group(2) if m_l else "NA",
                        chim_R=m_r.group(1) if m_r else "NA", hyb_R=m_r.group(2) if m_r else "NA",
                        unique=f[7], call_id=Sample.bed_id(f), vcf_filter=smp.vcf_filter.get(Sample.bed_id(f), "NA"))
            if cls == SVA and conf == "low":
                rows.append(dict(base, rule="R2"))
            elif cls == SVA and base["vcf_filter"] == "PASS":
                rows.append(dict(base, rule="R0"))
            elif cls != SVA and hs >= 1:
                sva_here = sum(k for (q, cl), k in smp.clip_classes.get((c, "L"), {}).items() if abs(q - p) <= TSD_GAP and cl == SVA) + \
                    sum(k for (q, cl), k in smp.clip_classes.get((c, "R"), {}).items() if abs(q - p) <= TSD_GAP and cl == SVA)
                rows.append(dict(base, rule="R1", sva_clips=sva_here))
    kept = set()
    p_f = find(d, "breakpoint_pairs_pooled_filtered_gaussian.txt")
    for line in opn(p_f):
        f = line.split("\t")
        kept.add((f[0], f[1], f[2], f[7]))
    for line in opn(find(d, "breakpoint_pairs_pooled_all.txt")):
        f = line.rstrip("\n").split("\t")
        if f[7] != SVA or (f[0], f[1], f[2], f[7]) in kept:
            continue
        c, p = f[0], (int(f[1]) + int(f[2])) // 2
        hs, ho, lp, rm = smp.hybrid_feats(c, p)
        ev = [float(x) for col in (f[8], f[9]) for x in col.split(";") if x not in ("", "NA")]
        evr = [float(x) for x in f[8].split(";") if x not in ("", "NA")]
        evl = [float(x) for x in f[9].split(";") if x not in ("", "NA")]
        rows.append(dict(rule="R4", chrom=c, pos=p, side=".", sva_clips=0, sva_clips_opp=0, hyb_sva=hs, hyb_other=ho,
                         hyb_left_plus=lp, hyb_right_minus=rm, polya_same=0, polya_opp=0, opp_labels="-",
                         clips_opp_any=0, call_class=SVA, call_conf="filtered",
                         chim_R=f[3].split(":")[1], chim_L=f[4].split(":")[1], hyb_R=f[12], hyb_L=f[13],
                         pA_R=f[5], pA_L=f[6], min_eval=min(ev) if ev else "NA",
                         eval_R=min(evr) if evr else "NA", eval_L=min(evl) if evl else "NA", unique="-", call_id="-"))
    # e-values for R2 from the filtered file
    filt = {}
    for line in opn(p_f):
        f = line.rstrip("\n").split("\t")
        if f[7] == SVA:
            evr = [float(x) for x in f[8].split(";") if x not in ("", "NA")]
            evl = [float(x) for x in f[9].split(";") if x not in ("", "NA")]
            filt[(f[0], int(f[1]), int(f[2]))] = (min(evr) if evr else "NA", min(evl) if evl else "NA", f[5], f[6])
    for r in rows:
        if r["rule"] == "R2":
            for (c, s, e), v in filt.items():
                if c == r["chrom"] and s - 5 <= r["pos"] <= e + 5:
                    r["eval_R"], r["eval_L"], r["pA_R"], r["pA_L"] = v
                    break
    return rows


def label(rows, truth_s, allsites, called_pass):
    by = collections.defaultdict(list)
    for c, p, fam, gt in truth_s:
        by[c].append((p, fam))
    for c in by:
        by[c].sort()
    for r in rows:
        c, p = r["chrom"], r["pos"]
        lst = by.get(c, [])
        i = bisect.bisect_left(lst, (p - NEAR, ""))
        fams = set()
        for q, fam in lst[i:]:
            if q > p + NEAR:
                break
            fams.add(fam)
        if "SVA" in fams:
            r["label"] = "called" if (c, p) in called_pass else "new"
        elif fams:
            r["label"] = "other_family"
        else:
            r["label"] = "false"
        r["pop"] = int(S.near_any(allsites, c, p, "SVA", NEAR))


def cmd_candidates(a):
    n2c = library(a.rep, a.repremove)
    refsva = ref_sva(a.rmout)
    truth = allsites = cen = None
    if a.truth:
        cen = S.centromeres(a.cytoband)
        truth, allsites = S.read_truth(a.truth)
    out = []
    for s in a.samples:
        d = os.path.join(a.run_dir, s)
        smp = Sample(d, n2c)
        rows = r3_r5_candidates(smp, refsva)
        fill_opposite_clips(smp, rows)
        rows += call_candidates(smp, d)
        for r in rows:
            r["sample"] = s
            if "ref_sva_dist" not in r:
                r["ref_sva_dist"] = dist_to(refsva.get(r["chrom"], []), r["pos"])
        if truth is not None:
            rows = [r for r in rows if not S.excluded(r["chrom"], r["pos"], cen)]
            pidx = collections.defaultdict(list)  # SVA calls MEGAnE already PASSes
            for c, lst in smp.final.items():
                for st, e, cls, conf, f in lst:
                    if cls == SVA and smp.vcf_filter.get(smp.bed_id(f)) == "PASS":
                        pidx[c].append((st, e))
            label(rows, [t for t in truth[s] if not S.excluded(t[0], t[1], cen)], allsites, set())
            for r in rows:
                if r["label"] == "new" and any(st - NEAR <= r["pos"] <= e + NEAR for st, e in pidx.get(r["chrom"], [])):
                    r["label"] = "called"
        print(f"{s}: {collections.Counter(r['rule'] for r in rows)}", file=sys.stderr)
        out += rows
    keys = ["sample", "rule", "chrom", "pos", "side", "label", "pop", "sva_clips", "sva_clips_opp", "clips_opp_any",
            "opp_labels", "polya_same", "polya_opp", "hyb_sva", "hyb_other", "hyb_left_plus", "hyb_right_minus",
            "ref_sva_dist", "call_class", "call_conf", "chim_L", "chim_R", "hyb_L", "hyb_R", "pA_L", "pA_R",
            "eval_L", "eval_R", "min_eval", "unique", "call_id", "vcf_filter"]
    with open(a.out, "w") as o:
        o.write("\t".join(keys) + "\n")
        for r in out:
            o.write("\t".join(str(r.get(k, "")) for k in keys) + "\n")


def derived(r):
    """Features computed from columns: polya_any (poly-A clips on either side), chim_total (clipped reads of
    both breakpoints of a MEGAnE record)."""
    if "chim_total" not in r:
        try:
            r["chim_total"] = sum(int(float(r[k])) for k in ("chim_L", "chim_R") if r.get(k) not in (None, "", "NA"))
        except ValueError:
            r["chim_total"] = ""
    if "polya_any" not in r:
        try:
            r["polya_any"] = int(float(r.get("polya_same") or 0)) + int(float(r.get("polya_opp") or 0))
        except ValueError:
            r["polya_any"] = ""
    return r


def passes(r, rule):
    """rule: dict of feature -> [min, max] (inclusive; None = open)."""
    derived(r)
    for k, (lo, hi) in rule.items():
        v = r.get(k, "")
        if v in ("", "NA", "-"):
            return False
        v = float(v)
        if (lo is not None and v < lo) or (hi is not None and v > hi):
            return False
    return True


def cmd_apply(a):
    rules = json.load(open(a.rules))
    rows = list(csv.DictReader(open(a.candidates), delimiter="\t"))
    os.makedirs(a.out_dir, exist_ok=True)
    for s in a.samples:
        chosen = [r for r in rows if r["sample"] == s and r["rule"] in rules and
                  any(passes(r, alt) for alt in rules[r["rule"]])]
        add = []
        order = {"R3": 0, "R4": 1, "R5": 2}
        for r in sorted((r for r in chosen if r["rule"] in order), key=lambda r: order[r["rule"]]):
            if not any(x["chrom"] == r["chrom"] and abs(int(x["pos"]) - int(r["pos"])) <= NEAR for x in add):
                add.append(r)  # one added record per site (R3 before R4 before R5)
        rescue = {r["call_id"]: r["rule"] for r in chosen if r["rule"] in ("R0", "R1", "R2")}
        vcf = os.path.join(a.run_dir, s, "MEI_final_gaussian_genotyped.vcf")
        out = open(os.path.join(a.out_dir, f"{s}.vcf"), "w")
        sample_col = None
        for line in open(vcf):
            if line.startswith("##"):
                out.write(line)
                continue
            if line.startswith("#"):
                out.write('##INFO=<ID=RESCUE,Number=1,Type=String,Description="SVA rescue rule (bench/sva_rescue.py)">\n')
                out.write('##FILTER=<ID=RefSVA,Description="SVA call inside a reference SVA element (rule R0)">\n')
                out.write(line)
                sample_col = line.rstrip("\n").split("\t")[9:]
                continue
            f = line.rstrip("\n").split("\t")
            rid = f[2]
            hit = rescue.get(rid)
            if hit == "R0":
                f[6] = "RefSVA"
                f[7] += ";RESCUE=R0"
            elif hit == "R2":
                f[6] = "PASS"
                f[7] += ";RESCUE=R2"
            elif hit == "R1":
                f[6] = "PASS"
                f[7] = re.sub(r"SVTYPE=[^;]+", "SVTYPE=" + SVA, f[7]) + ";RESCUE=R1"
            out.write("\t".join(f) + "\n")
        for r in sorted(add, key=lambda r: (r["chrom"], int(r["pos"]))):
            out.write("\t".join([r["chrom"], r["pos"], f"rescue_{r['rule']}_{r['chrom']}_{r['pos']}", "N", "<INS:ME>",
                                 ".", "PASS", f"SVTYPE={SVA};RESCUE={r['rule']}", "GT", "0/1"]) + "\n")
        out.close()
        print(f"{s}: added {len(add)}, rescued/relabelled {len(rescue)}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    c = sub.add_parser("candidates")
    c.add_argument("--run-dir", required=True)
    c.add_argument("--samples", nargs="+", required=True)
    c.add_argument("--rmout", required=True)
    c.add_argument("--rep", required=True)
    c.add_argument("--repremove", required=True)
    c.add_argument("--truth")
    c.add_argument("--cytoband")
    c.add_argument("--out", required=True)
    p = sub.add_parser("apply")
    p.add_argument("--candidates", required=True)
    p.add_argument("--rules", required=True, help='JSON: {"R3": [{"hyb_sva": [5, null], ...}, ...], ...}')
    p.add_argument("--run-dir", required=True)
    p.add_argument("--samples", nargs="+", required=True)
    p.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    if a.cmd == "candidates":
        cmd_candidates(a)
    elif a.cmd == "apply":
        cmd_apply(a)
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
