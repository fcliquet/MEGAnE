#!/usr/bin/env python3
"""Funnel: the last MEGAnE step that still has each true insertion of one family (default SVA).

    sva_funnel.py --truth MEI_Callset_GRCh38.ALL.20241211.csv.gz --cytoband cytoBand.txt.gz \
        --run-dir $WORK/runs/kmerfix --rep docs/Dfam3.2_human.rep \
        --repremove docs/human_non_ME_rep_headers.txt \
        --rmout $WORK/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa.out \
        [--samples ...] [--family SVA] --out funnel.tsv

Steps, in MEGAnE's order (1_indiv_call_genotype.py), each matched by position and family label:
  evidence   reads clipped at the site and aligned to the family (overhang_to_MEI_list, unmapped_to_MEI_list),
             poly-A clipped reads (overhang_pA, overhang_additional_pA), hybrid reads whose mate is in the
             family (hybrid_reads, within --hybrid-window bp)
  pair       a left and a right breakpoint of the same family, or one of them poly-A (breakpoint_pairs)
  kept       pair outside reference repeats (breakpoint_pairs_clean) or nested and uniquely mapped
             (breakpoint_pairs_in_TE_singletons)
  pooled     merged, hybrid reads counted (breakpoint_pairs_pooled_all)
  filtered   passes the read-count / e-value / hybrid filter (breakpoint_pairs_pooled_filtered_gaussian)
  final      MEI_final_gaussian.bed, then the VCF FILTER
For each site the table also gives what failed at the step where it was lost.

Sides: MEGAnE names a clipped read R when its mapped part ends at the breakpoint (the clip is to its right),
so R reads sit at the left junction of the insertion. For a + strand insertion the left junction is the 5'
end of the element and the right junction the poly-A tail; for a - strand insertion the reverse.
"""
import argparse, bisect, collections, csv, gzip, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score_mei as S  # noqa: E402

FAMS = {"SVA": "Retroposon/SVA", "ALU": "SINE/Alu", "LINE1": "LINE/L1"}
SHORT = {"Retroposon/SVA": "SVA", "SINE/Alu": "Alu", "LINE/L1": "L1"}
HEX = {"+": "CCCTCTCCCTCT", "-": "AGAGGGAGAGGG"}
STEPS = ["none", "evidence", "pair", "kept", "pooled", "filtered", "final", "PASS"]


def opn(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def find(d, name):
    for p in (os.path.join(d, name), os.path.join(d, name + ".gz")):
        if os.path.exists(p):
            return p
    return None


def short(cls):
    return SHORT.get(cls, "other")


def library(rep, repremove):
    """Subfamily name -> class, from the Dfam headers (">name<TAB>class<TAB>..."), minus non-ME classes."""
    drop = {l.strip().replace(" ", "_") for l in open(repremove) if l.strip()}
    name2cls = {}
    for line in open(rep):
        if line.startswith(">"):
            f = line[1:].rstrip("\n").split("\t")
            if len(f) >= 2 and f[1] not in drop:
                name2cls[f[0]] = f[1]
    return name2cls


def truth_sites(path, family, samples, cen):
    """Truth insertions of one family with length, strand, subfamily, TSD and poly-A length."""
    r = csv.reader(opn(path))
    h = next(r)
    i = {k: n for n, k in enumerate(h)}
    out = collections.defaultdict(list)
    for x in r:
        if S.TRUTH_FAM.get(x[i["TE_Designation"]]) != family:
            continue
        c, p = x[i["CHROM"]], int(x[i["POS"]])
        if S.excluded(c, p, cen):
            continue
        l1 = dict(kv.split(":", 1) for kv in x[i["L1ME-AID_INFO"]].split(";") if ":" in kv)
        pal = dict(kv.split("=", 1) for kv in x[i["PALMER_INFO"]].split(";") if "=" in kv)
        strand = l1.get("Orientation") or pal.get("STRAND") or "."
        alt = x[i["ALT"]][1:]
        hexa = "."
        if strand in HEX:
            end = alt[:150] if strand == "+" else alt[-150:]
            hexa = "yes" if HEX[strand] in end else "no"
        info = {"len": len(alt), "strand": strand, "subfam": l1.get("RM_Annotation") or pal.get("SUBFAM", "."),
                "tsd": pal.get("TSD_LEN", ".").split(",")[0], "polya": pal.get("POLYA_LEN", "."), "hex5": hexa}
        for s in samples:
            a = x[i[s]].split("|")[:2]
            n = sum(1 for y in a if y == "1")
            if n:
                out[s].append((c, p, "1/1" if n == 2 else "0/1", info))
    return out


def ref_repeats(rmout, sites, w, name2cls):
    """Reference RepeatMasker hits overlapping each site +- w: (name, class) lists keyed by (chrom, pos)."""
    by_chr = collections.defaultdict(list)
    for c, p in sites:
        by_chr[c].append(p)
    for c in by_chr:
        by_chr[c].sort()
    hits = collections.defaultdict(list)
    for line in open(rmout):
        f = line.split()
        if len(f) < 11 or not f[0].isdigit() or f[4] not in by_chr:
            continue
        c, s, e = f[4], int(f[5]), int(f[6])
        ps = by_chr[c]
        j = bisect.bisect_left(ps, s - w)
        while j < len(ps) and ps[j] <= e + w:
            name, cls = f[9], f[10]
            kind = "simple" if cls in ("Simple_repeat", "Low_complexity") else (
                "ME:" + short(name2cls[name]) if name in name2cls else "other")
            hits[(c, ps[j])].append((name, cls, kind))
            j += 1
    return hits


class Run:
    """Intermediate files of one sample, indexed by chromosome and position."""

    def __init__(self, d, name2cls):
        self.d = d
        self.n2c = name2cls
        self.clips = self._clips(["overhang_to_MEI_list.txt"])
        self.unmapped = self._clips(["unmapped_to_MEI_list.txt"])
        self.polya = self._polya()
        self.hybrid = self._hybrid()
        self.pairs = self._records("breakpoint_pairs.txt", 3)
        self.clean = self._records("breakpoint_pairs_clean.txt", 3)
        self.nested = self._records("breakpoint_pairs_in_TE_singletons.txt", 3)
        self.pooled = self._records("breakpoint_pairs_pooled_all.txt", 3)
        self.filtered = self._records("breakpoint_pairs_pooled_filtered_gaussian.txt", 3)
        self.final = self._records("MEI_final_gaussian.bed", 3)
        self.vcf = self._vcf()
        tot = [self.total(r) for c in self.filtered for r in self.filtered[c]]
        self.cutoff_est = min(tot) if tot else None  # every kept record has total >= the Gaussian cutoff

    def _clips(self, names):
        out = collections.defaultdict(list)  # chrom -> [(pos, side, class)]
        for n in names:
            p = find(self.d, n)
            if p is None:
                continue
            for line in opn(p):
                f = line.rstrip("\n").split("\t")
                if len(f) < 2:
                    continue
                classes = {short(self.n2c.get(h.split(",")[0], "")) for h in f[1].split(";") if h}
                for rd in f[0].strip(";").split(";"):
                    m = re.match(r"([^:]+):(\d+)-(\d+)/([LR])/", rd)
                    if m:
                        pos = int(m.group(3)) if m.group(4) == "R" else int(m.group(2))
                        for cl in classes:
                            out[m.group(1)].append((pos, m.group(4), cl))
        for c in out:
            out[c].sort()
        return out

    def _polya(self):
        out = collections.defaultdict(list)
        for n in ("overhang_pA.txt", "overhang_additional_pA.txt"):
            p = find(self.d, n)
            if p is None:
                continue
            for line in opn(p):
                m = re.match(r"([^:]+):(\d+)-(\d+)/([LR])/", line)
                if m:
                    pos = int(m.group(3)) if m.group(4) == "R" else int(m.group(2))
                    out[m.group(1)].append((pos, m.group(4)))
        for c in out:
            out[c].sort()
        return out

    def _hybrid(self):
        out = collections.defaultdict(list)
        p = find(self.d, "hybrid_reads.txt")
        if p:
            for line in opn(p):
                f = line.split("\t")
                out[f[0]].append((int(f[1]), int(f[2]), short(self.n2c.get(f[3], ""))))
        for c in out:
            out[c].sort()
        return out

    def _records(self, name, ncol):
        out = collections.defaultdict(list)
        p = find(self.d, name)
        if p:
            for line in opn(p):
                f = line.rstrip("\n").split("\t")
                if len(f) > ncol:
                    out[f[0]].append(f)
        for c in out:
            out[c].sort(key=lambda f: int(f[1]))
        return out

    def _vcf(self):
        out = collections.defaultdict(list)
        p = find(self.d, "MEI_final_gaussian_genotyped.vcf")
        if p:
            for line in opn(p):
                if line.startswith("#"):
                    continue
                f = line.split("\t")
                info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                out[f[0]].append((int(f[1]), info.get("SVTYPE", ""), f[6]))
        for c in out:
            out[c].sort()
        return out

    @staticmethod
    def near_pts(lst, p, w):
        i = bisect.bisect_left(lst, (p - w,))
        return [x for x in lst[i:] if x[0] <= p + w]

    @staticmethod
    def near_recs(lst, p, w):
        return [f for f in lst if int(f[1]) <= p + w and int(f[2]) >= p - w]

    @staticmethod
    def total(f):
        return sum(int(x.split(":")[1]) for x in (f[3], f[4]) if x.split(":")[1] != "NA")

    @staticmethod
    def evals(f):
        v = [float(x) for col in (f[8], f[9]) for x in col.split(";") if x not in ("", "NA")]
        return min(v) if v else None

    @staticmethod
    def side_evals(f, col):
        v = [float(x) for x in f[col].split(";") if x not in ("", "NA")]
        return min(v) if v else None


def best(recs, cls, col=7):
    """Record of family cls (in column col) with most reads, or None."""
    r = [f for f in recs if f[col] == cls]
    if not r:
        return None
    return max(r, key=Run.total) if col == 7 else r[0]


def site_row(run, c, p, gt, info, cls, w, hw, refrep):
    fam = short(cls)
    side5 = {"+": "R", "-": "L"}.get(info["strand"], "?")
    sideA = {"R": "L", "L": "R"}.get(side5, "?")
    row = collections.OrderedDict(chrom=c, pos=p, gt=gt, len=info["len"], strand=info["strand"],
                                  subfam=info["subfam"], tsd=info["tsd"], polya=info["polya"], hex5=info["hex5"])
    # evidence
    cl = run.near_pts(run.clips.get(c, []), p, w)
    um = run.near_pts(run.unmapped.get(c, []), p, w)
    pa = run.near_pts(run.polya.get(c, []), p, w)
    hy = [x for x in run.hybrid.get(c, []) if x[0] <= p + hw and x[1] >= p - hw]
    cnt = collections.Counter((x[1], x[2]) for x in cl)
    row["clip5_fam"] = cnt[(side5, fam)]
    row["clipA_fam"] = cnt[(sideA, fam)]
    others = collections.Counter({k: v for k, v in cnt.items() if k[1] != fam})
    row["clip_other"] = ",".join(f"{s}:{f}={n}" for (s, f), n in others.most_common(4)) or "-"
    ucnt = collections.Counter((x[1], x[2]) for x in um)
    row["unmapped_fam"] = ucnt[(side5, fam)] + ucnt[(sideA, fam)]
    pcnt = collections.Counter(x[1] for x in pa)
    row["polyA_5side"], row["polyA_Aside"] = pcnt[side5], pcnt[sideA]
    hcnt = collections.Counter(x[2] for x in hy)
    row["hybrid_fam"] = hcnt[fam]
    row["hybrid_other"] = sum(v for k, v in hcnt.items() if k != fam)
    ref = refrep.get((c, p), [])
    row["ref_repeat"] = ";".join(sorted({f"{n}({k})" for n, _, k in ref})) or "-"
    row["ref_kind"] = ",".join(sorted({k for _, _, k in ref})) or "-"

    # steps
    pairs = run.near_recs(run.pairs.get(c, []), p, w)
    row["pair_labels"] = ",".join(sorted({short(f[7]) for f in pairs})) or "-"
    bp = best(pairs, cls)
    row["pair"] = f"R{bp[3].split(':')[1]}/L{bp[4].split(':')[1]}/pA{bp[5]},{bp[6]}" if bp else "-"
    kept_clean = best(run.near_recs(run.clean.get(c, []), p, w), cls)
    kept_nested = best(run.near_recs(run.nested.get(c, []), p, w), cls)
    row["kept"] = "clean" if kept_clean else ("nested" if kept_nested else "-")
    po = best(run.near_recs(run.pooled.get(c, []), p, w), cls)
    fi = best(run.near_recs(run.filtered.get(c, []), p, w), cls)
    fin = best(run.near_recs(run.final.get(c, []), p, w), cls, col=3)
    vcf = run.near_pts(run.vcf.get(c, []), p, 100)
    vcf_fam = [x for x in vcf if x[1] == cls]
    if po:
        row["pooled_total"] = run.total(po)
        e = run.evals(po)
        row["pooled_min_eval"] = f"{e:.1e}" if e is not None else "NA"
        row["pooled_hybrid"] = f"{po[12]}/{po[13]}"
    else:
        row["pooled_total"] = row["pooled_min_eval"] = row["pooled_hybrid"] = "-"
    row["filter_conf"] = fi[-1] if fi else "-"
    if fin:
        row["final_conf"] = fin[6].replace("confidence:", "")
        row["final_unique"] = fin[7]
    else:
        row["final_conf"] = row["final_unique"] = "-"
    row["vcf_filter"] = vcf_fam[0][2] if vcf_fam else "-"
    row["vcf_other_label"] = ",".join(short(x[1]) for x in vcf if x[1] != cls) or "-"

    step = "none"
    if row["clip5_fam"] or row["clipA_fam"] or row["unmapped_fam"] or row["hybrid_fam"]:
        step = "evidence"
    if bp:
        step = "pair"
    if kept_clean or kept_nested:
        step = "kept"
    if po:
        step = "pooled"
    if fi:
        step = "filtered"
    if fin:
        step = "final"
    if vcf_fam and vcf_fam[0][2] == "PASS":
        step = "PASS"
    row["last_step"] = step

    # why it stopped there
    why = ""
    if step == "evidence":
        n5, nA = row["clip5_fam"], row["clipA_fam"]
        if n5 and nA:
            why = "both sides clipped, no pair (positions too far apart?)"
        elif n5 or nA:
            have = "5'" if n5 else "polyA"
            other_pa = row["polyA_Aside"] if n5 else row["polyA_5side"]
            why = f"one side only ({have} side); other side polyA clips={other_pa}"
        else:
            why = "no clipped read of the family (unmapped or hybrid only)"
    elif step == "pair":
        why = "pair removed (inside a reference repeat: " + row["ref_kind"] + ")"
        if Run.total(bp) < 3:
            why += "; under 3 reads, so no nested rescue"
    elif step in ("kept", "pooled") and po:
        reasons = []
        if run.cutoff_est is not None and run.total(po) < run.cutoff_est:
            reasons.append(f"reads {run.total(po)} < cutoff ~{run.cutoff_est}")
        e = run.evals(po)
        if e is None or e > 1e-15:
            reasons.append("best e-value > 1e-15")
        if int(po[12]) + int(po[13]) < 1:
            reasons.append("no hybrid read (needs high read count)")
        why = "; ".join(reasons) or "filtered, reason unclear"
    elif step == "final":
        why = row["final_conf"]
    if step in ("final", "PASS") or row["filter_conf"] == "low":
        if fi is not None and fi[-1] == "low":
            hr, hl = int(fi[12]), int(fi[13])
            er, el = run.side_evals(fi, 8), run.side_evals(fi, 9)
            lacks = []
            if not (hr >= 1 and hl >= 1):
                lacks.append(f"hybrid R/L {hr}/{hl}")
            if not (er is not None and el is not None and er < 1e-25 and el < 1e-25):
                lacks.append("e-values R/L " + "/".join("NA" if x is None else f"{x:.0e}" for x in (er, el)))
            why = (why + "; " if why else "") + "low because " + " and ".join(lacks)
    row["why"] = why or "-"
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--cytoband", required=True)
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--rep", required=True, help="repeat library given to MEGAnE (-rep)")
    ap.add_argument("--repremove", required=True, help="non-ME classes removed from it (-repremove)")
    ap.add_argument("--rmout", required=True, help="reference RepeatMasker .out given to MEGAnE (-repout)")
    ap.add_argument("--samples", nargs="+", default=["HG00731", "HG00732", "HG00733", "NA19240"])
    ap.add_argument("--family", default="SVA", choices=sorted(FAMS))
    ap.add_argument("--window", type=int, default=150, help="window around the truth position (bp)")
    ap.add_argument("--hybrid-window", type=int, default=500, help="window for hybrid reads (bp)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    cls = FAMS[a.family]
    name2cls = library(a.rep, a.repremove)
    cen = S.centromeres(a.cytoband)
    truth = truth_sites(a.truth, a.family, a.samples, cen)
    refrep = ref_repeats(a.rmout, {(c, p) for s in truth for c, p, _, _ in truth[s]}, a.window, name2cls)
    rows = []
    for s in a.samples:
        run = Run(os.path.join(a.run_dir, s), name2cls)
        print(f"{s}: {len(truth[s])} truth {a.family}; estimated read cutoff {run.cutoff_est}", file=sys.stderr)
        for c, p, gt, info in truth[s]:
            row = site_row(run, c, p, gt, info, cls, a.window, a.hybrid_window, refrep)
            rows.append(collections.OrderedDict([("sample", s)] + list(row.items())))
    with open(a.out, "w") as o:
        o.write("\t".join(rows[0].keys()) + "\n")
        for r in rows:
            o.write("\t".join(str(v) for v in r.values()) + "\n")
    steps = collections.Counter(r["last_step"] for r in rows)
    print(f"{len(rows)} truth {a.family} insertions; last step reached:")
    for st in STEPS:
        print(f"  {st:9} {steps[st]}")


if __name__ == "__main__":
    main()
