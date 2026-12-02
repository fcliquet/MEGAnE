#!/usr/bin/env python3
"""Score MEI calls (MELT, xTea, MEGAnE) against the HGSVC3 GRCh38 MEI callset.

    score_mei.py --truth MEI_Callset_GRCh38.ALL.20241211.csv.gz --cytoband cytoBand.txt.gz \
        --calls calls.tsv --window 100 --out prefix

calls.tsv: tool, sample, set, path   (set = a label such as "all" or "PASS"; path = a VCF)
Each VCF is read with a tool-specific parser that yields (chrom, pos, family, gt, filter).
"""
import argparse, csv, gzip, re, sys, collections, bisect

FAMILIES = ("ALU", "LINE1", "SVA")
TRUTH_FAM = {"SINE/Alu": "ALU", "LINE/L1": "LINE1", "Retroposon/SVA": "SVA"}
PRIMARY = {f"chr{c}" for c in list(range(1, 23)) + ["X"]}


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def centromeres(path):
    reg = collections.defaultdict(list)
    for l in opener(path):
        c, s, e, _, stain = l.rstrip("\n").split("\t")
        if stain in ("acen", "gvar", "stalk"):
            reg[c].append((int(s), int(e)))
    return reg


def excluded(c, p, cen):
    return c not in PRIMARY or any(s - 50000 <= p <= e + 50000 for s, e in cen.get(c, ()))


def read_truth(path):
    r = csv.reader(opener(path))
    h = next(r)
    i = {k: n for n, k in enumerate(h)}
    samples = h[9:i["Caller_Count"]]
    truth = collections.defaultdict(list)  # sample -> [(chrom,pos,fam,gt)]
    allsites = collections.defaultdict(list)  # chrom -> [(pos,fam)]
    for x in r:
        fam = TRUTH_FAM.get(x[i["TE_Designation"]])
        if not fam:
            continue
        c, p = x[i["CHROM"]], int(x[i["POS"]])
        allsites[c].append((p, fam))
        for s in samples:
            a = x[i[s]].split("|")[:2]
            n = sum(1 for y in a if y == "1")
            if n:
                truth[s].append((c, p, fam, "1/1" if n == 2 else "0/1"))
    for c in allsites:
        allsites[c].sort()
    return truth, allsites


def gt_of(fmt, sample_field):
    f = dict(zip(fmt.split(":"), sample_field.split(":")))
    if "GT" not in f and "CN" in f:  # MEGAnE: copy number of the inserted allele; 1.5 = undecided
        return {"1": "0/1", "2": "1/1", "0": "0/0"}.get(f["CN"], "./.")
    g = f.get("GT", "./.").replace("|", "/")
    a = [y for y in g.split("/") if y not in (".", "")]
    if not a:
        return "./."
    n = sum(1 for y in a if y != "0")
    return "0/0" if n == 0 else ("1/1" if n == len(a) and len(a) == 2 else "0/1")


def fam_from(text):
    t = text.upper()
    if "ALU" in t:
        return "ALU"
    if "SVA" in t:
        return "SVA"
    if "LINE" in t or "L1" in t:
        return "LINE1"
    return None


def read_vcf(path, tool):
    out = []
    for l in opener(path):
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        c, p, alt, flt, info = f[0], int(f[1]), f[4], f[6], f[7]
        if not c.startswith("chr"):
            c = "chr" + c
        im = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in info.split(";"))
        fam = fam_from(alt) or fam_from(str(im.get("SVTYPE", ""))) or fam_from(str(im.get("MEI", ""))) \
            or fam_from(str(im.get("ME", ""))) or fam_from(str(im.get("SUBTYPE", "")))
        if not fam:
            continue
        if alt.startswith("<DEL") or str(im.get("SVTYPE", "")).startswith("DEL"):
            continue  # reference-ME absences are not insertions
        gt = gt_of(f[8], f[9]) if len(f) > 9 else "0/1"
        out.append((c, p, fam, gt, flt))
    return out


def match(calls, truth, window):
    """Greedy one-to-one matching by distance within window, same family. Returns pairs and leftovers."""
    by = collections.defaultdict(list)
    for j, (c, p, fam, gt) in enumerate(truth):
        by[(c, fam)].append((p, j))
    for k in by:
        by[k].sort()
    cand = []
    for k, (c, p, fam, gt, flt) in enumerate(calls):
        lst = by.get((c, fam), [])
        ps = [x[0] for x in lst]
        lo = bisect.bisect_left(ps, p - window)
        hi = bisect.bisect_right(ps, p + window)
        for tp, j in lst[lo:hi]:
            cand.append((abs(tp - p), k, j))
    cand.sort()
    used_c, used_t, pairs = set(), set(), []
    for d, k, j in cand:
        if k in used_c or j in used_t:
            continue
        used_c.add(k)
        used_t.add(j)
        pairs.append((k, j, d))
    return pairs, used_c, used_t


def near_any(allsites, c, p, fam, window):
    lst = allsites.get(c, [])
    lo = bisect.bisect_left(lst, (p - window, ""))
    for q, f in lst[lo:]:
        if q > p + window:
            break
        if f == fam:
            return True
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("--cytoband", required=True)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--window", type=int, default=100)
    ap.add_argument("--out", required=True)
    ap.add_argument("--trio", action="append", metavar="FATHER,MOTHER,CHILD",
                    help="trio for the Mendelian check (repeatable; default HG00731,HG00732,HG00733)")
    a = ap.parse_args()
    cen = centromeres(a.cytoband)
    truth, allsites = read_truth(a.truth)
    rows, calls_by = [], {}
    for line in open(a.calls):
        if not line.strip() or line.startswith("#"):
            continue
        tool, sample, label, path = line.split()
        calls = [x for x in read_vcf(path, tool) if not excluded(x[0], x[1], cen)]
        if label.startswith("PASS"):
            calls = [x for x in calls if x[4] in ("PASS", ".")]
        calls = [x for x in calls if x[3] in ("0/1", "1/1")] if label.endswith("gt") else calls
        calls_by[(tool, sample, label)] = calls
        t = [x for x in truth[sample] if not excluded(x[0], x[1], cen)]
        for fam in FAMILIES + ("ALL",):
            cf = [x for x in calls if fam == "ALL" or x[2] == fam]
            tf = [x for x in t if fam == "ALL" or x[2] == fam]
            pairs, uc, ut = match(cf, tf, a.window)
            tp = len(pairs)
            fp = len(cf) - tp
            fn = len(tf) - tp
            fp_pop = sum(1 for k, x in enumerate(cf) if k not in uc and near_any(allsites, x[0], x[1], x[2], a.window))
            gt_ok = sum(1 for k, j, d in pairs if cf[k][3] == tf[j][3])
            gt_called = sum(1 for k, j, d in pairs if cf[k][3] in ("0/1", "1/1"))
            prec = tp / len(cf) if cf else 0
            rec = tp / len(tf) if tf else 0
            f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0
            dist = sorted(d for _, _, d in pairs)
            rows.append(dict(tool=tool, sample=sample, set=label, family=fam, calls=len(cf), truth=len(tf), tp=tp,
                             fp=fp, fp_in_other_samples=fp_pop, fn=fn, precision=round(prec, 3), recall=round(rec, 3),
                             f1=round(f1, 3), gt_concordance=round(gt_ok / gt_called, 3) if gt_called else "",
                             median_bp_offset=dist[len(dist) // 2] if dist else "",
                             gt_right_of_tp=round(gt_ok / tp, 3) if tp else ""))
    with open(a.out + ".metrics.tsv", "w") as o:
        w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    # trio: Mendelian consistency of each tool's calls in the child
    trios = [tuple(t.split(",")) for t in a.trio] if a.trio else [("HG00731", "HG00732", "HG00733")]
    with open(a.out + ".trio.tsv", "w") as o:
        o.write("tool\tset\tchild\tfamily\tchild_calls\tconsistent\tinconsistent\tapparent_de_novo\tconsistency\n")
        for trio, (tool, s, label) in ((t, k) for t in trios for k in sorted(calls_by)):
            if s != trio[2] or (tool, trio[0], label) not in calls_by or (tool, trio[1], label) not in calls_by:
                continue
            kid = calls_by[(tool, s, label)]
            dad, mom = calls_by[(tool, trio[0], label)], calls_by[(tool, trio[1], label)]
            for fam in FAMILIES + ("ALL",):
                k = [x for x in kid if fam == "ALL" or x[2] == fam]
                def parent_gt(par, x):
                    best = None
                    for y in par:
                        if y[0] == x[0] and y[2] == x[2] and abs(y[1] - x[1]) <= a.window:
                            if best is None or abs(y[1] - x[1]) < abs(best[1] - x[1]):
                                best = y
                    return best[3] if best else "0/0"
                byc = collections.defaultdict(list)
                for y in dad: byc[("d", y[0])].append(y)
                for y in mom: byc[("m", y[0])].append(y)
                ok = bad = dn = 0
                for x in k:
                    gd = parent_gt(byc[("d", x[0])], x)
                    gm = parent_gt(byc[("m", x[0])], x)
                    nd = {"0/0": 0, "0/1": 1, "1/1": 2}.get(gd, 0)
                    nm = {"0/0": 0, "0/1": 1, "1/1": 2}.get(gm, 0)
                    nk = {"0/1": 1, "1/1": 2}.get(x[3], 1)
                    if nd == 0 and nm == 0:
                        dn += 1
                        bad += 1
                        continue
                    # alleles each parent can transmit
                    td = {0: [0], 1: [0, 1], 2: [1]}[nd]
                    tm = {0: [0], 1: [0, 1], 2: [1]}[nm]
                    if nk in {u + v for u in td for v in tm}:
                        ok += 1
                    else:
                        bad += 1
                n = ok + bad
                o.write(f"{tool}\t{label}\t{trio[2]}\t{fam}\t{len(k)}\t{ok}\t{bad}\t{dn}\t{round(ok / n, 3) if n else ''}\n")


if __name__ == "__main__":
    main()
