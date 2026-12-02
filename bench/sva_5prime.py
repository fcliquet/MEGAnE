#!/usr/bin/env python3
"""What the 5' junction of each true SVA looks like in MEGAnE's clipped reads (H1 of the SVA plan).

    sva_5prime.py --funnel funnel.tsv --run-dir $WORK/runs/kmerfix [--window 150] --out 5prime.tsv

For every site of sva_funnel.py's table, on the side where the SVA 5' end should be (R reads at the left
junction for + strand insertions, L reads at the right junction for - strand): number of clipped reads in
overhang.fa (all chimeric reads, before BLAST), how many have any BLAST hit to the repeat library
(blastn_out_overhang_to_rep, before e-value thresholds), how many hit SVA, and how many have a clipped part
that is mostly the SVA hexamer (CCCTCT)n / (AGAGGG)n, which BLAST's default DUST filter masks.
Each read also gets a category from its best BLAST hit: SVA, Alu, other (any other repeat), or, without a
hit, hexamer or none; the site's 5' class is its most common category. With --truth, the PALMER fields
of the truth record are added: start of the element on the consensus (MEIcoord) and 5' transduction length.
"""
import argparse, collections, csv, gzip, os, re, sys

HEXA = re.compile(r"(?:CCCTCT|CCTCTC|CTCTCC|TCTCCC|CTCCCT|TCCCTC|AGAGGG|GAGGGA|AGGGAG|GGGAGA|GGAGAG|GAGAGG)")


def hex_fraction(seq):
    return 6 * len(HEXA.findall(seq)) / max(len(seq), 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--funnel", required=True)
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--window", type=int, default=150)
    ap.add_argument("--truth", help="HGSVC3 table, for PALMER MEIcoord and 5TD_LEN")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = list(csv.DictReader(open(a.funnel), delimiter="\t"))
    palmer = {}
    if a.truth:
        r_ = csv.reader(gzip.open(a.truth, "rt"))
        h = next(r_)
        i = {k: n for n, k in enumerate(h)}
        keys = {(r["chrom"], int(r["pos"])) for r in rows}
        for x in r_:
            k = (x[i["CHROM"]], int(x[i["POS"]]))
            if k in keys:
                pal = dict(kv.split("=", 1) for kv in x[i["PALMER_INFO"]].split(";") if "=" in kv)
                palmer[k] = (pal.get("MEIcoord", ".").split(",")[0], pal.get("5TD_LEN", "."))
    by_sample = collections.defaultdict(list)
    for r in rows:
        by_sample[r["sample"]].append(r)
    out = []
    for s, rs in by_sample.items():
        d = os.path.join(a.run_dir, s)
        want = collections.defaultdict(list)  # chrom -> [(lo, hi, side, row)]
        for r in rs:
            side5 = "R" if r["strand"] == "+" else "L"
            p = int(r["pos"])
            want[r["chrom"]].append((p - a.window, p + a.window, side5, r))
            r.update(n5=0, n5_blast=0, n5_sva=0, n5_hex=0, n5_cliplen=[], n5_cat=collections.Counter())
            r["mei_start"], r["td5_len"] = palmer.get((r["chrom"], p), (".", "."))
        reads = {}  # read id -> row
        hexreads = set()
        with gzip.open(os.path.join(d, "overhang.fa.gz"), "rt") as f:
            for head in f:
                seq = next(f).strip()
                for rd in head[1:].strip().strip(";").split(";"):
                    m = re.match(r"([^:]+):(\d+)-(\d+)/([LR])/", rd)
                    if not m or m.group(1) not in want:
                        continue
                    pos = int(m.group(3)) if m.group(4) == "R" else int(m.group(2))
                    for lo, hi, side5, r in want[m.group(1)]:
                        if lo <= pos <= hi and m.group(4) == side5:
                            r["n5"] += 1
                            r["n5_cliplen"].append(len(seq))
                            if hex_fraction(seq) >= 0.5:
                                r["n5_hex"] += 1
                                hexreads.add(rd)
                            reads[rd + ";"] = r
                            reads[rd] = r
        hit = collections.defaultdict(set)
        besthit = {}  # read -> (evalue, category)
        with gzip.open(os.path.join(d, "blastn_out_overhang_to_rep.txt.gz"), "rt") as f:
            for line in f:
                fl = line.split("\t")
                q, t, ev = fl[0], fl[1], float(fl[10])
                if q in reads:
                    hit[q].add("SVA" if t.startswith("SVA") else "other")
                    cat = "SVA" if t.startswith("SVA") else ("Alu" if t.startswith("Alu") else "other")
                    k = q.rstrip(";")
                    if k not in besthit or ev < besthit[k][0] or (ev == besthit[k][0] and cat == "SVA"):
                        besthit[k] = (ev, cat)
        for rd, r in reads.items():
            if rd.endswith(";"):
                continue
            r["n5_cat"][besthit[rd][1] if rd in besthit else ("nohit_hexamer" if rd in hexreads else "nohit")] += 1
        seen = set()
        for q, h in hit.items():
            k = q.rstrip(";")
            if k in seen:
                continue
            seen.add(k)
            r = reads[q]
            r["n5_blast"] += 1
            if "SVA" in h:
                r["n5_sva"] += 1
        for r in rs:
            cl = sorted(r.pop("n5_cliplen"))
            r["n5_median_clip"] = cl[len(cl) // 2] if cl else 0
            cat = r.pop("n5_cat")
            r["n5_class"] = cat.most_common(1)[0][0] if cat else "no_reads"
            r["n5_cats"] = ",".join(f"{k}={v}" for k, v in cat.most_common()) or "-"
            out.append(r)
    keys = list(out[0].keys())
    with open(a.out, "w") as o:
        o.write("\t".join(keys) + "\n")
        for r in out:
            o.write("\t".join(str(r[k]) for k in keys) + "\n")


if __name__ == "__main__":
    main()
