#!/usr/bin/env python3
"""What MEGAnE did with each true SVA insertion (HGSVC3 truth).

    sva_status.py --truth MEI_Callset_GRCh38.ALL.20241211.csv.gz --cytoband cytoBand.txt.gz \
        --run-dir $WORK/runs/baseline [--samples HG00731 HG00732] [--out sva_status.tsv]

For every truth SVA outside centromeres and non-primary contigs, the final VCF (MEI_final_gaussian_genotyped.vcf)
decides the outcome: SVA PASS, SVA filtered (FILTER value), another family, or no call within --window bp.
For SVAs without any call, the intermediate files tell whether MEGAnE saw them at all:
  - a breakpoint pair in breakpoint_pairs.txt.gz within --evidence-window bp (and its family);
  - clipped reads aligned to SVA in overhang_to_MEI_list.txt.gz, and on which side (L/R) they are clipped.
Prints a summary and, with --out, one line per truth SVA for later phases.
"""
import argparse, bisect, collections, gzip, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score_mei as S  # noqa: E402  (truth and cytoband readers)


def final_calls(path):
    calls = collections.defaultdict(list)
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        calls[f[0]].append((int(f[1]), info.get("SVTYPE", ""), f[6]))
    for c in calls:
        calls[c].sort()
    return calls


def sva_clips(path):
    """Positions of reads clipped into SVA: (pos, side), side L or R as written by MEGAnE."""
    out = collections.defaultdict(list)
    if not os.path.exists(path):
        return None
    for line in gzip.open(path, "rt"):
        reads, hit = line.split("\t")[:2]
        if "SVA" not in hit:
            continue
        for r in reads.strip(";").split(";"):
            m = re.match(r"(\w+):(\d+)-(\d+)/([LR])/", r)
            if m:
                pos = int(m.group(3)) if m.group(4) == "R" else int(m.group(2))
                out[m.group(1)].append((pos, m.group(4)))
    for c in out:
        out[c].sort()
    return out


def breakpoint_pairs(path):
    out = collections.defaultdict(list)
    if not os.path.exists(path):
        return None
    for line in gzip.open(path, "rt"):
        f = line.split("\t")
        out[f[0]].append((int(f[1]), f[7]))
    for c in out:
        out[c].sort()
    return out


def near(lst, p, w):
    i = bisect.bisect_left(lst, (p - w,))
    return [x for x in lst[i:] if x[0] <= p + w]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--cytoband", required=True)
    ap.add_argument("--run-dir", required=True, help="directory holding one MEGAnE output dir per sample")
    ap.add_argument("--samples", nargs="+", default=["HG00731", "HG00732", "HG00733", "NA19240"])
    ap.add_argument("--window", type=int, default=100, help="match window for final calls (bp)")
    ap.add_argument("--evidence-window", type=int, default=150, help="window for intermediate evidence (bp)")
    ap.add_argument("--out", help="per-SVA table (TSV)")
    a = ap.parse_args()

    cen = S.centromeres(a.cytoband)
    truth, _ = S.read_truth(a.truth)
    outcome, filters, others, missed, sides = (collections.Counter() for _ in range(5))
    rows = []
    for s in a.samples:
        d = os.path.join(a.run_dir, s)
        final = final_calls(os.path.join(d, "MEI_final_gaussian_genotyped.vcf"))
        clips = sva_clips(os.path.join(d, "overhang_to_MEI_list.txt.gz"))
        pairs = breakpoint_pairs(os.path.join(d, "breakpoint_pairs.txt.gz"))
        for c, p, fam, gt in truth[s]:
            if fam != "SVA" or S.excluded(c, p, cen):
                continue
            hits = near(final.get(c, []), p, a.window)
            sva = [x for x in hits if "SVA" in x[1]]
            detail = ""
            if sva:
                key = "SVA PASS" if sva[0][2] == "PASS" else "SVA filtered"
                if key == "SVA filtered":
                    filters[sva[0][2]] += 1
                    detail = sva[0][2]
            elif hits:
                key = "other family"
                others[hits[0][1]] += 1
                detail = hits[0][1]
            else:
                key = "no call"
                bp = near(pairs.get(c, []), p, a.evidence_window) if pairs is not None else []
                cl = near(clips.get(c, []), p, a.evidence_window) if clips is not None else []
                side = "".join(sorted({x[1] for x in cl}))
                n = "0" if not cl else ("1-2" if len(cl) < 3 else "3+")
                missed[("pair:" + (bp[0][1] if bp else "none"), "sva_clips:" + n)] += 1
                if cl:
                    sides[side] += 1
                detail = f"pair={bp[0][1] if bp else 'none'};sva_clips={len(cl)};sides={side or '-'}"
            outcome[key] += 1
            rows.append((s, c, p, gt, key, detail))

    print(f"truth SVAs: {sum(outcome.values())} in {len(a.samples)} samples")
    for k in ("SVA PASS", "SVA filtered", "other family", "no call"):
        print(f"  {k}: {outcome[k]}")
    print("  filters of SVA calls:", dict(filters))
    print("  labels of other-family calls:", dict(others))
    print("no call, by evidence in the intermediate files:")
    for k, v in sorted(missed.items(), key=lambda x: -x[1]):
        print(f"  {v}\t{k[0]}\t{k[1]}")
    print("  clip sides (L, R, LR):", dict(sides))
    if a.out:
        with open(a.out, "w") as o:
            o.write("sample\tchrom\tpos\ttruth_gt\toutcome\tdetail\n")
            for r in rows:
                o.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main()
