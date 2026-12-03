#!/usr/bin/env python3
"""Regression check between two MEGAnE insertion VCFs of the same genome (e.g. kmerfix and a fork run).

    compare_vcf.py REF.vcf NEW.vcf

Records are matched by ID. Header lines are compared apart from ##fileDate. Prints the number of identical
records, then the differences grouped by kind (only in REF, only in NEW, changed FILTER, CN, SVTYPE or other
INFO), with the family (Alu, L1, SVA, other) of each record in REF or NEW and the RESCUE tag if any.
Exit status 0 when the files are identical record for record.
"""
import collections, re, sys


def fam(info):
    m = re.search(r"SVTYPE=([^;]+)", info)
    t = m.group(1) if m else ""
    return "SVA" if "SVA" in t else "Alu" if "Alu" in t else "L1" if "L1" in t else "other"


def read(p):
    head, recs = [], collections.OrderedDict()
    for line in open(p):
        if line.startswith("##"):
            if not line.startswith("##fileDate"):
                head.append(line)
        elif not line.startswith("#"):
            f = line.rstrip("\n").split("\t")
            recs[f[2]] = f
    return head, recs


def main():
    hr, ref = read(sys.argv[1])
    hn, new = read(sys.argv[2])
    out = collections.Counter()
    for k in set(ref) | set(new):
        a, b = ref.get(k), new.get(k)
        if a == b:
            out[("identical", fam(a[7]))] += 1
            continue
        tag = re.search(r"RESCUE=(R\d)", b[7]).group(1) if b and "RESCUE=" in b[7] else "-"
        if a is None:
            out[("only_new", fam(b[7]), tag)] += 1
        elif b is None:
            out[("only_ref", fam(a[7]))] += 1
        else:
            what = []
            if a[:6] != b[:6]:
                what.append("pos/ref/alt")
            if a[6] != b[6]:
                what.append(f"FILTER {a[6]}>{b[6]}")
            if a[9:] != b[9:]:
                what.append(f"CN {a[9]}>{b[9]}")
            if fam(a[7]) != fam(b[7]):
                what.append(f"SVTYPE {fam(a[7])}>{fam(b[7])}")
            ia = re.sub(r";(RESCUE|CN_UNDECIDED)=[^;]+", "", re.sub(r"SVTYPE=[^;]+", "", a[7]))
            ib = re.sub(r";(RESCUE|CN_UNDECIDED)=[^;]+", "", re.sub(r"SVTYPE=[^;]+", "", b[7]))
            if ia != ib:
                what.append("other INFO")
            out[("changed", fam(a[7]), tag, "; ".join(what) if len(what) < 3 else "; ".join(what[:2]) + "; ...")] += 1
    print("header", "identical" if hr == hn else "differs: " + str([l.strip() for l in set(hr) ^ set(hn)][:6]))
    for k, n in sorted(out.items(), key=lambda x: (x[0][0] != "identical", x[0])):
        print(n, *k, sep="\t")
    sys.exit(0 if hr == hn and all(k[0] == "identical" for k in out) else 1)


if __name__ == "__main__":
    main()
