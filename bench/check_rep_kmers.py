#!/usr/bin/env python3
"""Check cpp/convert_rep_to_2bit_k11.so against an independent count of repeat 11-mers.

    check_rep_kmers.py --so cpp/convert_rep_to_2bit_k11.so --fasta docs/Dfam3.2_human.rep --tmp DIR [--runs 2]

The .so writes <prefix>.mk (sorted unique uint32 2-bit 11-mers, both strands) and <prefix>.mi (their number).
This script runs it --runs times on the same FASTA, then rebuilds the expected set in Python:
every 11-mer of every sequence (upper-cased; when a sequence holds a non-ATGC letter, four copies with all
such letters set to A, T, G or C, as the C++ does) and its reverse complement, encoded A=0 T=1 G=2 C=3.
v1.0.0.beta stored pointers to a reused std::string, so its output changed from run to run.
"""
import argparse, array, ctypes, hashlib, os, sys

K = 11
ENC = {"A": 0, "T": 1, "G": 2, "C": 3}
COMP = str.maketrans("ATGC", "TACG")


def read_fasta(path):
    seqs, cur = [], []
    for line in open(path):
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            cur = []
        else:
            cur.append(line.strip().upper())
    if cur:
        seqs.append("".join(cur))
    return seqs


def expected(seqs):
    out = set()
    for s in seqs:
        if len(s) < K:
            continue
        variants = [s] if set(s) <= set("ATGC") else [
            "".join(c if c in "ATGC" else a for c in s) for a in "ATGC"]
        for v in variants:
            rc = v.translate(COMP)[::-1]
            for seq in (v, rc):
                code = 0
                for i, c in enumerate(seq):
                    code = ((code << 2) | ENC[c]) & ((1 << 2 * K) - 1)
                    if i >= K - 1:
                        out.add(code)
    return out


def run_so(so, fasta, prefix):
    lib = ctypes.CDLL(os.path.abspath(so))
    argv = (ctypes.c_char_p * 3)(b"dummy", fasta.encode(), prefix.encode())
    sys.stdout.flush()
    ret = lib.main(3, argv)
    mk = array.array("I")
    with open(prefix + ".mk", "rb") as f:
        mk.frombytes(f.read())
    return ret, mk


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--so", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--tmp", required=True, help="directory for the .mk/.mi outputs")
    ap.add_argument("--runs", type=int, default=2)
    a = ap.parse_args()
    os.makedirs(a.tmp, exist_ok=True)

    exp = expected(read_fasta(a.fasta))
    print(f"expected unique 11-mers: {len(exp)}")
    digests = []
    for r in range(a.runs):
        ret, mk = run_so(a.so, a.fasta, os.path.join(a.tmp, f"run{r}"))
        got = set(mk)
        sorted_unique = list(mk) == sorted(got)
        digests.append(hashlib.md5(mk.tobytes()).hexdigest()[:12])
        print(f"run {r}: exit={ret} saved={len(mk)} md5={digests[-1]} sorted_unique={sorted_unique} "
              f"missing={len(exp - got)} extra={len(got - exp)}")
    print("identical across runs:", len(set(digests)) == 1)


if __name__ == "__main__":
    main()
