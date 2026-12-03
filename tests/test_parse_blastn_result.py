#!/usr/bin/env python
"""Unit tests for the unmapped-read fixes in scripts/parse_blastn_result.py (python -m unittest discover -s tests)."""
import itertools, os, sys, unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import parse_blastn_result as P  # noqa: E402


def blast(q, s, sstart, send, ev):
    return '\t'.join([q, s, '100', '50', '0', '0', '1', '50', str(sstart), str(send), ev, '90']) + '\n'


class BestEvalueHits(unittest.TestCase):
    def test_keeps_only_the_smallest_evalue(self):
        lines = [blast('q', 'chr1', 1, 50, '6.32e-07'), blast('q', 'chr2', 1, 50, '1.36e-08'),
                 blast('q', 'chr3', 50, 1, '1.36e-08')]
        self.assertEqual(P.best_evalue_hits(lines), lines[1:])

    def test_compares_as_numbers(self):
        lines = [blast('q', 'chr1', 1, 50, '1e-05'), blast('q', 'chr2', 1, 50, '9e-11')]
        self.assertEqual(P.best_evalue_hits(lines), lines[1:])


class UnmappedRefIds(unittest.TestCase):
    meis = [['R', 'read1/2', '+', 'SVA_F,421,465'], ['L', 'read1/2', '-', 'SVA_F,510,543']]
    refs = [['chr1:100-150', '-', '6e-07'], ['chr2:200-250', '+', '6e-07'], ['chr3:300-350', '-', '8e-06']]

    def test_each_genome_hit_judged_on_its_own(self):
        out = P.unmapped_ref_ids(self.meis, self.refs)
        self.assertIn(('chr1:100-150/L/read1/2/-;', '6e-07', 'SVA_F,421,465,-'), out)  # minus: side flipped
        self.assertIn(('chr2:200-250/R/read1/2/+;', '6e-07', 'SVA_F,421,465,+'), out)  # plus: unchanged
        self.assertIn(('chr3:300-350/L/read1/2/-;', '8e-06', 'SVA_F,421,465,-'), out)
        self.assertIn(('chr2:200-250/L/read1/2/+;', '6e-07', 'SVA_F,510,543,-'), out)
        self.assertEqual(len(out), 6)

    def test_independent_of_hit_order(self):
        ref = sorted(P.unmapped_ref_ids(self.meis, self.refs))
        for perm in itertools.permutations(self.refs):
            self.assertEqual(sorted(P.unmapped_ref_ids(self.meis, list(perm))), ref)


if __name__ == '__main__':
    unittest.main()
