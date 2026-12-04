#!/usr/bin/env python
"""Unit tests for scripts/sva_rescue.py (python -m unittest discover -s tests; Python >= 3.7, standard library)."""
import collections, logging, os, sys, tempfile, unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import log  # noqa: E402
import sva_rescue as R  # noqa: E402

log.logger = logging.getLogger('test')


class NS:
    pass


class Helpers(unittest.TestCase):
    def test_cluster_mode_and_bounds(self):
        self.assertEqual(R.cluster([10, 12, 12, 30], 5), [(12, 3, 10, 12), (30, 1, 30, 30)])

    def test_dist_to_inside_and_outside(self):
        iv = [(100, 200), (1000, 5000)]
        self.assertEqual(R.dist_to(iv, 150), 0)
        self.assertEqual(R.dist_to(iv, 250), 50)
        self.assertEqual(R.dist_to(iv, 4000), 0)
        self.assertEqual(R.dist_to([], 1), 10 ** 9)

    def test_dist_to_long_element_further_left(self):
        iv = [(0, 10000)] + [(100 * i, 100 * i + 10) for i in range(1, 5)]
        iv.sort()
        self.assertEqual(R.dist_to(iv, 5000), 0)

    def test_passes_open_bounds_and_missing(self):
        r = {'hyb_sva': 3, 'ref_sva_dist': 2000, 'polya_same': 1, 'polya_opp': 0}
        self.assertTrue(R.passes(dict(r), {'hyb_sva': [2, None], 'polya_any': [1, None]}))
        self.assertFalse(R.passes(dict(r), {'ref_sva_dist': [None, 999]}))
        self.assertFalse(R.passes(dict(r), {'chim_total': [8, None]}))  # no read counts: chim_total 0
        self.assertFalse(R.passes(dict(r), {'missing': [0, None]}))

    def test_default_r4_needs_an_sva_hybrid_read(self):
        r = {'ref_sva_dist': 5000, 'chim_total': 20}
        self.assertFalse(any(R.passes(dict(r, hyb_sva=0), alt) for alt in R.DEFAULT_RULES['R4']))
        self.assertTrue(any(R.passes(dict(r, hyb_sva=1), alt) for alt in R.DEFAULT_RULES['R4']))

    def test_derived_chim_total_skips_na(self):
        self.assertEqual(R.derived({'chim_L': '5', 'chim_R': 'NA'})['chim_total'], 5)


class AddedBedLine(unittest.TestCase):
    def test_r3_right_anchor(self):
        r = dict(rule='R3', chrom='chr1', pos=1000, side='R', sva_clips=7, clips_opp_any=3,
                 hyb_left_plus=2, hyb_right_minus=1, opp_pos=collections.Counter({990: 2, 991: 1}))
        rid, f = R.added_bed_line(r)
        self.assertEqual(rid, 'rescue_R3_chr1_1000')
        self.assertEqual(f[1:3], ['990', '1000'])  # TSD: right breakpoint left of the left one
        self.assertEqual(f[4], 'MEI_left:ref_pos=1000,chimeric=7,hybrid=2')
        self.assertEqual(f[5], 'MEI_right:ref_pos=990,chimeric=3,hybrid=1')
        self.assertEqual(f[6], 'confidence:low')
        self.assertEqual(f[-1], 'ID=rescue_R3_chr1_1000;')
        self.assertEqual(len(f), 11)

    def test_r3_left_anchor(self):
        r = dict(rule='R3', chrom='chr2', pos=500, side='L', sva_clips=4, clips_opp_any=2,
                 opp_pos=collections.Counter({515: 2}))
        _, f = R.added_bed_line(r)
        self.assertEqual(f[4], 'MEI_left:ref_pos=515,chimeric=2,hybrid=0')
        self.assertEqual(f[5], 'MEI_right:ref_pos=500,chimeric=4,hybrid=0')

    def test_r4_from_pooled_record(self):
        pooled = ['chr3', '100', '112', '112:9', '100:6', '0', '0', R.SVA, '', '', '', '', '2', '4', 'x']
        _, f = R.added_bed_line(dict(rule='R4', chrom='chr3', pos=106, pooled=pooled))
        self.assertEqual(f[4], 'MEI_left:ref_pos=112,chimeric=9,hybrid=2')
        self.assertEqual(f[5], 'MEI_right:ref_pos=100,chimeric=6,hybrid=4')

    def test_r5_both_breakpoints_at_site(self):
        _, f = R.added_bed_line(dict(rule='R5', chrom='chrX', pos=42, hyb_left_plus=3, hyb_right_minus=2))
        self.assertEqual(f[1:3], ['42', '42'])


class ApplyToRecord(unittest.TestCase):
    def test_unselected_record_unchanged(self):
        self.assertEqual(R.apply_to_record(None, 'SINE/Alu', 'PASS', 1), ('SINE/Alu', 'PASS', 1, ''))

    def test_r0_only_demotes_pass(self):
        self.assertEqual(R.apply_to_record('R0', R.SVA, 'PASS', 1)[1], 'RefSVA')
        self.assertEqual(R.apply_to_record('R0', R.SVA, 'LC', 1), (R.SVA, 'LC', 1, ''))  # unchanged, untagged
        self.assertEqual(R.apply_to_record('R0', R.SVA, 'PASS', 1)[3], ';RESCUE=R0')

    def test_r2_and_added_pass_but_keep_y(self):
        self.assertEqual(R.apply_to_record('R2', R.SVA, 'LC;F', 1)[1], 'PASS')
        self.assertEqual(R.apply_to_record('R3', R.SVA, 'LC;Y', 1)[1], 'Y')

    def test_r1_relabels(self):
        svtype, filt, cn, info = R.apply_to_record('R1', 'SINE/Alu', 'LC', 1)
        self.assertEqual((svtype, filt, info), (R.SVA, 'PASS', ';RESCUE=R1'))

    def test_undecided_pass_sva_homozygous(self):
        self.assertEqual(R.apply_to_record(None, R.SVA, 'PASS', 1.5), (R.SVA, 'PASS', 2, ';CN_UNDECIDED=hom'))
        self.assertEqual(R.apply_to_record(None, R.SVA, 'LC', 1.5)[2], 1.5)
        self.assertEqual(R.apply_to_record(None, 'SINE/Alu', 'PASS', 1.5)[2], 1.5)
        self.assertEqual(R.apply_to_record('R0', R.SVA, 'PASS', 1.5)[2], 1.5)


class LoadActions(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        with open(os.path.join(self.d, R.ACTIONS_FILE), 'w') as f:
            f.write('#id\trule\n12;13\tR2\trest\nrescue_R3_chr1_5\tR3\trest\n')
        self.fn = NS()
        self.fn.bp_final_g = os.path.join(self.d, 'MEI_final_gaussian.bed')
        self.args = NS()
        self.args.outdir, self.args.no_sva_rescue, self.args.ins_bed = self.d, False, self.fn.bp_final_g

    def test_loads_for_gaussian_bed(self):
        self.assertEqual(R.load_actions(self.args, self.fn), {'12;13': 'R2', 'rescue_R3_chr1_5': 'R3'})

    def test_off_for_other_bed_or_flag(self):
        self.args.ins_bed = os.path.join(self.d, 'MEI_final_percentile.bed')
        self.assertIsNone(R.load_actions(self.args, self.fn))
        self.args.ins_bed, self.args.no_sva_rescue = self.fn.bp_final_g, True
        self.assertIsNone(R.load_actions(self.args, self.fn))
        del self.args.no_sva_rescue  # other entry points (joint calling) have no such option
        self.assertIsNone(R.load_actions(self.args, self.fn))


if __name__ == '__main__':
    unittest.main()
