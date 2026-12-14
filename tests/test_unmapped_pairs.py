#!/usr/bin/env python
"""Unit tests for skipping fully unmapped pairs in scripts/exec_extract_discordant_cpp.py (python -m unittest discover -s tests)."""
import logging, os, sys, tempfile, types, unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import log  # noqa: E402
import exec_extract_discordant_cpp as E  # noqa: E402

log.logger = logging.getLogger('test_unmapped_pairs')


class SkipUnmappedPairs(unittest.TestCase):
    def run_extract(self, keep):
        d = tempfile.mkdtemp()
        args = types.SimpleNamespace(p=4, keep_unmapped_pairs=keep, b=None, c='in.cram', fa='ref.fa', outdir=d)
        filenames = types.SimpleNamespace(unmapped_fa=os.path.join(d, 'unmapped.fa'), reshaped_rep_mk='rep.mk')
        # an init_base without cpp/: loading extract_unmapped.so fails, which E.extract_unmapped turns into exit(1)
        E.extract_unmapped(args, None, filenames, os.path.join(d, 'no_such_dir'))
        return os.path.join(d, 'unmapped.fa4.txt')

    def test_default_skips_the_extractor_and_leaves_the_file_concat_expects(self):
        out = self.run_extract(keep=False)
        self.assertTrue(os.path.exists(out))
        self.assertEqual(os.path.getsize(out), 0)

    def test_keep_unmapped_pairs_runs_the_extractor(self):
        with self.assertRaises(SystemExit):
            self.run_extract(keep=True)


if __name__ == '__main__':
    unittest.main()
