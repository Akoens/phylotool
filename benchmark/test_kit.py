"""Tests for the benchmark kit. Run: python3 -m unittest discover -s benchmark -p 'test_*.py'"""
import filecmp
import os
import tempfile
import unittest

import rf
import simulate
import sp_score


class SpScoreTest(unittest.TestCase):

    def test_alignment_against_itself_scores_one(self):
        rows = {"a": "AC-GT", "b": "ACAGT", "c": "-CAG-"}
        self.assertEqual(1.0, sp_score.sp_score(rows, rows))

    def test_no_shared_pair_scores_zero(self):
        truth = {"a": "AC", "b": "AC"}
        self.assertEqual(0.0, sp_score.sp_score(truth, {"a": "AC-", "b": "-AC"}))

    def test_half_of_the_pairs_scores_half(self):
        truth = {"a": "AC", "b": "AC"}
        self.assertEqual(0.5, sp_score.sp_score(truth, {"a": "A-C", "b": "AC-"}))

    def test_case_is_ignored(self):
        truth = {"a": "AC", "b": "AC"}
        upper = sp_score.sp_score(truth, {"a": "A-C", "b": "AC-"})
        self.assertEqual(upper, sp_score.sp_score(truth, {"a": "a-c", "b": "ac-"}))


class RfTest(unittest.TestCase):

    def distance(self, a, b):
        return rf.rf(rf.parse_newick(a), rf.parse_newick(b))

    def test_child_order_does_not_matter(self):
        self.assertEqual(0, self.distance("((A,B),(C,D));", "((B,A),(D,C));")[0])

    def test_rooting_on_two_or_three_children_does_not_matter(self):
        self.assertEqual(0, self.distance("((A,B),C,D);", "((A,B),(C,D));")[0])

    def test_different_topologies_differ_by_two(self):
        self.assertEqual((2, 2), self.distance("((A,B),(C,D));", "((A,C),(B,D));"))

    def test_parser_reads_quotes_lengths_and_internal_labels(self):
        tree = rf.parse_newick("('a b':0.1,c:0.2,(d:0.1,e:0.1)95:0.3);")
        self.assertEqual(["a b", "c", "d", "e"], rf.leaves(tree))


class SimulateTest(unittest.TestCase):

    def test_same_seed_gives_identical_files(self):
        with tempfile.TemporaryDirectory() as one, tempfile.TemporaryDirectory() as two:
            simulate.simulate(8, 300, 7, one)
            simulate.simulate(8, 300, 7, two)
            for name in ("seqs.fasta", "true.aln.fasta", "true.nwk"):
                self.assertTrue(filecmp.cmp(os.path.join(one, name), os.path.join(two, name), shallow=False),
                                name)

    def test_true_alignment_matches_sequences_and_tree(self):
        with tempfile.TemporaryDirectory() as out:
            simulate.simulate(8, 300, 3, out, indel=0.5)
            seqs = sp_score.read_fasta(os.path.join(out, "seqs.fasta"))
            aln = sp_score.read_fasta(os.path.join(out, "true.aln.fasta"))
            with open(os.path.join(out, "true.nwk")) as f:
                tree = rf.parse_newick(f.read())

            self.assertEqual(1, len({len(row) for row in aln.values()}))
            self.assertEqual(sorted(seqs), sorted(aln))
            for name, row in aln.items():
                self.assertEqual(seqs[name], row.replace("-", ""), name)
            self.assertEqual(sorted(seqs), sorted(rf.leaves(tree)))
            self.assertTrue(any("-" in row for row in aln.values()), "indel rate 0.5 should leave gaps")


if __name__ == "__main__":
    unittest.main()
