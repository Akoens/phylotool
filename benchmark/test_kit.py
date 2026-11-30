"""Tests for the benchmark kit. Run: python3 -m unittest discover -s benchmark -p 'test_*.py'"""
import filecmp
import os
import tempfile
import unittest

import bench
import report
import rf
import simulate
import sp_score


class ProteinDetectionTest(unittest.TestCase):

    def test_protein_letters_make_a_protein_file(self):
        self.assertTrue(bench.is_protein({"a": "MKVLEA", "b": "ACGT"}))

    def test_dna_is_not_protein(self):
        self.assertFalse(bench.is_protein({"a": "ACGT", "b": "AC-GT"}))

    def test_iupac_codes_stay_dna(self):
        self.assertFalse(bench.is_protein({"a": "ACGTNRYKM"}))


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


class MsfTest(unittest.TestCase):

    MSF = """PileUp

   MSF:   14  Type: P    Check:  9113   ..

 Name: seq1 oo  Len:   14  Check:  1844  Weight:  10.0
 Name: seq_2 oo  Len:   14  Check:  3668  Weight:  10.0

//

seq1        KKPRG..SSY AF
seq_2       dr~KRPMNAF IV

seq1        FV
seq_2       WS
"""

    def test_blocks_are_joined_and_gaps_become_dashes(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "x.msf")
            with open(path, "w") as f:
                f.write(self.MSF)
            self.assertEqual({"seq1": "KKPRG--SSYAFFV", "seq_2": "DR-KRPMNAFIVWS"}, sp_score.read_msf(path))


class BalibaseSetsTest(unittest.TestCase):

    def test_truncated_sets_are_used_where_they_exist(self):
        with tempfile.TemporaryDirectory() as d:
            for name in ("RV11/BB11001", "RV11/BBS11001", "RV40/BB40001"):
                os.makedirs(os.path.join(d, os.path.dirname(name)), exist_ok=True)
                for ext in (".tfa", ".msf"):
                    open(os.path.join(d, name + ext), "w").close()
            names = [name for name, _, _ in bench.balibase_sets(d, ["RV11", "RV40"])]
            self.assertEqual(["RV11/BBS11001", "RV40/BB40001"], names)


class ReportTest(unittest.TestCase):

    @staticmethod
    def row(seed, sp, sp_mafft=""):
        return {"dataset": "simulated", "taxa": "10", "length": "500", "seed": str(seed), "status": "ok",
                "t_msa": "1.0", "t_distance": "0.2", "t_tree": "0.1", "t_run": "1.2",
                "sp_phylotool": str(sp), "rf_phylotool": "2", "t_mafft": "", "sp_mafft": sp_mafft,
                "t_iqtree": "", "rf_iqtree": "", "rf_phylotool_vs_iqtree": ""}

    def test_accuracy_is_the_mean_over_seeds(self):
        table = report.accuracy_table([self.row(1, 0.8), self.row(2, 0.6)])
        self.assertRegex(table, r"\| 0\.70\d* \|")

    def test_missing_mafft_is_reported_as_not_installed(self):
        table = report.accuracy_table([self.row(1, 0.8), self.row(2, 0.6)])
        self.assertIn("not installed", table)

    @staticmethod
    def bali(name, sp, sp_mafft):
        return {"dataset": "balibase", "taxa": "4", "length": "100", "seed": name, "status": "ok",
                "t_msa": "0.5", "t_distance": "", "t_tree": "", "t_run": "", "sp_phylotool": str(sp),
                "rf_phylotool": "", "t_mafft": "0.1", "sp_mafft": str(sp_mafft), "t_iqtree": "", "rf_iqtree": "",
                "rf_phylotool_vs_iqtree": ""}

    def test_balibase_table_has_one_line_per_reference_set(self):
        rows = [self.bali("RV11/BBS11001", 0.8, 0.9), self.bali("RV11/BBS11002", 0.6, 0.5),
                self.bali("RV12/BBS12001", 0.9, 0.9), self.row(1, 0.8)]
        table = report.balibase_table(rows)
        self.assertRegex(table, r"\| RV11 \| 2 \| 0\.7000 \| 0\.7000 \| .* \| 1 \|")
        self.assertRegex(table, r"\| RV12 \| 1 \| 0\.9000 \| 0\.9000 \| .* \| 1 \|")

    def test_real_data_table_leaves_out_balibase(self):
        self.assertNotIn("balibase", report.real_table([self.bali("RV11/BBS11001", 0.8, 0.9)]))

    def test_growth_exponent_of_quadratic_times_is_two(self):
        self.assertAlmostEqual(2.0, report.growth_exponent([500, 1000, 2000], [1, 4, 16]))


if __name__ == "__main__":
    unittest.main()
