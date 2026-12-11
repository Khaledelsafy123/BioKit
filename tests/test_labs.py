import unittest
from collections import Counter

from biotoolkit import lab1_dna as lab1
from biotoolkit import lab2_ops as lab2
from biotoolkit import lab3_pdp_brute as lab3
from biotoolkit import lab4_pdp_bb as lab4
from biotoolkit import lab5_motif_score as lab5
from biotoolkit import lab6_motif_search as lab6
from biotoolkit import lab7_rearrangements as lab7


class TestLab1(unittest.TestCase):

    def test_dna_operations(self):
        seq = "ATGCGTTAGC"

        self.assertEqual(lab1.complement(seq), "TACGCAATCG")
        self.assertEqual(lab1.reverse_complement(seq), "GCTAACGCAT")
        self.assertEqual(lab1.gc_content(seq), 0.5)
        self.assertEqual(lab1.hydrogen_bonds(seq), 25)

    def test_restriction_sites(self):
        self.assertEqual(lab1.find_sites("AAGAATTCGAATTC", "GAATTC"), [3, 9])

    def test_gc_window(self):
        self.assertEqual(
            lab1.most_gc_rich_window("ATGCGTTAGC", 3),
            (2, "GCG", 1.0)
        )

    def test_fasta(self):
        text = ">seq1 description\nATGC\n>seq2\nGGCC"
        self.assertEqual(
            lab1.parse_fasta(text),
            {"seq1": "ATGC", "seq2": "GGCC"}
        )

    def test_storage(self):
        self.assertAlmostEqual(lab1.storage_mb(1000), 0.00025)


class TestLab2(unittest.TestCase):

    def test_transcription_translation(self):
        self.assertEqual(lab2.transcribe("ATGCTT"), "AUGCUU")
        self.assertEqual(lab2.translate("AUGGCUUUGGGGUAA"), "MALG")

    def test_mutation_classification(self):
        original = "ATGGCTTAA"

        self.assertEqual(lab2.classify(original, "ATGGCCTAA"), "Silent")
        self.assertEqual(lab2.classify(original, "ATGGTTTAA"), "Missense")
        self.assertEqual(lab2.classify(original, "ATGTAGTAA"), "Nonsense")
        self.assertEqual(lab2.classify(original, "ATGGCTAA"), "Frameshift")

    def test_pcr(self):
        self.assertEqual(lab2.pcr_copies(30, 1.0), 1073741824.0)
        self.assertEqual(lab2.cycles_needed(1024, 1.0), 10)

    def test_copy_methods(self):
        sequential = lab2.copy_sequential("A", 10)
        doubling = lab2.copy_doubling("A", 10)

        self.assertEqual(len(sequential[0]), 1024)
        self.assertEqual(sequential[1], 1024)

        self.assertEqual(len(doubling[0]), 1024)
        self.assertEqual(doubling[1], 10)


class TestLab3(unittest.TestCase):

    def test_distance_multiset(self):
        self.assertEqual(
            lab3.delta_multiset([0, 2, 4]),
            Counter([2, 4, 2])
        )

    def test_point_count(self):
        self.assertEqual(lab3.n_from_len(10), 5)
        self.assertIsNone(lab3.n_from_len(9))

    def test_brute_force_pdp(self):
        L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]

        self.assertEqual(
            lab3.brute_force_pdp(L),
            [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]]
        )

    def test_mirror(self):
        self.assertEqual(
            lab3.mirror([0, 2, 4, 7, 10]),
            [0, 3, 6, 8, 10]
        )


class TestLab4(unittest.TestCase):

    def test_distances(self):
        self.assertEqual(
            lab4.distances(7, [2, 4, 10]),
            Counter([5, 3, 3])
        )

    def test_partial_digest(self):
        L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]

        solutions, stats = lab4.partial_digest(L)

        self.assertEqual(
            solutions,
            [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]]
        )
        self.assertEqual(stats, {"calls": 7, "tested": 10})

    def test_spdp(self):
        width, pairs, maps = lab4.spdp(
            [2, 4, 5, 9, 10, 12],
            [2, 2, 5, 5]
        )

        self.assertEqual(width, 14)
        self.assertEqual(pairs, [(2, 12), (4, 10), (5, 9)])
        self.assertEqual(
            maps,
            [[0, 2, 4, 9, 14], [0, 5, 10, 12, 14]]
        )


class TestLab5(unittest.TestCase):

    def setUp(self):
        self.motifs = ["AAAA", "AACC", "AAGG"]

    def test_profile_consensus_score(self):
        self.assertEqual(
            lab5.profile(self.motifs),
            {
                "A": [3, 3, 1, 1],
                "C": [0, 0, 1, 1],
                "G": [0, 0, 1, 1],
                "T": [0, 0, 0, 0]
            }
        )
        self.assertEqual(lab5.consensus(self.motifs), "AAAA")
        self.assertEqual(lab5.score(self.motifs), 8)

    def test_information_content(self):
        self.assertAlmostEqual(lab5.info_content([4, 0, 0, 0]), 2.0)

    def test_consensus_score(self):
        self.assertEqual(
            lab5.consensus_score(["AAAA", "AACC"], (1, 1), 2),
            4
        )

    def test_motif_search(self):
        self.assertEqual(
            lab5.brute_force_motif(["AAAA", "AACC"], 2),
            ((1, 1), 4)
        )


class TestLab6(unittest.TestCase):

    def setUp(self):
        self.dna = [
            "ACGTTTGACCGA",
            "TTACGTAGGCAT",
            "GGACGTCTATTC",
            "CCATACGTAGGA"
        ]

    def test_hamming(self):
        self.assertEqual(lab6.hamming("AAAAAA", "ACAAAC"), 2)

    def test_total_distance(self):
        self.assertEqual(
            lab6.total_distance("AC", ["GGACTT", "TTCAGG"]),
            1
        )

    def test_median(self):
        self.assertEqual(
            lab6.brute_force_median(self.dna, 4),
            ("ACGT", 0)
        )

    def test_nearest_windows(self):
        self.assertEqual(
            lab6.nearest_windows("ACGT", self.dna),
            [1, 3, 3, 5]
        )

    def test_branch_and_bound(self):
        self.assertEqual(
            lab6.median_string_bb(self.dna, 4),
            ("ACGT", 0, 33, 4)
        )


class TestLab7(unittest.TestCase):

    def test_reverse(self):
        self.assertEqual(
            lab7.reverse((1, 2, 3, 4, 5, 6, 7, 8), 3, 5),
            (1, 2, 5, 4, 3, 6, 7, 8)
        )

    def test_simple_reversal_sort(self):
        steps = lab7.simple_reversal_sort((6, 1, 2, 3, 4, 5))

        self.assertEqual(len(steps), 5)
        self.assertEqual(steps[-1][1], (1, 2, 3, 4, 5, 6))

    def test_bfs(self):
        distances = lab7.bfs_distances(6)

        self.assertEqual(len(distances), 720)
        self.assertEqual(distances[(6, 1, 2, 3, 4, 5)], 2)
        self.assertEqual(max(distances.values()), 5)

    def test_pancake(self):
        self.assertEqual(
            lab7.pancake_sort((3, 1, 4, 2)),
            [3, 4, 2, 3]
        )


if __name__ == "__main__":
    unittest.main()