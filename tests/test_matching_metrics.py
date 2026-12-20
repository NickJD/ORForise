import unittest

from ORForise.matching import MatchPolicy
from ORForise.metrics import compare_features
from ORForise.model import Feature


def cds(start, end, strand="+"):
    return Feature("c", start, end, strand, "CDS", "test", ".", "0")


class MatchingTests(unittest.TestCase):
    def test_opposite_strand_same_coordinates_is_not_exact_or_detected(self):
        result = compare_features([cds(1, 9, "+")], [cds(1, 9, "-")])
        self.assertEqual(result.metrics["exact_matches"], 0)
        self.assertEqual(result.metrics["missed_reference_features"], 1)

    def test_positive_frame_is_anchored_at_start_not_stop(self):
        result = compare_features(
            [cds(1, 9)], [cds(2, 9)],
            policy=MatchPolicy(mode="reference", threshold=0.75),
        )
        self.assertEqual(result.metrics["detected_reference_features"], 0)
        self.assertEqual(result.metrics["out_of_frame_reference_features"], 1)

    def test_candidate_tie_prefers_exact_coordinates(self):
        result = compare_features([cds(1, 9)], [cds(1, 15), cds(1, 9)])
        self.assertEqual(result.matches[0].prediction_index, 1)

    def test_empty_prediction_still_reports_all_references_missed(self):
        result = compare_features([cds(1, 9), cds(20, 31)], [])
        self.assertEqual(result.metrics["missed_reference_features"], 2)
        self.assertIsNone(result.metrics["prediction_precision"])
        self.assertEqual(result.metrics["reference_recall"], 0.0)

    def test_empty_reference_has_defined_non_nan_semantics(self):
        result = compare_features([], [cds(1, 9)])
        self.assertIsNone(result.metrics["reference_recall"])
        self.assertEqual(result.metrics["prediction_precision"], 0.0)
        self.assertNotIn("nan", repr(result.metrics).lower())

    def test_one_prediction_can_detect_multiple_references_in_paper_mode(self):
        result = compare_features([cds(1, 9), cds(1, 12)], [cds(1, 12)])
        self.assertEqual(result.metrics["detected_reference_features"], 2)
        self.assertEqual(result.metrics["multi_matched_prediction_features"], 1)

    def test_one_to_one_assignment_is_available(self):
        result = compare_features(
            [cds(1, 9), cds(1, 12)], [cds(1, 12)],
            policy=MatchPolicy(assignment="one-to-one"),
        )
        self.assertEqual(result.metrics["detected_reference_features"], 1)

    def test_nucleotide_confusion_counts_use_interval_unions(self):
        result = compare_features(
            [cds(1, 9), cds(7, 12)], [cds(4, 10)],
            policy=MatchPolicy(frame="ignore"), sequences={"c": "A" * 20},
        )
        self.assertEqual(result.metrics["nucleotide_true_positive"], 7)
        self.assertEqual(result.metrics["nucleotide_false_positive"], 0)
        self.assertEqual(result.metrics["nucleotide_false_negative"], 5)
        self.assertEqual(result.metrics["nucleotide_true_negative"], 8)

    def test_short_orf_definition_is_strictly_under_100_nt(self):
        result = compare_features([], [cds(1, 99), cds(101, 200)])
        self.assertEqual(result.metrics["short_prediction_features_lt_threshold"], 1)


if __name__ == "__main__":
    unittest.main()

