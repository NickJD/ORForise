"""Pure comparison metrics with explicit denominators and empty-input semantics."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from statistics import median
from typing import Iterable, Mapping

from .io import feature_sequence
from .matching import IntervalIndex, Match, MatchPolicy, candidate_matches, match_features
from .model import Feature


def safe_ratio(numerator: int | float, denominator: int | float) -> float | None:
    return numerator / denominator if denominator else None


def _median(values: Iterable[int | float]) -> float | None:
    data = list(values)
    return float(median(data)) if data else None


def _merged_intervals(features: Iterable[Feature]) -> dict[str, list[tuple[int, int]]]:
    grouped: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for feature in features:
        intervals = (
            [(start, end) for start, end, _phase in feature.segments]
            if feature.segments else [(feature.start, feature.end)]
        )
        grouped[feature.seqid].extend(intervals)
    merged: dict[str, list[tuple[int, int]]] = {}
    for seqid, intervals in grouped.items():
        merged[seqid] = output = []
        current_start = current_end = None
        for start, end in sorted(intervals):
            if current_end is None or start > current_end + 1:
                if current_end is not None:
                    output.append((current_start, current_end))  # type: ignore[arg-type]
                current_start, current_end = start, end
            else:
                current_end = max(current_end, end)
        if current_end is not None:
            output.append((current_start, current_end))  # type: ignore[arg-type]
    return merged


def _union_length(features: Iterable[Feature]) -> int:
    return sum(end - start + 1 for rows in _merged_intervals(features).values() for start, end in rows)


def _intersection_length(left: Iterable[Feature], right: Iterable[Feature]) -> int:
    left_rows, right_rows = _merged_intervals(left), _merged_intervals(right)
    total = 0
    for seqid in left_rows.keys() & right_rows.keys():
        first, second = left_rows[seqid], right_rows[seqid]
        i = j = 0
        while i < len(first) and j < len(second):
            start, end = max(first[i][0], second[j][0]), min(first[i][1], second[j][1])
            if start <= end:
                total += end - start + 1
            if first[i][1] < second[j][1]:
                i += 1
            else:
                j += 1
    return total


def _stranded_intersection_length(left: Iterable[Feature], right: Iterable[Feature]) -> int:
    """Count overlapping bases only when both features share + or - strand."""
    left_rows = [feature.copy(seqid=f"{feature.seqid}\0{feature.strand}") for feature in left if feature.strand in {"+", "-"}]
    right_rows = [feature.copy(seqid=f"{feature.seqid}\0{feature.strand}") for feature in right if feature.strand in {"+", "-"}]
    return _intersection_length(left_rows, right_rows)


def _overlap_statistics(features: list[Feature]) -> tuple[int, int | None, float | None]:
    affected: set[int] = set()
    lengths: list[int] = []
    grouped: dict[str, list[tuple[int, Feature]]] = defaultdict(list)
    for index, feature in enumerate(features):
        grouped[feature.seqid].append((index, feature))
    for rows in grouped.values():
        active: list[tuple[int, Feature]] = []
        for index, feature in sorted(rows, key=lambda pair: (pair[1].start, pair[1].end)):
            active = [(i, f) for i, f in active if f.end >= feature.start]
            for other_index, other in active:
                overlap = feature.overlap_length(other)
                if overlap:
                    affected.update((index, other_index))
                    lengths.append(overlap)
            active.append((index, feature))
    return len(affected), max(lengths) if lengths else None, _median(lengths)


def _overlap_strand_statistics(features: list[Feature]) -> dict[str, int]:
    counts = {"same_strand": 0, "opposite_strand": 0, "unknown_strand": 0}
    grouped: dict[str, list[Feature]] = defaultdict(list)
    for feature in features:
        grouped[feature.seqid].append(feature)
    for rows in grouped.values():
        active: list[Feature] = []
        for feature in sorted(rows, key=lambda item: (item.start, item.end)):
            active = [other for other in active if other.end >= feature.start]
            for other in active:
                if feature.overlap_length(other):
                    if feature.strand not in {"+", "-"} or other.strand not in {"+", "-"}:
                        counts["unknown_strand"] += 1
                    elif feature.strand == other.strand:
                        counts["same_strand"] += 1
                    else:
                        counts["opposite_strand"] += 1
            active.append(feature)
    return counts


def _oriented_errors(reference: Feature, prediction: Feature) -> tuple[int, int]:
    if reference.strand == "-":
        return prediction.end - reference.end, prediction.start - reference.start
    return prediction.start - reference.start, prediction.end - reference.end


def _within_sequences(feature: Feature, sequences: Mapping[str, str]) -> bool:
    if feature.seqid not in sequences:
        return False
    length = len(sequences[feature.seqid])
    intervals = feature.segments or ((feature.start, feature.end, feature.phase),)
    return all(start >= 1 and end <= length for start, end, _phase in intervals)


_GENETIC_CODES = {
    1: ({"ATG"}, {"TAA", "TAG", "TGA"}),
    4: ({"ATG", "GTG", "TTG", "TTA", "ATA"}, {"TAA", "TAG"}),
    11: ({"ATG", "GTG", "TTG", "CTG", "ATT", "ATC", "ATA"}, {"TAA", "TAG", "TGA"}),
}


@dataclass(slots=True)
class Comparison:
    references: list[Feature]
    predictions: list[Feature]
    matches: list[Match]
    candidates: dict[int, list[Match]]
    metrics: dict[str, object]

    def to_dict(self, include_features: bool = False) -> dict[str, object]:
        result: dict[str, object] = {"metrics": self.metrics, "matches": [asdict(m) for m in self.matches]}
        if include_features:
            result["references"] = [f.to_gff3() for f in self.references]
            result["predictions"] = [f.to_gff3() for f in self.predictions]
        return result


def compare_features(
    references: Iterable[Feature],
    predictions: Iterable[Feature],
    *,
    policy: MatchPolicy = MatchPolicy(),
    sequences: Mapping[str, str] | None = None,
    short_orf_length: int = 100,
    translation_table: int = 11,
) -> Comparison:
    if translation_table not in _GENETIC_CODES:
        raise ValueError(f"Unsupported translation table {translation_table}; supported tables: 1, 4, 11")
    refs, preds = list(references), list(predictions)
    candidates = candidate_matches(refs, preds, policy)
    matches = match_features(refs, preds, policy)
    detected_refs = {match.reference_index for match in matches}
    matched_preds = {match.prediction_index for match in matches}
    exact = [m for m in matches if m.exact_coordinates and m.same_strand and m.same_frame]
    overlap_index = IntervalIndex(preds)
    out_of_frame = sum(
        1
        for ref_index, reference in enumerate(refs)
        if not candidates[ref_index]
        and any(
            reference.overlap_length(prediction) > 0
            and reference.strand == prediction.strand
            and reference.frame() is not None
            and prediction.frame() is not None
            and reference.frame() != prediction.frame()
            for pred_index in overlap_index.overlaps(reference)
            for prediction in (preds[pred_index],)
        )
    )
    multi_predictions = Counter(match.prediction_index for match in matches)
    multi_count = sum(1 for count in multi_predictions.values() if count > 1)
    start_errors, stop_errors = zip(
        *(_oriented_errors(refs[m.reference_index], preds[m.prediction_index]) for m in matches)
    ) if matches else ((), ())
    perfect_starts = sum(error == 0 for error in start_errors)
    perfect_stops = sum(error == 0 for error in stop_errors)
    matched_prediction_rows = [preds[index] for index in sorted(matched_preds)]
    overlap_count, maximum_overlap, median_overlap = _overlap_statistics(preds)
    matched_overlap_count, matched_max_overlap, matched_median_overlap = _overlap_statistics(matched_prediction_rows)
    overlap_strands = _overlap_strand_statistics(preds)

    tp = len(matched_preds)
    fp = len(preds) - tp
    fn = len(refs) - len(detected_refs)
    precision = safe_ratio(tp, tp + fp)
    recall = safe_ratio(len(detected_refs), len(refs))
    f1 = safe_ratio(2 * precision * recall, precision + recall) if precision is not None and recall is not None else None
    metric_refs = [feature for feature in refs if sequences is None or _within_sequences(feature, sequences)]
    metric_preds = [feature for feature in preds if sequences is None or _within_sequences(feature, sequences)]
    ref_bases = _union_length(metric_refs)
    pred_bases = _union_length(metric_preds)
    nt_tp = _intersection_length(metric_refs, metric_preds)
    nt_fp, nt_fn = pred_bases - nt_tp, ref_bases - nt_tp
    stranded_ref_bases = _union_length(
        feature.copy(seqid=f"{feature.seqid}\0{feature.strand}") for feature in metric_refs if feature.strand in {"+", "-"}
    )
    stranded_pred_bases = _union_length(
        feature.copy(seqid=f"{feature.seqid}\0{feature.strand}") for feature in metric_preds if feature.strand in {"+", "-"}
    )
    stranded_nt_tp = _stranded_intersection_length(metric_refs, metric_preds)
    stranded_nt_fp = stranded_pred_bases - stranded_nt_tp
    stranded_nt_fn = stranded_ref_bases - stranded_nt_tp
    genome_bases = sum(len(value) for value in sequences.values()) if sequences else None
    nt_tn = max(0, genome_bases - nt_tp - nt_fp - nt_fn) if genome_bases is not None else None
    stranded_genome_bases = 2 * genome_bases if genome_bases is not None else None
    stranded_nt_tn = max(0, stranded_genome_bases - stranded_nt_tp - stranded_nt_fp - stranded_nt_fn) if stranded_genome_bases is not None else None

    starts: Counter[str] = Counter()
    stops: Counter[str] = Counter()
    gc_values: list[float] = []
    complete_cds = 0
    sequence_extraction_failures = 0
    extracted_cds = 0
    if sequences:
        for feature in preds:
            if not _within_sequences(feature, sequences):
                sequence_extraction_failures += 1
                continue
            try:
                sequence = feature_sequence(feature, dict(sequences))
            except (KeyError, ValueError):
                sequence_extraction_failures += 1
                continue
            if feature.type != "CDS":
                called = [base for base in sequence.upper() if base in "ACGT"]
                gc_values.append(100 * sum(base in "GC" for base in called) / len(called) if called else 0.0)
                continue
            extracted_cds += 1
            start_codon = sequence[:3].upper() if len(sequence) >= 3 else ""
            stop_codon = sequence[-3:].upper() if len(sequence) >= 3 else ""
            start_codons, stop_codons = _GENETIC_CODES[translation_table]
            # GFF3 phase describes the offset to the first complete codon.
            # A canonical initiator is meaningful only for phase 0; a stop
            # must also align with the CDS reading frame at its 3' end.
            has_valid_start = feature.phase == "0" and start_codon in start_codons
            phase_offset = int(feature.phase) if feature.phase in {"0", "1", "2"} else 0
            has_valid_stop = (
                len(sequence) >= 3
                and (len(sequence) - phase_offset) % 3 == 0
                and stop_codon in stop_codons
            )
            if has_valid_start:
                starts[start_codon] += 1
            if has_valid_stop:
                stops[stop_codon] += 1
            if has_valid_start and has_valid_stop:
                complete_cds += 1
            called = [base for base in sequence.upper() if base in "ACGT"]
            gc_values.append(100 * sum(base in "GC" for base in called) / len(called) if called else 0.0)

    metrics: dict[str, object] = {
        "reference_features": len(refs),
        "prediction_features": len(preds),
        "detected_reference_features": len(detected_refs),
        "matched_prediction_features": len(matched_preds),
        "exact_matches": len(exact),
        "partial_matches": len(matches) - len(exact),
        "missed_reference_features": len(refs) - len(detected_refs),
        "unmatched_prediction_features": len(preds) - len(matched_preds),
        "multi_matched_prediction_features": multi_count,
        "out_of_frame_reference_features": out_of_frame,
        "reference_recall": recall,
        "prediction_precision": precision,
        "f1": f1,
        "false_discovery_rate": safe_ratio(fp, tp + fp),
        "exact_match_rate": safe_ratio(len(exact), len(refs)),
        "median_prediction_length": _median(feature.length for feature in preds),
        "median_reference_length": _median(feature.length for feature in refs),
        "median_length_error": _median(preds[m.prediction_index].length - refs[m.reference_index].length for m in matches),
        "median_start_error": _median(start_errors),
        "median_stop_error": _median(stop_errors),
        "perfect_starts": perfect_starts,
        "perfect_stops": perfect_stops,
        "short_prediction_features_lt_threshold": sum(feature.length < short_orf_length for feature in preds),
        "short_matched_prediction_features_lt_threshold": sum(feature.length < short_orf_length for feature in matched_prediction_rows),
        "short_orf_threshold_nt": short_orf_length,
        "overlapping_prediction_features": overlap_count,
        "maximum_prediction_overlap_nt": maximum_overlap,
        "median_prediction_overlap_nt": median_overlap,
        "same_strand_prediction_overlap_pairs": overlap_strands["same_strand"],
        "opposite_strand_prediction_overlap_pairs": overlap_strands["opposite_strand"],
        "unknown_strand_prediction_overlap_pairs": overlap_strands["unknown_strand"],
        "overlapping_matched_prediction_features": matched_overlap_count,
        "maximum_matched_prediction_overlap_nt": matched_max_overlap,
        "median_matched_prediction_overlap_nt": matched_median_overlap,
        "positive_strand_predictions": sum(feature.strand == "+" for feature in preds),
        "negative_strand_predictions": sum(feature.strand == "-" for feature in preds),
        "nucleotide_true_positive": nt_tp,
        "nucleotide_false_positive": nt_fp,
        "nucleotide_false_negative": nt_fn,
        "nucleotide_true_negative": nt_tn,
        "nucleotide_precision": safe_ratio(nt_tp, nt_tp + nt_fp),
        "nucleotide_recall": safe_ratio(nt_tp, nt_tp + nt_fn),
        "unstranded_nucleotide_true_positive": nt_tp,
        "unstranded_nucleotide_false_positive": nt_fp,
        "unstranded_nucleotide_false_negative": nt_fn,
        "unstranded_nucleotide_true_negative": nt_tn,
        "unstranded_nucleotide_precision": safe_ratio(nt_tp, nt_tp + nt_fp),
        "unstranded_nucleotide_recall": safe_ratio(nt_tp, nt_tp + nt_fn),
        "stranded_nucleotide_true_positive": stranded_nt_tp,
        "stranded_nucleotide_false_positive": stranded_nt_fp,
        "stranded_nucleotide_false_negative": stranded_nt_fn,
        "stranded_nucleotide_true_negative": stranded_nt_tn,
        "stranded_nucleotide_precision": safe_ratio(stranded_nt_tp, stranded_nt_tp + stranded_nt_fp),
        "stranded_nucleotide_recall": safe_ratio(stranded_nt_tp, stranded_nt_tp + stranded_nt_fn),
        "reference_nucleotide_coverage": safe_ratio(ref_bases, genome_bases) if genome_bases is not None else None,
        "prediction_nucleotide_coverage": safe_ratio(pred_bases, genome_bases) if genome_bases is not None else None,
        "median_prediction_gc_percent": _median(gc_values),
        "translation_table": translation_table,
        "complete_cds_with_canonical_start_and_stop": complete_cds if sequences else None,
        "partial_or_noncanonical_cds_end_count": extracted_cds - complete_cds if sequences else None,
        "cds_end_status_definition": "An extracted CDS is counted as canonical-terminal only when its first codon is an allowed initiator and its last codon is a stop under the selected translation table; this does not prove internal ORF completeness.",
        "sequence_extraction_failure_count": sequence_extraction_failures if sequences else None,
        "features_excluded_from_nucleotide_metrics": len(refs) + len(preds) - len(metric_refs) - len(metric_preds) if sequences else 0,
        "start_codons": dict(starts),
        "stop_codons": dict(stops),
    }
    return Comparison(refs, preds, matches, candidates, metrics)
