"""Backward-compatible facade over the stateless ORForise comparison engine.

The historical module exposed one function returning a large nested mapping.
That shape is retained, but calculations now use explicit one-based intervals,
same-strand/same-frame matching, deterministic candidate selection, and safe
empty-input semantics. New code should use :mod:`ORForise.metrics` directly.
"""

from __future__ import annotations

import collections
from collections import Counter, defaultdict
from statistics import median
from typing import Mapping

from .io import feature_sequence
from .matching import MatchPolicy
from .metrics import compare_features, safe_ratio
from .model import Feature


def _pct(numerator, denominator):
    value = safe_ratio(numerator, denominator)
    return round(value * 100, 6) if value is not None else "N/A"


def _median(values):
    data = list(values)
    return round(float(median(data)), 6) if data else "N/A"


def _difference(predicted, reference):
    if reference in (None, 0, "N/A") or predicted in (None, "N/A"):
        return "N/A"
    return round(100 * (float(predicted) - float(reference)) / float(reference), 6)


def _coverage(features: list[Feature], length: int) -> list[int]:
    result = [0] * max(0, length)
    for feature in features:
        for position in range(max(0, feature.start - 1), min(length, feature.end)):
            result[position] = 1
    return result


def _legacy_references(record: object, seqid: str) -> list[Feature]:
    if not isinstance(record, (list, tuple)) or len(record) < 3:
        return []
    references: list[Feature] = []
    for item in record[2]:
        detail = next(iter(item.values())) if isinstance(item, Mapping) and item else item
        if isinstance(detail, (list, tuple)) and len(detail) >= 3:
            references.append(Feature(seqid, int(detail[0]), int(detail[1]), str(detail[2]), "CDS", "reference", ".", "0"))
    return references


def _legacy_predictions(mapping: object, seqid: str) -> list[Feature]:
    if not isinstance(mapping, Mapping):
        return []
    predictions: list[Feature] = []
    for position, detail in mapping.items():
        if not isinstance(detail, (list, tuple)):
            continue
        fields = str(position).split(",")
        try:
            start = int(detail[7]) if len(detail) > 8 else int(fields[0])
            end = int(detail[8]) if len(detail) > 8 else int(fields[1])
        except (IndexError, TypeError, ValueError):
            continue
        strand = str(detail[0]) if detail else "."
        type_ = str(detail[3]) if len(detail) > 3 else "CDS"
        tool = str(detail[4]) if len(detail) > 4 else "prediction"
        score = str(detail[5]) if len(detail) > 5 else "."
        if len(detail) > 6:
            phase = str(detail[6]) if str(detail[6]) in {"0", "1", "2"} else "."
        else:
            phase = "0"
        predictions.append(Feature(seqid, start, end, strand, type_, tool, score, phase, tool=tool))
    return predictions


def _legacy_key(feature: Feature, sequence: str, tool: str | None = None) -> str:
    start, stop = "", ""
    if sequence:
        start, stop = sequence[:3], sequence[-3:]
    fields = [str(feature.start), str(feature.end), feature.strand, start, stop]
    if tool:
        fields.append(tool)
    return ",".join(fields)


def tool_comparison(all_orfs, dna_regions, verbose=False):
    """Compare historical nested ORF/reference mappings.

    Detection follows the paper definition: at least 75% reference coverage on
    the same strand and in the same translation frame. One prediction may detect
    multiple references; the best candidate per reference is selected.
    """
    results = collections.OrderedDict()
    for seqid, record in dna_regions.items():
        sequence = str(record[0]) if isinstance(record, (list, tuple)) and record else str(record)
        references = _legacy_references(record, seqid)
        per_contig = all_orfs.get(seqid, {}) if isinstance(all_orfs, Mapping) else {}
        predictions = _legacy_predictions(per_contig, seqid)
        comparison = compare_features(
            references, predictions,
            policy=MatchPolicy(mode="reference", threshold=0.75, strand="require", frame="require", assignment="many"),
            sequences={seqid: sequence} if sequence else None,
            short_orf_length=100,
        )
        modern = comparison.metrics
        matched_ref = {match.reference_index for match in comparison.matches}
        matched_pred = {match.prediction_index for match in comparison.matches}
        pred_to_refs: dict[int, list[int]] = defaultdict(list)
        for match in comparison.matches:
            pred_to_refs[match.prediction_index].append(match.reference_index)

        perfect = collections.OrderedDict()
        partial = collections.OrderedDict()
        for match in comparison.matches:
            reference, prediction = references[match.reference_index], predictions[match.prediction_index]
            ref_seq = feature_sequence(reference, {seqid: sequence}) if sequence else ""
            pred_seq = feature_sequence(prediction, {seqid: sequence}) if sequence else ""
            pred_key = _legacy_key(prediction, pred_seq, prediction.tool)
            if match.exact_coordinates and match.same_strand and match.same_frame:
                perfect[pred_key] = pred_seq
            else:
                partial[f"{_legacy_key(reference, ref_seq)};{pred_key}"] = [ref_seq, pred_seq]

        missed = collections.OrderedDict()
        for index, reference in enumerate(references):
            if index not in matched_ref:
                ref_seq = feature_sequence(reference, {seqid: sequence}) if sequence else ""
                missed[_legacy_key(reference, ref_seq)] = ref_seq
        unmatched = collections.OrderedDict()
        for index, prediction in enumerate(predictions):
            if index not in matched_pred:
                pred_seq = feature_sequence(prediction, {seqid: sequence}) if sequence else ""
                unmatched[_legacy_key(prediction, pred_seq, prediction.tool)] = pred_seq
        multi = collections.defaultdict(list)
        for pred_index, ref_indices in pred_to_refs.items():
            if len(ref_indices) > 1:
                prediction = predictions[pred_index]
                multi[f"{prediction.start},{prediction.end},{prediction.strand}"] = [
                    f"{references[index].start},{references[index].end},{references[index].strand}" for index in ref_indices
                ]

        pred_lengths = [feature.length for feature in predictions]
        ref_lengths = [feature.length for feature in references]
        matched_predictions = [predictions[index] for index in sorted(matched_pred)]
        matched_ref_lengths = [references[match.reference_index].length for match in comparison.matches]
        pred_median, ref_median = _median(pred_lengths), _median(ref_lengths)
        pred_min = min(pred_lengths) if pred_lengths else "N/A"
        ref_min = min(ref_lengths) if ref_lengths else "N/A"
        pred_max = max(pred_lengths) if pred_lengths else "N/A"
        ref_max = max(ref_lengths) if ref_lengths else "N/A"
        start_counts = Counter(modern["start_codons"])
        stop_counts = Counter(modern["stop_codons"])
        start_total, stop_total = sum(start_counts.values()), sum(stop_counts.values())
        start_pct = {codon: _pct(start_counts[codon], start_total) for codon in ("ATG", "GTG", "TTG", "ATT", "CTG")}
        stop_pct = {codon: _pct(stop_counts[codon], stop_total) for codon in ("TAG", "TAA", "TGA")}
        other_start = _pct(start_total - sum(start_counts[c] for c in ("ATG", "GTG", "TTG", "ATT", "CTG")), start_total)
        other_stop = _pct(stop_total - sum(stop_counts[c] for c in ("TAG", "TAA", "TGA")), stop_total)
        extended_start = extended_stop = extended_cds = 0
        for match in comparison.matches:
            ref, pred = references[match.reference_index], predictions[match.prediction_index]
            start_extended = pred.start < ref.start if ref.strand == "+" else pred.end > ref.end
            stop_extended = pred.end > ref.end if ref.strand == "+" else pred.start < ref.start
            extended_start += start_extended
            extended_stop += stop_extended
            extended_cds += start_extended or stop_extended

        precision = modern["prediction_precision"]
        recall = modern["reference_recall"]
        fdr = modern["false_discovery_rate"]
        metric = lambda name: modern.get(name)
        gene_coverage = _coverage(references, len(sequence))
        orf_coverage = _coverage(predictions, len(sequence))
        matched_coverage = _coverage(matched_predictions, len(sequence))
        orf_difference = _difference(len(predictions), len(references))
        length_difference = _difference(pred_median, ref_median)
        gc_median = metric("median_prediction_gc_percent")

        pred_metrics = collections.OrderedDict({
            "Number_of_ORFs": len(predictions), "Percent_Difference_of_All_ORFs": orf_difference,
            "perfect_Matches": perfect, "unmatched_ORFs": unmatched, "unmatched_ORF_Metrics": "",
            "orf_Coverage_Genome": orf_coverage, "matched_ORF_Coverage_Genome": matched_coverage,
            "multi_Matched_ORFs": multi, "partial_Hits": partial,
            "Number_of_ORFs_that_Detected_a_Gene": len(matched_pred),
            "Percentage_of_ORFs_that_Detected_a_Gene": _pct(len(matched_pred), len(predictions)),
            "Number_of_Genes_Detected": len(matched_ref), "Percentage_of_Genes_Detected": _pct(len(matched_ref), len(references)),
            "Median_Length_of_All_ORFs": pred_median, "Median_Length_Difference": length_difference,
            "Minimum_Length_of_All_ORFs": pred_min, "Minimum_Length_Difference": _difference(pred_min, ref_min),
            "Maximum_Length_of_All_ORFs": pred_max, "Maximum_Length_Difference": _difference(pred_max, ref_max),
            "Median_GC_content_of_All_ORFs": gc_median if gc_median is not None else "N/A",
            "Percent_Difference_of_All_ORFs_Median_GC": "N/A",
            "Median_GC_content_of_Matched_ORFs": "N/A", "Percent_Difference_of_Matched_ORF_GC": "N/A",
            "Number_of_ORFs_which_Overlap_Another_ORF": metric("overlapping_prediction_features"),
            "Percent_Difference_of_Overlapping_ORFs": "N/A", "Maximum_ORF_Overlap": metric("maximum_prediction_overlap_nt") or "N/A",
            "Median_ORF_Overlap": metric("median_prediction_overlap_nt") or "N/A",
            "Number_of_Matched_ORFs_Overlapping_Another_ORF": metric("overlapping_matched_prediction_features"),
            "Percentage_Difference_of_Matched_Overlapping_CDSs": "N/A",
            "Maximum_Matched_ORF_Overlap": metric("maximum_matched_prediction_overlap_nt") or "N/A",
            "Median_Matched_ORF_Overlap": metric("median_matched_prediction_overlap_nt") or "N/A",
            "Number_of_Short-ORFs": metric("short_prediction_features_lt_threshold"),
            "Percent_Difference_of_Short-ORFs": "N/A",
            "Number_of_Short-Matched-ORFs": metric("short_matched_prediction_features_lt_threshold"),
            "Percent_Difference_of_Short-Matched-ORFs": "N/A",
            "Number_of_Perfect_Matches": len(perfect), "Percentage_of_Perfect_Matches": _pct(len(perfect), len(references)),
            "Number_of_Perfect_Starts": metric("perfect_starts"), "Percentage_of_Perfect_Starts": _pct(metric("perfect_starts"), len(comparison.matches)),
            "Number_of_Perfect_Stops": metric("perfect_stops"), "Percentage_of_Perfect_Stops": _pct(metric("perfect_stops"), len(comparison.matches)),
            "Number_of_Out_of_Frame_ORFs": metric("out_of_frame_reference_features"),
            "Number_of_Matched_ORFs_Extending_a_Coding_Region": extended_cds,
            "Percentage_of_Matched_ORFs_Extending_a_Coding_Region": _pct(extended_cds, len(comparison.matches)),
            "Number_of_Matched_ORFs_Extending_Start_Region": extended_start,
            "Percentage_of_Matched_ORFs_Extending_Start_Region": _pct(extended_start, len(comparison.matches)),
            "Number_of_Matched_ORFs_Extending_Stop_Region": extended_stop,
            "Percentage_of_Matched_ORFs_Extending_Stop_Region": _pct(extended_stop, len(comparison.matches)),
            "Number_of_All_ORFs_on_Positive_Strand": metric("positive_strand_predictions"),
            "Percentage_of_All_ORFs_on_Positive_Strand": _pct(metric("positive_strand_predictions"), len(predictions)),
            "Number_of_All_ORFs_on_Negative_Strand": metric("negative_strand_predictions"),
            "Percentage_of_All_ORFs_on_Negative_Strand": _pct(metric("negative_strand_predictions"), len(predictions)),
            "Median_Start_Difference_of_Matched_ORFs": metric("median_start_error") if metric("median_start_error") is not None else "N/A",
            "Median_Stop_Difference_of_Matched_ORFs": metric("median_stop_error") if metric("median_stop_error") is not None else "N/A",
            "ATG_Start_Percentage": start_pct["ATG"], "GTG_Start_Percentage": start_pct["GTG"],
            "TTG_Start_Percentage": start_pct["TTG"], "ATT_Start_Percentage": start_pct["ATT"],
            "CTG_Start_Percentage": start_pct["CTG"], "Other_Start_Codon_Percentage": other_start,
            "TAG_Stop_Percentage": stop_pct["TAG"], "TAA_Stop_Percentage": stop_pct["TAA"],
            "TGA_Stop_Percentage": stop_pct["TGA"], "Other_Stop_Codon_Percentage": other_stop,
            "True_Positive": len(matched_pred), "False_Positive": len(predictions) - len(matched_pred),
            "False_Negative": len(references) - len(matched_ref),
            "Precision": round(precision, 6) if precision is not None else "N/A",
            "Recall": round(recall, 6) if recall is not None else "N/A",
            "False_Discovery_Rate": round(fdr, 6) if fdr is not None else "N/A",
            "Nucleotide_True_Positive": metric("nucleotide_true_positive"),
            "Nucleotide_False_Positive": metric("nucleotide_false_positive"),
            "Nucleotide_True_Negative": metric("nucleotide_true_negative") if metric("nucleotide_true_negative") is not None else "N/A",
            "Nucleotide_False_Negative": metric("nucleotide_false_negative"),
            "Nucleotide_Precision": metric("nucleotide_precision") if metric("nucleotide_precision") is not None else "N/A",
            "Nucleotide_Recall": metric("nucleotide_recall") if metric("nucleotide_recall") is not None else "N/A",
            "Nucleotide_False_Discovery_Rate": safe_ratio(metric("nucleotide_false_positive"), metric("nucleotide_true_positive") + metric("nucleotide_false_positive")) or 0,
            "ORF_Nucleotide_Coverage_of_Genome": orf_coverage,
            "Matched_ORF_Nucleotide_Coverage_of_Genome": matched_coverage,
        })
        rep_metrics = collections.OrderedDict({
            "Percentage_of_Genes_Detected": pred_metrics["Percentage_of_Genes_Detected"],
            "genes_Undetected": missed, "undetected_Gene_Metrics": "", "gene_Coverage_Genome": gene_coverage,
            "Percentage_of_ORFs_that_Detected_a_Gene": pred_metrics["Percentage_of_ORFs_that_Detected_a_Gene"],
            "Percent_Difference_of_All_ORFs": orf_difference, "Median_Length_Difference": length_difference,
            "Percentage_of_Perfect_Matches": pred_metrics["Percentage_of_Perfect_Matches"],
            "Median_Start_Difference_of_Matched_ORFs": pred_metrics["Median_Start_Difference_of_Matched_ORFs"],
            "Median_Stop_Difference_of_Matched_ORFs": pred_metrics["Median_Stop_Difference_of_Matched_ORFs"],
            "Percentage_Difference_of_Matched_Overlapping_CDSs": "N/A",
            "Percent_Difference_of_Short-Matched-ORFs": "N/A",
            "Precision": pred_metrics["Precision"], "Recall": pred_metrics["Recall"],
            "False_Discovery_Rate": pred_metrics["False_Discovery_Rate"],
        })
        results[seqid] = collections.OrderedDict(rep_metrics=rep_metrics, pred_metrics=pred_metrics)
        if verbose:
            print(f"Finished calculating metrics for: {seqid}")
    return results
