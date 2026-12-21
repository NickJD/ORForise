#!/usr/bin/env python3
import collections
import sys

# Constants
SHORT_ORF_LENGTH = 100
MIN_COVERAGE = 75
ORForise_Version = 'v1.7.0'
CLOSING=("\n####\nThank you for using ORForise\nPlease report any issues to: https://github.com/NickJD/ORForise/issues\n"
        "Please Cite: https://doi.org/10.1093/bioinformatics/btab827\n"
        "#####")


def warn_deprecated_path(default):  # Warns about a defaulted relative input path
    sys.stderr.write(
        "warning: defaulting to the deprecated relative path " + repr(default) +
        "; pass an explicit file path instead\n"
    )
    return default


_INPUT_FLAGS = {
    "fasta": "-fa/--genome_fasta",
    "gff": "-gff/--genome_gff",
    "results": "-tp/--tool_results",
}


def analysis_inputs(options, require=("fasta", "gff", "results")):
    """Resolve (fasta, gff, results) input paths from shared analysis CLI options.

    Explicit arguments (-fa/-gff/-tp) take precedence. Omitted arguments fall
    back to the historical CWD-relative defaults built from the tool/genome
    names, with a deprecation warning because those defaults only resolve from
    one working directory.
    """
    tool = getattr(options, "tool", "") or ""
    parameters = getattr(options, "parameters", "") or ""
    genome = getattr(options, "genome", "") or ""

    fasta = getattr(options, "genome_fasta", "") or ""
    gff = getattr(options, "genome_gff", "") or ""
    results = getattr(options, "tool_results", "") or ""

    if not fasta and genome:
        fasta = warn_deprecated_path("../Genomes/" + genome + ".fa")
    if not gff and genome:
        gff = warn_deprecated_path("../Genomes/" + genome + ".gff")
    if not results and (tool or genome):
        suffix = "_" + parameters if parameters else ""
        results = warn_deprecated_path("../Tools/" + tool + "/" + tool + "_" + genome + suffix + ".csv")

    resolved = {"fasta": fasta, "gff": gff, "results": results}
    missing = [_INPUT_FLAGS[name] for name in require if not resolved[name]]
    if missing:
        raise SystemExit(
            "error: missing input(s): " + ", ".join(missing) +
            "; pass explicit file paths or -g/-t names to use the deprecated relative defaults"
        )
    return fasta, gff, results


def revCompIterative(watson):  # Gets Reverse Complement
    return watson.upper()[::-1].translate(str.maketrans("ATCGRYKMVBHD","TAGCYRMKBVDH"))


def sortORFs(tool_ORFs):  # Will sort by stored numeric start if available, else by key
    # tool_ORFs is an OrderedDict-like mapping of pos->value
    try:
        # If values are lists and include a numeric start at index 7, use that
        first_val = next(iter(tool_ORFs.values()))
        if isinstance(first_val, (list, tuple)) and len(first_val) > 7 and first_val[7] is not None:
            tool_ORFs_Sorted = sorted(tool_ORFs.items(), key=lambda kv: int(kv[1][7]))
        else:
            tool_ORFs_Sorted = sorted(tool_ORFs.items(), key=lambda v: int(v[0].split(",")[0]))
    except StopIteration:
        return collections.OrderedDict()
    except Exception:
        # Fallback: try splitting key
        tool_ORFs_Sorted = sorted(tool_ORFs.items(), key=lambda v: int(v[0].split(",")[0]))
    tool_ORFs_Sorted = collections.OrderedDict(tool_ORFs_Sorted)
    return tool_ORFs_Sorted


def sortGenes(Genes):  # Will sort by given start position and then rearrange for given stop
    Genes_Sorted_list = sorted(Genes.values(), key=lambda v: int(v[0]))
    Genes_Sorted = []
    for idx,gene in enumerate(Genes_Sorted_list):
        Genes_Sorted.append([idx,gene])
    Genes_Sorted = collections.OrderedDict(Genes_Sorted)
    prev_stop = 0
    for pos, detail in Genes_Sorted.items():
        if detail[1] < prev_stop:
            Genes_Sorted[pos], Genes_Sorted[pos-1] = Genes_Sorted[pos-1], Genes_Sorted[pos]
        prev_stop = detail[1]
    return Genes_Sorted


def gff_load(options,gff_in,dna_regions):
    """Load selected GFF feature types into the historical FASTA mapping.

    Selection is exact and accepts either a comma-separated string or an
    iterable. The former implementation iterated strings character-by-character
    and used substring matching, so ``CDS,exon`` could accidentally select genes.
    """
    gene_ident = getattr(options, 'gene_ident', ('CDS',))
    if isinstance(gene_ident, str):
        gene_types = {item.strip() for item in gene_ident.split(',') if item.strip()}
    else:
        gene_types = {str(item).strip() for item in gene_ident if str(item).strip()}
    count = 0
    for line in gff_in:  # Get gene loci from GFF - ID=Gene will also classify Pseudogenes as genes
        line_data = line.split('\t')
        if line.startswith('\n') or line.startswith('#') or 'European Nucleotide Archive' in line:  # Not to crash on empty lines in GFF
            continue
        elif 'ID=gene' in gene_types:
            if len(line_data) == 9 and line_data[0] in dna_regions and 'ID=gene' in line_data[8]:
                start = int(line_data[3])
                stop = int(line_data[4])
                strand = line_data[6]
                gene_details = [start,stop,strand]
                dna_regions[line_data[0]][2].append({count:gene_details}) # This will add to list
                count += 1
        else:
            try:
                if line_data[2] == 'region':
                    continue
                elif line_data[0] in dna_regions:
                    if line_data[2] in gene_types:
                        start = int(line_data[3])
                        stop = int(line_data[4])
                        strand = line_data[6]
                        gene_details = [start, stop, strand]
                        if gene_details not in dna_regions[line_data[0]][2]:
                            dna_regions[line_data[0]][2].append({count:gene_details}) # This will add to list
                            count += 1
            except IndexError:
                continue
    return dna_regions


def fasta_load(fasta_in):
    from .io import read_fasta
    sequences = read_fasta(fasta_in)
    return collections.OrderedDict(
        (seqid, (sequence, len(sequence), list(), None)) for seqid, sequence in sequences.items()
    )


def get_rep_metrics(result):
    rep_metric_description = ('Percentage_of_Genes_Detected,Percentage_of_ORFs_that_Detected_a_Gene,'
                              'Percent_Difference_of_All_ORFs,Median_Length_Difference,Percentage_of_Perfect_Matches,'
                              'Median_Start_Difference_of_Matched_ORFs,Median_Stop_Difference_of_Matched_ORFs,'
                              'Percentage_Difference_of_Matched_Overlapping_CDSs,Percent_Difference_of_Short-Matched-ORFs,'
                              'Precision,Recall,False_Discovery_Rate')
    rep_metrics = [result['rep_metrics']['Percentage_of_Genes_Detected'],
                   result['rep_metrics']['Percentage_of_ORFs_that_Detected_a_Gene'],
                   result['rep_metrics']['Percent_Difference_of_All_ORFs'],
                   result['rep_metrics']['Median_Length_Difference'],
                   result['rep_metrics']['Percentage_of_Perfect_Matches'],
                   result['rep_metrics']['Median_Start_Difference_of_Matched_ORFs'],
                   result['rep_metrics']['Median_Stop_Difference_of_Matched_ORFs'],
                   result['rep_metrics']['Percentage_Difference_of_Matched_Overlapping_CDSs'],
                   result['rep_metrics']['Percent_Difference_of_Short-Matched-ORFs'],
                   result['rep_metrics']['Precision'],
                   result['rep_metrics']['Recall'],
                   result['rep_metrics']['False_Discovery_Rate']]
    return rep_metric_description, rep_metrics


def get_all_metrics(result):
    all_metric_description = ('Number_of_ORFs,Percent_Difference_of_All_ORFs,Number_of_ORFs_that_Detected_a_Gene,'
         'Percentage_of_ORFs_that_Detected_a_Gene,Number_of_Genes_Detected,Percentage_of_Genes_Detected,'
         'Median_Length_of_All_ORFs,Median_Length_Difference,Minimum_Length_of_All_ORFs,Minimum_Length_Difference,'
         'Maximum_Length_of_All_ORFs,Maximum_Length_Difference,Median_GC_content_of_All_ORFs,'
         'Percent_Difference_of_All_ORFs_Median_GC,Median_GC_content_of_Matched_ORFs,'
         'Percent_Difference_of_Matched_ORF_GC,Number_of_ORFs_which_Overlap_Another_ORF,'
         'Percent_Difference_of_Overlapping_ORFs,Maximum_ORF_Overlap,Median_ORF_Overlap,'
         'Number_of_Matched_ORFs_Overlapping_Another_ORF,Percentage_Difference_of_Matched_Overlapping_CDSs,'
         'Maximum_Matched_ORF_Overlap,Median_Matched_ORF_Overlap,Number_of_Short-ORFs,Percent_Difference_of_Short-ORFs,'
         'Number_of_Short-Matched-ORFs,Percent_Difference_of_Short-Matched-ORFs,Number_of_Perfect_Matches,'
         'Percentage_of_Perfect_Matches,Number_of_Perfect_Starts,Percentage_of_Perfect_Starts,Number_of_Perfect_Stops,'
         'Percentage_of_Perfect_Stops,Number_of_Out_of_Frame_ORFs,Number_of_Matched_ORFs_Extending_a_Coding_Region,'
         'Percentage_of_Matched_ORFs_Extending_a_Coding_Region,Number_of_Matched_ORFs_Extending_Start_Region,'
         'Percentage_of_Matched_ORFs_Extending_Start_Region,Number_of_Matched_ORFs_Extending_Stop_Region,'
         'Percentage_of_Matched_ORFs_Extending_Stop_Region,Number_of_All_ORFs_on_Positive_Strand,'
         'Percentage_of_All_ORFs_on_Positive_Strand,Number_of_All_ORFs_on_Negative_Strand,'
         'Percentage_of_All_ORFs_on_Negative_Strand,Median_Start_Difference_of_Matched_ORFs,'
         'Median_Stop_Difference_of_Matched_ORFs,ATG_Start_Percentage,GTG_Start_Percentage,TTG_Start_Percentage,'
         'ATT_Start_Percentage,CTG_Start_Percentage,Other_Start_Codon_Percentage,TAG_Stop_Percentage,'
         'TAA_Stop_Percentage,TGA_Stop_Percentage,Other_Stop_Codon_Percentage,True_Positive,False_Positive,'
         'False_Negative,Precision,Recall,False_Discovery_Rate,Nucleotide_True_Positive,Nucleotide_False_Positive,'
         'Nucleotide_True_Negative,Nucleotide_False_Negative,Nucleotide_Precision,Nucleotide_Recall,'
         'Nucleotide_False_Discovery_Rate,ORF_Nucleotide_Coverage_of_Genome,Matched_ORF_Nucleotide_Coverage_of_Genome')
    all_metrics = rep_metrics = [result['pred_metrics']['Number_of_ORFs'],
                                    result['pred_metrics']['Percent_Difference_of_All_ORFs'],
                                    result['pred_metrics']['Number_of_ORFs_that_Detected_a_Gene'],
                                    result['pred_metrics']['Percentage_of_ORFs_that_Detected_a_Gene'],
                                    result['pred_metrics']['Number_of_Genes_Detected'],
                                    result['pred_metrics']['Percentage_of_Genes_Detected'],
                                    result['pred_metrics']['Median_Length_of_All_ORFs'],
                                    result['pred_metrics']['Median_Length_Difference'],
                                    result['pred_metrics']['Minimum_Length_of_All_ORFs'],
                                    result['pred_metrics']['Minimum_Length_Difference'],
                                    result['pred_metrics']['Maximum_Length_of_All_ORFs'],
                                    result['pred_metrics']['Maximum_Length_Difference'],
                                    result['pred_metrics']['Median_GC_content_of_All_ORFs'],
                                    result['pred_metrics']['Percent_Difference_of_All_ORFs_Median_GC'],
                                    result['pred_metrics']['Median_GC_content_of_Matched_ORFs'],
                                    result['pred_metrics']['Percent_Difference_of_Matched_ORF_GC'],
                                    result['pred_metrics']['Number_of_ORFs_which_Overlap_Another_ORF'],
                                    result['pred_metrics']['Percent_Difference_of_Overlapping_ORFs'],
                                    result['pred_metrics']['Maximum_ORF_Overlap'],
                                    result['pred_metrics']['Median_ORF_Overlap'],
                                    result['pred_metrics']['Number_of_Matched_ORFs_Overlapping_Another_ORF'],
                                    result['pred_metrics']['Percentage_Difference_of_Matched_Overlapping_CDSs'],
                                    result['pred_metrics']['Maximum_Matched_ORF_Overlap'],
                                    result['pred_metrics']['Median_Matched_ORF_Overlap'],
                                    result['pred_metrics']['Number_of_Short-ORFs'],
                                    result['pred_metrics']['Percent_Difference_of_Short-ORFs'],
                                    result['pred_metrics']['Number_of_Short-Matched-ORFs'],
                                    result['pred_metrics']['Percent_Difference_of_Short-Matched-ORFs'],
                                    result['pred_metrics']['Number_of_Perfect_Matches'],
                                    result['pred_metrics']['Percentage_of_Perfect_Matches'],
                                    result['pred_metrics']['Number_of_Perfect_Starts'],
                                    result['pred_metrics']['Percentage_of_Perfect_Starts'],
                                    result['pred_metrics']['Number_of_Perfect_Stops'],
                                    result['pred_metrics']['Percentage_of_Perfect_Stops'],
                                    result['pred_metrics']['Number_of_Out_of_Frame_ORFs'],
                                    result['pred_metrics']['Number_of_Matched_ORFs_Extending_a_Coding_Region'],
                                    result['pred_metrics']['Percentage_of_Matched_ORFs_Extending_a_Coding_Region'],
                                    result['pred_metrics']['Number_of_Matched_ORFs_Extending_Start_Region'],
                                    result['pred_metrics']['Percentage_of_Matched_ORFs_Extending_Start_Region'],
                                    result['pred_metrics']['Number_of_Matched_ORFs_Extending_Stop_Region'],
                                    result['pred_metrics']['Percentage_of_Matched_ORFs_Extending_Stop_Region'],
                                    result['pred_metrics']['Number_of_All_ORFs_on_Positive_Strand'],
                                    result['pred_metrics']['Percentage_of_All_ORFs_on_Positive_Strand'],
                                    result['pred_metrics']['Number_of_All_ORFs_on_Negative_Strand'],
                                    result['pred_metrics']['Percentage_of_All_ORFs_on_Negative_Strand'],
                                    result['pred_metrics']['Median_Start_Difference_of_Matched_ORFs'],
                                    result['pred_metrics']['Median_Stop_Difference_of_Matched_ORFs'],
                                    result['pred_metrics']['ATG_Start_Percentage'],
                                    result['pred_metrics']['GTG_Start_Percentage'],
                                    result['pred_metrics']['TTG_Start_Percentage'],
                                    result['pred_metrics']['ATT_Start_Percentage'],
                                    result['pred_metrics']['CTG_Start_Percentage'],
                                    result['pred_metrics']['Other_Start_Codon_Percentage'],
                                    result['pred_metrics']['TAG_Stop_Percentage'],
                                    result['pred_metrics']['TAA_Stop_Percentage'],
                                    result['pred_metrics']['TGA_Stop_Percentage'],
                                    result['pred_metrics']['Other_Stop_Codon_Percentage'],
                                    result['pred_metrics']['True_Positive'],
                                    result['pred_metrics']['False_Positive'],
                                    result['pred_metrics']['False_Negative'],
                                    result['pred_metrics']['Precision'],
                                    result['pred_metrics']['Recall'],
                                    result['pred_metrics']['False_Discovery_Rate'],
                                    result['pred_metrics']['Nucleotide_True_Positive'],
                                    result['pred_metrics']['Nucleotide_False_Positive'],
                                    result['pred_metrics']['Nucleotide_True_Negative'],
                                    result['pred_metrics']['Nucleotide_False_Negative'],
                                    result['pred_metrics']['Nucleotide_Precision'],
                                    result['pred_metrics']['Nucleotide_Recall'],
                                    result['pred_metrics']['Nucleotide_False_Discovery_Rate'],
                                    result['pred_metrics']['ORF_Nucleotide_Coverage_of_Genome'],
                                    result['pred_metrics']['Matched_ORF_Nucleotide_Coverage_of_Genome']]


    return all_metric_description, all_metrics
