"""Compatibility functions for tabular-to-GFF conversion.

Unlike the v1.6 mapping keyed only by ``start,end``, these functions return a
list of :class:`ORForise.model.Feature` objects and therefore cannot collapse
features on different contigs or duplicate loci.
"""

from ORForise.adapters import convert_tabular


def parse_blast_tab6(path, genome_seq=None, gene_ident="region"):
    return convert_tabular(path, "blast", feature_type=gene_ident or "region")[0]


def parse_abricate(path, genome_seq=None, gene_ident="region"):
    return convert_tabular(path, "abricate", feature_type=gene_ident or "region")[0]


def parse_genemark(path, genome_seq=None, gene_ident="CDS"):
    return convert_tabular(path, "genemark", feature_type=gene_ident or "CDS")[0]


def parse_amrfinderplus(path, genome_seq=None, gene_ident="region"):
    return convert_tabular(path, "amrfinder", feature_type=gene_ident or "region")[0]


def TabToGFF(input_file, genome_seq=None, gene_ident="region", fmt="blast"):
    aliases = {
        "blast_tab6": "blast", "tab6": "blast", "abricate_tsv": "abricate",
        "abricate_format": "abricate", "gene_mark": "genemark",
        "amrfinderplus": "amrfinder", "amr": "amrfinder",
    }
    return convert_tabular(input_file, aliases.get(fmt.lower(), fmt.lower()), feature_type=gene_ident or "region")[0]
