from ORForise.adapters import legacy_adapter

def MetaGeneAnnotator(path, dna_regions, *args):
    return legacy_adapter("MetaGeneAnnotator", path, dna_regions)
