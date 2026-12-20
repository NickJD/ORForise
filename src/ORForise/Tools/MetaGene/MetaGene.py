from ORForise.adapters import legacy_adapter

def MetaGene(path, dna_regions, *args):
    return legacy_adapter("MetaGene", path, dna_regions)
