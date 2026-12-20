from ORForise.adapters import legacy_adapter

def EasyGene(path, dna_regions, *args):
    return legacy_adapter("EasyGene", path, dna_regions)
