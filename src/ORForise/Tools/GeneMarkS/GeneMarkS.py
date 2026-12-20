from ORForise.adapters import legacy_adapter

def GeneMarkS(path, dna_regions, *args):
    return legacy_adapter("GeneMarkS", path, dna_regions)

GeneMark_S = GeneMarkS
