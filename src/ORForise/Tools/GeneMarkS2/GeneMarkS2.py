from ORForise.adapters import legacy_adapter

def GeneMarkS2(path, dna_regions, *args):
    return legacy_adapter("GeneMarkS2", path, dna_regions)

GeneMark_S_2 = GeneMarkS2
