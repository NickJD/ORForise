from ORForise.adapters import legacy_adapter

def GeneMarkHMM(path, dna_regions, *args):
    return legacy_adapter("GeneMarkHMM", path, dna_regions)

GeneMark_HMM = GeneMarkHMM
