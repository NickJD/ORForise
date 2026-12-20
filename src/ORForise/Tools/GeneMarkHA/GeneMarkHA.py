from ORForise.adapters import legacy_adapter

def GeneMarkHA(path, dna_regions, *args):
    return legacy_adapter("GeneMarkHA", path, dna_regions)

GeneMark_HA = GeneMarkHA
