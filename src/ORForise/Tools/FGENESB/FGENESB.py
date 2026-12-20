from ORForise.adapters import legacy_adapter

def FGENESB(path, dna_regions, *args):
    return legacy_adapter("FGENESB", path, dna_regions)
