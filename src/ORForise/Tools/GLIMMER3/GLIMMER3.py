from ORForise.adapters import legacy_adapter

def GLIMMER3(path, dna_regions, *args):
    return legacy_adapter("GLIMMER3", path, dna_regions)

GLIMMER_3 = GLIMMER3
