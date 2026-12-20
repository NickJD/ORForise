from ORForise.adapters import legacy_adapter

def GeneMark(path, dna_regions, *args):
    return legacy_adapter("GeneMark", path, dna_regions)
