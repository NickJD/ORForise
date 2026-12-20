from ORForise.adapters import legacy_adapter

def MetaGeneMark(path, dna_regions, *args):
    return legacy_adapter("MetaGeneMark", path, dna_regions)
