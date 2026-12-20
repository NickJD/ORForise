from ORForise.adapters import legacy_adapter

def Augustus(path, dna_regions, *args):
    return legacy_adapter("Augustus", path, dna_regions)
