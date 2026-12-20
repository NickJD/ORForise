from ORForise.adapters import legacy_adapter

def FragGeneScan(path, dna_regions, *args):
    return legacy_adapter("FragGeneScan", path, dna_regions)
