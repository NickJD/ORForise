from ORForise.adapters import legacy_adapter

def TransDecoder(path, dna_regions, *args):
    return legacy_adapter("TransDecoder", path, dna_regions)
