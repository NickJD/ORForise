from ORForise.adapters import legacy_adapter

def Prodigal(path, dna_regions, *args):
    return legacy_adapter("Prodigal", path, dna_regions)
