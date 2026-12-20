from ORForise.adapters import legacy_adapter

def Prokka(path, dna_regions, *args):
    return legacy_adapter("Prokka", path, dna_regions, args[0] if args else ("CDS",))
