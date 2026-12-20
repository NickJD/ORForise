from ORForise.adapters import legacy_adapter

def GFF(path, dna_regions, *args):
    feature_types = args[0] if args and args[0] else ("CDS",)
    if isinstance(feature_types, str):
        feature_types = tuple(item.strip() for item in feature_types.split(","))
    return legacy_adapter("GFF", path, dna_regions, feature_types)
