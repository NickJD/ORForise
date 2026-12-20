from ORForise.adapters import legacy_adapter

def StORF_Reporter(path, dna_regions, *args):
    return legacy_adapter("StORF-Reporter", path, dna_regions)

StORFReporter = StORF_Reporter
