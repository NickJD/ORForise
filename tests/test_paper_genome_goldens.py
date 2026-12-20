import json
import unittest
from pathlib import Path

from ORForise.adapters import comparison_units, read_tool_annotation
from ORForise.io import read_fasta
from ORForise.matching import MatchPolicy
from ORForise.metrics import compare_features


class GenomeGoldenTests(unittest.TestCase):
    def test_bundled_ecoli_prodigal_multicontig_golden(self):
        root = Path(__file__).resolve().parents[1]
        data = root / "Test_Data" / "Genomes" / "E-coli"
        golden = json.loads((Path(__file__).parent / "golden" / "ecoli_prodigal.json").read_text(encoding="utf-8"))
        sequences = read_fasta(data / "Escherichia_coli.fasta")
        references = comparison_units(read_tool_annotation(data / "Escherichia_coli.gff", "GFF", ("CDS",)))
        predictions = comparison_units(read_tool_annotation(data / "Prodigal_Escherichia_coli.gff", "Prodigal", ("CDS",)))
        self.assertEqual(len(sequences), 4, "Bundled E. coli fixture should exercise a multi-contig FASTA")
        metrics = compare_features(references, predictions, policy=MatchPolicy(), sequences=sequences).metrics
        self.assertEqual({key: metrics[key] for key in golden}, golden)


if __name__ == "__main__":
    unittest.main()
