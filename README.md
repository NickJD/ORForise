# ORForise

ORForise compares, validates, converts, intersects, and combines genome annotations. It accompanies the peer-reviewed [Bioinformatics paper](https://doi.org/10.1093/bioinformatics/btab827).

Version 1.7 is a correctness-focused release. It uses one shared feature model, exact contig identity, valid GFF3 serialization, explicit match policies, deterministic matching, and dependency-free metric calculations. Python 3.10 or later is required; the release CI matrix tests Python 3.10–3.14.

## Installation

```bash
python -m pip install ORForise
orforise --version
```

For development:

```bash
python -m pip install -e '.[test]'
python -m unittest discover -s tests -v
```

## Example data

The repository's `Test_Data/` directory holds reference genomes, reference
annotations, and sample per-tool outputs used by the examples and test suite
(see [`Test_Data/README.md`](Test_Data/README.md)). This data is not
installed with the package: the distribution contains code only, and no
command reads example data at runtime.

## Unified command line

```text
orforise compare     Compare one prediction set with a reference
orforise aggregate   Compare the union of several prediction sets
orforise convert     Convert tabular results to validated GFF3
orforise add         Add non-redundant features to a reference
orforise intersect   Retain reference features supported by another annotation
orforise validate    Validate GFF3 structure and semantics
orforise tools       List adapters or test a real input file
```

The historical commands (`Annotation-Compare`, `Aggregate-Compare`, `Convert-To-GFF`, `GFF-Adder`, `Annotation-Intersector`, `List-Tools`, and `StORForise`) remain available as compatibility entry points.

### Compare annotations

```bash
orforise compare \
  -dna Test_Data/Genomes/E-coli/Escherichia_coli.fasta \
  -ref Test_Data/Genomes/E-coli/Escherichia_coli.gff \
  -t Prodigal \
  -tp Test_Data/Genomes/E-coli/Prodigal_Escherichia_coli.gff \
  -o comparison
```

The default paper-compatible detection rule is at least 75% reference coverage on the same strand and in the same translation frame when both phases are known. Coordinates are one-based and closed. Missing CDS phase remains unknown and cannot establish a frame match; use `--frame-policy ignore` when phase data are unavailable. One prediction may detect multiple reference features, matching the paper’s reference-oriented evaluation; use `--assignment one-to-one` for a globally optimized maximum-cardinality assignment (coverage, endpoint error, reciprocal coverage, then deterministic ties).

Matching is configurable:

```bash
orforise compare ... \
  --match-mode reciprocal --coverage 0.8 \
  --strand-policy require --frame-policy require \
  --type-policy require --assignment one-to-one
```

Modes are `exact`, `nucleotide`, `reference`, `reciprocal`, and `jaccard`. Coverage accepts either a fraction (`0.75`) or percentage (`75`). Reports include `dashboard.html`, per-contig and `__overall__` metrics in `metrics.tsv`/`metrics.json`, `matches.tsv`, evidence FASTA files, and `run_manifest.json` with input SHA-256 hashes and the full policy. Open the self-contained dashboard locally; it works offline and provides selectable SVG figures, sorted/searchable per-contig metrics, coverage and length-difference distributions, a paginated feature audit table with strand/frame/coverage filters, filtered CSV download, and a selected-row detail view. Undefined denominators are JSON `null` and TSV `NA`, never `nan`. Nucleotide metrics distinguish strand-aware overlap from unstranded genomic coverage; the older `nucleotide_*` keys remain aliases for unstranded coverage.

### Aggregate predictions for comparison

```bash
orforise aggregate \
  -dna genome.fasta -ref prodigal.gff \
  -t Bakta,smORFinder \
  -tp bakta.gff,smorfinder.gff \
  -o aggregate-report
```

`aggregate` compares the union of the listed prediction sets against the reference; it does not write a consensus annotation. Multi-record FASTA inputs are supported and results are calculated separately for each exact contig identifier before the combined summary is written. Bakta uses the standards-first GFF3 adapter. An unlisted predictor is also accepted when its file is valid GFF3; the supplied tool name is retained in feature-level provenance. `Annotation-Compare` accepts one prediction set; use `Aggregate-Compare` / `orforise aggregate` for multiple tools.

### Compose a Prodigal-priority annotation

```bash
orforise add \
  -ref prodigal.gff3 \
  -at Bakta,smORFinder \
  -add bakta.gff3,smorfinder.gff3 \
  --allow-shorter-alternative-frames \
  -o combined.gff3
```

The reference annotation is retained as the base. Supplementary predictions that are not already represented are added when their overlap with the base is at most 50 nt (configurable with `--maximum-overlap`). With `--allow-shorter-alternative-frames`, a supplementary ORF may also be retained when it substantially overlaps a longer base feature but has a known, different strand/frame relationship and is shorter than every materially overlapping base feature. Same-frame or equal/longer overlapping predictions remain suppressed. This option is off by default so existing paper-compatible addition behaviour is unchanged. The JSON report records the number of alternative-frame additions.

### Convert tabular output

Supported presets are Abricate, AMRFinderPlus, BED, BLAST tabular, DIAMOND, MMseqs2, `nhmmer --tblout`, and GeneMark. Automatic detection reports a confidence. A declarative generic mapping handles other tables.

```bash
orforise convert -i hits.tsv --format auto -o hits.gff3

orforise convert -i custom.tsv --format generic \
  --columns seqid=1,start=2,end=3,strand=4,score=5 \
  --skip-header --zero-based --feature-type region -o custom.gff3
```

For BLAST-like files, `--coordinate-target subject` is the default and `query` is available explicitly. BED is always interpreted as zero-based, half-open. Generic input uses one-based, closed coordinates unless `--zero-based` is set. Use `-` for standard input/output, `.gz` for transparent compression, and `--batch` with repeated, comma-separated, or globbed inputs:

```bash
orforise convert -i 'runs/*.tsv' --batch --format abricate -o converted
```

Sequence-similarity hits default to feature type `region`; selecting `CDS` is an explicit biological claim. The converter preserves a supplied phase and leaves an absent phase unknown, so strict validation will flag a CDS row without phase.

### Add annotations

```bash
orforise add -ref reference.gff3 \
  -at Prodigal,GeneMarkS2 -add prodigal.gff3,genemarks2.gff3 \
  -o combined.gff3
```

Reference support uses the same explicit default 75% strand/frame rule as comparison. For paper-compatible addition, an otherwise unmatched prediction is added only if its maximum overlap with any same-strand reference is at most 50 nt; change this with `--maximum-overlap`. Use `--overlap-strand-policy any` if opposite-strand overlap should also count toward this admission rule. The opt-in `--allow-shorter-alternative-frames` additionally retains a shorter ORF in a different known frame when it overlaps a longer base feature. Predictions from several tools at identical loci are collapsed without loss of provenance in `ORForise_support`. Reference score, phase, source, type, and attributes are preserved.

Outputs include valid GFF3, a JSON/TSV conflict report, and a manifest. If exporting a feature-type subset leaves a `Parent` outside the subset, the dangling relationship is removed and retained as `ORForise_original_Parent`, keeping the output both auditable and valid.

### Intersect annotations

```bash
orforise intersect -ref reference.gff3 -at Prodigal \
  -add prodigal.gff3 -o intersection.gff3
```

The default threshold is 75%, not 100%. A true empty intersection produces a header-only GFF3. Sidecars distinguish reference-only, additional-only, and overlapping-but-policy-mismatched features (`*.only_in_reference.gff3`, `*.only_in_additional.gff3`, and `*.mismatches.gff3`) and include JSON/TSV details.

### Validate and inspect adapters

```bash
orforise validate annotation.gff3 -dna genome.fasta
orforise tools
orforise tools --tool Balrog --check balrog.gff3
```

Validation checks coordinates, sequence bounds, strand, CDS phase, unique IDs, and `Parent` references. `tools --check` parses the supplied file and reports real feature and contig counts; it does not treat importability as evidence that an adapter works.

Most predictors now use the generic GFF3 adapter, including Augustus, Bakta, Balrog, FragGeneScan, GeneMark variants, MetaGeneMark, Prodigal/Pyrodigal, Prokka, StORF-Reporter, and TransDecoder. Unlisted predictor names are also accepted for valid GFF3 input and retained for provenance. Dedicated readers remain for GLIMMER predict files and legacy GeneMark/MetaGene tables. The bundled GeneMark table reader is tested against one alternative-start report dialect; GeneMarkHA, GeneMarkHMM, and GeneMarkS are supported as GFF only. Run a conformance check for historical non-GFF variants because vendor output dialects vary.

## Scientific definitions

- Coordinates: one-based, closed intervals; length is `end - start + 1`.
- Exact match: identical contig, coordinates, strand, and phase-aware frame.
- Start/stop errors: reported in transcriptional orientation on both strands.
- Short ORF: length strictly under 100 nt by default, matching the supplementary definition; configurable with `--short-orf-length`.
- Nucleotide metrics: calculated from interval unions, so overlapping features are never double-counted.
- Split CDS rows sharing exactly one `Parent` are reconstructed as transcript-level comparison units. Multi-parent or unknown-strand segments remain uncombined because their transcript interpretation is ambiguous.
- Codon-end summaries require an annotated phase-0 start and an in-frame terminal stop under the selected NCBI translation table (`--translation-table`, default 11); these are terminal-end checks, not proof of internal completeness.
- Circular-origin-spanning features and protein-domain-to-genome coordinate projection are not inferred; provide linear genomic coordinates or an external nucleotide mapping.
- Feature precision: unique matched predictions divided by all predictions.
- Reference recall: detected reference features divided by all reference features.
- Tie-breaking: reference coverage, endpoint error, reciprocal coverage, then stable coordinates.

See [CHANGES.md](CHANGES.md) for the full migration and correctness record.

## Citation

Dimonaco NJ, Aubrey W, Kenobi K, Clare A, Creevey CJ. ORForise: a comprehensive Python tool for inferring the accuracy of prokaryotic gene callers. *Bioinformatics*. 2022;38(5):1198–1201. [doi:10.1093/bioinformatics/btab827](https://doi.org/10.1093/bioinformatics/btab827).
