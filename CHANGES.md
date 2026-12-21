# ORForise changes

## Unreleased

### Repository and packaging

- Moved all example and historical tool outputs (~476 MB across 319 files) out
  of the importable package into `Test_Data/`, one subdirectory per tool or
  workflow, and documented the layout in `Test_Data/README.md`.
- The installed distribution now declares code only: removed
  `include-package-data` and the empty package-data declaration from
  `pyproject.toml`, so no data file can enter the wheel or source
  distribution implicitly.
- CI now fails the build if the wheel gains non-Python files or exceeds 2 MiB.

### Bundled analysis helpers

- The `ORForise_Analysis` helpers now accept explicit input paths:
  `-fa/--genome_fasta`, `-gff/--genome_gff`, and `-tp/--tool_results` on
  `result_File_Analysis`, `missed_Gene_Metrics`, `parital_Match_Analysis`, and
  `start_Codon_Substitution`; `gene_Lenghts` accepts `-gff/--genome_gff`.
- The historical CWD-relative defaults built from `-t`/`-p`/`-g`
  (`../Genomes/<genome>.fa|.gff` and `../Tools/<tool>/<tool>_<genome>.csv`)
  are deprecated: they only resolve from one working directory, and each use
  now prints a warning to stderr. Explicit file arguments take precedence.
- Missing inputs are reported as a clear error instead of an obscure
  `FileNotFoundError` from a relative path.
- Added `tests/test_orforise_analysis.py` covering all seven helper modules,
  including the deprecated relative-path fallback.

## 1.7.0 — correctness, usability, and scientific-rigor release

This release replaces the duplicated workflow-specific parsing and matching code with shared, tested components. It intentionally changes results where v1.6.6 contained confirmed logic errors. Existing executable names remain installed, but the preferred interface is `orforise <command>`.

### Scientific behavior and metric definitions

- Added a single `Feature` model carrying contig, one-based closed coordinates, strand, type, source, score, phase, attributes, and tool provenance. Coordinates are normalized once rather than reinterpreted independently by each command.
- Made the detection policy explicit. The paper-compatible default is 75% reference coverage, same strand, same phase-aware translation frame, and reference-oriented many-to-one assignment. Alternative exact, minimum-nucleotide, reciprocal-coverage, and Jaccard policies are available.
- Corrected “perfect match” so identical coordinates on opposite strands are not perfect or detected under the default policy.
- Corrected positive-strand frame comparison to use the translation start rather than the stop coordinate. Both strands include GFF3 CDS phase in frame calculation; missing phase remains unknown rather than being silently treated as phase 0.
- For the legacy Python comparator API only, historical prediction tuples that predate a phase field are adapted as phase 0; an explicitly invalid or unknown phase is still preserved as unknown.
- Corrected best-candidate selection. It now chooses highest reference coverage, lowest endpoint error, highest reciprocal coverage, then stable coordinates. The old comparison selected a worse candidate in a confirmed tie case.
- Corrected start and stop differences on the negative strand. Errors are now defined in transcriptional orientation.
- Corrected zero-prediction behavior. Every reference feature is reported as missed instead of returning an empty result.
- Reconstruct split CDS rows sharing one `Parent` as transcript-level comparison units. Multi-parent and unknown-strand segments remain uncombined rather than receiving an assumed transcript structure.
- Calculate exact-coordinate and nucleotide-coverage metrics from merged CDS segments, not the outer bounding span, so introns between split CDS segments are not counted as coding sequence.
- Record and rank candidate endpoint error explicitly; calculate its one-to-one assignment upper bound in linear rather than reference-by-prediction time.
- Validate all matching-policy enumerations at construction time, in addition to numeric thresholds.
- Make start/stop summaries translation-table-aware and require a phase-0 start plus an in-frame terminal stop. These are terminal-end heuristics, not proof of internal ORF completeness. Sequence extraction failures are reported separately and excluded from the end-status denominator.
- Defined all empty denominators. Modern JSON uses `null`, TSV uses `NA`, and legacy mappings use `N/A`; no metric emits `nan`.
- Reconciled “short ORF” with the supplementary definition: length strictly under 100 nt. The threshold is recorded and configurable.
- Reimplemented feature-overlap counts as the number of distinct features overlapping another feature, with maximum and median overlap reported separately.
- Reimplemented nucleotide confusion counts using interval unions. Overlapping annotations therefore do not double-count bases. Explicit `stranded_nucleotide_*` metrics require strand agreement; `unstranded_nucleotide_*` metrics describe genomic coverage, and historical `nucleotide_*` keys alias the unstranded metrics.
- Clarified feature-level precision and recall: precision uses unique matched predictions; recall uses detected reference features. F1 and false-discovery rate are reported with their denominators.
- Preserved paper-compatible multi-matching while adding globally optimized maximum-cardinality one-to-one assignment. Among maximum-cardinality solutions it maximizes total reference coverage, minimizes endpoint error, maximizes reciprocal coverage, then resolves remaining ties deterministically.

### GFF3 and FASTA correctness

- Added streaming UTF-8 FASTA/GFF3 I/O with `.gz`, stdin, and stdout support.
- Emit the required `##gff-version 3` directive (a space, not a tab).
- Preserve source, type, score, phase, and attributes through addition and intersection instead of resetting score and phase to `.`.
- Parse and percent-encode reserved GFF3 attribute characters. Multiple attribute values are represented correctly rather than embedded as malformed nested `ID` strings.
- Generate deterministic unique IDs where converted or composed records lack them, and report duplicate IDs during validation.
- Validate strand, coordinate range/order, FASTA bounds, CDS phase, ID uniqueness, and `Parent` integrity. Validate CDS segment bounds, phases, and internal segment overlap as well.
- Accept leading whitespace before GFF3 directives/comments, including the version directive and embedded FASTA separator, without treating those lines as feature records.
- When a requested feature subset excludes its parent, remove the dangling `Parent` and retain it as `ORForise_original_Parent`. This preserves provenance without emitting invalid GFF3.
- Use exact contig equality throughout. The former substring test could associate `contig1` features with `contig10`.
- Reject ambiguous malformed input with a non-zero exit status rather than swallowing broad exceptions and printing a success-looking closing message.

### Comparison and aggregate reports

- Replaced stateful module-global comparison variables with pure, per-call calculations. Repeated calls cannot contaminate one another.
- Removed NumPy from the runtime path and package requirements; all statistics use the standard library.
- Fixed per-contig CSV output that attempted to write through a closed summary handle.
- Added coherent TSV and JSON metrics, a row-per-match audit table, and categorized FASTA evidence.
- Added a self-contained offline HTML dashboard with selectable SVG figures, sorted/searchable per-contig metrics, pair-weighted coverage and length-difference distributions, a paginated feature audit table with strand/frame/coverage filters and filtered CSV export, row details, and run provenance.
- Added SHA-256 input hashes, version, command, coordinate convention, and the complete match policy to `run_manifest.json`.
- Made aggregate output mandatory in the unified CLI and validate equal tool/file list lengths before computation.
- Applied `-rt/--reference-tool` consistently; it is no longer parsed and ignored.
- Preserve repeated input files under the same tool label by accumulating their features instead of overwriting earlier files.
- Apply the generic GFF3 fallback consistently in aggregate, intersection, and tool-check CLI paths for unlisted predictor names, retaining the supplied label.

### Converter (`convert_to_gff`)

- Rebuilt conversion around lists of `Feature` objects. Features are no longer keyed only by `start,end`, so identical coordinates on different contigs—or duplicate loci—cannot overwrite one another.
- Fixed BLAST and GeneMark paths that returned list-like records to a writer expecting dictionaries.
- Added presets for Abricate, AMRFinderPlus, BED, BLAST tabular, DIAMOND, MMseqs2, `nhmmer --tblout`, and GeneMark.
- Added conservative automatic format detection with a reported confidence; ambiguous BED/BLAST-like data require an explicit format.
- Added declarative one-based column maps for arbitrary delimited tables, including optional type, source, score, strand, phase, and ID columns, custom delimiters, and explicit header skipping.
- Added explicit BLAST query-versus-subject coordinate selection.
- Added explicit zero-based half-open conversion. BED always follows BED coordinates; generic tables require `--zero-based` when applicable.
- Made `-gi/--feature-type` functional. Similarity hits default to `region`; users can explicitly claim `CDS` when biologically justified.
- Added repeated/comma-separated/globbed batch inputs, gzip, standard streams, output validation, stable IDs, and per-output manifests.
- Corrected Abricate parsing to tolerate its normal preamble before the `#FILE` header.
- `TabToGFF` compatibility functions now return feature lists rather than lossy coordinate-keyed dictionaries.
- Deliberately supports nucleotide-coordinate `nhmmer --tblout`, not protein `hmmsearch`/`hmmscan --domtblout`: protein-domain coordinates cannot be converted to genomic coordinates without an external mapping and ORForise will not invent one.

### GFF Adder (`gff_adder` / `orforise add`)

- Restored the paper-described addition rule: unmatched predictions may overlap a reference by at most 50 nt by default. This threshold is an absolute nucleotide count and is independently configurable.
- Separately identifies reference support with the documented match policy (75% same-strand/same-frame by default), avoiding the former conflation of support and admission thresholds.
- Fixed multi-tool coordinate collisions. Predictions at the same locus are clustered and all tool support is retained in `ORForise_support` and `ORForise_support_count`.
- Preserves reference metadata and uses a representative additional record without flattening its score, phase, or attributes.
- Adds machine-readable JSON and TSV reports with input/support totals, additions, overlap suppressions, collapsed duplicate counts, and conflict detail.
- Replaced the prefix-wide bisect scan with contig-partitioned bounded interval lookup, materially improving typical whole-genome comparisons.

### Annotation Intersector (`annotation_intersector` / `orforise intersect`)

- Changed the default from the accidental 100% threshold to the paper-described 75% reference coverage.
- Fixed the empty-intersection fallback that wrote the entire reference. A true empty intersection is now a valid header-only GFF3.
- Added reference-only, additional-only, and overlapping-but-policy-mismatched GFF3 sidecars plus JSON/TSV discordance data.
- Retained every overlapping mismatch pair for each unmatched reference, including both reference-relative and additional-relative coverage, instead of selecting only one pair and hiding other evidence.
- Records support tool, coverage, and additional coordinates as valid namespaced attributes on retained reference features.

### Tool adapters

- Replaced repeated per-tool nested-dictionary implementations with a shared adapter and exact-contig parser. This fixes the systemic `OrderedDict.update()`-at-the-wrong-level failure present in Augustus, Balrog, FGENESB, FragGeneScan, MetaGeneMark, Prokka, StORF-Reporter, TransDecoder, and related modules.
- Added callable aliases for the historical naming mismatches `GLIMMER_3`, `GeneMark_HA`, `GeneMark_HMM`, `GeneMark_S`, `GeneMark_S_2`, and `StORF_Reporter`.
- Use a generic standards-first GFF3 path for modern outputs from Augustus, Bakta, Balrog, FragGeneScan, GeneMark variants, MetaGeneMark, Prodigal/Pyrodigal, Prokka, StORF-Reporter, and TransDecoder.
- Retain focused legacy readers for GLIMMER predict files and non-GFF GeneMark/MetaGene tables. GeneMark non-GFF support is limited to the bundled and tested alternative-start report dialect; GeneMarkHA, GeneMarkHMM, and GeneMarkS advertise GFF support only.
- Replaced import-only `List-Tools` claims with a capability table and `tools --check`, which actually parses a supplied output and reports feature/contig counts.

### Command-line usability and compatibility

- Added `orforise compare|aggregate|convert|add|intersect|validate|tools` and global `--version`.
- Added consistent `--strict/--no-strict`, `--dry-run`, fractional-or-percent coverage, policy choices, and documented exit codes (0 success, 2 argument error, 3 parsing/validation error, 4 missing input).
- Replaced unsafe `type=eval` boolean parsing with flags.
- Kept all published console-script names as deprecation-compatible argument translators.
- Reimplemented StORForise against the current comparison signature. It now requires explicit inputs, writes to a user-selected report directory, validates modern comparison FASTA headers as well as historical coordinate headers, and no longer writes inside the installed package.
- Made bundled analysis helpers safe to import from other Python applications: argument parsing now occurs only in their command-line entry points.
- Replaced the missed-gene helper's undeclared ordered-set dependency and per-base position materialisation with inclusive interval arithmetic.

### Packaging and verification

- Declared no third-party runtime dependencies. Removed `levenshtein` from build requirements and the undeclared NumPy import that made a clean wheel fail at startup.
- Removed residual NumPy use and broken `ORForise.src...` imports from the bundled analysis helpers; their feature lengths now use the same inclusive coordinate convention.
- Added focused unit/integration tests covering confirmed regressions, GFF/FASTA escaping and validation, coordinate systems, bundled legacy dialects, empty inputs, duplicate loci, multi-tool support, overlap boundaries, nucleotide unions, compatibility metrics, CLI behavior, and a bundled multi-contig E. coli/Prodigal golden comparison.
- Added a Python 3.10–3.14 CI matrix, including source/wheel builds, clean wheel installation, CLI smoke checks, and a bundled E. coli/Prodigal comparison.
- Added an explicit source-distribution manifest with the minimal tests and fixtures needed to rerun the suite; test-only fixtures are excluded from the installed wheel.
- Updated package metadata to the SPDX `GPL-3.0-only` expression and a setuptools build requirement that supports the modern license metadata.
- The six-genome paper golden data are not shipped in this source archive; the automated golden test uses the bundled four-contig E. coli fixture instead.


### [Issue #17 — multi-contig and unlisted GFF3 predictors](https://github.com/NickJD/ORForise/issues/17)

- Verified multi-record FASTA handling through per-contig comparison and combined reporting.
- Added GFF3 fallback for unlisted predictor names, retaining the caller-supplied tool label in reports and provenance.
- Added explicit Prodigal-priority composition support: optional shorter alternative-frame ORFs can be retained while same-frame/equal-or-longer overlapping candidates remain suppressed.
- Documented that `aggregate` compares a union of prediction sets, whereas `add` writes a base-plus-supplementary composite annotation.
- Improved dashboard length-difference display for sparse distributions, added outcome colour keys, corrected print pagination for chart sections, made the feature audit start on a fresh print page, documented that the PDF contains the current audit-table page only, and removed absolute user paths from shared report provenance.

### Migration notes

- Prefer `orforise <command>`; old executable names continue to work.
- Percentages in modern JSON are fractions in `[0, 1]`. Human/legacy percentage fields remain percentages where their historical names require it.
- `Convert-To-GFF -o DIRECTORY` is translated by the legacy shim. `orforise convert -o` names a file unless `--batch` is used.
- The legacy `--olap PERCENT` adder option maps to the support coverage policy. New addition admission is controlled separately by `--maximum-overlap 50`.
- Intersector sidecars now end in `.gff3` and are standards-valid.
- Direct callers of `TabToGFF` receive `list[Feature]`, eliminating the data-loss-prone coordinate dictionary.
