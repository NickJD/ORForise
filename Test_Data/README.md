# Test_Data

Example and reference data used to exercise the ORForise commands, adapters, and
test suite.

## Layout

- `Genomes/` — reference genomes, reference annotations, and precomputed
  comparison reports for the reference set (including `Genomes/E-coli/`, the
  genome used by the automated tests).
- `<Tool>/` — one directory per annotation or similarity-search tool
  (e.g. `Augustus/`, `Balrog/`, `FGENESB/`, `GeneMarkS2/`, `Prodigal/`),
  holding sample or historical raw outputs in the tool's native format.
- `<Workflow>/` — one directory per ORForise workflow for its generated or
  example artifacts (e.g. `Convert_To_GFF/`, `Annotation-Intersector/`,
  `StORF_Undetected/`, `Aggregated/`).

## Important

- This data exists only in the repository. **The installed distribution ships
  code only** — no example corpora are bundled in the wheel or source
  distribution, and none are read at runtime.
- The automated test suite reads only the curated fixtures under
  `tests/fixtures/` and the small E. coli subset declared in `MANIFEST.in`;
  it does not depend on the full corpora in this directory.
- When adding new example data, keep one subdirectory per tool or workflow and
  use the file names the corresponding adapter or command documents.