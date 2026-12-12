# Recovering uncertain 5.8S annotations

ITSME distinguishes assembly recovery, structural annotation, read support and
taxonomic assignment. A contig may span both rRNA anchors even when ITSx cannot
find one 5.8S boundary. Before version 1.9.3 that graph candidate was excluded
from all complete-locus FASTAs solely because its ITSx status was `PARTIAL_ITS`.

## Default verification in new runs

After ITSx, an isolated missing/uncertain 5.8S boundary is checked against the
complete annotated 5.8S sequences in `references/five8s.fasta`. Accession,
organism, feature coordinates and source links are recorded in
`references/five8s_provenance.tsv`. The initial panel contains three sea-star
references. Its limited coverage is deliberate: unsupported lineages retain
their existing validation status, rather than being forced to pass.

Rescue requires all of the following:

- A passing dual-anchor layout and existing, ordered SSU/ITS1/ITS2/LSU coordinates.
- A `PARTIAL_ITS` call with an uncertain 5.8S boundary, rather than an ITSx chimera
  or a failure involving additional regions.
- At least two distinct accession roots supporting full-reference, ungapped
  matches with at least 95% identity and no ambiguous bases in the matched gene.
- A single placement, with reference endpoints agreeing within three bases,
  inside the existing ITS cassette. Repeated alternative placements are rejected.

The selected reference alignment supplies inferred 5.8S endpoints. ITS1 ends
immediately before that interval, and ITS2 starts immediately after it. Their
outer endpoints, the assembled sequence, and the SSU/LSU coordinates are
unchanged. These are homology-inferred boundaries, not newly measured boundaries.
The conservative ungapped method may leave true indel-containing genes unresolved.
The 95% identity rule verifies gene homology; it is not a species cutoff.

`final/itsx_validation.raw.tsv` retains the original ITSx table. The revised
table includes `structure_method` and `structure_note` fields, also carried into
`rrna_locus_summary.tsv`. `validation/five8s_homology.tsv` records accepted and
rejected checks and supporting accessions. `itsx_positions.txt` remains the
original ITSx output; use the revised validation table for corrected coordinates.

Structural verification does not bypass length, anchor, read-supported join,
taxonomic chimera or exact-duplicate checks. Missing support for a multi-node
path is an explicit failure. Rejected nonchimeric graph candidates are also
available in `final/unvalidated_graph_loci.fasta`, with their failure status;
they are not included in the complete-locus counts.

## Recover a saved run

Use the native ITSME directory that contains `final/` and `validation/`:

```bash
python recover_its_annotation.py /path/to/native/output \
  -o /path/to/new/recovered_output
```

The output directory must be new and outside the original run. The command
copies concise evidence, restores the unfiltered candidate set, verifies 5.8S,
and runs the same locus-reporting code used by the native pipeline. It does not
copy reads, rerun assembly, map reads, or make network requests. It requires saved
graph path and join-support evidence when graph candidates are present.

Settings for junction support, report length and the expected-taxon query are
read from the original `run_summary.txt` when present. Older runs did not record
the taxonomy near-top fraction; those use the historical 0.95 default, explicitly
recorded in `annotation_recovery.json`. This recovery is not an exact replay of
unrecorded custom settings. Native runs now record that fraction.

The command regenerates:

- `final/reported_loci.fasta`: complete loci that pass reporting checks.
- `final/complete_rDNA_loci.fasta`: complete native and reconstructed sequences.
- `final/complete_ITS.fasta`: the ITS1–5.8S–ITS2 cassette.
- `final/ITS1.fasta`, `5_8S.fasta`, and `ITS2.fasta`: inferred component sequences.
- Native summary tables, graph decisions and annotation provenance.

Saved BLAST results remain historical evidence and are not recalculated for the
regenerated region FASTAs. The command does not infer the expected species from
a sample name or assign it from a supplied comparison assembly. It does not
refresh Tortuga's exported summaries or dashboard; the recovery is a separate
native result directory for inspection.

An alternative curated panel can be provided with `--references`. Each FASTA
record must be a complete, annotated 5.8S gene of 100–250 unambiguous bases, with
an accession identifier. Full rDNA loci are not suitable for this option. Keep
accession/version and annotation provenance with any custom panel.
