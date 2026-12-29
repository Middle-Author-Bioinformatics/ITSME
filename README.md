# ITSME

Run `./itsme --help` for single-library recovery or `bash itsme_controller.sh --help`
for a batch. Both use the standalone v2 workflow. Neither MITSscan nor
MitoMine is required.

**Iterative Targeted Sequence Mining and Extension**

For the combined ITS and mitochondrial workflow, use
[MITSscan](https://github.com/Middle-Author-Bioinformatics/MITSscan)
(formerly Tortuga). Its manual is available at
[itsmito.readthedocs.io](https://itsmito.readthedocs.io/en/latest/).
ITSME remains the separately maintained nuclear rDNA pipeline.

```text
18S (SSU) ── ITS1 ── 5.8S ── ITS2 ── 28S (LSU)
```

ITSME recovers eukaryotic nuclear rDNA loci from paired short reads, including
mixed environmental samples. It maps raw reads to 18S and 28S seeds, performs
graph-aware inward recruitment and one conservative outward pass, quality
filters only recruited reads, and assembles the enriched pool with metaSPAdes.

```mermaid
flowchart LR
    A[Raw reads] --> B[18S and 28S baiting]
    B --> C[Guarded extension]
    C --> D[metaSPAdes graph]
    D --> E[Validated rDNA loci]
```

Native SPAdes `NODE_...` contigs are retained when they meet the default 150-bp
reporting minimum. ITSME also enumerates bounded assembly-graph paths and
promotes them as `ITSME_LOCUS_...` sequences when they have the expected
SSU–ITS1–5.8S–ITS2–LSU structure, supported graph junctions, and concordant SSU
and LSU taxonomy. Distinct validated graph sequences are retained even when taxonomy matches.
At the graph-validation stage, exact full-length duplicates within a resolved lineage share
a representative. Every original path remains in `validation/graph_paths/`. SSU/LSU conflicts
at domain, kingdom, or phylum are excluded from the master summary and reported
FASTA, but retained with both assignments in dedicated chimera files.

## Install

Clone the source before creating the environment; installing Conda tools alone
does not install ITSME. `itsme.v2.sh` is the current entry point (1.9.4);
`itsme.sh` is the older 1.8 pipeline. MITSscan installs this repository as a
sibling dependency and calls `itsme.v2.sh`.

```bash
git clone https://github.com/Middle-Author-Bioinformatics/ITSME.git /home/ark/MAB/bin/ITSME
cd /home/ark/MAB/bin/ITSME
mamba create -n itsme -c conda-forge -c bioconda \
    python=3.11 biopython \
    bowtie2 samtools bcftools spades blast itsx bbmap \
    trimmomatic flash2 pigz seqkit --yes
mamba activate itsme
```

The database directory supplied with `--db-dir` must contain:

```text
itsme_db/
├── silva-euk-18s-id95.fasta
├── silva-euk-28s-id98.fasta
├── NCBI_rRNA_BLAST/
│   ├── SSU_eukaryote_rRNA.*
│   ├── ITS_eukaryote_sequences.*
│   ├── LSU_eukaryote_rRNA.*
│   └── taxdb.*
└── taxdump/
    ├── nodes.dmp
    ├── names.dmp
    └── merged.dmp
```

Create or populate it with `bash /home/ark/MAB/bin/ITSME/setup_db.sh`, optionally using
`--db-dir /path/to/itsme_db`. Helper 1.1.0 detects `update_blastdb.pl` or
`update_blastdb`, probes the supported thread option, and falls back to the
public HTTP seed endpoint if Galaxy HTTPS fails. It rejects non-FASTA seed
responses. Check the helper version with `bash setup_db.sh --version`.

## Quick start

Run one library with the balanced sensitivity preset:

```bash
bash /home/ark/MAB/bin/ITSME/itsme.v2.sh \
    -1 sample_R1_001.fastq.gz \
    -2 sample_R2_001.fastq.gz \
    -o itsme_sample \
    --db-dir /home/ark/databases/itsme_db \
    --sensitivity 2
```

`--sensitivity` accepts `1` (specific), `2` (balanced; default), or `3`
(sensitive). The minimum reported full contig or reconstructed locus is 150 bp;
change it with `--min-report-length`. Individual ITS subregions may be shorter.

Run all paired libraries in a directory:

```bash
bash /home/ark/MAB/bin/ITSME/itsme_controller.sh \
    -i /path/to/fastqs \
    -o /path/to/results \
    --db-dir /home/ark/databases/itsme_db \
    --sensitivity 2 \
    --resume
```

No `--` separator is required before ITSME options.

## Key outputs

| File | Contents |
| --- | --- |
| `master_summary.csv` | Complete nonchimeric ITS-containing loci with region coordinates and consensus taxonomy |
| `partials.csv` | Incomplete 18S/28S and other seed-anchored candidates without a validated complete ITS cassette |
| `final/reported_loci.fasta` | Complete sequences corresponding one-for-one to the master-summary rows, with annotated region coordinates |
| `final/complete_rDNA_loci.fasta` | Complete nonchimeric native and reconstructed rDNA loci |
| `final/reconstructed_graph_loci.fasta` | Distinct validated reconstructed sequences; exact duplicates share a representative |
| `final/taxonomic_chimeras.fasta` | Structurally recovered loci excluded for SSU/LSU disagreement at phylum or above |
| `final/taxonomic_chimeras.tsv` | Conflict rank and separate SSU/LSU assignments for excluded chimeras |
| `final/graph_locus_validation.tsv` | Decision, SSU/LSU taxonomy, and representative mapping for every bounded graph path |
| `final/partial_locus_contigs.fasta` | Native partial 18S/28S contigs retained from the assembly |
| `validation/graph_paths/graph_candidate_paths.fasta` | Every bounded path before promotion filtering |
| `validation/graph_paths/collapsed_same_taxonomy_paths.fasta` | Exact duplicate paths omitted from the concise report (legacy filename) |
| `run_summary.txt` | Run settings, counts, stopping reason, and elapsed time |

Use `bash /home/ark/MAB/bin/ITSME/itsme.v2.sh --help` and `bash /home/ark/MAB/bin/ITSME/itsme_controller.sh --help` for all options.


## Paired and single reads

The current pipeline accepts paired `-1`/`-2` inputs plus `-s` (alias `-U`)
additional unpaired reads. Paired `-1` and `-2` inputs are still required;
single-read-only libraries are not currently supported. Merged reads belong in
the single-read input. Supply each read
once; do not also pass the original pairs when those same reads were merged.
MITSscan currently supplies the original read pair and does not merge reads or
create an additional single-read stream.

## Recruitment stops and sea-star troubleshooting

A rejected extension means newly recruited reads exceeded the configured growth
or count guard. Previously accepted seed reads still proceed to assembly; this
is different from a process failure. For example, 144.8-fold growth exceeds the
3-fold default guard. Do not disable that guard globally to force a result.

Use the current v2 entry point and inspect `taxon_bins/*/bridge_rescue.tsv`,
`recruitment.tsv`, `recruitment_graph.tsv`, `partials.csv`, and the ITSx logs.
V2 includes guarded contig-tip bridge rescue, but recovery on a particular sample
still requires checking that sample's reads, graph and output. Zero complete
loci, overlapping partial contigs and an ITSx 5.8S boundary failure cannot be
diagnosed from one completion log alone. Overlapping contigs are assembly
candidates, not proof of separate ITS haplotypes.

## Recovering an ITSx 5.8S boundary false negative

Version 1.9.3 verifies an uncertain 5.8S call against bundled, annotated reference
genes before discarding the candidate. The initial reference panel covers sea
stars; it is not a universal eukaryotic rescue database. No additional software
or database download is required. Full-reference matches to at least two
accessions, each with at least 95% identity, must support a unique location
between the existing SSU/LSU anchors. Original ITSx calls and the inferred
boundaries remain available. Assembly-join support and chimera checks still run.

Saved runs can be reprocessed into a new directory, without repeating assembly:

```bash
python recover_its_annotation.py /path/to/native/itsme/output \
  -o /path/to/new/recovered_output
```

The source must contain `final/` and `validation/`, including the saved unfiltered
candidate FASTA and graph-validation tables. The original run is unchanged.
The recovered locus is `recovered_output/final/reported_loci.fasta`; the ITS
cassette and its components are written alongside it. Saved BLAST results are
reused, so this command does not improve taxonomic resolution or replace the
original MITSscan dashboard. See [annotation recovery](ANNOTATION_RECOVERY.md).


## Ambiguous bases

The master summaries and `final/all_locus_records.tsv` report counts for the
ITS1–5.8S–ITS2 sequence, excluding flanking rRNA. `its_ambiguous_bp` counts
all bases outside A/C/G/T, including `its_n_bp` and `its_other_ambiguous_bp`.
`its_longest_n_run_bp` gives the longest consecutive stretch of Ns. Counts
ignore case. Missing sequences have blank counts.

## Distinct ITS sequences (1.9.4)

After validation, the master summaries, reported_loci.fasta and region FASTAs
retain one record per identical oriented ITS1–5.8S–ITS2 sequence per library.
Case is ignored. A substitution, indel or different ambiguity symbol keeps
sequences separate. Missing sequences are never grouped. The first accepted
record in stable catalog order supplies the displayed flanks. A disagreement
between member lineages is flagged as mixed_source_taxonomy.

In final/, join its_membership.tsv (member) to locus_source_map.tsv (locus)
to recover source paths and nodes. all_locus_records.tsv, all_reported_loci.fasta
and the all_* region files preserve the original calls. Graph validation,
read support and candidate paths are unchanged. Counts of distinct cassettes
do not establish copy number or the specimen's species.

### Check 28S assignments

Run this against a native result or a MITSscan cohort with the retained TSV files.

```bash
python lsu_audit.py RUN_DIR > lsu_audit.tsv
```

The audit shows the representative's 18S and 28S assignments, number of
near-top LSU hits, top accession, identity, aligned length, query coverage and
bit score. For sea stars it also shows the best retained Asteroidea hit.
Blank fields indicate missing evidence. An absent Asteroidea hit in the
reported list does not establish absence from the database. Compare the
reference release in final/ncbi_database_info.txt and the full ncbi_LSU_hits.tsv
when investigating conflicts. Default classification uses at most ten reported
hits per marker, keeping scores at least 95% of the highest bit score. A single
surviving hit can supply the entire lineage. Confirm target identity independently.
