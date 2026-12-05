# ITS reconstruction records and variants (1.9.1)

`ITSME_BIN_001_NODE_1_length_6340_cov_1057.215752` identifies a SPAdes contig
from taxonomic bin 001. `ITSME_LOCUS_000001` identifies a validated graph-path
reconstruction. The length covers the reported rDNA sequence, including flanks,
and is distinct from the ITS cassette length. These records can overlap or have
different flank lengths. A record count is not a phased haplotype count.

Version 1.9.1 preserves distinct validated graph sequences even when taxonomy is
identical. Earlier versions selected the longest representative per resolved
lineage; that could hide sequence variants. Only exact oriented-sequence
duplicates within the same lineage now share a representative. Tentative,
unresolved paths retain the existing separate treatment. Taxonomic, structural
and read-supported-junction requirements are unchanged.

Original contigs, promoted graph loci and their source/path validation tables
remain available. Tortuga's companion update compares the extracted ITS
cassettes, retains original sequences, and exports compatible-variant alignments
and substitution-only IUPAC summaries separately. A consensus is a summary of
observed alternatives, not a replacement for the variants or a phased haplotype.
Indels require an alignment; IUPAC symbols cannot express base presence/absence.

Previously discarded or cleaned path sequences cannot be restored by rebuilding
a dashboard. Rerun ITSME in a fresh output directory to apply variant retention.
