# ASE at missense variants

The analysis starts with native phASER markers and the exonic-part tests from the RNA ASE analysis. It uses Sscrofa11.1 and Ensembl release 115 (GTF, CDS FASTA and peptide FASTA). Text inputs may be plain or gzip-compressed. The full run requires Python 3.10 or later, matplotlib 3.7 or later, Bash and samtools with `view --fetch-pairs`.

## Fig. 1F and Table S4

Supply one row per animal in a tab-delimited manifest with columns `animal`, `markers` and `tests`. File paths are relative to the manifest or absolute. Preserve leading zeros in animal IDs.

| Input | Columns | Contents |
| --- | --- | --- |
| Markers | `chrom pos ref alt block first` | One row per eligible phased heterozygous SNV. Use 1-based positions, the native RNA block ID and the genomic base on H1. |
| ASE tests | `gene part block tissue a b sig` | Concatenate the original tests across the animal's tissues. Use `gene_id`, `part_id`, `block_id`, tissue, H1 and H2 fragment counts, and the original library-specific `significant` flag (0 or 1). Include nonsignificant tests. |

Use autosomal biallelic SNVs passing the [RNA marker filters](../01_genotypes/marker_filters.py) (PASS, heterozygous, DP ≥ 10, GQ ≥ 20, ALT balance 0.20–0.80). In a marker catalog, `pos1`, `native_block` and `native_first` supply `pos`, `block` and `first`. The marker block IDs and H1 orientation must match the ASE tests, including the rephased data for animal 0349.

```bash
python3 03_ase_across_tissues/missense_ase.py samples.tsv genes.gtf.gz cds.fa.gz peptides.fa.gz results
```

A variant contributes only to tests of the same gene and native block whose exonic part contains the SNV. The original test requires at least 15 assigned fragments. The reported transcript is the canonical transcript if it has a validated missense consequence, followed by the first qualifying Ensembl transcript ID in lexical order.

`missense_by_tissue.tsv` contains the data columns of Table S4. Each row represents a variant, gene, exonic part and tissue with at least one significant test. Animal cells show ALT / REF fragments and an asterisk for significant ASE. The median major-haplotype fraction includes all tested animals in that row. For Fig. 1F, each variant contributes once to `recurrence.tsv` at the largest number of animals with significant ASE favoring the same allele in one gene, part and tissue.

## Fig. 1G–H

For each library supply its indexed RNA BAM, the complete eligible marker set on the focal chromosome and the original strand-specific exonic parts (`part_id` and semicolon-delimited `gene_ids`). Include eligible markers in other blocks and outside coding sequence because they can affect fragment assignment. For 0349, use the rephased chromosome 7 markers retained by the original RNA assignment. A locus SAM containing both primary mates of each overlapping template is also accepted.

The track manifest is tab-delimited. Its columns in order are `library`, `gene`, `read_group`, `alignment`, `markers` and `source_parts`. Supply the BAM RG tag as recorded, e.g. `0235_Tenderlo` for library `0235_Tenderloin`. Give the TPM-positive source part IDs used in the original test, separated by semicolons if there are several. Paths are relative to the track manifest or absolute.

| Gene | Transcript | Exonic part used for counts (0-based, half-open) | Panel window (1-based, inclusive) |
| --- | --- | --- | --- |
| SDR39U1 | ENSSSCT00000085514 | `7:74853455-74854388:+` | `7:74853456-74853900` |
| SULT1A3 | ENSSSCT00000026919 | `3:18352254-18352380:+` | `3:18352255-18352380` |

Coverage counts each paired fragment once at each aligned base, including bases on its other mate. Marker observations require base quality ≥ 10. Fragments must have a unique gene assignment and concordant allele observations within the focal block to contribute to the REF or ALT track. The two SDR39U1 ALT alleles must lie on the same haplotype. At SULT1A3 the ALT-bearing haplotype is determined separately for each animal.

## Run all three panels and the table

From the repository root, launch the background job on the analysis server. Set `PYTHON` to select a particular Python environment.

```bash
bash 03_ase_across_tissues/run_missense.sh samples.tsv tracks.tsv parts.tsv.gz \
    genes.gtf.gz cds.fa.gz peptides.fa.gz results
```

The launcher prints the PID and the paths to the log and status file. Each run has its own directory under `results`. Use the printed paths with `tail -f /path/to/run.log` and `cat /path/to/status`. The status progresses through `TABLES`, `COVERAGE` and `PANELS`. `COMPLETE` means the two tables, library coverage files and `Fig1F-H.pdf` have all been written. On failure, the status identifies the stage and the log records the error.

The plot checks the exonic-part REF and ALT counts against Table S4 for each displayed library. Panel G shows significant libraries within each muscle, eight per tissue. Panel H requires at least 30 assigned fragments and significant ASE in each tissue. The same five animals favored REF in lung and ALT in backfat. REF and ALT coverage share a scale within each library.
