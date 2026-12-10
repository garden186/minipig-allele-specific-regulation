# Korean minipig allele-specific regulation

## Read processing and genotype filters

- [preprocessing.md](01_genotypes/preprocessing.md) — Commands for WGS variant calling and phasing, two-pass STAR alignment with WASP filtering, and WGBS alignment and deduplication.
- [marker_filters.py](01_genotypes/marker_filters.py) — Select heterozygous markers for RNA and methylation analyses using assay-specific genotype quality and allele-balance filters.

## Allele-specific expression and splicing

- [exonic_parts.py](02_rna_allelic_tests/exonic_parts.py) — Build strand-specific exonic parts and select the parts covered by expressed transcripts.
- [event_paths.py](02_rna_allelic_tests/event_paths.py) — Use splice junctions and retained-intron boundaries to assign RNA fragments to alternative splice paths.
- [fragment_assignment.py](02_rna_allelic_tests/fragment_assignment.py) — Assign RNA fragments to haplotypes within phase blocks and count fragments per exonic part.
- [allelic_tests.py](02_rna_allelic_tests/allelic_tests.py) — Test allele-specific expression (ASE) with a binomial test and allele-specific alternative splicing (ASAS) or methylation (ASM) with Fisher’s exact test. Apply Benjamini–Hochberg correction within each assay and library.

## ASE across tissues

- [reference_part.py](03_ase_across_tissues/reference_part.py) — Select one exonic part per gene and one phase block per animal for comparisons across tissues.
- [expression_groups.py](03_ase_across_tissues/expression_groups.py) — Classify tissue-shared and tissue-dependent ASE from allelic fractions at the selected exonic parts.
- [pig_gtex.py](03_ase_across_tissues/pig_gtex.py) — Compare ASE recurrence with PigGTEx ASE and eGene status using tissue- and depth-stratified Mantel–Haenszel odds ratios.

## ASE at missense variants

- [missense_annotation.py](03_ase_across_tissues/missense_annotation.py) — Annotate coding SNVs against Ensembl 115 transcripts and reference peptides.
- [missense_ase.py](03_ase_across_tissues/missense_ase.py) — Count animals with significant ASE favoring the same allele at a missense site within the same tissue and exonic part (Fig. 1F and Table S4).
- [missense_coverage.py](05_locus_examples/missense_coverage.py) — Count paired RNA fragments by haplotype across the SDR39U1 and SULT1A3 exons (Fig. 1G–H).
- [missense_panels.py](03_ase_across_tissues/missense_panels.py) — Plot recurrence across animals and REF/ALT coverage at the two loci.
- [run_missense.sh](03_ase_across_tissues/run_missense.sh) — Run the tables, coverage and plots in the background. Use `bash 03_ase_across_tissues/run_missense.sh --help` for the command and input formats.

## Splice variant prediction

- [sequence_scoring.py](04_splice_prediction/sequence_scoring.py) — Score reference and alternate sequences with SpliceAI and Pangolin and calculate changes in splice-site scores.
- [event_direction.py](04_splice_prediction/event_direction.py) — Link candidate variants to RNA haplotypes and compare the predicted change in splice-path usage with the observed allelic direction.
- [event_summary.py](04_splice_prediction/event_summary.py) — Group direction-matched candidate variants by ASAS event and classify support from REF/REF and ALT/ALT animals.
- [animal_scores.py](04_splice_prediction/animal_scores.py) — Select the highest direction-matched score per animal and take the median for each event and tissue.
- [score_trend.R](04_splice_prediction/score_trend.R) — Test whether agreement between predicted and observed directions increases across score bins, using logistic regression and a chromosome jackknife.

## ART3 and ANKRD23 splicing

- [haplotype_models.py](05_locus_examples/haplotype_models.py) — Reconstruct haplotypes and rank SNP combinations by how well their haplotype classes explain exon inclusion.
- [art3_coding.py](05_locus_examples/art3_coding.py) — Remove the skipped ART3 exon from the coding sequence, translate the resulting sequence and compare the proteins.
- [ankrd23_sequences.py](05_locus_examples/ankrd23_sequences.py) — Construct ANKRD23 single-variant and haplotype sequences and score each at the selected splice sites.
- [ankrd23_structure.py](05_locus_examples/ankrd23_structure.py) — Compare predicted ANKRD23 protein structures across exon-inclusion and exon-skipping models at corresponding residues.

## Allele-specific methylation and functional annotation

- [variant_masks.py](06_asm/variant_masks.py) — Build an N-masked reference, identify CpGs disrupted by variants and count methylated and unmethylated fragments by haplotype.
- [fragment_assignment.py](06_asm/fragment_assignment.py) — Assign bisulfite-sequenced fragments to haplotypes, reconcile CpG calls from read pairs and identify CpG calls on the same fragment.
- [promoter_annotation.py](06_asm/promoter_annotation.py) — Define strand-aware promoter intervals around transcript start sites and prioritize overlapping genomic features.
- [cpg_selection.py](06_asm/cpg_selection.py) — Count animals with ASM at each CpG by tissue, summarize recurrence by genomic feature and select genes for enrichment testing.
- [go_ancestry.py](06_asm/go_ancestry.py) — Propagate gene annotations to ancestor terms in the Gene Ontology biological process hierarchy.
- [promoters_and_go.R](06_asm/promoters_and_go.R) — Test tissue-specific gene sets for biological process enrichment using a hypergeometric test and Benjamini–Hochberg correction.
- [atlas_comparison.py](06_asm/atlas_comparison.py) — Map recurrent pig CpGs to human coordinates and compare sites and genes with tissue-specific human ASM intervals.

## Promoter ASM and expression

- [cooccurrence.py](07_asm_ase_integration/cooccurrence.py) — Match promoter ASM to local ASE in the same gene, animal and tissue and summarize their effect sizes.
- [phase_bridge.py](07_asm_ase_integration/phase_bridge.py) — Use shared variants to orient DNA and RNA phase blocks and compare methylation and expression on the same haplotype.

## Paired tissue comparisons of ASM

- [common_anchor.py](08_tissue_specific_asm/common_anchor.py) — Select a common anchor variant for each CpG by the number of animals carrying the marker and its distance from the CpG.
- [paired_counts.py](08_tissue_specific_asm/paired_counts.py) — Orient methylation counts to the anchor REF and ALT alleles and assemble paired counts from the same animals in both tissues.
- [paired_edgeR.R](08_tissue_specific_asm/paired_edgeR.R) — Fit paired edgeR quasi-likelihood models for the tissue-by-allele interaction and adjust P values across tissue comparisons.

## Transcription factor motif enrichment

- [matched_regions.py](09_motif_enrichment/matched_regions.py) — Group CpGs with larger allelic methylation differences in liver into regions and select matched control regions.
- [motif_test.py](09_motif_enrichment/motif_test.py) — Scan both strands with JASPAR motif matrices and test enrichment by permuting labels within matched sets.

## Genotype dosage and methylation

- [anchor_genotypes.py](10_genotype_dosage/anchor_genotypes.py) — Call the genotype at each anchor variant from single-animal VCF records and gVCF reference blocks.
- [dosage.py](10_genotype_dosage/dosage.py) — Summarize bulk methylation by genotype and compare tissue differences between homozygotes with allelic differences in heterozygotes.
