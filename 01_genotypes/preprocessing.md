# Read processing and phasing

The blocks below show the operations used, in order. Shell variables name analyst-supplied inputs and outputs. Run a block in the corresponding tool environment after setting its variables. STAR pass 1 is run per RNA library and the first-pass junction lists for one animal are supplied to pass 2.

## WGS read trimming

```bash
fastp \
    --in1 "${R1_IN}" \
    --in2 "${R2_IN}" \
    --out1 "${R1_OUT}" \
    --out2 "${R2_OUT}" \
    --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
    --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
    --cut_right \
    --cut_right_window_size 4 \
    --cut_right_mean_quality 15 \
    --qualified_quality_phred 15 \
    --unqualified_percent_limit 40 \
    --n_base_limit 5 \
    --length_required 50 \
    --trim_poly_g \
    --poly_g_min_len 10 \
    --json "${JSON_OUT}" \
    --html "${HTML_OUT}" \
    --thread "${THREADS}"
```

## WGS mapping and coordinate sorting

```bash
bwa mem \
    -t "${THREADS}" \
    -K 100000000 \
    -Y \
    -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:${SAMPLE}" \
    "${REF_FASTA}" \
    "${R1}" "${R2}" \
| samtools sort \
    -@ 8 \
    -m 4G \
    -T "${SORT_TMP_PREFIX}" \
    -o "${SORTED_BAM}" \
    -
```

## Mark WGS duplicates

```bash
PIXEL_DIST=2500  # NovaSeq patterned flow cell
gatk --java-options "-Djava.io.tmpdir=${TMP_BASE} -Xmx16g -XX:ParallelGCThreads=4" \
    MarkDuplicates \
    -I "${SORTED_BAM}" \
    -O "${DEDUP_BAM}" \
    -M "${DEDUP_METRICS}" \
    --TMP_DIR "${TMP_BASE}" \
    --REMOVE_DUPLICATES false \
    --VALIDATION_STRINGENCY LENIENT \
    --CREATE_INDEX true \
    --ASSUME_SORT_ORDER coordinate \
    --OPTICAL_DUPLICATE_PIXEL_DISTANCE "${PIXEL_DIST}" \
    --TAGGING_POLICY OpticalOnly
```

## Select WGS alignments for phasing

```bash
samtools view \
    -@ "${THREADS}" \
    -b \
    -f 2 \
    -F 3844 \
    -q 30 \
    -o "${PHASEREADY_BAM}" \
    "${DEDUP_BAM}"
```

## Autosomal variant calls with DeepVariant

```bash
run_deepvariant \
  --model_type=WGS \
  --ref="${REF_FASTA}" \
  --reads="${DEDUP_BAM}" \
  --output_vcf="${OUT_VCF}" \
  --output_gvcf="${OUT_GVCF}" \
  --num_shards=${THREADS} \
  --sample_name=${SAMPLE} \
  --regions="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18" \
  --intermediate_results_dir="${INTERMEDIATE_DIR}" \
  --logging_dir="${LOG_DIR}" \
  --vcf_stats_report=true
```

## Select DNA markers

```bash
AUTOSOMES=$(seq -s, 1 18)
MIN_DP=10
bcftools view -r "${AUTOSOMES}" "${VCF_IN}" -Ou | \
bcftools view -m2 -M2 -Ou | \
bcftools norm -f "${REF}" -c w -Ou | \
bcftools view -v snps -f PASS -Ou | \
bcftools view -g het -i "FORMAT/DP>=${MIN_DP}" \
  -Oz -W=tbi \
  -o "${VCF_OUT}"
```

## Phase the heterozygous variants

```bash
whatshap phase \
    -o "${OUT_VCF}" \
    --reference "${REF}" \
    --tag PS \
    --only-snvs \
    --sample "${SAMPLE}" \
    --mapping-quality 30 \
    --output-read-list "${READS_TXT}" \
    "${HET_VCF}" \
    "${WGS_BAM}"
```

## Trim RNA reads

```bash
QUALITY=20
MIN_LENGTH=20
trim_galore \
    --paired \
    --quality "${QUALITY}" \
    --length "${MIN_LENGTH}" \
    --cores "${CORES}" \
    --basename "${BASENAME}" \
    --output_dir "${TISSUE_OUT}" \
    "${R1}" "${R2}"
```

## RNA mapping, STAR pass 1

```bash
STAR \
    --runMode alignReads \
    --runThreadN ${THREADS} \
    --genomeDir "${STAR_INDEX}" \
    --readFilesIn "${RNA_R1}" "${RNA_R2}" \
    --readFilesCommand zcat \
    --outSAMtype None \
    --outFilterType BySJout \
    --outFilterMultimapNmax 20 \
    --alignSJoverhangMin 8 \
    --alignSJDBoverhangMin 1 \
    --alignIntronMin 20 \
    --alignIntronMax 1000000 \
    --alignMatesGapMax 1000000 \
    --outFileNamePrefix "${STAR_OUT_PREFIX}"
```

## RNA mapping, STAR pass 2

```bash
SJDB_OVERHANG=150
STAR \
    --runMode alignReads \
    --runThreadN ${THREADS} \
    --genomeDir "${STAR_INDEX}" \
    --readFilesIn "${RNA_R1}" "${RNA_R2}" \
    --readFilesCommand zcat \
    --sjdbFileChrStartEnd "${SJ_LIST[@]}" \
    --sjdbOverhang ${SJDB_OVERHANG} \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMattributes NH HI AS nM NM MD vA vG vW \
    --waspOutputMode SAMtag \
    --varVCFfile "${HET_VCF}" \
    --outFilterType BySJout \
    --outFilterMultimapNmax 20 \
    --alignSJoverhangMin 8 \
    --alignSJDBoverhangMin 1 \
    --outFilterMismatchNmax 999 \
    --outFilterMismatchNoverReadLmax 0.04 \
    --alignIntronMin 20 \
    --alignIntronMax 1000000 \
    --alignMatesGapMax 1000000 \
    --outSAMattrRGline ID:${SAMPLE}_${T} SM:${SAMPLE} PL:ILLUMINA LB:${SAMPLE}_${T} \
    --outFileNamePrefix "${STAR_OUT_PREFIX}"
```

## Mark RNA duplicates

Use the coordinate-sorted BAM from STAR pass 2. Supply the marked BAM as `IN` in the WASP filter below. The duplicate flag is used later during fragment counting.

```bash
gatk --java-options "-Djava.io.tmpdir=${TMP_BASE} -Xmx16g -XX:ParallelGCThreads=4" \
    MarkDuplicates \
    -I "${STAR_SORTED_BAM}" \
    -O "${MARKED_BAM}" \
    -M "${DEDUP_METRICS}" \
    --TMP_DIR "${TMP_BASE}" \
    --REMOVE_DUPLICATES false \
    --VALIDATION_STRINGENCY LENIENT \
    --CREATE_INDEX true \
    --ASSUME_SORT_ORDER coordinate \
    --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \
    --TAGGING_POLICY OpticalOnly
```

## Filter WASP tags, secondary and supplementary alignments

```bash
samtools view -h "${IN}" \
    | awk '/^@/ || !/vW:i:[2-7]/' \
    | samtools view -bh -F 2304 -@ 4 - \
    > "${OUT}"
```

phASER receives the phased VCF and a comma-separated BAM list per animal, with WGS first and RNA libraries following. The MAPQ list uses 30 for WGS and 255 for RNA. The insert-size limits are 1,000 and 1,000,000 respectively, and paired-end mode is enabled for every BAM.

## Joint WGS and RNA phase blocks

```bash
CC_THRESHOLD=0.05
python "${PHASER_PY}" \
    --vcf "${PHASED_VCF}" \
    --bam "${BAM_LIST}" \
    --sample "${SAMPLE}" \
    --mapq "${MAPQ_LIST}" \
    --isize "${ISIZE_LIST}" \
    --paired_end "${PE_LIST}" \
    --baseq 10 \
    --threads ${THREADS} \
    --cc_threshold ${CC_THRESHOLD} \
    --haplo_count_bam_exclude 1 \
    --gw_phase_method 0 \
    --gw_phase_vcf 1 \
    --unphased_vars 1 \
    --pass_only 1 \
    --o "${OUT_PREFIX}" \
    --temp_dir "${TEMP_DIR}"
```

## Trim WGBS reads

```bash
CLIP_R1=10
CLIP_R2=15
THREE_PRIME_CLIP_R1=10
THREE_PRIME_CLIP_R2=10
QUALITY=20
trim_galore \
    --paired \
    --cores "${CORES}" \
    --clip_R1 "${CLIP_R1}" \
    --clip_R2 "${CLIP_R2}" \
    --three_prime_clip_R1 "${THREE_PRIME_CLIP_R1}" \
    --three_prime_clip_R2 "${THREE_PRIME_CLIP_R2}" \
    --quality "${QUALITY}" \
    --output_dir "${outdir}" \
    "${r1}" "${r2}"
```

## Align WGBS reads to the animal-specific N-masked reference

Build the animal's reference with `masked_reference` in `06_asm/variant_masks.py` before indexing it for Bismark. The per-animal nonreference-variant mask for CpG testing is calculated separately with `disrupted_cpgs`.

```bash
bismark \
    --genome "${BISMARK_GENOME_DIR}" \
    --bowtie2 \
    --score_min L,0,-0.6 \
    -X 700 \
    --dovetail \
    --parallel ${PARALLEL} \
    --output_dir "${OUT_DIR}" \
    --temp_dir "${TMP_DIR}" \
    -1 "${R1}" \
    -2 "${R2}"
```

## Deduplicate WGBS pairs

```bash
deduplicate_bismark \
    --paired \
    --bam \
    --output_dir "${OUT_DIR}" \
    "${ALIGN_BAM}"
```

During fragment counting, skip alignments flagged as unmapped, secondary, QC failed, duplicate or supplementary (`flag & 0xF04`).
