# wf-virus-longread

De novo assembly, reference-based alignment, variant calling and annotation of viral genomes from Oxford Nanopore long reads.

## Contents

- [Introduction](#introduction)
- [Compute requirements](#compute-requirements)
- [Install and run](#install-and-run)
- [Input example](#input-example)
- [Pipeline overview](#pipeline-overview)
- [Input parameters](#input-parameters)
- [Outputs](#outputs)
- [Workflow report](#workflow-report)
- [Troubleshooting](#troubleshooting)
- [FAQs](#faqs)
- [Technical details](#technical-details)
- [Acknowledgements](#acknowledgements)

## Introduction

`wf-virus-longread` analyses long-read FASTQ files from a viral sample. It is designed to run in [EPI2ME Desktop](https://labs.epi2me.io/installation/), so you can analyse sequencing results through a form and an interactive report, without using bioinformatics tools directly.

Choose **one** of two analysis modes:

| Mode | Use it when | What you get |
| --- | --- | --- |
| **De novo** (default) | You have no reference genome, or you want to assemble the genome from the reads alone. | Assembled contigs polished with Medaka, assembly statistics and read coverage on the contigs. |
| **Reference-based** | You have a reference genome (FASTA) for the virus. | Read alignment, variants (VCF), a consensus genome and coverage plots. |


![Overview of the wf-virus-longread analysis workflow](wf-virus-longread.png)


## Compute requirements

- **Software:** [Docker](https://docs.docker.com/get-docker/) and [Nextflow](https://www.nextflow.io/) 23.04.2 or later. EPI2ME Desktop can install and manage both for you.
- **Resources per task:** 3 CPUs (`threads`) and 4 GB memory by default. Medaka polishing requests 8 GB memory.
- **Internet access:** needed the first time to download the public containers and, if they are not already in the container, the Clair3 or Medaka models. No custom image build is required.
- **Platform:** Linux, or Windows with WSL2. Runs are executed locally.

## Install and run

### Option A: EPI2ME Desktop (recommended)

1. Open EPI2ME Desktop and import this workflow from its repository URL:

   ```text
   https://github.com/klvsjeju/wf-virus-longread
   ```

2. Select **Run locally** and choose your **FASTQ file or folder**.
3. Choose the analysis mode:
   - **De novo:** leave **Reference-based assembly** switched off.
   - **Reference-based:** switch it on and select an uncompressed reference FASTA.
4. *(Optional)* Give a **sample name**, or select a **sample sheet** for barcoded data.
5. *(Optional)* To annotate variants, switch on **Run reference annotation** and select a GFF3 that matches the reference.
6. *(Optional)* Review **Advanced options**. The defaults suit most runs.
7. Start the run. When it finishes, open the **Reports** tab for the results and the **Files** tab for the output files.

To update the workflow later, update it in EPI2ME Desktop and reopen the launch settings so new options appear.

### Option B: Command line

Run from the repository directory:

```bash
# De novo assembly
nextflow run . -profile standard --fastq /path/to/reads --out_dir output

# Reference-based variant calling and consensus
nextflow run . -profile standard \
  --fastq /path/to/reads \
  --reference_based_assembly \
  --reference /path/to/reference.fa \
  --out_dir output

# Reference-based with variant annotation
nextflow run . -profile standard \
  --fastq /path/to/reads \
  --reference_based_assembly \
  --reference /path/to/reference.fa \
  --run_annotation \
  --annotation_gff /path/to/reference.gff3 \
  --out_dir output
```

You can also store settings in a parameter file. Edit the paths in [params.denovo.example.json](params.denovo.example.json) or [params.reference.example.json](params.reference.example.json), then run:

```bash
nextflow run . -profile standard -params-file params.reference.example.json
```

The `standard` profile uses Docker. The `local` profile disables Docker and requires every tool and report dependency to be installed separately.

## Input example

The workflow accepts `.fastq` or `.fq` files, uncompressed or gzip-compressed (`.gz`), in one of three layouts:

```text
1. One file                 2. One sample folder       3. Multiple sample folders

reads.fastq.gz              sample_A/                  run/
                            ├── reads_01.fastq.gz     ├── barcode01/
                            └── reads_02.fastq.gz     │   ├── reads_01.fastq.gz
                                                      │   └── reads_02.fastq.gz
                                                      └── barcode02/
                                                          └── reads_01.fastq.gz
```

### Sample sheet (optional)

```csv
barcode,alias
barcode01,Sample01
barcode02,Sample02
```

- `barcode` values start with `barcode` followed by at least two digits, all of the same length (for example `barcode01`).
- `barcode` and `alias` values must be unique, and an alias must not start with `barcode`.
- Spaces in names become underscores. A name must start with a letter or digit and contain only letters, digits, `_`, `.` or `-`.

## Pipeline overview

### 1. Read preparation and quality control

[fastcat](https://github.com/epi2me-labs/fastcat) combines each sample's reads and records read statistics. In de novo mode it also removes reads shorter than `min_read_length` (default 1,000 bp). Reference-based mode does not filter by length. [NanoPlot](https://github.com/wdecoster/NanoPlot) then produces a read QC report.

### 2a. De novo assembly

1. **Assembly:** [Flye](https://github.com/mikolmogorov/Flye) assembles the reads in `--nano-hq` mode. If you enter the estimated genome size (`flye_genome_size`), Flye uses it; otherwise Flye estimates the size itself.
2. **Polishing:** [Medaka](https://github.com/nanoporetech/medaka) corrects small errors left by Flye, mostly in runs of the same base (homopolymers). The reads are aligned to the Flye contigs and Medaka's consensus model for the reads' basecalling model is applied. The unpolished draft is kept as `flye/assembly.fasta`. Switch this off with `polish_assembly`.
3. **Coverage check:** reads are mapped back to the final contigs with [minimap2](https://github.com/lh3/minimap2) to measure total, forward and reverse depth. This step only reports coverage; it does not change the contigs.

Polishing needs the basecalling model, which is read from the FASTQ headers or chosen in **Advanced options > Manual basecalling model** (`override_basecaller_cfg`). If it cannot be found, the run stops and asks you to choose the model or switch polishing off.

### 2b. Reference-based analysis

1. **Alignment:** reads are aligned to your reference with minimap2. [samtools](https://www.htslib.org/) removes unmapped, secondary, supplementary and low mapping-quality (below `min_mapq`) alignments.
2. **Variant calling:** [Clair3](https://github.com/HKU-BAL/Clair3) calls variants in haploid-sensitive mode. Its model is chosen from the basecalling model recorded in the reads.
3. **Variant filtering:** [bcftools](https://www.htslib.org/) normalises the calls and writes two separately filtered VCFs:
   - `<sample>_norm.vcf.gz` is the **variant list** used in the report and for annotation. By default it keeps variants with depth ≥30 and quality ≥10.
   - `<sample>_norm.cons.vcf.gz` is the **consensus set**. By default it keeps PASS variants with depth ≥30, quality ≥10 and allele frequency ≥0.5.
4. **Consensus:** bcftools applies the consensus set to the reference. Positions below the masking depth can optionally be replaced with `N` (see `mask_opts`).

See [Variant filtering rules](#variant-filtering-rules) for the exact behaviour.

### 3. Variant annotation (optional, reference-based only)

When `run_annotation` is on, [snpEff](https://pcingola.github.io/SnpEff/) annotates the variant list using your reference FASTA and GFF3. The database is built and checked automatically and can be reused in later runs. Results are written as an annotated VCF, a table (`var.tsv`) and an Excel workbook (`var.xlsx`) with separate SNP, indel and other-variant sheets. See [Annotation database](#annotation-database) for details.

### 4. Report

All samples are summarised in one interactive HTML report. See [Workflow report](#workflow-report).

## Input parameters

In EPI2ME Desktop, these appear in the same groups as below. Options marked **[de novo]** or **[reference-based]** apply only to that mode.

### Input options

| Parameter | Default | Description |
| --- | --- | --- |
| `fastq` | *required* | FASTQ file, folder of FASTQ files, or folder of sample subfolders. |
| `reference_based_assembly` | `false` | Switch on for reference-based analysis; leave off for de novo assembly. |
| `reference` | — | Uncompressed reference FASTA. Required in reference-based mode. |
| `analyse_unclassified` | `false` | Also analyse the `unclassified` folder in a barcoded run. |

### Sample options

| Parameter | Default | Description |
| --- | --- | --- |
| `sample_sheet` | — | CSV mapping `barcode` folders to `alias` sample names. |
| `sample` | — | Name for a single-sample input. For a multi-sample folder, selects that one sample. |

### Advanced options

| Parameter | Default | Description |
| --- | --- | --- |
| `override_basecaller_cfg` | auto-detect | Basecalling model of the reads. Set it only if detection fails or is wrong. |
| `min_mapq` | `20` | Minimum mapping quality. Reference-based: alignments used for calling and depth. De novo: coverage check only. |
| `flye_genome_size` | — | **[de novo]** Optional estimated genome size in bp, for example `30000` for a 30 kb genome. Leave empty to let Flye estimate it. Required when `flye_opts` includes `--asm-coverage`. |
| `min_read_length` | `1000` | **[de novo]** Remove reads shorter than this (bp); `0` keeps all reads. |
| `flye_opts` | — | **[de novo]** Extra Flye arguments, for example `--meta --iterations 2`. `--asm-coverage` also needs `flye_genome_size`. |
| `polish_assembly` | `true` | **[de novo]** Polish the Flye contigs with Medaka. Needs the basecalling model. |
| `min_coverage` | `30` | **[reference-based]** Minimum depth for Clair3 to call a variant. |
| `variant_opts` | `--min-dp 30 --min-qual 10` | **[reference-based]** Filters for the variant list (`norm.vcf.gz`). |
| `consensus_opts` | `--min-dp 30 --min-qual 10 --min-af 0.5` | **[reference-based]** Filters for the consensus set (`norm.cons.vcf.gz`), plus optional `bcftools consensus` arguments. |
| `mask_opts` | `--min-depth 0` | **[reference-based]** Mask consensus positions below this depth with `N`. `0` disables masking. Example: `--min-depth 30 -q 15 -Q 20`. |

### Reference annotation

| Parameter | Default | Description |
| --- | --- | --- |
| `run_annotation` | `false` | Annotate variants with snpEff (reference-based only). |
| `annotation_gff` | — | Uncompressed GFF3 for the **same** reference FASTA. Needed the first time; optional when reusing a database. |
| `snpeff_cache` | `<out_dir>/annotation_database` | Folder in which annotation databases are stored and reused. |

### Miscellaneous options

| Parameter | Default | Description |
| --- | --- | --- |
| `threads` | `3` | CPUs per task. |
| `out_dir` | `analysis_result` | Output folder. If unset, results go to `analysis_result` inside the input folder, or beside a single input file. |

## Outputs

Results are grouped by sample. Only the folders relevant to the selected mode are created.

```text
<out_dir>/
├── wf-virus-longread-report.html   # Interactive report for all samples
├── results.json                    # Structured results and run settings
├── execution/                      # Nextflow report, timeline and trace
├── annotation_database/            # snpEff databases (annotation only)
└── <sample>/
    ├── qc/NanoPlot/                # Read QC report
    ├── metadata/                   # Basecaller info and read statistics
    ├── <sample>.contigs.fasta      # [de novo] Final (polished) contigs
    ├── flye/                       # [de novo] Flye output, incl. unpolished draft
    ├── coverage/                   # [de novo] Depth on contigs
    ├── alignment/                  # [reference-based] BAM and depth
    ├── varcalling/                 # [reference-based] VCFs, consensus, mask
    ├── annot/                      # [annotation] Annotated VCF, TSV, Excel
    └── model_selection.json        # [reference-based] Clair3 model used
```

## Troubleshooting

- **A new option does not appear in EPI2ME:** update the workflow and reopen the launch settings. Different commits can share the same version number (`0.3.3`), so the displayed version alone does not confirm an update.
- **"No reads meet min_read_length":** lower `min_read_length`, or set it to `0`.
- **The basecalling model is unknown or wrong:** check `<sample>/metadata/basecaller.json`, then choose the model actually used in **Advanced options > Manual basecalling model** (`--override_basecaller_cfg`). In de novo mode you can instead switch off **Advanced options > [de novo] Polish assembly with Medaka** (`--polish_assembly false`) to keep the unpolished Flye contigs.
- **Medaka polishing fails:** check that the basecalling model is one Medaka supports, and that Medaka can download its model on the first run if the container does not already include it. To continue without polishing, switch off **Advanced options > [de novo] Polish assembly with Medaka** (`--polish_assembly false`).
- **Clair3 model preparation fails:** check network access and that the model is supported. The workflow does not fall back to an approximate model.
- **Annotation database preparation fails:** check that sequence IDs in the FASTA and GFF3 match exactly, including version suffixes (`AB097933.1` ≠ `AB097933`). Also check GFF3 coordinates, CDS phase and `Parent` links. See the task log and `snpeff_build_failed.log`.
- **The report is missing:** the report is built after all other steps, so a failed step prevents it. Check the **Logs** tab for the failed process.

## FAQs

**Which mode should I use?**
Use reference-based mode when a close reference genome exists and you want variants and a consensus. Use de novo mode to assemble without a reference, or when your sample may differ strongly from available references.

**Which viruses can I analyse?**
Any virus sequenced with long reads. For de novo assembly, you can optionally enter the expected genome size. For reference-based analysis, provide a reference FASTA for the virus, plus a matching GFF3 if you want annotation.

**How is the basecalling model detected?**
It is read from the FASTQ headers (model tags or `RG:Z:` read-group information). In reference-based mode it selects the matching Clair3 model, which is downloaded if not already present. In de novo mode it selects the Medaka polishing model. If reads from different models are mixed, the run stops and asks you to set `override_basecaller_cfg`. De novo mode needs the model only when polishing is on.

**Why are there two variant VCFs?**
The variant list (`norm.vcf.gz`) shows all reasonably supported variants, including minor ones. The consensus set (`norm.cons.vcf.gz`) is stricter, because those variants change the consensus sequence. Each has its own filter settings.

**How do I reuse an annotation database?**
Select the same `snpeff_cache` folder in a later run. You can omit the GFF3 when exactly one verified database matches the reference.

## Technical details

### Variant filtering rules

- `variant_opts` and `consensus_opts` are independent: changing one does not affect the other.
- Supported flags are `--min-dp` (sample depth), `--min-qual` (QUAL) and, for consensus only, `--min-af` (allele frequency as a fraction, so `0.5` means ≥50%). All thresholds are inclusive.
- Setting a flag to `0` disables that check. Omitting a flag keeps its default; leaving the field empty uses all defaults.
  - Disable all variant-list thresholds: `--min-dp 0 --min-qual 0`
  - Disable all consensus thresholds: `--min-dp 0 --min-qual 0 --min-af 0`
- Both VCFs always require **REF read depth ≤ ALT read depth** (sample `AD`), including ties. Records with missing REF or ALT `AD` are excluded. After multiallelic splitting, the REF count is compared with the selected ALT count, not the sum of all ALTs.
- The variant list includes qualifying non-PASS records. The consensus set additionally requires Clair3 PASS, even when all thresholds are `0`.
- Extra `bcftools consensus` arguments can follow the flags in `consensus_opts`, for example `--min-dp 30 --min-qual 10 --min-af 0.5 --mask-with N`. Extra include/exclude expressions restrict only the consensus sequence, not the published VCFs.
- `min_coverage` is a separate Clair3 setting. Relaxing downstream filters cannot restore variants that Clair3 did not call.

### Consensus masking

`mask_opts` combines the masking depth with [samtools depth](https://www.htslib.org/doc/samtools-depth.html) options. The workflow interprets `--min-depth`; the remaining options are passed to samtools depth, where `-q` is minimum base quality and `-Q` minimum mapping quality. The defaults keep `-aa -J`. Positions outside a region restriction are not masked. Masking cannot restore reads removed during alignment.

The older `min_variant_qual`, `min_variant_depth`, `min_variant_af`, `mask_depth` and `mask_depth_opts` parameters have been replaced by `variant_opts`, `consensus_opts` and `mask_opts`. Update saved parameter files accordingly.

## Acknowledgements

This workflow structure was adapted from EPI2ME's [wf-bacterial-genomes](https://github.com/epi2me-labs/wf-bacterial-genomes). 