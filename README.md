# wf-virus-longread

Long-read viral genome analysis with reference-based variant calling, consensus generation, optional annotation, or de novo contig assembly.

## Introduction

`wf-virus-longread` processes existing Oxford Nanopore FASTQ reads in Nextflow and can be imported into EPI2ME Desktop. Choose the analysis mode that fits your input:

- **De novo:** assemble reads with Flye and return contigs, assembly statistics and read-to-contig coverage.
- **Reference-based:** align reads to a user-selected reference, call variants with Clair3, and generate a consensus with optional low-coverage masking.
- **Optional reference annotation:** add snpEff variant effects and a tabular summary using a database that matches the reference.

Both modes produce read QC, sample metadata and an interactive HTML report. De novo analysis stops at Flye contigs; the additional alignment measures coverage without polishing or changing those contigs. Basecalling itself is not performed.

![Overview of the wf-virus-longread analysis workflow](wf-virus-longread.png)

The workflow was developed and tested with VZV inputs. Using another viral reference requires a suitable reference sequence and, when annotation is enabled, a matching snpEff database. See [VALIDATION.txt](VALIDATION.txt) for the tests performed and their scope.

## Run the workflow

### EPI2ME Desktop

Import the repository into EPI2ME Desktop:

```text
https://github.com/klvsjeju/wf-virus-longread
```

Select **Run locally**, choose a FASTQ file or folder, and configure the analysis:

1. Leave **Reference-based assembly** disabled for de novo contigs, or enable it and select an uncompressed reference FASTA.
2. Optionally provide a sample sheet or sample name.
3. Adjust the advanced options as needed. The minimum read length defaults to 1,000 bp for de novo analysis.
4. To annotate reference variants, enable annotation and select a matching GFF3. An optional database folder can be selected for reuse.
5. Start the analysis and inspect the report, files and logs in EPI2ME.

### Command line

The workflow requires Nextflow **23.04.2 or later** and access to a Docker daemon for its standard profile. The configured public images are downloaded when they are not already cached; no custom image build is required.

Run from this repository directory:

```bash
# De novo contigs; reads shorter than 1,000 bp are excluded by default.
nextflow run . -profile standard --fastq /path/to/reads --out_dir output

# Reference-based variants and consensus, without annotation.
nextflow run . -profile standard \
  --fastq /path/to/reads \
  --reference_based_assembly \
  --reference /path/to/reference.fa \
  --out_dir output

# Alternatively, edit the example paths and use a parameter file.
nextflow run . -profile standard -params-file params.reference.example.json
```

The default is **4 threads per task** and a **4 GB task memory request**. Total resource use depends on concurrent tasks and input data; these defaults are not a measured minimum for every dataset. The `local` profile disables Docker and requires the analysis tools and report dependencies to be installed separately.

## Input example

The workflow accepts `.fastq` or `.fq` files, either uncompressed or gzip-compressed. It supports three input layouts:

```text
1. One file                 2. One sample folder       3. Multiple sample folders

reads.fastq.gz              sample_A/                  run/
                            ├── reads_01.fastq.gz     ├── barcode01/
                            └── reads_02.fastq.gz     │   ├── reads_01.fastq.gz
                                                      │   └── reads_02.fastq.gz
                                                      └── barcode02/
                                                          └── reads_01.fastq.gz
```

For a single file or flat folder, `--sample` sets the sample name. If it is empty, the workflow derives a name from the file or folder. For multiplex input, subfolder names identify samples, and `--sample` selects a matching sample rather than renaming every folder. Only one subdirectory level is supported; do not mix top-level FASTQ files with sample subfolders.

### Sample sheets and names

An optional `--sample_sheet` CSV maps barcode folders or alias folders to final sample names:

```csv
barcode,alias
barcode01,VZV01
barcode02,VZV02
```

For this example, a folder named either `barcode01` or `VZV01` is assigned the final name `VZV01`. Supplying both folders for the same row is an error. Folders absent from the sheet are ignored with a warning; sheet rows without corresponding input are listed as missing in the report. Single-file and flat-folder inputs use their own naming rule rather than the sheet.

Barcode values must start with `barcode` followed by at least two digits, all of the same length. Barcode and alias values must be unique; aliases must not start with `barcode`. Spaces in final names become underscores. Final names must start with a letter or digit and contain only letters, digits, `_`, `.` or `-`. The shared output names `execution`, `results.json` and `wf-virus-longread-report.html` are reserved, case-insensitively.

### Basecalling model

Leave the manual basecalling model unset for automatic detection from fastcat statistics. When needed, header fallback checks explicit model tags and versioned `RG:Z:` read-group metadata. A manual selection overrides detection; mixed detected models otherwise cause an error.

Reference mode selects a compatible Clair3 1.x checkpoint from the detected model. It uses a matching preinstalled model when available, or downloads a supported model automatically. Downloading requires network access. Unsupported or unknown models require a correct manual selection or compatible custom checkpoint; the workflow does not guess an approximate match. De novo analysis can run without basecaller tags.

## Pipeline overview

### 1. Prepare reads and generate QC

Fastcat concatenates sample reads, applies the de novo minimum-length filter, and collects input and retained-read statistics. Threaded bgzip compresses the resulting FASTQ. NanoPlot then generates QC from those retained reads.

Input counts, retained counts and reads excluded by length are reported separately. In de novo mode, `min_read_length=1000` retains reads of at least 1,000 bp; `0` disables the filter. Reference-based analysis ignores this setting. If no reads survive, ingestion stops with guidance to lower the threshold.

### 2a. De novo assembly

Flye runs with the fixed `--nano-hq` input mode and the selected genome size and additional arguments. The workflow returns a sample-prefixed contig FASTA and the Flye output directory.

For report QC, the retained reads are mapped back to those contigs. Primary mapped alignments meeting `min_mapq` are used to calculate total, forward and reverse depth. This step adds coverage information without altering the assembly. No downstream Medaka or Clair3 polishing is performed.

### 2b. Reference-based analysis

The selected reference is indexed, reads are aligned using `mini_align`, and samtools removes unmapped, secondary, supplementary and low-MAPQ alignments. Clair3 performs ONT haploid-sensitive variant calling using the selected checkpoint.

Bcftools normalizes the merged calls, then selects the two VCFs independently. `variant_opts` controls `<sample>_norm.vcf.gz` (default DP >=30, QUAL >=10); report statistics and annotation use this VCF, including qualifying non-PASS records. `consensus_opts` controls `<sample>_norm.cons.vcf.gz` (default DP >=30, QUAL >=10, AF >=0.5, plus caller PASS). A threshold set to 0 disables that comparison, including its missing-value requirement. Setting both variant thresholds to 0 disables DP/QUAL selection; setting all three consensus thresholds to 0 disables DP/QUAL/AF selection. Both VCFs always require sample AD REF depth <= ALT depth, including equal counts; missing REF or ALT AD is excluded. Caller PASS is also required for consensus. The AD comparison is applied after multiallelic splitting, using the REF and the selected ALT counts rather than summing all ALT counts. Consensus does not inherit the variant VCF thresholds. Clair3 `min_coverage` remains a separate upstream caller setting; disabling downstream filters cannot restore calls absent from Clair3 output.

### 3. Optional variant annotation

When `run_annotation` is enabled, snpEff annotates the **QUAL/DP-filtered normalized VCF**, including qualifying non-PASS records. SnpSift extracts a TSV with positions, alleles, genes, effects, impacts, genotype, depth, allele fraction and HGVS fields. The workflow also writes `annot/var.xlsx` with SNPs, Indels and Other variants worksheets, preserving every TSV column and record. Simple single-base substitutions go to SNPs; sequence alleles of unequal length go to Indels; equal-length multi-base substitutions, symbolic alleles and other records go to Other variants. The original `var.tsv` is retained. ORF gene-name labels are displayed without the descriptive `_gene` suffix (e.g., `ORF3_gene` becomes `ORF3`) consistently in the published annotation VCF, TSV, workbook and report; gene IDs, source GFF and cached databases are unchanged.

The alignment reference FASTA is reused automatically. In EPI2ME, choose:

| Setting | Select or enter |
| --- | --- |
| `annotation_gff` | An uncompressed GFF3 for the selected reference. Required for a new DB; optional when a unique matching verified DB already exists. |
| `snpeff_cache` | Optional writable annotation database folder. Defaults to `<out_dir>/annotation_database`. |

The workflow creates the snpEff configuration, database ID and data folders automatically. A prepared copy is published under `annotation_database/prepared_db/`; cached databases use `wfvirus_<hash>` folders. To reuse a DB in a new analysis, select the same database folder and omit the GFF, or select the same GFF to identify the intended annotation version. Multiple matching GFF versions are not resolved by arbitrarily choosing the newest file.

```bash
nextflow run . -profile standard \
  --fastq /path/to/reads --reference_based_assembly \
  --reference /path/to/reference.fa --run_annotation \
  --annotation_gff /path/to/reference.gff3 \
  --snpeff_cache /path/to/annotation_database --out_dir output
```

Sequence IDs are compared exactly, including accession version suffixes. For example, `AB097933.1` is not automatically renamed to `AB097933`. Coordinates, CDS strand/phase, feature IDs, Parent links and parent bounds are checked. Gene and transcript IDs/Parent links must be present; valid directly gene-parented CDS features receive generated transcript links, recorded in provenance. Embedded FASTA records, if supplied in GFF, are compared with the selected reference. The original inputs are not modified.

Names and coordinate consistency do not independently prove that a GFF without embedded sequence originated from the same genome. GFF-only builds skip comparison against independently supplied CDS/protein FASTA (`-noCheckCds -noCheckProtein`); that limitation is recorded, not reported as a passed independent validation. The automatic mode uses the Standard genetic code and rejects a declared non-standard `transl_table`.

Cache reuse requires matching reference sequence/ID hashes, GFF identity when provided, snpEff version and preparation policy. Stored resource hashes are checked before reuse. Incomplete or changed cache bundles cause an error instead of being silently overwritten. Raw legacy databases without workflow provenance are not auto-selected. Legacy `snpeff_config`, `snpeff_data`, `snpeff_db` remain CLI-only and must be supplied together, without `annotation_gff`; their reference identity is explicitly marked unverified.

Annotation is optional and is not run in de novo mode. The annotated VCF and TSV remain under `<sample>/annot/`, with `annotation_provenance.json` recording database identity, validation, normalization, tool version and cache reuse. Provenance remains available as JSON under Result files. This mode builds from local FASTA+GFF and does not download annotations from an accession.

## Main options

EPI2ME groups the launch settings into Input options, Sample options, Advanced option, Reference annotation and Miscellaneous option. Its Nextflow configuration area is supplied by Desktop.

| Parameter | Default | Purpose |
| --- | --- | --- |
| `fastq` | Required | FASTQ file, flat folder or parent of sample folders. |
| `sample_sheet` | Unset | Optional barcode-to-alias CSV for multiplex input. |
| `sample` | Unset | Name a single input, or select a multiplex sample. |
| `reference_based_assembly` | `false` | Enable reference analysis instead of de novo assembly. |
| `reference` | Unset | User-provided reference FASTA; required in reference mode. |
| `min_read_length` | `1000` | De novo minimum read length in bp; `0` disables filtering. |
| `flye_genome_size` | `125000` | Estimated genome size in bp for Flye. |
| `override_basecaller_cfg` | Unset | Manually identify the model used to basecall the existing reads. |
| `min_mapq` | `20` | Minimum MAPQ for retained reference alignments and de novo coverage QC. |
| `min_coverage` | `30` | Clair3 minimum coverage. |
| `variant_opts` | `--min-dp 30 --min-qual 10` | Independent norm.vcf.gz thresholds; 0 disables each. |
| `consensus_opts` | `--min-dp 30 --min-qual 10 --min-af 0.5` | Independent norm.cons.vcf.gz thresholds plus optional bcftools consensus arguments. |
| `mask_opts` | `--min-depth 0` | Combined mask depth threshold and samtools depth arguments. |
| `run_annotation` | `false` | Enable snpEff and SnpSift in reference mode. |
| `annotation_gff` | Unset | Matching GFF3 for automatic DB construction. |
| `snpeff_cache` | Automatic | Writable DB folder; defaults to `<out_dir>/annotation_database`. |
| `threads` | `4` | Threads allocated per task. |
| `out_dir` | Automatic | Output root; see the folder layout below. |

### Manual additional options

Advanced fields identify applicable modes with `[de novo]` or `[reference-based]`. MAPQ applies to both: reference alignment/calling, or de novo coverage QC only.

| Setting | Example | Effect |
| --- | --- | --- |
| `flye_opts` | `--meta --iterations 2 --asm-coverage 50` | Additional de novo Flye arguments. |
| `variant_opts` | `--min-dp 30 --min-qual 10` | Thresholds for norm.vcf.gz only. |
| `consensus_opts` | `--min-dp 30 --min-qual 10 --min-af 0.5` | Thresholds for norm.cons.vcf.gz only. |
| `mask_opts` | `--min-depth 30 -q 15 -Q 20` | Mask positions below 30x after base/MAPQ selection. |

Use `--min-dp 0 --min-qual 0` to disable both variant thresholds. Use `--min-dp 0 --min-qual 0 --min-af 0` to disable all three consensus thresholds; caller PASS status is still required, and the default REF <= ALT AD rule remains active for both VCFs. AF uses fractions, so 0.5 means 50% inclusive. Empty fields use workflow defaults. Omitting a flag keeps its default; explicitly set it to 0 to disable it.

Additional bcftools consensus arguments can follow the workflow flags, for example `--min-dp 30 --min-qual 10 --min-af 0.5 --mask-with N`. Extra include/exclude expressions further restrict sequence generation and do not alter either published VCF.

The previous standalone `min_variant_qual`, `min_variant_depth`, `min_variant_af`, `mask_depth` and `mask_depth_opts` controls are replaced by these option strings. Update saved parameter files accordingly. `mask_opts` combines the old masking controls: `--min-depth` is interpreted by the workflow, while remaining options go to samtools depth. `-q` is base quality and `-Q` is MAPQ; defaults retain `-aa -J`. Region restrictions leave positions outside the selected region untreated by the mask. Depth options cannot restore reads removed during alignment.

## Output folder layout

All per-sample results are grouped directly under `<out_dir>/<sample>/`:

```text
<out_dir>/
├── <sample>/
│   ├── alignment/             # Reference BAM/index and total/fwd/rev depth
│   ├── varcalling/                # Reference VCFs, consensus, optional mask and statistics
│   ├── annot/                 # Optional reference annotation
│   ├── model_selection.json   # Reference Clair3 model provenance
│   ├── <sample>.contigs.fasta  # De novo contigs
│   ├── flye/                  # De novo assembly outputs
│   ├── coverage/              # De novo total/fwd/rev depth against contigs
│   ├── qc/NanoPlot/
│   └── metadata/
│       ├── basecaller.json
│       └── fastcat_stats/
├── annotation_database/      # Automatic snpEff DB cache and prepared resources
├── wf-virus-longread-report.html
├── results.json
└── execution/
```

Only folders relevant to the selected mode are created. If `out_dir` is unset, the workflow writes to `analysis_result` inside the selected input directory, or beside a single input FASTQ file. EPI2ME folder outputs are registered in [output_definition.json](output_definition.json) for its native folder handling.

### Reference VCFs and consensus

| File | Contents / use |
| --- | --- |
| `<sample>_merge_output.vcf.gz` | Merged Clair3 calls retained for provenance. |
| `<sample>_norm.vcf.gz` | QUAL/DP-filtered normalized calls, including qualifying non-PASS records; used for report statistics and annotation. |
| `<sample>_norm.cons.vcf.gz` | Independent consensus selection with DP >=30, QUAL >=10, AF >=0.5 and caller PASS by default. |
| `<sample>_annot.vcf` | Optional snpEff-annotated normalized calls, stored in `annot/`. |
| `<sample>_consensus.fa` | Reference-guided consensus. |

VCF indexes use the matching filename prefix. Pileup/full-alignment intermediate VCFs and their indexes are omitted from published results. A single-reference consensus header is `><sample>`; additional records use `><sample>|contig2`, `><sample>|contig3`, etc. to preserve unique identifiers.

## Results and report

The report uses EPI2ME Labs components with sample dropdowns, searchable tables and interactive plots. Sections depend on the analysis:

| Report section | When shown | Contents |
| --- | --- | --- |
| Sample summary | Always | Sample names, input/retained counts, excluded short reads and sequence totals; missing inputs are listed separately. |
| Read summary | Usable read statistics exist | Read quality, length and base yield from fastcat histograms. |
| Assembly summary statistics | De novo | Contig length, coverage, circular/repeat status and multiplicity. |
| Variant calling | Reference-based | Counts from the full normalized VCF, Ts/Tv, substitution heatmap and indel length histogram. |
| Genome coverage | Both modes | Total/fwd/rev depth plots and coverage statistics, including 30x/50x percentages. |
| Consensus and masking | Reference-based | Consensus totals and mask links. |
| Variant annotations | Annotation enabled | Complete annotation table, with all rows and columns. |
| Models, files and execution | Common | Model provenance, result links, runtime information and container settings. |

Coverage statistics use all assessed positions; plots summarize at most 500 bins per reference/contig and display the 20 longest sequences. Full depth files remain available. Missing coverage produces an explanatory message. The annotation section shows the complete searchable/paginated table, without the previous 500-row limit or impact/effect/provenance summaries. Software versions includes tools queried in the configured analysis containers; unused tools are marked as not used, and unsuccessful version detection is stated explicitly. Container environment/image tables are omitted from the HTML report.

EPI2ME Desktop provides the following tabs:

| Tab | Contents |
| --- | --- |
| Details | Run status and launch settings. |
| Reports | Workflow HTML report, with separate NanoPlot and Nextflow reports where available. |
| Files | Sample outputs and folders described in the output definition. |
| Logs | Workflow and process logs; the task trace is also in `execution/trace.tsv`. |

Keep the output directory structure intact when moving results so relative report links continue to work. If the embedded viewer restricts file links, use the Files tab. The aggregate report waits for analysis and QC; a failed process can prevent its generation.

## Troubleshooting

- **A new option is missing in EPI2ME:** update the installed workflow, including its schema and scripts, then reopen the launch settings. The displayed version alone does not distinguish commits that share version `0.3.3`.
- **No reads remain after length filtering:** lower `min_read_length` or set it to `0` for de novo analysis.
- **The basecaller is unknown:** inspect the FASTQ header and `<sample>/metadata/basecaller.json`, or select the model that was actually used.
- **Clair3 model preparation fails:** check model support and network access, or supply compatible custom CLI checkpoints. No approximate automatic model fallback is used.
- **Annotation DB preparation fails:** check exact FASTA/GFF IDs (including versions), GFF coordinates, CDS phase and Parent links. Provide the intended GFF when no unique verified cache exists. Inspect the task log and `snpeff_build_failed.log` for build failures.

The shared input handling and report structure were adapted with reference to [wf-bacterial-genomes](https://github.com/epi2me-labs/wf-bacterial-genomes). This viral workflow uses Clair3 and snpEff and does not include the bacterial workflow's MLST, AMR, species identification or plasmid analyses. Implementation and execution checks are recorded in [VALIDATION.txt](VALIDATION.txt).

### Report header styling

`bin/report_branding.py` controls the white/red header, badge colors and custom bird-logo link to this GitHub repository. The unmodified reference artwork is stored in `bin/report_assets/header-reference.png`; the logo viewport is embedded in the final HTML, so no external artwork is needed when sharing a report. Date and workflow version are generated dynamically. To deploy this design, include the branding helper and its asset directory as well as `bin/labs_report.py`.
