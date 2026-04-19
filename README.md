# scRNA-seq 10x Genomics — From FASTQ to Count Matrix

A step-by-step tutorial for processing 10x Chromium scRNA-seq data using STARsolo and DropletUtils on Galaxy.

---

## What this tutorial covers

This tutorial walks through the full preprocessing pipeline for 10x Genomics single-cell RNA-seq data — from raw FASTQ files all the way to a filtered, high-quality count matrix ready for downstream analysis.

---

## Dataset

- **Sample**: 1k PBMCs from a Healthy Donor (v3 chemistry) — subsampled to ~300 cells
- **Source**: [Zenodo record 3457880](https://zenodo.org/record/3457880)
- **Files needed**:
  - `subset_pbmc_1k_v3_S1_L001_R1_001.fastq.gz` — barcodes, lane 1
  - `subset_pbmc_1k_v3_S1_L001_R2_001.fastq.gz` — cDNA reads, lane 1
  - `subset_pbmc_1k_v3_S1_L002_R1_001.fastq.gz` — barcodes, lane 2
  - `subset_pbmc_1k_v3_S1_L002_R2_001.fastq.gz` — cDNA reads, lane 2
  - `Homo_sapiens.GRCh37.75.gtf` — gene annotations (hg19)
  - `3M-february-2018.txt.gz` — 10x cell barcode whitelist

---

## Tools used

| Tool | Version | Purpose |
|------|---------|---------|
| RNA STARsolo | 2.7.11a+galaxy1 | Demultiplexing, mapping, quantification |
| MultiQC | 1.27+galaxy0 | Mapping quality visualisation |
| DropletUtils | 1.10.0+galaxy2 | Cell filtering (DefaultDrops + EmptyDrops) |

All tools are run on **Galaxy** (usegalaxy.org).

---

## Pipeline overview

```
Raw FASTQ files (R1 barcode + R2 cDNA)
        |
        v
  [RNA STARsolo]
  - Demultiplex using barcode whitelist
  - Map to hg19 reference genome
  - Quantify gene expression
        |
        v
  Output: Matrix (genes x barcodes), Log, BAM
        |
        v
  [MultiQC] — check mapping quality
        |
        v
  [DropletUtils]
  - Method 1: DefaultDrops (Cell Ranger emulation)
  - Method 2: Rank Barcodes → knee plot → EmptyDrops
        |
        v
  Filtered count matrix (~300 high-quality cells)
```

---

## Step-by-step

### Step 1 — Set up Galaxy history
Create a new history and name it (e.g. `scRNA-seq 10X tutorial`). Import all 6 files from Zenodo into it.

> **Screenshot to add here**: Galaxy history panel showing all 6 uploaded files with green status ticks.

---

### Step 2 — Check chemistry version
Open one of the R1 FASTQ files (click the eye icon) and count the basepairs in any read.

| Chemistry | R1 read length (CB + UMI) |
|-----------|--------------------------|
| v2 | 26 bp (16 CB + 10 UMI) |
| v3 | 28 bp (16 CB + 12 UMI) |

> **Screenshot to add here**: Galaxy file preview showing an R1 read with the basepair count visible.

---

### Step 3 — Run RNA STARsolo
Run STARsolo with these key settings:
- Reference genome: hg19
- Chemistry: Chromium v3
- UMI deduplication: CellRanger2-4 algorithm
- Cell barcode matching: 1MM_multi (multiple matches, CellRanger 2 style)
- Cell filter: **disabled** (we filter manually later)

> **Screenshot to add here**: RNA STARsolo tool form in Galaxy with parameters filled in as described.

> **Screenshot to add here**: Galaxy history showing STARsolo output — 6 output files (Log, Feature Statistic Summaries, Alignments, Matrix Gene Counts, Barcodes, Genes) all with green status.

---

### Step 4 — Check mapping quality with MultiQC
Run MultiQC on the STARsolo log file to visualise alignment rates.

Expected result: majority of reads uniquely mapped (>60%).

> **Screenshot to add here**: MultiQC report showing the STAR alignment summary bar chart with unique mapping percentage highlighted.

---

### Step 5 — Inspect STARsolo Feature Statistics
Open the Feature Statistic Summaries file directly. Key metrics to check:

- `yesCellBarcodes` — number of detected cells (~5200 before filtering)
- `yessubWLmatch_UniqueFeature` — number of uniquely matched reads (should be the largest value)
- `noNoFeature` — reads not mapping to any gene (expected to be high in 10x data)

> **Screenshot to add here**: Raw text view of the Feature Statistic Summaries file in Galaxy showing the Barcodes and Genes sections.

---

### Step 6 — Filter cells: DefaultDrops method
Run DropletUtils in DefaultDrops mode to emulate the Cell Ranger pipeline:
- Expected number of cells: 3000
- Upper quantile: 0.99
- Lower proportion: 0.1

This produces a filtered count matrix (~272 cells from the subsampled data).

> **Screenshot to add here**: DropletUtils tool form with DefaultDrops parameters set.

> **Screenshot to add here**: Galaxy history showing DropletUtils output (filtered matrix files).

---

### Step 7 — Barcode rank plot (knee plot)
Run DropletUtils in Rank Barcodes mode (lower bound: 100) to generate the knee plot.

The **knee point** and **inflection point** mark the boundary between real cells (high UMI counts) and empty droplets (low UMI counts).

> **Screenshot to add here**: The barcode rank plot (knee plot) output from DropletUtils, with the knee and inflection lines clearly visible.

---

### Step 8 — Filter cells: EmptyDrops method
Use the inflection point from the knee plot to set a custom threshold. Run DropletUtils in EmptyDrops mode:
- Lower-bound threshold: 200
- FDR threshold: 0.01

This recovers ~279 high-quality cells — slightly more than the DefaultDrops method.

> **Screenshot to add here**: DropletUtils EmptyDrops parameters form in Galaxy.

> **Screenshot to add here**: The detected cells plot (red dots = real cells) from EmptyDrops output.

---

## Key results summary

| Step | Result |
|------|--------|
| Raw detected barcodes | ~5,200 |
| DefaultDrops filtered cells | ~272 |
| EmptyDrops filtered cells | ~279 |
| Uniquely mapped reads | >60% |

---

## Output

The final output is a filtered count matrix in bundled format:
- `barcodes.tsv` — cell barcodes
- `genes.tsv` — gene identifiers
- `matrix.mtx` — sparse UMI count matrix

This can be loaded directly into Scanpy/AnnData for downstream analysis:

```python
import scanpy as sc
adata = sc.read_10x_mtx('path/to/filtered_matrix/', var_names='gene_symbols')
adata
```

---

## Notes

- The subsampled dataset (~300 cells) is used here for speed. The full 1k PBMC dataset takes ~2 hours to process with STARsolo.
- During Smörgåsbord training on usegalaxy.org, use `hg19 chrX` as the reference genome to reduce memory usage.
- The DefaultDrops and EmptyDrops methods give slightly different cell counts — EmptyDrops is generally preferred for large datasets as it is more sensitive.

---

## References

- [Galaxy Training Network — 10x scRNA tutorial](https://training.galaxyproject.org)
- [STARsolo documentation](https://github.com/alexdobin/STAR/blob/master/docs/STARsolo.md)
- [DropletUtils Bioconductor package](https://bioconductor.org/packages/DropletUtils)
- Luecken et al. (2021) — NeurIPS 2021 benchmarking dataset
