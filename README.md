# Dup15q Organoid Explorer

An interactive R Shiny application for exploring gene expression in a single-cell RNA-sequencing dataset of human cortical organoids. The project compares cell lines with duplication 15q syndrome (dup15q) with control lines at different developmental time points.

This is an exploratory course project based on published data. It is intended for research and education, not clinical diagnosis.

## Project question

How do gene-expression patterns differ between dup15q and control organoid cell lines across cell types and days in culture, and which biological processes are associated with those differences?

Autism has many genetic and environmental contributors. Dup15q syndrome, which involves extra copies of a region of chromosome 15, is one genetic condition associated with autism. This project uses dup15q as a model for exploring possible links between a genetic change and gene-expression patterns during cortical development.

## Data and study design

The analysis uses the cortical organoid data from:

> Perez, Y. et al. (2025). *Single-cell analysis of dup15q syndrome reveals developmental and postnatal molecular changes in autism*. Nature Communications, 16, 6177. https://doi.org/10.1038/s41467-025-61184-4

The original study reports that its processed cell-count matrix and metadata are available through the [UCSC Cell Browser](https://dup15q-cortex-organoids.cells.ucsc.edu/). Its raw sequencing data are available under [NCBI BioProject PRJNA1017130](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1017130/). This project analyzes the organoid data, rather than the study's post-mortem brain samples.

Six cell lines were included:

| Group | Cell lines | Number of lines |
| --- | --- | ---: |
| Control | 13234, CBY48, PB_BD1 | 3 |
| Dup15q | DUP1_8, Rx68i, SCC115 | 3 |
| `check_inputs.sh` | Bash script that checks the input files before the R analysis. |

The project focuses on two annotated cell populations: **L5–6 neurons** and **intermediate progenitor cells (IPCs)**. For each population, pseudobulk differential expression and gene-set enrichment were performed separately at days 50, 100 and 150 in vitro. The gene-set score display focuses on L5–6 neurons at days 50 and 150.

The source organoids include lines derived from people with dup15q syndrome. The prepared app files are summarized or derived analysis outputs and retain cell-line labels.

## What the app shows

- **Cell scores:** Compare neuron-development and synaptic-signaling gene-set expression scores in L5–6 neurons at days 50 and 150. Each point is the median score for one cell line; lines connect summaries from the same cell line.
- **Gene explorer:** Select a cell population, day and gene to view the estimated dup15q-versus-control difference and normalized expression for each line.
- **Pathway explorer:** Compare Gene Ontology (GO) biological-process enrichment across the six comparisons; examine the top terms, a GSEA curve and leading-edge genes.
- **Methods and notes:** Read a short explanation of the analysis and its limitations.

## Project files

| File or folder | Purpose |
| --- | --- |
| `app.R` | Shiny app. It reads the prepared results; it does not rerun the analysis. |
| `Full_Analysis.R` | Single-cell scoring, pseudobulk analysis, GO GSEA and preparation of app files. |
| `shiny_data/` | Prepared CSV tables and GSEA R objects used by the app. Keep its subfolders and file names intact. |
| `README.md` | Project background and instructions. |

The `shiny_data` folder contains the L5–6 score and pseudobulk tables, an `ipc_pseudobulk` folder, and a `gsea_results` folder containing GSEA tables, ranked-gene tables and saved `.rds` objects. The saved objects are needed to draw GSEA curves.

## Requirements

Install R and, for the analysis file-selection dialogs, use an interactive R session such as RStudio. Run the commands below from the project folder containing `app.R` and `shiny_data/`.

Install the CRAN packages:

```r
install.packages(c("shiny", "ggplot2", "Matrix", "msigdbr", "Seurat", "statmod"))
```

Install the Bioconductor packages:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(c("edgeR", "clusterProfiler", "org.Hs.eg.db", "AnnotationDbi", "enrichplot"))
```

The app primarily uses `shiny`, `ggplot2` and `enrichplot`; the other packages are needed to rerun the analysis or to support the saved GSEA objects. Package versions and gene annotations are not currently locked, so results may vary across installations. Downloading gene sets and installing packages require an internet connection.

## Run the app using prepared results

1. Put `app.R` and the complete `shiny_data` folder in the same project folder.
2. In RStudio, set that project folder as the working directory. For example, use **Session → Set Working Directory → Choose Directory**.
3. In the R console, run:

```r
shiny::runApp(".")
```

There is no need to run the analysis first if the prepared `shiny_data` files are already present. Stop the app using the Stop button in RStudio or the console interrupt.

## Reproduce the analysis

The analysis starts with the processed count matrix and metadata supplied by the original study, rather than raw sequencing reads.

1. Obtain the organoid cell metadata and count matrix files from the [UCSC Cell Browser dataset](https://dup15q-cortex-organoids.cells.ucsc.edu/). The script expects these four files:
   - `meta.tsv`
   - `counts_matrix.mtx.gz`
   - `counts_features.tsv.gz`
   - `counts_barcodes.tsv.gz`
2. From the project folder, run the Bash input checks in Terminal:

   ```bash
   bash check_inputs.sh "/path/to/input/files"
   ```

   Replace `/path/to/input/files` with the folder containing the four downloaded files. The script checks that the files exist, the matrix dimensions match the feature and barcode lists, and the cell barcodes are present in the metadata.

   The Bash script does not download the files or run the R analysis.
   
3. Install the packages above and set the working directory to the project folder.
4. In an interactive RStudio session, run:

```r
source("analysis_combined.R", local = FALSE)
```

5. Select the four files when the dialogs appear, in the order listed above. The script writes the resulting tables and GSEA objects to `shiny_data/`.
6. When the analysis finishes, run `shiny::runApp(".")` to explore the results.

The script may overwrite files already in `shiny_data/`; keep a copy if you need to retain the current results. Processing the count matrix and running the six enrichment analyses can take time and memory. The script uses the installed versions of MSigDB gene sets and annotation packages, so a rerun may differ from the supplied output.

## Analysis methods

### Single-cell gene-set scores

The script selects L5–6 neurons and IPCs from all three days, normalizes their counts using Seurat `LogNormalize`, and calculates scores with `AddModuleScore`. It uses the MSigDB GO biological-process neuron-development set (`GOBP_NEURON_DEVELOPMENT`) and GO synaptic-signaling annotations (`GO:0099536`). Scores summarize gene-set expression relative to control genes. The app displays the median across cells for each L5–6 line at days 50 and 150.

### Pseudobulk differential expression

For each cell type and day, raw counts from cells belonging to the same line are summed to produce one pseudobulk profile per line. Genes are filtered using `filterByExpr`, TMM normalization factors are calculated, and an edgeR quasi-likelihood model compares dup15q with control while including sequencing batch in the design. Results are adjusted for multiple testing; the project uses **FDR < 0.05** as its significance threshold.

A positive log2 fold change indicates higher estimated expression in dup15q; a negative value indicates lower estimated expression in dup15q.

### Gene-set enrichment

For each of the six comparisons, tested genes are mapped to Entrez IDs and ranked by `sign(logFC) * sqrt(F)`, using the edgeR F statistic. `clusterProfiler::gseGO` tests GO biological-process gene sets using that ranked list. The Benjamini–Hochberg method adjusts p-values within each comparison.

A positive normalized enrichment score (NES) means the set tends toward the higher-expression-in-dup15q end of the ranked list; a negative NES means it tends toward the lower-expression end. Leading-edge genes contribute to the enrichment signal and do not need to be individually significant.

## Example results

In the analysis run summarized during this project, the numbers of genes with FDR < 0.05 were:

| Cell population | Day 50 | Day 100 | Day 150 |
| --- | ---: | ---: | ---: |
| L5–6 neurons | 0 | 38 | 65 |
| IPCs | 0 | 61 | 20 |

These are the counts from that run, not a guarantee that a fresh run will reproduce the same values. A lack of individually significant genes does not prevent a ranked gene-set analysis from finding enrichment, because GSEA considers the full ranked list.

## Interpretation and limitations

- The study has only three lines in each group, so results are exploratory and should be interpreted in light of variation between lines. Cell numbers also vary; some day-150 L5–6 line summaries have relatively few cells.
- Sequencing and capture conditions vary across samples. The differential-expression model includes sequencing batch, but technical and biological influences cannot always be completely separated.
- The score is a gene-expression summary, not a validated measure of neuronal maturity or a direct measurement of synaptic function. An increase in score should not automatically be described as improvement.
- GO terms often overlap, and enrichment describes a pattern in measured RNA expression rather than direct proof of pathway activity or causation.
- Each day is analyzed separately. A difference in significance between days does not by itself establish a statistically significant change in the group effect over time.
- The findings come from an organoid model of a particular genetic condition and should not be generalized to all autistic people.

## AI-use declaration

The project author carried out the analysis and selected and interpreted the biological questions and results. AI assistance was used in developing and organizing the Shiny app code and interface. The author is responsible for reviewing and understanding the code, outputs and conclusions.
