# Transcriptomic Profiling & Differential Gene Expression Analysis Pipeline

An end-to-end Python bioinformatics data pipeline designed to parse high-throughput transcriptomic dataset files, run library-size normalization, compute differential expression metrics, and filter statistical biomarker targets.

## 📊 Core Architecture
1. **Normalization:** Converted raw RNA-Seq metrics to Counts Per Million (CPM) to standardize data scales across variable biological sample volumes.
2. **Statistical Core:** Executed independent multi-sample Student’s T-tests to calculate explicit **Log2 Fold Changes** and **P-values** across thousands of gene rows.
3. **Filtering Array:** Isolated targets passing strict regulatory bio-thresholds ($P < 0.05$, $|Log2FC| \ge 1$).

## 🚀 Execution Instructions
To execute the pipeline locally, run the terminal command:
```bash
python pipeline.py
```

## 📈 Functional Insights & Outputs
* **Biomarker Matrix:** Generates a filtered target table saved automatically to `filtered_DEGs_output.csv`.
* **Volcano Plot:** Generates a high-resolution scatter data distribution map saved as `volcano_plot.png`.
* **Pathway Enrichment Framing:** Translates localized gene lists into collective biological functions via GO/KEGG pathways, validating potential systemic configurations for therapeutic **Drug Repurposing**.
