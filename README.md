# enrichSimple

A simple and robust R package for **GO BP and KEGG enrichment analysis**,  
with automatic Excel export and quick barplot visualization.

---

## 🚀 Installation

```r
install.packages("remotes")

remotes::install_github("CakeManka/enrichSimple", upgrade = "never")

library(enrichSimple)
```

---

## 📦 Main Functions

- **run_gobp_kegg()**  
  Perform GO BP and KEGG enrichment analysis and export results to Excel

- **plot_gobp_kegg_top_batch()**  
  Batch generate top enriched pathway barplots

- **plot_gobp_kegg_selected()**  
  Plot selected pathways (by ID or Description)

---

## 🧪 Example Workflow

### 1. Prepare gene sets

```r
gene_list <- list(
  inflammation = c("IL6","TNF","STAT3","NFKB1","RELA"),
  proliferation = c("TP53","EGFR","AKT1","MYC","CCND1"),
  ECM = c("COL1A1","COL3A1","FN1","MMP2","MMP9")
)
```

---

### 2. Run enrichment analysis

```r
res <- run_gobp_kegg(
  x = gene_list,
  file = "enrichment_results.xlsx",
  timeout = 600
)
```

---

### 3. Batch plot top GO BP pathways

```r
plot_gobp_kegg_top_batch(
  res = res,
  type = "GO_BP",
  top_n = 8,
  outdir = "go_plots"
)
```

---

### 4. Plot selected pathways

#### By Description

```r
plot_gobp_kegg_selected(
  res = res,
  gene_set = "inflammation",
  type = "GO_BP",
  selected = c(
    "inflammatory response",
    "response to lipopolysaccharide"
  ),
  file = "selected_go.pdf"
)
```

#### By ID

```r
plot_gobp_kegg_selected(
  res = res,
  gene_set = "ECM",
  type = "GO_BP",
  selected = c("GO:0030198","GO:0007155"),
  file = "selected_go_id.pdf"
)
```

---

## 📊 Output

### Excel file
- GO_BP enrichment results
- KEGG enrichment results
- Gene ID mapping

### PDF plots
- Batch top pathway barplots
- Custom selected pathway plots

---

## ⚠️ Notes

- KEGG enrichment relies on online API and may fail due to network issues
- You can increase timeout using the `timeout` parameter
- GO BP analysis is generally more stable

---

## 📌 Author

Shaoguang An

---

## 📄 License

MIT License
