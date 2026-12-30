# Factor IV for perturbation-aligned effects in high-dimensional multi-omics data

Factor IV is a workflow for estimating outcome effects along molecular directions shifted by instrumental perturbations. It first fits a sparse, low-rank model of the instrument–exposure relationship. It then uses the instrument-derived scores and observed covariates in the outcome model.

The project contains three major components to provide the overall conceptual architecture, methodology, study design, and guidance for navigating the repository:

1. **Simulation Study**\
2. **HCC Metabolome–Microbiome Application**\
3. **DIABIMMUNE Multi-omics Application**


---

# 1. Methodological Overview

![Figure 1. Factor IV schematic](Figure_schema.png)

**Figure 1. Factor IV framework.** (A) Instruments shift molecular exposures in the presence of observed and unobserved confounding. (B) A sparse, low-rank first stage constructs instrument-derived factors for the outcome model.

With valid instruments, a linear structural outcome model, and sufficient variation in the instrument-derived scores, Factor IV targets the effects of coordinated exposure changes along the loading directions. The factor coefficients depend on the chosen loading basis. Their feature-space representation is the projection of the structural effect onto the instrument-induced exposure space. This projection equals the full structural effect when the latter lies in that space.

The benchmark uses a continuous outcome with either Gaussian exposures or negative binomial count exposures. The causal interpretation of count-based factors on the log-mean scale requires assumptions linking the count mean to the latent log intensities in the structural outcome model.

---

# 2. Simulation Study

### Purpose

The benchmark compares Factor IV with Ridge IV across eight settings, with ten replicates per setting. It crosses Gaussian and negative binomial exposures with two sources of endogeneity and two levels of alignment between the structural effect and the instrument-induced exposure space.

### Files and workflow

| Files | Role |
| --- | --- |
| `SimulationStudy_Linear_Benchmark.R`, `SimulationStudy_NB_Benchmark.R` | Run the replicated benchmark |
| `simulate_data.R`, `simulate_analysis.R` | Generate data, fit comparison models, and summarize results |
| `run_sparse_shared_error_benchmark.sh` | Run seeds 123–132 and produce the tables and figures |
| `SimulationStudy.Rmd` | Generate the single-run illustrations |
| `identification_gap.R`, `identification_gap_theory.R` | Run the sample-size analyses and generate the analytic figure |

### Key comparisons

The IV methods are compared by projection RMSE with Monte Carlo standard errors, before and after screening factor coefficients. OLS, DESeq2, and feature-wise negative binomial regression provide association rankings. The [simulation guide](Simulation/README.md) lists dependencies, commands, and generated outputs.

---

# 3. HCC Application

Folder: `HCCAnalysis/`

### Data sources
Metabolomics, 16S, and metadata from **MD Anderson**.

### Workflow
1. **Data Prep**\
   Scripts: `HCCAnalysis/dataPrep_md_otu.R`, `HCCAnalysis/dataPrep_metabolitesGNP.R`\
   Standardizes IDs, builds instruments (treatment/diet/antibiotics), controls (age/weight/strain), encodes phenotypes, and CLR-transforms OTUs/metabolites.

2. **Model Fitting**\
   Script: `HCCAnalysis/microb_metabolites_otu.R`\
   Loads a prefit GOFAR object (`output/microb_metabolites_full_otu_wsd1.RData`), derives latent scores, uses IV probit to explore relationships with binary phenotypes, and exports plots/Excel outputs. Uncomment the GOFAR fit block to refit.

3. **Outputs**
   - `HCCAnalysis/plots/*.pdf` (latent balances, instrument contributions, feature-summary heatmaps)\
   - `HCCAnalysis/output/microb_metabolites_analysis.xlsx`, `causal_effect_mtb.xlsx`, `metabolites_annotation.xlsx`

See `HCCAnalysis/README.md` for details.

---

# 4. DIABIMMUNE Application

Folder: `Diabimmune/`

### Data Sources
Longitudinal 16S + metagenomics + autoimmunity phenotypes.

### Workflow
1. **Data Preparation** — `Diabimmune/dataPrep_diabimmune.R`\
   Harmonizes metadata/ontology, defines age windows (0–12, 12–24, >24 months), and saves matched objects.

2. **Microbiome Modeling** — `Diabimmune/microb_diabimmune.R`\
   Fits GOFAR latent factors for metagenomics and 16S per age window (`index_select` 1–3), then uses IV probit to explore relationships with binary phenotypes.

3. **Figure Generation** — `Diabimmune/compile_figure_diabimmune.R`\
   Heatmaps, instrument contribution barplots, and latent factor boxplots. Expects causal‑effect RData available at the load paths noted in the Diabimmune README.

Plots are stored in `Diabimmune/plots/`. See `Diabimmune/README.md` for run notes and path expectations.

---

# 5. Repository Structure

```
ProjectRoot/
│
├── Simulation/
│   ├── README.md
│   ├── SimulationStudy.Rmd
│   ├── SimulationStudy_Linear_Benchmark.R
│   ├── SimulationStudy_NB_Benchmark.R
│   ├── run_sparse_shared_error_benchmark.sh
│   ├── identification_gap.R
│   └── identification_gap_theory.R
│
├── HCCAnalysis/
│   │── dataPrep_md_otu.R
│   │── dataPrep_metabolitesGNP.R
│   │── microb_metabolites_otu.R
│   ├── output/
│   ├── plots/
│   └── README.md
│
├── Diabimmune/
│   ├── dataPrep_diabimmune.R
│   ├── microb_diabimmune.R
│   ├── compile_figure_diabimmune.R
│   ├── output/
│   ├── plots/
│   └── README.md
│
└── README.md  ← (this file)
```

---

# 6. Citation

Mishra A, Badri M, Coler E, Liu Z, Bonneau R, Morton JT, and Aksenov AA. *Factor IV for perturbation-aligned effects in high-dimensional multi-omics data*. Manuscript.

---

# 7. Contact

Questions can be sent to [Aditya Mishra](mailto:aditya.mishra@uga.edu).
