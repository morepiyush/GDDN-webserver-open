# GenesetDiseaseDrugNetwork (GDDN): a web server for disease enrichment, drug prioritization, and drug repurposing

[![License: GPL v3](https://img.shields.io/badge/License-GPL_v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![R-Version](https://img.shields.io/badge/R-%E2%89%A5%204.2.0-blue.svg)](https://www.r-project.org/)
[![Shiny-App](https://img.shields.io/badge/Shiny-v1.8.0%2B-orange)](https://shiny.posit.co/)

**GDDN** is an interactive, web-based tool designed to seamlessly associate gene and protein sets to diseases and identify potential drugs. The drugs are ranked according to their relevance, regulatory impact, specificity, and potency.  
This is the open-source version of the web server including open ChEMBL data.

![](figure/01_GDDN-Overview.png)  

🌐 **Web Server Access:** [https://cbdm-01.zdv.uni-mainz.de/shiny/piyusmor/GDDN/](https://cbdm-01.zdv.uni-mainz.de/shiny/piyusmor/GDDN/)  
📄 **Manuscript Citation:** *Coming soon*  

---

## Key Features

- Based on biomedical literature data from PubMed and drug annotations from DrugBank  
- Single step to associate multiple genes and proteins to diseases and drugs  
- Novel drug ranking method to prioritize drug re-purposing  

---

## Repository Structure

```
GDDN-webserver/
├── geneset-enrichment-cbdm-shiny.R         # Core computational module for GDDN associations & statistical tests
├── global.R                                # Unified entry point sourcing ui, server, and core modules
├── ui.R                                    # Shiny user interface layout and styling
├── server.R                                # Server-side reactive expressions and processing logic
├── renv.lock                               # Reproducible environment lockfile (generated via renv)
├── .gitignore                              # R-specific file exclusions
├── LICENSE                                 # MIT Open-Source License terms
├── README.md                               # Repository documentation
├── www/                                    # Static assets (custom CSS)
│   └── bootstrap.min.css
    └── custom.css
    └── darkly-navbar.css
    └── lux.css
    └── styles.css
└── data/                       # Gene - disease associations computed from PubMed and drug candidates information from ChEMBL	
    └── 01_Liver-Hepatocelluar_TP53mt-vs-wt_Expression.txt
    └── 07_GeneSet2Disease-Gene-Dababase.qs
    └── 23_DiseaseGeneAssociationTableUnfiltered_HsMm_SYMBOL_Ortho_FINAL_FDR.qs
    └── chembl_37_open_drug_database.qs
    └── DATA_LICENSE.txt
└── helpfiles/                  # Markdown files for documentation, version information etc
    └── GDDN-Dataprotection.md
    └── GDDN-Documentation.md
    └── GDDN-Help.md
    └── GDDN-Version-Info.md
```

---

## Getting Started (Local Deployment)

To run **GDDN-webserver** locally or deploy it on your own Shiny Server, follow the steps below.

### Prerequisites

Ensure you have [R (version ≥ 4.2.0)](https://cran.r-project.org/) installed on your machine. 

### Method 1: Instant Launch via GitHub (Recommended)

You can launch the application directly from the R console without cloning the repository manually:

```R
if (!requireNamespace("shiny", quietly = TRUE)) install.packages("shiny")
shiny::runGitHub("morepiyush/GDDN-webserver-open")
```

### Method 2: Manual Clone and Environment Restoration

For local modifications, or offline inspection:

1. **Clone the repository:**
```bash
   git clone [https://github.com/morepiyush/GDDN-webserver.git](https://github.com/morepiyush/GDDN-webserver.git)
   cd GDDN-webserver
   ```

2. **Restore the exact runtime environment:**
   We use `renv` to guarantee reproducibility. Open R in the project root directory and run:
```R
   # Install renv if not already present
   if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
   
   # Restore package dependencies from renv.lock
   renv::restore()
   ```

3. **Launch the application:**
```R
   shiny::runApp()
   ```

---

## Contributing & Bug Reports

We welcome community contributions, feature requests, and bug discoveries!
1. Fork the repository.
2. Create your feature branch (`git checkout -b feature/NewAnalysisModule`).
3. Commit your changes (`git commit -m 'Add support for Reactome pathways'`).
4. Push to the branch (`git push origin feature/NewAnalysisModule`).
5. Open a **Pull Request**.

For bugs or errors, please submit an issue detailing the exact input data, R session information, and traceback logs via the [GitHub Issues](https://github.com/morepiyush/GDDN-webserver/issues) tab.

---

## License

### Source Code
The source code for this R Shiny web server is licensed under the **Apache License 2.0**. See the [LICENSE](LICENSE) file for details.

### Data Sources & Attribution
This application integrates publicly available biomedical data from the following third-party resources. The Apache 2.0 License applies **only to the software source code** and does not supersede the terms of the underlying databases:

* **PubMed (NCBI / NLM):** Literature metadata is retrieved via NCBI E-utilities / PubMed. PubMed metadata is in the public domain, while individual article abstracts and full texts remain subject to their respective publishers' copyrights. Users must comply with the [NCBI Website and Data Usage Policies](https://www.ncbi.nlm.nih.gov/home/about/policies/).
* **Ensembl (EMBL-EBI):** Gene annotations and identifiers are sourced from [Ensembl](https://www.ensembl.org/), which provides open, freely accessible genomic data. Please cite the relevant Ensembl release when using derived annotations.
* **ChEMBL (EMBL-EBI):** Drug, target, and indication data are sourced from [ChEMBL](https://www.ebi.ac.uk/chembl/) and are licensed under the **Creative Commons Attribution-ShareAlike 3.0 Unported License ([CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/))**. Any pre-processed or derivative ChEMBL data files bundled in this repository or exported from this web server are likewise distributed under **CC BY-SA 3.0**.

> **Disclaimer:** Drug repurposing rankings generated by this tool are intended for research and hypothesis-generation purposes only and do not constitute medical or clinical advice.

## Citation
If you use this web server or its source code in your research, please cite:

> More, P., Fontaine, J.-F., ten Cate, V., Wild, P. S., & Andrade-Navarro, M. A. (2026). *GenesetDiseaseDrugNetwork (GDDN): a web server for disease enrichment and drug prioritization*. bioRxiv. https://doi.org/10.64898/2026.05.22.727145	

---

## Contact & Acknowledgements

Developed by **Dr. Piyush More**, Johannes Gutenberg University Mainz, Germany. 
For questions or collaborative inquiries, please contact: **piyusmor@uni-mainz.de**.