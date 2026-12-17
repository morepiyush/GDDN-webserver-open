---
title: "GDDN-Dataprotection.md"
author: "Piyush More"
date: "08/26/2025"
output: html_document
---
## Version Info

**v3.0 - Latest *(Major Changes)***
November 16, 2026
- Migrated from DrugBank to ChEMBL database (previous version available at [GDDN-v2](https://cbdm-01.zdv.uni-mainz.de/shiny/piyusmor/GDDN-v2/))
- Replaced loop-based Fisher's test with vectorized phyper (hypergeometric upper tail)
- Improved Drug Prioritization scoring to consider drugs relevant to the enriched diseases and to also prioritize approved drugs or drugs under clinical investigations
- Added manual settings to fine-tune the Drug Prioritization scoring
- Added approved drugs to the "Diseases to Genes" analysis
- Improved loading and computation time
- Improved visual presentations

**[v2.0](https://cbdm-01.zdv.uni-mainz.de/shiny/piyusmor/GDDN-v2/)**
August 26, 2025  
- Migrated from GeneSet2Disease to GeneDiseaseDrugNetwork  
- Added Drug Association analysis to the enriched diseases
- Added Drug Network visualization  
- Added Version Info  
- Improved documentation  
  
**v1.5**  
May 28, 2025  
- Added support for mouse genes considering human orthology - this significantly increases the number of PubMed articles used for enrichment statistics  
  
**v1.2**  
February 11, 2025  
- Enrichment plot: to visualize the results, can be adjusted dynamically  
- New functions: Genes to Diseases and Diseases to Genes. These functions provide associations using individual gene/disease  
- Added ENSEMBL IDs and SYMBOLS to the results to make results easier to understand  
- Added biotypes (e.g. protein_coding, miRNA etc) to the genes  
- Improved documentation  
  
**v1.0**  
January 22, 2025 
- GeneSet2Disease tool for associating genes to diseases using biomedical literature data   
