---
title: "GSD-Help"
author: "Piyush More"
date: "02/10/2025"
output: html_document
---

### Analysis type

#### Select the type of analysis you would like to perform:

- **Gene-set enrichment**: select this to enrich *a set of genes* to diseases (minimum number of genes considered for association can be set using <ins>Additional options</ins> below)  
- **Genes to Diseases**: select this option to associate *individual genes* to diseases  
- **Dieases to Genes**: select this option to associate *individual diseases* to genes  

Click on **example** in the form to understand the input format  

How to enter the data?  
You could enter a list of **ENTREZ Gene IDs** or **Official Gene SYMBOLS** for genes or **MeSH Unique IDs** for diseases (one per each line)  
Or  
You could select the gene symbols or disease names from the dropdown list below the text box (simply start typing the desired gene or disease and then click on the dropdown list to select)  

Note that, for **Gene-set enrichment** analysis, there needs to be at least 2 genes (or cut-off set in the <ins>Additional options</ins>) matched with the database.
