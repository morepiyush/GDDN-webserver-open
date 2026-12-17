---
title: "GDDN-Documentation"
author: "Piyush More"
date: "02/10/2025"
output: html_document
---
## Scope  
The GenesetDiseaseDrugNetwork tool performs disease enrichment analysis on genes using biomedical literature data and ranks associated drugs according to calculated prority scores. Kindly note that the resulting associations are only predictions and not the curated data.

## Licence  
The tool is free for non-commercial and academic use. Kindly contact us for commercial and non-academic use.

## Citation  
Coming soon..


## Data sources  
The tool uses the data from [PubMed](https://pubmed.ncbi.nlm.nih.gov/), [MeSH](https://meshb.nlm.nih.gov/search), and [DrugBank Online](https://go.drugbank.com/). The list of genes associated with PubMed PMIDs is obtained from NCBI. Diseases are identified by MeSH terms from the C branch. Citations associated with diseases are identified using the MeSH annotations in PubMed. Significant co-occurences of genes and diseases in PMIDs is identified by performing Fisher's exact test. Drugs approved for specific indications and their protein targets are obtained from the DrugBank Online database.  

## Using the tool  

### Input panel  
The input panel can be found on the left side of the webpage. This is used to submit the user input data in the specified format.

#### Analysis type  
User can perform following three types of analysis:  
1. **Geneset enrichment**  
This perfoms enrichment analysis on a set of genes, considered altogether. User can define the minimum number of genes considered for the enrichment using the “Additional options (minimum number of genes)” settings. There is no limit to the number of genes the user can enter.  
2. **Geness to Diseases**  
This associates individual genes, considered independently, to diseases. There is no limit to the number of genes the user can enter. Each gene will by independently associated with the diseases.  
3. **Dieases to Genes**  
This associates individual diseases, considered independently, to genes. There is no limit to the number of diseases the user can enter. Each disease will by independently associated with the genes. 

#### Entering the data  
User can enter the data in following two ways:  
1. **Paste a list of genes**   
Here user can paste the list of Entrez Gene IDs/ENSEMBL Gene IDs/Official Gene SYMBOLS or the combinations of those. The tool will automatically convert all IDs to ENTREZ Gene IDs  

<ins>Hint</ins>
Click on **example** from the selection panel to load the predefined data  

#### Additional options  
1. **Minimum number of genes from the input geneset to be associated with a disease**  
Use this option to define minimum number of genes required to associate with a specific disease.  
2. **Minimum number of citations confirming gene-disease association (min=5)**  
Use this option to set minimum number of PubMed articles to be used for defining a reliable gene-disease association.  
3. **False Discovery Rate (FDR) cutoff**  
Use this option to change the stringency of results.  

<ins>Hint</ins>
For **Genes to Diseases** and **Diseases to Genes**, the associations are already filtered to include statistically significant co-occurences of genes and diseases using Fisher's exact test. Hence, only **Minimum number of citations confirming gene-disease association (min=5)** will be considered as an additional filter.  

Click on **Submit** to perform the analysis!  
  
Click on **Reset** to reset all settings to defaults!  

### Output panel  
The output panel can be found on the right side of the input panel. This consists of following four tabs:  
  
1. **Enrichment table**  
This shows the main analysis result in the form of a table. There will be a message above the table stating whether all input genes are found within the database. If not, missing genes will be displayed and excluded from the analysis.  
The table may be divided in several pages, depending on the length, accessible from a navigation bar at the bottom of the table. By default, the table displays 10 rows per page. This can be configured using the <ins>Show NN entries</ins> option at the top left corner of the table. The table rows can be filtered for any term from any column using the <ins>Search</ins> option at the top right corner of the table.  
By default, the table is sorted according to FDR values. The table can be freely sorted by clicking on the column header (Shift+Click for multi-column sorting).  

disease_mesh_id/term, gene_id, and pmid are linked to MeSH, NCBI Entrez, and PubMed respectively. Click on them to open respective links in a new browser tab.  

  **Output table definition**  
    
    - disease_mesh_id: disease (MeSH ID) associated with specific genes (links to respective MeSH database entry)
    - disease_mesh_term: disease (MeSH TERM) associated with specific genes (links to respective MeSH database entry)
    - gene_id: NCBI ENTREZ Gene IDs of the genes associated with a specific disease (links to respective Entrez database entry)
    - gene_symbol: Official SYMBOLS of the genes associated with a specific disease (separated by ;)
    - gene_ensembl: ENSEMBL Gene IDs of the genes associated with a specific disease (separated by ; and links to respective ENSEMBL database entry)
    - gene_biotype: a gene classification (separated by ;)
    - n_gene: total number of genes associated with a specific disease
    - pmid: number of citations co-mentioning specific genes and diseases (links to respective PubMed entry)
    - p_val: P value calculated by a Fisher's exact test
    - fdr_bh: False Discovery Rate calculateed by Benjamini Hochberg method  
      
2. **Enrichment plot**  
A plot, summarizing the output, will be generated in case of **Gene-set enrichment** analysis. This plot can be locally saved by clicking on the Download the plot as a PDF file button below the plot figure. User can also dynamically adjust the height and width as well as the minimum number of genes in an intersection and total number of intersections of the rendered plot by adjusting the sliders. These settings will also reflect into the downloaded pdf file.   

3. **Drug Prioritization**  
This shows the ranked liked of drugs associated with input geneset and enriched diseases. This analysis facilitates drug discovery by identifying related drugs approved for enriched diseases and drugs targeting protein products of input geneset. Drugs targets selected proteins that are not approved/used for specific indication could offer potential for repurposing.  

The table may be divided in several pages, depending on the length, accessible from a navigation bar at the bottom of the table. By default, the table displays 10 rows per page. This can be configured using the <ins>Show NN entries</ins> option at the top left corner of the table. The table rows can be filtered for any term from any column using the <ins>Search</ins> option at the top right corner of the table.  
  
By default, the table is sorted according to the drug_priority_score. The table can be freely sorted by clicking on the column header (Shift+Click for multi-column sorting).  
  
The drug_priority_score is calculated for each drug considering following factors:
    - Total number of targets  
    - Whether the drug targets proteins involved in regulatory processes  
    - pchembl score (obtained from [ChEMBL](https://www.ebi.ac.uk/chembl/) database)  
    - How many protein products from the input geneset are targeted by the drug  

Please read the publication for more methodological details.  

Entries from the drug_id column are linked to DrugBank Online. Click on them to open respective links in a new browser tab.  

  **Output table definition**  
    
    - drug_id: DrugBank IDs (links to respective DrugBank Online database entry)
    - drug_name: Drug names
    - targets_in_set: the number of protein products targeted by the drug from the input geneset
    - drug_priority_score: aggregated score used for ranking drugs  

4. **Drug Network**  
A network plot, visualizing the results of Drug Network analysis. Please note that the network is generated for each individual disease. Select the disease of interest from the drop down list and click on GENERATE to create and visualize the network.  

5. **Download**  
Both output, Enrichment and Drug Prioritization, tables can be locally saved by clicking the respective **Enrichment Table** and **Drug Prioritization Table** buttons. This will generate a tab-seperated *.tsv file.  

6. **Documentation**  
This page can be accessed here.
<ins>Hint</ins>
For quick help, click on the small help icon to the right of **Select analysis type** option on the selection panel.  

7. **Impressum and Privacy**  
Here you can find our privacy policy.  

