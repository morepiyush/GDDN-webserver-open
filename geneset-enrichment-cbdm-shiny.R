# Define functions to generate links in the output html table

generatePubmedLinks <- function(val) {
  sprintf('<a href="https://pubmed.ncbi.nlm.nih.gov/?term=%s" target="_blank">%s</a>', paste0(unlist(strsplit(val, split = ";")), collapse = " "), length(unlist(strsplit(val, split = ";"))))
}

generateDiseaseLinks <- function(val) {
  sprintf('<a href="https://meshb.nlm.nih.gov/record/ui?name=%s" target="_blank">%s</a>', paste0(val), val)
}

generateDiseaseIDLinks <- function(val) {
  sprintf('<a href="https://meshb.nlm.nih.gov/record/ui?ui=%s" target="_blank">%s</a>', paste0(val), val)
}

generateGeneLinks <- function(val) {
  if (!grepl(";", val)) {  # Check if there are no multiple entries
    return(sprintf('<a href="https://www.ncbi.nlm.nih.gov/gene/?term=%s" target="_blank">%s</a>', val, val))
  }
  
  val <- unlist(strsplit(val, split = ";"))
  val <- sapply(val, function(x) {
    sprintf('<a href="https://www.ncbi.nlm.nih.gov/gene/?term=%s" target="_blank">%s</a>', x, x)
  })
  
  return(knitr::combine_words(val, sep = " ", and = " "))
}

generateGeneEnsemblLinks <- function(val) {
  if (!grepl(";", val)) {  # Check if there are no multiple entries
    if (val == "NA") {
      return(val)
    } else {
      return(sprintf('<a href="https://www.ensembl.org/Multi/Search/Results?q=%s;site=ensembl" target="_blank">%s</a>', val, val))
    }
  }
  
  val <- unlist(strsplit(val, split = ";"))
  val <- sapply(val, function(x) {
    if (x == "NA") {
      return(x)
    } else {
      sprintf('<a href="https://www.ensembl.org/Multi/Search/Results?q=%s;site=ensembl" target="_blank">%s</a>', x, x)
    }
  })
  
  return(knitr::combine_words(val, sep = " ", and = " "))
}

generateGeneSymbolLinks <- function(val) {
  # Handle actual NA, NULL, or empty values FIRST
  if (is.null(val) || length(val) == 0) return("NA")
  if (is.na(val)) return("NA")
  if (val == "" || val == "NA" || val == "No known drug") return(val)
  
  if (!grepl(";", val)) {
    # Single gene
    return(sprintf(
      '<a href="https://pubchem.ncbi.nlm.nih.gov/gene/%s" target="_blank">%s</a>',
      val, val
    ))
  }
  
  val <- unlist(strsplit(val, split = ";"))
  val <- sapply(val, function(x) {
    if (x == "NA") {
      return(x)
    } else {
      sprintf('<a href="https://pubchem.ncbi.nlm.nih.gov/gene/%s" target="_blank">%s</a>', x, x)
    }
  })
  
  return(knitr::combine_words(val, sep = " ", and = " "))
}

generateDrugLinks <- function(val) {
  sprintf('<a href="https://www.ebi.ac.uk/chembl/explore/compound/%s" target="_blank">%s</a>', paste0(val), val)
}

from_list <- function(list_data) {
  members = unique(unlist(list_data))
  data.frame(
    lapply(list_data, function(set) members %in% set),
    row.names=members,
    check.names=FALSE
  )
}

# Load example of genes overexpressed in TP53-mutated HPTC
gene_example_hptc <- readLines("./datafiles/01_Liver-Hepatocelluar_TP53mt-vs-wt_Expression.txt")


gene_db$external_gene_name <- ifelse(trimws(gene_db$external_gene_name) == "", NA, gene_db$external_gene_name)
gene_db_filtered <- gene_db[!is.na(gene_db$external_gene_name), ]

geneDiseaseAssociationTable_filtered <- geneDiseaseAssociationTable[geneDiseaseAssociationTable$n_pmid_common >= 3 & geneDiseaseAssociationTable$fdr_bh < 0.05,]

geneDiseaseAssociationTableGroup <- geneDiseaseAssociationTable_filtered %>%
  group_by(mesh_id, mesh_term) %>%
  summarise(
    n_gene_collapsed = n_distinct(gene_id)  # Count of unique gene_id
    #gene_collapsed = paste(unique(gene_id), collapse = ";")  # Concatenate gene_id
  ) %>%
  ungroup()

################# For Drug Network #####################
meshTerms <- vector()

drug_gene <- drug_gene_chembl %>%
  dplyr::rename(
    drug_id    = drug_chembl_id,
    Name       = drug_name
  )

# Parent-salt deduplication lookup (for pipeline)
salt_to_parent <- molecule_hierarchy %>%
  filter(molregno != parent_molregno) %>%
  distinct(child_chembl_id, parent_chembl_id, parent_name)


drug_disease <- chembl_indications %>%
  dplyr::rename(drug_id = drug_chembl_id) %>%
  dplyr::select(drug_id, mesh_id, mesh_heading, max_phase_for_ind, drug_name)

drug_atc <- drug_atc %>%
  dplyr::rename(drug_id = chembl_id, Name = pref_name)

drug_status <- drug_status %>%
  dplyr::rename(drug_id = drug_chembl_id, Name = pref_name)

# Regulatory gene annotation (from ChEMBL is_regulatory)

regulatory_biotypes <- c(
  "transcription_factor", "kinase", "phosphatase",
  "receptor", "ion_channel"
)

# If gene_db has a biotype/regulatory flag
if (exists("gene_db") && "gene_biotype" %in% colnames(gene_db)) {
  regulatory_gene_symbols <- gene_db %>%
    filter(gene_biotype %in% regulatory_biotypes) %>%
    pull(external_gene_name) %>%
    unique()
} else {
  # or use a fixed list or skip
  regulatory_gene_symbols <- c()
  message("Warning: No regulatory gene annotation found. ",
          "regulatory_target_score will be 0 for all drugs.")
}

# Add is_regulatory flag to drug_gene
drug_gene <- drug_gene %>%
  mutate(is_regulatory = as.integer(gene_symbol %in% regulatory_gene_symbols))

# Construct Drug-Gene bipartite graph
drug_gene_edges <- drug_gene %>%
  distinct(drug_id, gene_symbol)


################# Drug Network End ########################

# Function 1: Geneset enrichment (disease association and drug prioritization)
enrichDisease <- function(inputGenes, diseaseGeneTable, diseaseGeneTableGroup, minGenes, minCitations, fdrCutoff, weightRelevance, weightRegulatory, weightSpecificity, weightBinding, weightApproved, weightIndication, weightDevStage, weightTherapeutic, weightTargetQuality) {
  
  minGenes <- as.numeric(minGenes)
  minCitations <- as.numeric(minCitations)
    
  uniqueGeneDatabase <- unique(geneDiseaseAssociationTable$gene_id)
  uniqueDiseaseDatabase <- unique(geneDiseaseAssociationTable$mesh_term)
  
  inputGenes <- toupper(inputGenes)
  # Check which entries are gene symbols
  is_gene_symbol <- inputGenes %in% keys(org.Hs.eg.db, keytype = "SYMBOL")
  
  # Extract only the gene symbols
  gene_symbols <- inputGenes[is_gene_symbol]
  
  if (length(gene_symbols) > 0) {
    
    # Map gene symbols to NCBI Gene IDs
    symbol_to_id <- mapIds(org.Hs.eg.db,
                           keys = gene_symbols,
                           column = "ENTREZID",
                           keytype = "SYMBOL",
                           multiVals = "first")
    
    # Combine results
    gene_ids <- ifelse(is_gene_symbol, symbol_to_id[match(inputGenes, names(symbol_to_id))], inputGenes)
  } else {
    
    gene_ids <- unique(inputGenes)
  }
  
  
  # Check if the GeneID is in the uniqueGeneDatabase
  is_in_database <- ifelse(!is.na(gene_ids) & gene_ids %in% uniqueGeneDatabase, "YES", "NO")
  
  inputGeneIDs <- data.frame(
    Input = inputGenes,
    IsGeneSymbol = is_gene_symbol,
    GeneID = gene_ids,
    IsInDatabase = is_in_database
  )
  
  matchedGenes <<- inputGeneIDs$Input[inputGeneIDs$IsInDatabase=="YES"]
  unmatchedGenes <<- inputGeneIDs$Input[inputGeneIDs$IsInDatabase=="NO"]
  matchedGeneIDs <<- inputGeneIDs$GeneID[inputGeneIDs$IsInDatabase=="YES"]
  
  # create matched gene SYMBOLS for ChEMBL

  matchedGeneSymbols <<- inputGeneIDs$Input[
    inputGeneIDs$IsInDatabase == "YES" & inputGeneIDs$IsGeneSymbol
  ]
  
  # For entries that were Entrez IDs, convert to symbols
  entrez_matched <- inputGeneIDs %>%
    filter(IsInDatabase == "YES" & !IsGeneSymbol)
  
  if (nrow(entrez_matched) > 0) {
    entrez_to_symbol <- mapIds(org.Hs.eg.db,
                               keys = entrez_matched$GeneID,
                               column = "SYMBOL",
                               keytype = "ENTREZID",
                               multiVals = "first")
    matchedGeneSymbols <<- unique(c(
      matchedGeneSymbols,
      na.omit(unname(entrez_to_symbol))
    ))
  }
  
  matchedGeneSymbols <<- toupper(matchedGeneSymbols)

  if (length(unmatchedGenes)==0){
    geneMatchMessage <<-  "All entered genes are included in the database and used for the analysis"
  } else{
    geneMatchMessage <<- "Following genes are not available in the database and therefore excluded from the analysis: "
  }
  
  # Remove duplicated GeneID entries, keeping only the first occurrence
  inputGeneIDs <- inputGeneIDs[!duplicated(inputGeneIDs$GeneID) & inputGeneIDs$IsInDatabase=="YES", ]
  
  associatedDiseases <- diseaseGeneTable[diseaseGeneTable$gene_id %in% inputGeneIDs$GeneID,]  
  associatedDiseasesGroup <- associatedDiseases %>%
    group_by(mesh_id, mesh_term) %>%
    summarise(
      gene_id_collapsed = paste(unique(gene_id), collapse = ";"),
      gene_symbol_collapsed = paste(unique(gene_symbol), collapse = ";"),
      gene_ensembl_collapsed = paste(unique(gene_ensembl), collapse = ";"),
      gene_biotype_collapsed = paste(unique(gene_biotype), collapse = ";"),
      gene_count = length(unique(gene_id)),
      pmid_collapsed = paste(unique(unlist(strsplit(pmid, split = ";"))), collapse = ";"),
      n_pmid = length(unique(unlist(strsplit(pmid, split = ";")))),
      .groups = 'drop'
    )
  
  associatedDiseasesGroup <- associatedDiseasesGroup[associatedDiseasesGroup$gene_count >= minGenes & associatedDiseasesGroup$n_pmid >= minCitations,]
  
  if (!isEmpty(associatedDiseasesGroup)) {
    input_gene_ids_valid <- inputGeneIDs$GeneID[inputGeneIDs$IsInDatabase == "YES"]
    n_input_genes <- length(input_gene_ids_valid)
    
    # Precompute non-input gene counts
    non_input_pairs <- diseaseGeneTable %>%
      filter(!gene_id %in% input_gene_ids_valid) %>%
      distinct(mesh_id, gene_id)
    
    n_total_non_input <- n_distinct(non_input_pairs$gene_id)
    
    gene_n_diseases <- non_input_pairs %>%
      group_by(gene_id) %>%
      summarise(n_dis = n_distinct(mesh_id), .groups = "drop")
    
    exclusive_per_disease <- non_input_pairs %>%
      inner_join(gene_n_diseases %>% filter(n_dis == 1), by = "gene_id") %>%
      group_by(mesh_id) %>%
      summarise(n_exclusive = n(), .groups = "drop")
    
    # Build contingency values vectorized
    contingency <- associatedDiseasesGroup %>%
      left_join(
        diseaseGeneTableGroup %>% dplyr::select(mesh_id, n_gene_collapsed),
        by = "mesh_id"
      ) %>%
      left_join(exclusive_per_disease, by = "mesh_id") %>%
      mutate(
        n_exclusive = replace_na(n_exclusive, 0L),
        A = gene_count,
        B = n_gene_collapsed - gene_count,
        C = n_input_genes - gene_count,
        D = n_total_non_input - n_exclusive
      )
    
    # Hypergeometric test (one-tailed, over-representation)    
    associatedDiseasesGroup$p_value <- phyper(
      q = contingency$A - 1,
      m = contingency$A + contingency$B,
      n = contingency$C + contingency$D,
      k = contingency$A + contingency$C,
      lower.tail = FALSE
    )
    
    associatedDiseasesGroup$fdr_bh <- p.adjust(associatedDiseasesGroup$p_value, method = "BH")
    colnames(associatedDiseasesGroup) <- c("disease_mesh_id", "disease_mesh_term", "gene_id", "gene_symbol", "gene_ensembl", "gene_biotype", "n_gene", "pmid", "n_pmid", "p_val", "fdr_bh")
    
    associatedDiseasesGroup <<- associatedDiseasesGroup
    
    associatedDiseasesGroupFDR <- associatedDiseasesGroup[associatedDiseasesGroup$fdr_bh < as.numeric(fdrCutoff),]
    
    tableToPrint <- associatedDiseasesGroupFDR %>% dplyr::select(-n_pmid)
    tableToPrint <<- tableToPrint[order(-tableToPrint$`n_gene`, tableToPrint$`fdr_bh`),]
    
    disease_gene_list <- list()
    for (i in 1:nrow(tableToPrint)) {
      term <- tableToPrint$disease_mesh_term[i]
      
      # Use gene SYMBOLS (consistent with ChEMBL pipeline)
      genes <- unlist(strsplit(tableToPrint$gene_symbol[i], ";"))
      genes <- trimws(genes)
      genes <- unique(genes)
      
      disease_gene_list[[term]] <- genes
    }
    
    m <- from_list(disease_gene_list)
    m$gene_name = rownames(m)
    m <- m %>%
      distinct(gene_name, .keep_all = TRUE)
    m <<- m
    
    #### For Drug Network ############
    tableToNetwork <<- tableToPrint[order(tableToPrint$`fdr_bh`, -tableToPrint$`n_gene`),]
    meshTerms <<- tableToPrint$disease_mesh_term
    
    ######### For Drug Ranking ###########
    safe_rescale <- function(x, to = c(0, 1)) {
      if (length(unique(na.omit(x))) <= 1) return(rep(0, length(x)))
      scales::rescale(x, to = to)
    }

    unique_enriched_diseases <- unique(tableToPrint$disease_mesh_id)
    
    # Drug-gene: match on gene SYMBOLS (ChEMBL uses symbols)
    select_drug_gene <- drug_gene %>%
      filter(gene_symbol %in% matchedGeneSymbols)
    
    # Drug-disease: match on MeSH IDs
    select_drug_disease <- drug_disease %>%
      filter(mesh_id %in% unique_enriched_diseases)
    
     # Union of drugs from both sources
    unique_enriched_drugs <- unique(c(
      select_drug_gene$drug_id,
      select_drug_disease$drug_id
    ))
    
    # Full target profile for candidate drugs
    drug_db_select <- drug_gene %>%
      filter(drug_id %in% unique_enriched_drugs)
    
     # Determine disease context from enriched diseases
    disease_categories <- get_disease_category(
      unique_enriched_diseases,
      tableToPrint$disease_mesh_term
    )
    
    # Get relevant ATC prefixes for this disease context
    relevant_atc_prefixes <- unlist(
      disease_atc_relevance[disease_categories]
    )
    
    # Score each drug's therapeutic relevance
    if (!is.null(relevant_atc_prefixes) && length(relevant_atc_prefixes) > 0) {
      
      # Build ATC relevance lookup per drug
      atc_relevance <- drug_atc %>%
        filter(drug_id %in% unique_enriched_drugs) %>%
        mutate(
          atc_prefix = substr(atc_code, 1, 3),
          is_relevant_class = as.integer(
            atc_prefix %in% relevant_atc_prefixes
          )
        ) %>%
        group_by(drug_id) %>%
        summarise(
          therapeutic_relevance = max(is_relevant_class),
          atc_classes = paste(unique(atc_prefix), collapse = "; "),
          .groups = "drop"
        )
      
    } else {
      # No filtering — all drugs equally relevant
      atc_relevance <- data.frame(
        drug_id = unique_enriched_drugs,
        therapeutic_relevance = 1,
        atc_classes = NA_character_
      )
    }

    # HARD FILTER: Remove therapeutically irrelevant drugs using ATC codes
    
    # Determine disease context
    disease_categories <- get_disease_category(
      unique_enriched_diseases,
      tableToPrint$disease_mesh_term
    )
    
    relevant_atc_prefixes <- unlist(
      disease_atc_relevance[disease_categories]
    )
    
    if (!is.null(relevant_atc_prefixes) && length(relevant_atc_prefixes) > 0) {
      
      # Find drugs WITH a relevant ATC code
      relevant_drug_ids <- drug_atc %>%
        mutate(atc_prefix = substr(atc_code, 1, 3)) %>%
        filter(atc_prefix %in% relevant_atc_prefixes) %>%
        pull(drug_id) %>%
        unique()
      
      # Find drugs with NO ATC code at all (keep — might be novel)
      all_drugs_with_atc <- unique(drug_atc$drug_id)
      drugs_without_atc <- setdiff(
        unique(drug_db_select$drug_id),
        all_drugs_with_atc
      )
      
      # Keep: relevant ATC OR no ATC (benefit of doubt)
      drugs_to_keep <- unique(c(relevant_drug_ids, drugs_without_atc))
      
      n_before <- n_distinct(drug_db_select$drug_id)
      
      drug_db_select <- drug_db_select %>%
        filter(drug_id %in% drugs_to_keep)
      
      n_after <- n_distinct(drug_db_select$drug_id)
      
      message(sprintf(
        "ATC therapeutic filter [%s]: %d → %d drugs (removed %d irrelevant)",
        paste(disease_categories, collapse = "+"),
        n_before, n_after, n_before - n_after
      ))

    # Additional filter for drugs without ATC
    # If a drug has no ATC AND none of its targets are in cancer-related 
    # gene sets, it's likely irrelevant
    
    if (!is.null(relevant_atc_prefixes) && length(relevant_atc_prefixes) > 0) {
      
      # Define non-cancer gene families to exclude
      # (drugs targeting ONLY these families are likely irrelevant)
      non_cancer_gene_prefixes <- c(
        "GABR",   # GABA receptors
        "CHRN",   # Nicotinic cholinergic receptors
        "CHRM",   # Muscarinic cholinergic receptors
        "HTR",    # Serotonin receptors (5-HT)
        "DRD",    # Dopamine receptors
        "ADRA",   # Adrenergic receptors alpha
        "ADRB",   # Adrenergic receptors beta
        "OPRM",   # Opioid receptors mu
        "OPRD",   # Opioid receptors delta
        "OPRK",   # Opioid receptors kappa
        "GRI",    # Glutamate ionotropic receptors
        "SCN",    # Sodium channels
        "CACN",   # Calcium channels
        "KCNJ",   # Potassium inwardly-rectifying
        "SLC6A"   # Neurotransmitter transporters
      )
      
      non_cancer_pattern <- paste0("^(", 
        paste(non_cancer_gene_prefixes, collapse = "|"), 
        ")")
      
      # For drugs WITHOUT ATC: check if ALL their matched targets 
      # are from non-cancer gene families
      drugs_no_atc_to_remove <- drug_db_select %>%
        filter(drug_id %in% drugs_without_atc) %>%
        filter(gene_symbol %in% matchedGeneSymbols) %>%
        group_by(drug_id) %>%
        summarise(
          all_targets_non_cancer = all(
            grepl(non_cancer_pattern, gene_symbol)
          ),
          .groups = "drop"
        ) %>%
        filter(all_targets_non_cancer) %>%
        pull(drug_id)
      
      if (length(drugs_no_atc_to_remove) > 0) {
        drug_db_select <- drug_db_select %>%
          filter(!drug_id %in% drugs_no_atc_to_remove)
        
        message(sprintf(
          "Removed %d drugs without ATC targeting only non-cancer genes",
          length(drugs_no_atc_to_remove)
        ))
      }
    }
    }

    # Compute target promiscuity penalty
    
    # How many drugs target each gene?
    gene_drug_counts <- drug_gene %>%
      group_by(gene_symbol) %>%
      summarise(
        n_drugs_targeting = n_distinct(drug_id),
        .groups = "drop"
      )
    
    # Gene-level promiscuity: genes hit by many drugs are less informative
    # Score: 1 for rare targets, decreasing for common targets
    gene_drug_counts <- gene_drug_counts %>%
      mutate(
        target_specificity = 1 / log2(n_drugs_targeting + 1)
      )
    
    # Drug-level: average target specificity of matched genes
    drug_target_quality <- drug_db_select %>%
      filter(gene_symbol %in% matchedGeneSymbols) %>%
      left_join(gene_drug_counts, by = "gene_symbol") %>%
      group_by(drug_id) %>%
      summarise(
        avg_target_specificity = mean(target_specificity, na.rm = TRUE),
        max_drugs_per_target = max(n_drugs_targeting, na.rm = TRUE),
        .groups = "drop"
      )

    # Gene-based scores
    # Calculate drug-level metrics
    drug_scores <- drug_db_select %>%
      group_by(drug_id, Name) %>%
      summarise(
        # Total number of unique targets for the drug
        total_targets = n_distinct(gene_symbol),

        # Binding: use ONLY actual data, not imputed
        has_binding_data = as.integer(any(!is.na(avg_pchembl))),

        # Average pChEMBL score across all targets
        pchembl_score = ifelse(
          any(!is.na(avg_pchembl)),
          mean(avg_pchembl, na.rm = TRUE),
          NA_real_
        ),

        # How many of the genes of interest do the drug hit?
        targets_in_set = sum(gene_symbol %in% matchedGeneSymbols),
        gene_targets_in_set = paste(
          sort(unique(gene_symbol[gene_symbol %in% matchedGeneSymbols])),
          collapse = "; "
        ),
        all_gene_targets = paste(
          sort(unique(gene_symbol)),
          collapse = "; "
        ),
        selectivity_score = targets_in_set / total_targets,
        # Does it hit a regulatory gene *from the set of interest*?
        regulatory_target_score = as.integer(
          any(gene_symbol %in% matchedGeneSymbols & is_regulatory == 1)
        ),
        .groups = "drop"
      ) %>%
      mutate(
        specificity_score = 1 / log2(total_targets + 1),
        gene_targets_in_set = ifelse(
          gene_targets_in_set == "", NA_character_, gene_targets_in_set
        )
      )
    
    # Merge therapeutic relevance and target quality
    drug_scores <- drug_scores %>%
      left_join(atc_relevance, by = "drug_id") %>%
      left_join(drug_target_quality, by = "drug_id") %>%
      mutate(
        therapeutic_relevance = replace_na(therapeutic_relevance, 0),
        avg_target_specificity = replace_na(avg_target_specificity, 0.5)
      )

    drug_scores <- drug_scores %>%
      left_join(salt_to_parent, by = c("drug_id" = "child_chembl_id")) %>%
      mutate(
        canonical_id = ifelse(!is.na(parent_chembl_id), parent_chembl_id, drug_id),
        canonical_name = ifelse(!is.na(parent_name), parent_name, Name)
      ) %>%
      group_by(canonical_id) %>%
      # Keep the entry with most targets in set, then highest pchembl
      slice_max(order_by = targets_in_set, n = 1, with_ties = TRUE) %>%
      slice_max(order_by = pchembl_score, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      mutate(
        drug_id = canonical_id,
        Name = canonical_name
      ) %>%
      dplyr::select(-canonical_id, -canonical_name, -parent_chembl_id, -parent_name)
    
    # Indication-based scores
    drug_indication_scores <- select_drug_disease %>%
      mutate(
        phase_score = case_when(
          max_phase_for_ind == 4  ~ 1.00,
          max_phase_for_ind == 3  ~ 0.75,
          max_phase_for_ind == 2  ~ 0.50,
          max_phase_for_ind == 1  ~ 0.25,
          max_phase_for_ind == -1 ~ 0.10,
          TRUE                    ~ 0.00
        ),
        # Human-readable phase label for display
        phase_label_display = case_when(
          max_phase_for_ind == 4  ~ "Approved",
          max_phase_for_ind == 3  ~ "Phase III",
          max_phase_for_ind == 2  ~ "Phase II",
          max_phase_for_ind == 1  ~ "Phase I",
          max_phase_for_ind == -1 ~ "Unknown",
          TRUE                    ~ "Pre-clinical"
        )
      ) %>%
      group_by(drug_id) %>%
      summarise(
        indication_phase_score = max(phase_score),
        best_phase_for_ind = max(max_phase_for_ind, na.rm = TRUE),
        best_phase_label = case_when(
          max(max_phase_for_ind, na.rm = TRUE) == 4  ~ "Approved",
          max(max_phase_for_ind, na.rm = TRUE) == 3  ~ "Phase III",
          max(max_phase_for_ind, na.rm = TRUE) == 2  ~ "Phase II",
          max(max_phase_for_ind, na.rm = TRUE) == 1  ~ "Phase I",
          TRUE                                        ~ "Unknown"
        ),
        n_approved_indications = sum(max_phase_for_ind == 4, na.rm = TRUE),
        n_total_indications = n(),
        # Human-readable indication details with phase labels
        indication_detail = paste(
          unique(paste0(mesh_heading, " (", phase_label_display, ")")),
          collapse = "; "
        ),
        .groups = "drop"
      ) %>%
      mutate(best_phase_for_ind = ifelse(
        is.infinite(best_phase_for_ind), NA_integer_, best_phase_for_ind
      ))

    # Merge all scores
    drug_scores <- drug_scores %>%
      left_join(drug_indication_scores, by = "drug_id") %>%
      left_join(
        drug_status %>% dplyr::select(
          drug_id, max_phase, is_approved, is_withdrawn,
          dev_benefit_score, dev_risk_score,
          has_black_box, is_global_withdrawal,
          warning_classes, warning_detail
        ),
        by = "drug_id"
      ) %>%
      mutate(
        across(
          c(indication_phase_score, n_approved_indications,
            n_total_indications, dev_benefit_score, dev_risk_score,
            is_approved, is_withdrawn, has_black_box,
            is_global_withdrawal),
          ~ replace_na(.x, 0)
        )
      )
      
    # Disease-specific risk adjustment
    if (length(unique_enriched_diseases) > 0 &&
        "warning_mesh_ids" %in% colnames(drug_scores)) {
      
      # Build one regex pattern from all enriched disease MeSH IDs
      enriched_pattern <- paste0(
        "\\b(", paste(unique_enriched_diseases, collapse = "|"), ")\\b"
      )
      
      drug_scores <- drug_scores %>%
        mutate(
          warning_overlaps_indication = as.integer(
            grepl(enriched_pattern, warning_mesh_ids, perl = TRUE)
          ),
          adjusted_risk_score = case_when(
            warning_overlaps_indication == 1 ~ pmin(dev_risk_score + 0.2, 1.0),
            TRUE                             ~ dev_risk_score
          )
        )
      
    } else {
      drug_scores <- drug_scores %>%
        mutate(
          warning_overlaps_indication = 0L,
          adjusted_risk_score = dev_risk_score
        )
    }
    
    # Normalize
    # Binding: normalize ONLY among drugs that have data
    # Drugs without data get score 0 (no bonus)
    # Normalize binding ONLY for drugs with data
    pchembl_with_data <- drug_scores$pchembl_score[!is.na(drug_scores$pchembl_score)]
    
    if (length(unique(pchembl_with_data)) > 1) {
      pchembl_min <- min(pchembl_with_data)
      pchembl_max <- max(pchembl_with_data)
      drug_scores <- drug_scores %>%
        mutate(
          norm_pchembl_score = case_when(
            is.na(pchembl_score) ~ 0,   # no data = no binding bonus
            TRUE ~ (pchembl_score - pchembl_min) / (pchembl_max - pchembl_min)
          )
        )
    } else {
      # All same or no data
      drug_scores$norm_pchembl_score <- ifelse(
        is.na(drug_scores$pchembl_score), 0, 0.5
      )
    }

    score_cols <- c(
      "targets_in_set", "specificity_score", "selectivity_score",
      "regulatory_target_score",
      "indication_phase_score", "dev_benefit_score",
      "therapeutic_relevance", "avg_target_specificity"
    )
    
    drug_scores <- drug_scores %>%
      mutate(across(
        all_of(score_cols),
        ~ safe_rescale(.x),
        .names = "norm_{.col}"
      ))
    
    
    # Weighted composite score
    weights <- c(
      norm_targets_in_set          = as.numeric(weightRelevance) / 100,
      norm_pchembl_score           = as.numeric(weightBinding) / 100,
      norm_specificity_score       = as.numeric(weightSpecificity) / 100,
      norm_regulatory_target_score = as.numeric(weightRegulatory) / 100,
      norm_indication_phase_score  = as.numeric(weightIndication) / 100,
      norm_dev_benefit_score       = as.numeric(weightDevStage) / 100,
      norm_therapeutic_relevance   = as.numeric(weightTherapeutic) / 100,
      norm_avg_target_specificity  = as.numeric(weightTargetQuality) / 100
    )
    
    score_matrix <- as.matrix(drug_scores[, names(weights)])
    drug_scores$raw_score <- as.numeric(score_matrix %*% weights[colnames(score_matrix)])
    
    # Apply risk penalty
    risk_penalty_strength <- 0.5
    
    drug_scores <- drug_scores %>%
      mutate(
        # Smooth multiplier: log-based
        # 0 targets → 0.15, 1 → 0.55, 2 → 0.75, 3 → 0.85, 5 → 0.93
        target_boost = 0.15 + 0.85 * (1 - 1 / (1 + targets_in_set)),
        
        boosted_score = raw_score * target_boost,
        final_score = boosted_score * (1 - risk_penalty_strength * adjusted_risk_score)
      )
    
    # Classify drug candidates
    drug_scores <- drug_scores %>%
      mutate(
        safety_flag = case_when(
          is_global_withdrawal == 1 ~ "Globally withdrawn",
          is_withdrawn == 1         ~ "Withdrawn (some markets)",
          has_black_box == 1        ~ "Black box warning",
          TRUE                      ~ "No major warnings"
        ),
        candidate_type = case_when(
          is_global_withdrawal == 1 & is_approved == 0 ~
            "Withdrawn",
          n_approved_indications > 0 & targets_in_set > 0 ~
            "Validated (approved + target)",
          is_approved == 1 & targets_in_set > 0 ~
            "Repurposing (approved)",
          indication_phase_score > 0 & targets_in_set > 0 ~
            paste0("Candidate (", best_phase_label, " + target)"),
          targets_in_set > 0 ~
            "Target match only",
          TRUE ~
            "Indirect"
        )
      )
    
    # Final ranking
    ranked_drugs <- drug_scores %>%
      arrange(desc(final_score)) %>%
      dplyr::select(
        drug_id, Name,
        candidate_type, safety_flag,
        final_score, raw_score,
        targets_in_set, gene_targets_in_set,
        total_targets, all_gene_targets,
        norm_targets_in_set,
        norm_specificity_score = norm_specificity_score,
        norm_selectivity_score = norm_selectivity_score,
        norm_pchembl_score,
        norm_regulatory_target_score,
        norm_indication_phase_score,
        norm_dev_benefit_score,
        indication_detail,
        best_phase_label,
        n_approved_indications,
        adjusted_risk_score,
        warning_classes
      )
    
    # Merge ATC codes
    ranked_drugs <- ranked_drugs %>%
      left_join(
        drug_atc %>% dplyr::select(drug_id, atc_code, who_name) %>% distinct(),
        by = "drug_id"
      )
    
    # Rename for display
    ranked_drugs <- ranked_drugs %>%
      dplyr::rename(
        drug_name                    = Name,
        drug_priority_score          = final_score,
        drug_relevance_score         = norm_targets_in_set,
        drug_regulatory_impact_score = norm_regulatory_target_score,
        drug_specificity_score       = norm_specificity_score,
        drug_binding_affinity_score  = norm_pchembl_score,
        drug_indication_score        = norm_indication_phase_score,
        drug_dev_stage_score         = norm_dev_benefit_score,
        n_approved_for_enriched_diseases = n_approved_indications
      )
    
    ranked_drugs <<- ranked_drugs %>%
      distinct(drug_id, drug_name, .keep_all = TRUE) %>%
      dplyr::select(
        drug_id, drug_name,
        candidate_type, safety_flag,
        targets_in_set, gene_targets_in_set,
        total_targets, all_gene_targets,
        drug_priority_score,
        drug_relevance_score,
        drug_regulatory_impact_score,
        drug_specificity_score,
        drug_binding_affinity_score,
        drug_indication_score,
        drug_dev_stage_score,
        best_phase_label,
        n_approved_for_enriched_diseases,
        indication_detail,
        adjusted_risk_score,
        warning_classes,
        atc_code
      ) %>%
      arrange(desc(drug_priority_score))
}
}

# Function 2: Genes to diseases (Gene-diseases association)
associateDisease <- function(inputGenes, diseaseGeneTable, minCitations, fdrCutoff) {
  
  minCitations <- as.numeric(minCitations)
  fdrCutoff <- as.numeric(fdrCutoff)
  
  uniqueGeneDatabase <- unique(diseaseGeneTable$gene_id)
  uniqueDiseaseDatabase <- unique(diseaseGeneTable$mesh_term)
  
  inputGenes <- toupper(inputGenes)
  # Check which entries are gene symbols
  is_gene_symbol <- inputGenes %in% keys(org.Hs.eg.db, keytype = "SYMBOL")
  
  # Extract only the gene symbols
  gene_symbols <- inputGenes[is_gene_symbol]
  
  if (length(gene_symbols) > 0) {
    
    # Map gene symbols to NCBI Gene IDs
    symbol_to_id <- mapIds(org.Hs.eg.db,
                           keys = gene_symbols,
                           column = "ENTREZID",
                           keytype = "SYMBOL",
                           multiVals = "first")
    
    # Combine results
    gene_ids <- ifelse(is_gene_symbol, symbol_to_id[match(inputGenes, names(symbol_to_id))], inputGenes)
  } else {
    
    gene_ids <- unique(inputGenes)
  }
  
  
  # Check if the GeneID is in the uniqueGeneDatabase
  is_in_database <- ifelse(!is.na(gene_ids) & gene_ids %in% uniqueGeneDatabase, "YES", "NO")
  
  inputGeneIDs <- data.frame(
    Input = inputGenes,
    IsGeneSymbol = is_gene_symbol,
    GeneID = gene_ids,
    IsInDatabase = is_in_database
  )
  
  matchedGenes <<- inputGeneIDs$Input[inputGeneIDs$IsInDatabase=="YES"]
  unmatchedGenes <<- inputGeneIDs$Input[inputGeneIDs$IsInDatabase=="NO"]
  
  if (length(unmatchedGenes)==0){
    geneMatchMessage <<-  "All entered genes are included in the database and used for the analysis"
  } else{
    geneMatchMessage <<- "Following genes are not available in the database and therefore excluded from the analysis: "
  }
  
  # Remove duplicated GeneID entries, keeping only the first occurrence
  inputGeneIDs <- inputGeneIDs[!duplicated(inputGeneIDs$GeneID) & inputGeneIDs$IsInDatabase=="YES", ]
  
  associatedDiseases <- diseaseGeneTable[diseaseGeneTable$gene_id %in% inputGeneIDs$GeneID,]  
  associatedDiseasesGroup <<- associatedDiseases[,c("mesh_id", "mesh_term", "gene_id", "gene_symbol", "gene_ensembl", "gene_biotype", "pmid", "n_pmid_common", "p_value", "fdr_bh")]
  associatedDiseasesGroup <- associatedDiseasesGroup[associatedDiseasesGroup$n_pmid >= minCitations & associatedDiseasesGroup$fdr_bh <= fdrCutoff,]
  
  if (!isEmpty(associatedDiseasesGroup)) {
    colnames(associatedDiseasesGroup) <- c("disease_mesh_id", "disease_mesh_term", "gene_id", "gene_symbol", "gene_ensembl", "gene_biotype", "pmid", "n_pmid", "p_val", "fdr_bh")
    
    tableToPrint <- associatedDiseasesGroup
    tableToPrint <<- tableToPrint %>% arrange(fdr_bh, desc(n_pmid)) %>% dplyr::select(-n_pmid)
  }
}

# Function 3: Diseases to genes (returns associated genes and approved drugs)
associateGenes <- function(inputDiseases, diseaseGeneTable, minCitations, fdrCutoff) {
  
  minCitations <<- as.numeric(minCitations)
  fdrCutoff <<- as.numeric(fdrCutoff)
  
  inputDiseases <- unique(inputDiseases)
  
  is_in_database <- ifelse(
    !is.na(inputDiseases) & inputDiseases %in% diseaseGeneTable$mesh_id,
    "YES", "NO"
  )
  
  inputDiseases <- data.frame(
    Input = inputDiseases,
    IsInDatabase = is_in_database
  )
  
  matchedDiseases <<- inputDiseases$Input[inputDiseases$IsInDatabase == "YES"]
  unmatchedDiseases <<- inputDiseases$Input[inputDiseases$IsInDatabase == "NO"]
  
  if (is.null(unmatchedDiseases) || length(unmatchedDiseases) == 0) {
    diseaseMatchMessage <<- "All entered diseases are included in the database and used for the analysis"
  } else {
    diseaseMatchMessage <<- "Following diseases are not available in the database and therefore excluded from the analysis: "
  }
  
  inputDiseases <- inputDiseases[!duplicated(inputDiseases$Input) &
                                   inputDiseases$IsInDatabase == "YES", ]
  
  associatedGenes <- diseaseGeneTable[diseaseGeneTable$mesh_id %in% inputDiseases$Input, ]
  associatedGenesGroup <- associatedGenes[, c(
    "mesh_id", "mesh_term", "gene_id", "gene_symbol",
    "gene_ensembl", "gene_biotype", "pmid", "n_pmid_common",
    "p_value", "fdr_bh"
  )]
  associatedGenesGroup <- associatedGenesGroup[
    associatedGenesGroup$n_pmid_common >= minCitations &
      associatedGenesGroup$fdr_bh <= fdrCutoff, ]
  
  colnames(associatedGenesGroup) <- c(
    "disease_mesh_id", "disease_mesh_term", "gene_id", "gene_symbol",
    "gene_ensembl", "gene_biotype", "pmid", "n_pmid", "p_val", "fdr_bh"
  )
  
  # ==================================
  # TABLE 1: Disease → Approved Drugs 
  # ==================================
  diseaseDrugTable <<- drug_disease %>%
    filter(mesh_id %in% inputDiseases$Input) %>%
    left_join(
      drug_status %>% dplyr::select(drug_id, max_phase),
      by = c("drug_id" = "drug_id")
    ) %>%
    mutate(
      phase_label = case_when(
        max_phase_for_ind == 4  ~ "Approved",
        max_phase_for_ind == 3  ~ "Phase III",
        max_phase_for_ind == 2  ~ "Phase II",
        max_phase_for_ind == 1  ~ "Phase I",
        max_phase_for_ind == -1 ~ "Unknown",
        TRUE                    ~ "Pre-clinical"
      )
    ) %>%
    group_by(mesh_id, mesh_heading, phase_label) %>%
    summarise(
      drugs = paste(sort(unique(drug_name)), collapse = "; "),
      n_drugs = n_distinct(drug_id),
      .groups = "drop"
    ) %>%
    arrange(mesh_id, desc(phase_label)) %>%
    dplyr::select(
      disease_mesh_id = mesh_id,
      disease_name = mesh_heading,
      phase = phase_label,
      n_drugs,
      drugs
    )
  
  # ============================================================
  # TABLE 2: Gene → Targeting Drugs (per gene, no repetition)
  # ============================================================
  valid_symbols <- unique(associatedGenesGroup$gene_symbol[
    !is.na(associatedGenesGroup$gene_symbol) &
      associatedGenesGroup$gene_symbol != ""
  ])
  
  if (length(valid_symbols) > 0) {
    gene_drug_lookup <- drug_gene %>%
      filter(gene_symbol %in% valid_symbols) %>%
      left_join(
        drug_status %>% dplyr::select(drug_id, max_phase),
        by = c("drug_id" = "drug_id")
      ) %>%
      mutate(
        phase_label = case_when(
          max_phase == 4   ~ "Approved",
          max_phase == 3   ~ "Phase III",
          max_phase == 2   ~ "Phase II",
          max_phase == 1   ~ "Phase I",
          max_phase == 0.5 ~ "Early Phase I",
          TRUE             ~ "Pre-clinical"
        ),
        drug_label = paste0(Name, " (", phase_label, ")")
      ) %>%
      group_by(gene_symbol) %>%
      summarise(
        gene_target_drug = paste(
          sort(unique(drug_label)),
          collapse = "; "
        ),
        .groups = "drop"
      )
  } else {
    gene_drug_lookup <- data.frame(
      gene_symbol = character(0),
      gene_target_drug = character(0)
    )
  }
  
  # Merge only gene-targeting drugs into main table
  associatedGenesGroup <- associatedGenesGroup %>%
    left_join(gene_drug_lookup, by = "gene_symbol") %>%
    mutate(
      gene_target_drug = ifelse(
        is.na(gene_target_drug) | gene_target_drug == "",
        "No known drug",
        gene_target_drug
      )
    )
  
  # ============================================================
  # FINAL OUTPUT
  # ============================================================
  newDF <<- associatedGenesGroup
  
  if (!is.null(newDF) && nrow(newDF) > 0) {
    tableToPrint <<- associatedGenesGroup %>%
      arrange(fdr_bh, desc(n_pmid)) %>%
      dplyr::select(
        disease_mesh_id, disease_mesh_term,
        gene_id, gene_symbol, gene_ensembl, gene_biotype,
        pmid,
        gene_target_drug,
        p_val, fdr_bh
      )
  }
}

############### Interactive Drug Network ##########################
generateDrugNetwork <- function(geneDb, drugGene, drugDisease, disease_gene, disease){
  # Step 1: Define target disease
  target_disease <- disease  # This is the disease mesh_term from meshTerms
  
  # Step 2: Get all genes associated with that disease
  # disease_gene is tableToPrint — has semicolon-separated gene_symbol column
  disease_row <- disease_gene %>%
    filter(disease_mesh_term == target_disease)
  
  # Get gene symbols (ChEMBL uses symbols, not Entrez IDs)
  genes_for_disease_symbols <- disease_row %>%
    pull(gene_symbol) %>%
    str_split(";") %>%
    unlist() %>%
    trimws() %>%
    unique()
  
  # Also get Entrez IDs (for gene_db lookups)
  genes_for_disease_ids <- disease_row %>%
    pull(gene_id) %>%
    str_split(";") %>%
    unlist() %>%
    trimws() %>%
    unique()
  
  # Step 3: Get drugs that target any of these genes
  # drugGene uses gene_symbol now (ChEMBL)
  relevant_drug_gene <- drugGene %>%
    filter(gene_symbol %in% genes_for_disease_symbols)
  
  # Step 4: Create edge list (Drug ↔ Gene)
  # Use gene_symbol as node ID for genes
  drug_gene_edges <- relevant_drug_gene %>%
    distinct(drug_id, gene_symbol, Name, action_type)
  
  edges <- drug_gene_edges %>%
    dplyr::select(from = drug_id, to = gene_symbol)
  
  # Disease → Gene edges (using gene symbols)
  disease_gene_edges <- data.frame(
    from = target_disease,
    to = genes_for_disease_symbols,
    stringsAsFactors = FALSE
  )
  
  # Combine all edges
  edges <- edges %>%
    mutate(from = as.character(from), to = as.character(to))
  disease_gene_edges <- disease_gene_edges %>%
    mutate(from = as.character(from), to = as.character(to))
  
  all_edges <- bind_rows(edges, disease_gene_edges)
  
  # Step 5: Build nodes
  all_node_names <- unique(c(all_edges$from, all_edges$to))
  
  # Get unique drug IDs from the drug-gene edges
  drug_ids <- unique(drug_gene_edges$drug_id)
  
  nodes <- tibble(name = all_node_names) %>%
    mutate(type = case_when(
      name %in% drug_ids               ~ "Drug",
      name %in% genes_for_disease_symbols ~ "Gene",
      name == target_disease            ~ "Disease",
      TRUE                              ~ "Unknown"
    ))
  
  # Step 6: Label nodes
  # Create drug name lookup (ChEMBL ID → drug name)
  drug_name_lookup <- drug_gene_edges %>%
    distinct(drug_id, Name)
  
  nodes_named <- nodes %>%
    mutate(
      label = case_when(
        # Drugs: look up name from ChEMBL
        type == "Drug" ~ drug_name_lookup$Name[match(name, drug_name_lookup$drug_id)],
        # Genes: already using gene symbols as node IDs
        type == "Gene" ~ name,
        # Disease: use as-is (mesh term)
        TRUE ~ name
      ),
      # Fallback if label is NA
      label = ifelse(is.na(label), name, label)
    )
  
  # Step 7: Style nodes
  vis_nodes <- nodes_named %>%
    mutate(
      id = name,
      title = case_when(
        # Drug tooltip: name + action types on matched genes
        type == "Drug" ~ paste0(
          "<b>", label, "</b>",
          "<br>ChEMBL: ", name,
          "<br>Targets: ",
          paste(
            drug_gene_edges$gene_symbol[drug_gene_edges$drug_id == name],
            ifelse(
              drug_gene_edges$action_type[drug_gene_edges$drug_id == name] != "" &
                !is.na(drug_gene_edges$action_type[drug_gene_edges$drug_id == name]),
              paste0(" (", drug_gene_edges$action_type[drug_gene_edges$drug_id == name], ")"),
              ""
            ),
            collapse = ", "
          )
        ),
        # Gene tooltip
        type == "Gene" ~ paste0(
          "<b>", name, "</b>",
          "<br>",
          geneDb$description[match(
            geneDb$external_gene_name[geneDb$external_gene_name == name][1],
            geneDb$external_gene_name
          )]
        ),
        # Disease tooltip
        TRUE ~ paste0("<b>", name, "</b>")
      ),
      color = case_when(
        type == "Drug"    ~ "skyblue",
        type == "Gene"    ~ "orange",
        type == "Disease" ~ "red",
        TRUE              ~ "gray"
      ),
      shape = case_when(
        type == "Drug"    ~ "dot",
        type == "Gene"    ~ "diamond",
        type == "Disease" ~ "star",
        TRUE              ~ "dot"
      ),
      size = case_when(
        type == "Drug"    ~ 15,
        type == "Gene"    ~ 20,
        type == "Disease" ~ 30,
        TRUE              ~ 10
      )
    )
  
  # Step 8: Style edges
  vis_edges <- all_edges %>%
    mutate(
      color = case_when(
        from == target_disease ~ "red",       # disease-gene edges
        TRUE                   ~ "lightblue"  # drug-gene edges
      ),
      dashes = case_when(
        from == target_disease ~ FALSE,
        TRUE                   ~ TRUE
      ),
      width = case_when(
        from == target_disease ~ 2,
        TRUE                   ~ 1
      )
    )
  
  # Step 9: Render network
  drugNetworkPlotTest <<- visNetwork(
    vis_nodes, vis_edges,
    width = "100%", height = "800px"
  ) %>%
    visOptions(
      highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE),
      nodesIdSelection = TRUE,
      selectedBy = "type"
    ) %>%
    visLegend(
      addNodes = list(
        list(label = "Disease", shape = "star",    color = "red"),
        list(label = "Gene",    shape = "diamond", color = "orange"),
        list(label = "Drug",    shape = "dot",     color = "skyblue")
      ),
      useGroups = FALSE
    ) %>%
    visLayout(randomSeed = 42) %>%
    visPhysics(
      solver = "forceAtlas2Based",
      forceAtlas2Based = list(
        gravitationalConstant = -50,
        centralGravity = 0.01,
        springLength = 100
      ),
      stabilization = list(iterations = 150)
    )
}