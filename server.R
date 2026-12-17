gene_entrez <- gene_db$gene_id
gene_symbol <- gene_db$external_gene_name
gene_ensembl <- gene_db$ensembl_gene_id

gene_all <- c(gene_entrez, gene_symbol,gene_ensembl)
gene_all <- gene_all[!is.na(gene_all)]
  
shinyServer(function(input, output, session) {
  
  waiter_hide()
  
  observe_helpers(withMathJax = TRUE)
  
  onclick("toggleAdvanced", toggle(id = "advanced", anim = TRUE))
  
  observe({
    updateSelectizeInput(session, "input_genes2", choices = gene_symbol[!is.na(gene_symbol)], server = TRUE)
  })
  
  observe({
    updateSelectizeInput(session, "input_genes3", choices = gene_symbol[!is.na(gene_symbol)], server = TRUE)
  })
  
  observe({
    updateSelectizeInput(session, "input_genes4", choices = unique(geneDiseaseAssociationTableGroup$mesh_term), server = TRUE)
  })
  
  observe({
    if (input$enrichMethod=="Gene-set enrichment") {
      toggleState("submit", length(as.vector(str_split(input$input_genes, "\n", simplify = TRUE))[as.vector(str_split(input$input_genes, "\n", simplify = TRUE)) != ""])>=2)
    } else{
      toggleState("submit", !is.null(input$input_genes) & as.vector(str_split(input$input_genes, "\n", simplify = TRUE)) != "")
    }
  })
  
  # Show/hide tabs according to the selected analysis type.
  # NOTE: showTab()/hideTab() are imperative, so EVERY branch must explicitly set
  # the state of ALL conditional tabs. Otherwise tabs that were shown for one
  # analysis (e.g. "Enrichment plot"/"Drug Network" for Gene-set enrichment)
  # stay visible after switching to an analysis that does not use them.
  observe({
    if (input$enrichMethod=="Gene-set enrichment") {
      showTab(inputId = "inTabset", target = "plotTab")
      showTab(inputId = "inTabset", target = "drugTab")
      showTab(inputId = "inTabset", target = "drugNet")
    } else if (input$enrichMethod=="Diseases to Genes"){
      hideTab(inputId = "inTabset", target = "plotTab")
      showTab(inputId = "inTabset", target = "drugTab")
      hideTab(inputId = "inTabset", target = "drugNet")
    } else {
      hideTab(inputId = "inTabset", target = "plotTab")
      hideTab(inputId = "inTabset", target = "drugTab")
      hideTab(inputId = "inTabset", target = "drugNet")
    }
    
    # If the tab, the user is currently on, has just been hidden, jump to the
    # results tab so the user is not left on an invisible tab
    visible_tabs <- switch(input$enrichMethod,
                           "Gene-set enrichment" = c("plotTab", "drugTab", "drugNet"),
                           "Diseases to Genes"   = c("drugTab"),
                           character(0))
    current_tab <- isolate(input$inTabset)
    if (isTRUE(current_tab %in% c("plotTab", "drugTab", "drugNet")) &&
        !isTRUE(current_tab %in% visible_tabs)) {
      updateTabsetPanel(session, inputId = "inTabset", selected = "Enrichment table")
    }
  })
  
  
  observe({
    toggleState("downloadData", input$submit)
    toggleState("downloadPlot1", input$submit)
    toggleState("generate", length(meshTerms)>=2)
  })
  
  # Reactive value to track reset state
  plot_visible <- reactiveVal(TRUE)
  shinyjs::show(id = "drug_network_plot")
  
  # Reactive flag controlling the visibility of the "Enrichment Results" title.
  # It is TRUE only while a result table is available (i.e. after a successful
  # analysis) and FALSE initially, while an analysis is running/fails and after Reset.
  enrichmentTableReady <- reactiveVal(FALSE)
  output$hasEnrichmentTable <- reactive({ enrichmentTableReady() })
  outputOptions(output, "hasEnrichmentTable", suspendWhenHidden = FALSE)
  
  # Reactive flag controlling the visibility of the "Drugs for Input Diseases"
  # table (produced only by the "Diseases to Genes" analysis). Using a reactiveVal
  # guarantees the table is hidden again after Reset / a new run.
  diseaseDrugTableReady <- reactiveVal(FALSE)
  output$hasDiseaseDrugTable <- reactive({ diseaseDrugTableReady() })
  outputOptions(output, "hasDiseaseDrugTable", suspendWhenHidden = FALSE)
  
  # Reactive flag controlling the visibility of the "Drug Prioritization table"
  # download button. The table (ranked_drugs) is produced ONLY by the
  # "Gene-set enrichment" analysis, so the button must not be offered for the
  # other analyses (it used to download the previous run's table).
  drugTableReady <- reactiveVal(FALSE)
  output$hasDrugPrioritizationTable <- reactive({ drugTableReady() })
  outputOptions(output, "hasDrugPrioritizationTable", suspendWhenHidden = FALSE)

  output$weightSumWarning <- renderText({
    total <- as.numeric(input$weightRelevance) +
      as.numeric(input$weightRegulatory) +
      as.numeric(input$weightSpecificity) +
      as.numeric(input$weightBinding) +
      as.numeric(input$weightIndication) +
      as.numeric(input$weightDevStage) +
      as.numeric(input$weightTherapeutic) +
      as.numeric(input$weightTargetQuality)
    
    if (total != 100) {
      paste0("Warning: Weights sum to ", total, "% (must equal 100%)")
    } else {
      paste0("Weights sum to 100%")
    }
  })
  
  observeEvent(input$reset, {
    shinyjs::reset("input_genes")
    shinyjs::reset("input_genes2")
    shinyjs::reset("input_genes3")
    shinyjs::reset("input_genes4")
    shinyjs::reset("minCitations")
    shinyjs::reset("minGenes")
    shinyjs::reset("fdr")
    shinyjs::reset("weightRelevance")
    shinyjs::reset("weightRegulatory")
    shinyjs::reset("weightSpecificity")
    shinyjs::reset("weightBinding")
    shinyjs::reset("weightIndication")
    shinyjs::reset("weightDevStage")
    shinyjs::reset("weightTherapeutic")
    shinyjs::reset("weightTargetQuality")
    shinyjs::reset("myplot")
    shinyjs::reset("height")
    shinyjs::reset("width")
    shinyjs::reset("min_size")
    shinyjs::reset("n_intersections")
    shinyjs::reset("meshTerms")
    shinyjs::reset("drug_network_plot")
    
    # Set plot visibility to FALSE (hide the plot)
    plot_visible(FALSE)
    shinyjs::hide(id = "drug_network_plot")
    
    # Hide the "Enrichment Results" title (no results after reset)
    enrichmentTableReady(FALSE)
    
    # Hide the "Drugs for Input Diseases" table (no results after reset)
    diseaseDrugTableReady(FALSE)
    
    # Hide the "Drug Prioritization table" download (no results after reset)
    drugTableReady(FALSE)
    
    # Reset the output$view to NULL to clear the DataTable
    output$view <- DT::renderDataTable({
      datatable(data.frame())  # or use NULL to clear it completely
    })
    
    output$viewDrug <- DT::renderDataTable({
      datatable(data.frame())  # or use NULL to clear it completely
    })

    output$diseaseDrugTableOutput <- DT::renderDataTable({
      datatable(data.frame())  # or use NULL to clear it completely
    })
  
    # Reset the tableToPrint_html variable if needed
    tableToPrint_html <<- data.frame()  # or set it to a default value
    ranked_drugs_html <<- data.frame()
    diseaseDrugTable <<- data.frame()

    # Reset output$lipMessage and output$unmatched
    output$paramMessage <- renderText({ "" })
    output$lipMessage <- renderText({ "" })  # Clear the lipMessage output
    output$unmatched <- renderText({ "" })    # Clear the unmatched output
    
    # Disable the downloadData button
    toggleState("downloadData", FALSE)  # Set to FALSE to disable
    toggleState("downloadDrugData", FALSE)
    toggleState("downloadDiseaseDrugs", FALSE)
    
    updateSelectizeInput(session, "output_disease", choices = NULL, selected = character(0))

  })
  
  
  observe({
    # Using the input$controller variable multiple times, so saving it as x
    # for convenience.
    
    if (input$enrichMethod=="Gene-set enrichment") {
      x <- input$input_genes2
      if (length(x)>0) {
        y = ""
        for (i in 1:length(x)) {
          y[i] <- gene_db_filtered$external_gene_name[gene_db_filtered$external_gene_name==x[i]]
        }
        # This will change the value of input$inText, based on x
        updateTextAreaInput(session, "input_genes", value = paste(y, "\n", collapse = "", sep = ""))
      }
      onclick("example1", updateTextAreaInput(session, "input_genes", value = paste(gene_example_hptc, collapse = "\n")))
    } else if (input$enrichMethod=="Genes to Diseases") {
      x <- input$input_genes3
      if (length(x)>0) {
        y = ""
        for (i in 1:length(x)) {
          y[i] <- gene_db_filtered$external_gene_name[gene_db_filtered$external_gene_name==x[i]]
        }
        # This will change the value of input$inText, based on x
        updateTextAreaInput(session, "input_genes", value = paste(y, "\n", collapse = "", sep = ""))
      }
      onclick("example2", updateTextAreaInput(session, "input_genes", value = paste("BRCA1","NOD2","PPARG", collapse = "", sep = "\n")))
    } else if (input$enrichMethod=="Diseases to Genes") {
      x <- input$input_genes4
      if (length(x)>0) {
        y = ""
        for (i in 1:length(x)) {
          y[i] <- geneDiseaseAssociationTableGroup$mesh_id[geneDiseaseAssociationTableGroup$mesh_term==x[i]]
        }
        # This will change the value of input$inText, based on x
        updateTextAreaInput(session, "input_genes", value = paste(y, "\n", collapse = "", sep = ""))
      }
      onclick("example3", updateTextAreaInput(session, "input_genes", value = paste("D005234","D007417","D064420", collapse = "", sep = "\n")))
    }
    
  })
  
  observeEvent(input$submit, {

    output$view <- DT::renderDataTable({
      datatable(data.frame())  # or use NULL to clear it completely
    })

    # Hide the "Enrichment Results" title until a new table has been produced
    enrichmentTableReady(FALSE)

    # Hide the "Drugs for Input Diseases" table until a new one has been produced
    diseaseDrugTableReady(FALSE)

    # Hide the "Drug Prioritization table" download until a new one is produced
    drugTableReady(FALSE)

    # Reset the tableToPrint_html variable if needed
    tableToPrint_html <<- data.frame()  # or set it to a default value

    # Reset output$lipMessage and output$unmatched
    output$lipMessage <- renderText({ "" })  # Clear the lipMessage output
    output$unmatched <- renderText({ "" })    # Clear the unmatched output

    input_genes <- input$input_genes
    input_genes <- as.vector(str_split(input_genes, "\n", simplify = TRUE))
    input_genes <- input_genes[input_genes != ""]
    
    updateTabsetPanel(session, inputId = "inTabset", selected = "Enrichment table")
    
    if (input$enrichMethod=="Gene-set enrichment") {

      total_weight <- as.numeric(input$weightRelevance) +
        as.numeric(input$weightRegulatory) +
        as.numeric(input$weightSpecificity) +
        as.numeric(input$weightBinding) +
        as.numeric(input$weightIndication) +
        as.numeric(input$weightDevStage) +
        as.numeric(input$weightTherapeutic) +
        as.numeric(input$weightTargetQuality)
      
      if (total_weight != 100) {
        showNotification(
          paste0("Weights must sum to 100%. Current total: ", total_weight, "%.", "Please check the additional options."),
          type = "error",
          duration = 5
        )
        return()
      }
    
      withProgress(message = 'Running the analysis...', value = 15, min = 0, max = 100, {
        plot_visible(TRUE)
        enrichDisease(inputGenes = input_genes, diseaseGeneTable = geneDiseaseAssociationTable_filtered, diseaseGeneTableGroup = geneDiseaseAssociationTableGroup, minGenes = input$minGenes, minCitations = input$minCitations, fdrCutoff = input$fdr, weightRelevance = input$weightRelevance, weightRegulatory = input$weightRegulatory, weightSpecificity = input$weightSpecificity, weightBinding = input$weightBinding, weightIndication = input$weightIndication, weightDevStage = input$weightDevStage, weightTherapeutic = input$weightTherapeutic, weightTargetQuality = input$weightTargetQuality)
        
        output$paramMessage <- renderText({ 
          HTML(paste("<span style='font-size: 30px;'><strong>Current parameters:</strong></span>", "<br>",
                     "<strong>Minimum Genes:</strong> ", input$minGenes,
                     "<br>", "<strong>Minimum Citations:</strong> ", input$minCitations,
                     "<br>", "<strong>False discovery rate:</strong> ", input$fdr,
                     "<br><br>"
                     ))
        })
        
        output$lipMessage <- renderText({
          geneMatchMessage
        })
        
        if (length(unmatchedGenes)>0) {
          output$unmatched <- renderText({ 
            unmatchedGenes
          })
        }
        
        if (length(matchedGenes)<2){
          shinyjs::alert("Analysis failed: You need at least 2 genes (default parameter) matched with the database. Please check the input and additional options.")
        } else{
          if (isEmpty(associatedDiseasesGroup)) {
            output$errorMessage <- renderText({ 
              paste("ERROR: No disease was associated with citations more than", minCitations, "(minCitations) and genes more than", minGenes, "(minGenes)")
            })
          } else{
            tableToPrint_html <- tableToPrint
            # Add a column with the count of PMIDs (for sorting purposes)
            tableToPrint_html$n_pmid <- sapply(tableToPrint_html$pmid, function(x) length(unlist(strsplit(x, ";"))))
            tableToPrint_html$pmid <- sapply(tableToPrint_html$pmid, generatePubmedLinks)
            tableToPrint_html$disease_mesh_id <- sapply(tableToPrint_html$disease_mesh_id, generateDiseaseIDLinks)
            tableToPrint_html$disease_mesh_term <- sapply(tableToPrint_html$disease_mesh_term, generateDiseaseLinks)
            tableToPrint_html$gene_id <- sapply(tableToPrint_html$gene_id, generateGeneLinks)
            tableToPrint_html$gene_ensembl <- sapply(tableToPrint_html$gene_ensembl, generateGeneEnsemblLinks)
            
            output$view <- DT::renderDataTable({
              datatable(
                tableToPrint_html,
                caption = htmltools::tags$caption(
                  style = 'caption-side: top; text-align: center; font-weight: bold; font-size: 150%;',
                  'Enrichment Table'
                ),
                rownames = FALSE,
                escape = FALSE,
                options = list(
                  scrollX = TRUE,
                  columnDefs = list(
                    # Your existing rules for n_pmid and pmid sorting
                    list(
                      targets = which(names(tableToPrint_html) == "n_pmid") - 1,
                      visible = FALSE
                    ),
                    list(
                      targets = which(names(tableToPrint_html) == "pmid") - 1,
                      orderData = which(names(tableToPrint_html) == "n_pmid") - 1
                    ),
                    
                    # --- FINAL RULE WITH SHOW MORE / SHOW LESS TOGGLE ---
                    list(
                      targets = which(names(tableToPrint_html) %in% c("gene_id", "gene_symbol", "gene_ensembl")) - 1,
                      render = DT::JS(
                        "function(data, type, row, meta) {",
                        "  if (type === 'display') {",
                        "    var items;",
                        "    var separator;",
                        "    if (data.includes('<a')) {",
                        "      items = data.match(/<a [^>]+>.*?<\\/a>/g);",
                        "      separator = ' ';",
                        "    } else {",
                        "      items = data.split(';');",
                        "      separator = '; ';",
                        "    }",
                        "    if (items && items.length > 5) {",
                        "      var id_short = 'short_' + meta.row + '_' + meta.col;",
                        "      var id_full = 'full_' + meta.row + '_' + meta.col;",
                        "      ",
                        "      var short_content = items.slice(0, 5).join(separator);",
                        "      var full_content = items.join(separator);",
                        "      ",
                        "      var html = `",
                        "        <div id='${id_short}'>",
                        "          ${short_content} ... ",
                        "          <a href='#' onclick=\\\"document.getElementById('${id_short}').style.display='none'; document.getElementById('${id_full}').style.display='block'; return false;\\\">",
                        "            (show ${items.length - 5} more)",
                        "          </a>",
                        "        </div>",
                        "        <div id='${id_full}' style='display:none;'>",
                        "          ${full_content}",
                        "          <a href='#' onclick=\\\"document.getElementById('${id_full}').style.display='none'; document.getElementById('${id_short}').style.display='block'; return false;\\\">",
                        "            (show less)",
                        "          </a>",
                        "        </div>",
                        "      `;",
                        "      return html;",
                        "    }",
                        "  }",
                        "  return data;",
                        "}"
                      )
                    )
                  )
                )
              ) %>% formatSignif(columns = c('p_val', 'fdr_bh'), digits = 3)
            }, server = TRUE)

            # A result table exists -> show the "Enrichment Results" title
            enrichmentTableReady(TRUE)

            output$downloadData <- downloadHandler(
              filename = function() {
                paste("gddn_output_enrichment_", format(Sys.time(), "%m%d%Y_%H%M%S"), ".tsv", sep="")
              },
              content = function(file) {
                write.table(tableToPrint, file, sep = "\t", row.names = FALSE)
              }
            )
            
            ranked_drugs_html <- ranked_drugs
            ranked_drugs_html$drug_id <- sapply(ranked_drugs_html$drug_id, generateDrugLinks)
            ranked_drugs_html$gene_targets_in_set <- sapply(ranked_drugs_html$gene_targets_in_set, generateGeneSymbolLinks)
            ranked_drugs_html$all_gene_targets <- sapply(ranked_drugs_html$all_gene_targets, generateGeneSymbolLinks)

            output$viewDrug <- DT::renderDataTable({
              datatable(ranked_drugs_html,
                        rownames = FALSE, 
                        escape = FALSE,
                        options = list(
                          scrollX = TRUE,
                          columnDefs = list(                  
                            list(
                              targets = which(names(ranked_drugs_html) %in% c("gene_targets_in_set", "all_gene_targets", "indication_detail", "warning_classes")) - 1,
                              render = DT::JS(
                                "function(data, type, row, meta) {",
                                "  if (type === 'display') {",
                                "    // SAFETY CHECK: If data is null, NA, or not a string, return it as-is",
                                "    if (!data || typeof data !== 'string') return data;",
                                "    ",
                                "    var items;",
                                "    var separator;",
                                "    if (data.includes('<a')) {",
                                "      items = data.match(/<a [^>]+>.*?<\\/a>/g) || [data];",
                                "      separator = ' ';",
                                "    } else {",
                                "      items = data.split(';');",
                                "      separator = '; ';",
                                "    }",
                                "    ",
                                "    // Changed to > 5 to match your slice(0, 5) math",
                                "    if (items && items.length > 5) {", 
                                "      var id_short = 'short_' + meta.row + '_' + meta.col;",
                                "      var id_full = 'full_' + meta.row + '_' + meta.col;",
                                "      ",
                                "      var short_content = items.slice(0, 5).join(separator);",
                                "      var full_content = items.join(separator);",
                                "      ",
                                "      var html = `",
                                "        <div id='${id_short}'>",
                                "          ${short_content} ... ",
                                "          <a href='#' onclick=\"document.getElementById('${id_short}').style.display='none'; document.getElementById('${id_full}').style.display='block'; return false;\">",
                                "            (show ${items.length - 5} more)",
                                "          </a>",
                                "        </div>",
                                "        <div id='${id_full}' style='display:none;'>",
                                "          ${full_content}",
                                "          <a href='#' onclick=\"document.getElementById('${id_full}').style.display='none'; document.getElementById('${id_short}').style.display='block'; return false;\">",
                                "            (show less)",
                                "          </a>",
                                "        </div>",
                                "      `;",
                                "      return html;",
                                "    }",
                                "  }",
                                "  return data;",
                                "}"
                              )
                            )
                          )
                        )
              ) %>% formatSignif(columns = c('drug_relevance_score', 'drug_regulatory_impact_score', 'drug_specificity_score', 'drug_binding_affinity_score', 'drug_indication_score', 'drug_dev_stage_score', 'drug_priority_score'), digits = 2) %>%
                formatStyle(
                  'best_phase_label',
                  backgroundColor = styleEqual(
                    c("Approved", "Phase III", "Phase II", "Phase I", "Unknown", "Pre-clinical"),
                    c("#d4edda", "#fff3cd", "#ffeeba", "#f8d7da", "#e2e3e5", "#e2e3e5")
                  ),
                  fontWeight = styleEqual("Approved", "bold")
                )
            }, server = TRUE)
            
            output$downloadDrugData <- downloadHandler(
              filename = function() {
                paste("gddn_output_drug_", format(Sys.time(), "%m%d%Y_%H%M%S"), ".tsv", sep="")
              },
              content = function(file) {
                write.table(ranked_drugs, file, sep = "\t", row.names = FALSE)
              }
            )
            
            # The drug prioritization table exists -> offer/enable its download
            drugTableReady(!is.null(ranked_drugs) && nrow(ranked_drugs) > 0)
            toggleState("downloadDrugData", drugTableReady())
            
            output$myPlot <- renderPlot(
              width = function() input$width,
              height = function() input$height,
              res = 96,
              {
                if (!plot_visible()) return(NULL)
                
                disease_cols <- colnames(m)[!colnames(m) %in% 
                                c("gene_name", "entrez_id", "display_label")]
                
                p_upset <<- upset(
                  m,
                  min_size = input$min_size,
                  n_intersections = input$n_intersections,
                  intersect = disease_cols,
                  
                  # Main intersection bars
                  base_annotations = list(
                    'Shared genes' = (
                      intersection_size(
                        bar_number_threshold = 1,
                        fill = "#2B6CB0",
                        color = "#1A4A7A"
                      )
                      + ggfittext::geom_bar_text(
                        mapping = aes(
                          label = gene_name
                        ),
                        min.size = 3,
                        position = 'stack',
                        colour = "white",
                        fontface = "italic",
                        contrast = TRUE,
                        vjust = 1,
                        padding.x = grid::unit(1, "mm"),
                        padding.y = grid::unit(0.5, "mm")
                      )
                      + scale_y_continuous(
                        expand = expansion(mult = c(0, 0.15))
                      )
                      + ylab("Shared genes")
                      + theme(
                        plot.background = element_rect(fill = "white", color = NA),
                        panel.background = element_rect(fill = "white"),
                        panel.grid.major.y = element_line(
                          color = "#E0E0E0", linewidth = 0.3
                        ),
                        panel.grid.minor = element_blank(),
                        panel.grid.major.x = element_blank(),
                        axis.title.y = element_text(
                          size = 12, face = "bold", color = "#333333"
                        ),
                        axis.text.y = element_text(size = 10, color = "#555555")
                      )
                    )
                  ),
                  
                  # Set size bars
                  set_sizes = (
                    upset_set_size(
                      # Blue bars matching the main plot
                      geom = geom_bar(
                        fill = "#4A90C4",
                        color = NA,
                        width = 0.7
                      )
                    )
                    + geom_text(
                      aes(label = after_stat(count)),
                      stat = "count",
                      hjust = -0.2,
                      size = 3,
                      fontface = "bold",
                      color = "#333333"
                    )
                    + scale_y_continuous(
                      expand = expansion(mult = c(0, 0.2))
                    )
                    + theme(
                      panel.background = element_rect(fill = "white"),
                      panel.grid.major.x = element_line(
                        color = "#E0E0E0", linewidth = 0.3
                      ),
                      panel.grid.minor = element_blank(),
                      panel.grid.major.y = element_blank(),
                      axis.title.x = element_text(
                        size = 10, face = "bold", color = "#333333"
                      ),
                      axis.text.x = element_text(size = 9, color = "#555555")
                    )
                  ),
                  
                  # Matrix dot styling
                  matrix = intersection_matrix(
                    geom = geom_point(shape = 16, size = 3),
                    segment = geom_segment(linewidth = 0.8, color = "#2B6CB0")
                  ),
                  
                  # Layout
                  width_ratio = 0.2,
                  height_ratio = 0.35,
                  stripes = c("white", "#F7FAFC"),
                  sort_sets = "descending",
                  sort_intersections = "descending",
                  sort_intersections_by = "cardinality",
                  
                  # Matrix panel theme
                  themes = upset_modify_themes(
                    list(
                      'intersections_matrix' = theme(
                        panel.background = element_rect(fill = "white", color = NA),
                        axis.text.y = element_text(
                          size = 10, face = "bold", color = "#333333"
                        ),
                        panel.grid = element_blank()
                      )
                    )
                  )
                  
                ) &
                  theme(
                    plot.background = element_rect(fill = "white", color = NA),
                    text = element_text(family = "sans", color = "#333333")
                  )
                
                plot(p_upset)
              }
            )
            
            output$downloadPlot1 <- downloadHandler(
              filename = function() {
                paste("outputPlot.pdf")
              },
              content = function(file) {
                
                width_in <- input$width / 92
                height_in <- input$height / 92
                
                ggsave(file, p_upset, width = width_in, height = height_in, units = "in", dpi = 300, device = cairo_pdf)
              }
            )
            
            toggleState("generate", length(meshTerms)>=1)
            updateSelectizeInput(session, "output_disease", choices = meshTerms, server = TRUE, options = list(sortField = NULL))
          }
        }
      })
    } else if (input$enrichMethod=="Genes to Diseases") {
      
      withProgress(message = 'Running the analysis...', value = 15, min = 0, max = 100, {
        associateDisease(inputGenes = input_genes, diseaseGeneTable = geneDiseaseAssociationTable, minCitations=input$minCitations, fdrCutoff = input$fdr)
        
        output$paramMessage <- renderText({ 
          HTML(paste("Current parameters:", "<br>",
                     "Minimum Citations: ", input$minCitations, "<br>",
                     "False discovery rate: ", input$fdr))
        })
        
        output$lipMessage <- renderText({ 
          geneMatchMessage
        })
        if (length(unmatchedGenes)>0) {
          output$unmatched <- renderText({ 
            unmatchedGenes
          })
        }
        
        if (length(matchedGenes)<1){
          shinyjs::alert("Analysis failed: You need at least 1 gene (default parameter) matched with the database. Please check the input and additional options.")
        } else{
          if (isEmpty(associatedDiseasesGroup)) {
            output$errorMessage <- renderText({ 
              paste("ERROR: No disease was associated with citations more than", minCitations, "(minCitations)")
            })
          } else{
            tableToPrint_html <- tableToPrint
            # Add a column with the count of PMIDs (for sorting purposes)
            tableToPrint_html$n_pmid <- sapply(tableToPrint_html$pmid, function(x) length(unlist(strsplit(x, ";"))))
            tableToPrint_html$pmid <- sapply(tableToPrint_html$pmid, generatePubmedLinks)
            tableToPrint_html$disease_mesh_id <- sapply(tableToPrint_html$disease_mesh_id, generateDiseaseIDLinks)
            tableToPrint_html$disease_mesh_term <- sapply(tableToPrint_html$disease_mesh_term, generateDiseaseLinks)
            tableToPrint_html$gene_id <- sapply(tableToPrint_html$gene_id, generateGeneLinks)
            tableToPrint_html$gene_ensembl <- sapply(tableToPrint_html$gene_ensembl, generateGeneEnsemblLinks)
            output$view <- DT::renderDataTable({
              datatable(tableToPrint_html,
                        rownames = F, 
                        escape = FALSE, 
                        options = list(
                          scrollX = TRUE,
                          columnDefs = list(
                            list(targets = which(names(tableToPrint_html) == "n_pmid") - 1, visible = FALSE),
                            list(targets = which(names(tableToPrint_html) == "pmid") - 1, orderData = which(names(tableToPrint_html) == "n_pmid") - 1)
                          ))) %>% formatSignif(columns = c('p_val', 'fdr_bh'), digits = 3)
            }, server = TRUE)
            # A result table exists -> show the "Enrichment Results" title
            enrichmentTableReady(TRUE)
            output$downloadData <- downloadHandler(
              filename = function() {
                paste("gddn_output_enrichment_", format(Sys.time(), "%m%d%Y_%H%M%S"), ".tsv", sep="")
              },
              content = function(file) {
                write.table(tableToPrint, file, sep = "\t", row.names = FALSE)
              }
            )
          }
        }
      })
    } else if (input$enrichMethod=="Diseases to Genes") {

      withProgress(message = 'Running the analysis...', value = 15, min = 0, max = 100, {
        associateGenes(inputDiseases = input_genes, diseaseGeneTable = geneDiseaseAssociationTable, minCitations = input$minCitations, fdrCutoff = input$fdr)

        output$paramMessage <- renderText({
          HTML(paste("Current parameters:", "<br>",
                     "Minimum Citations: ", input$minCitations, "<br>",
                     "False discovery rate: ", input$fdr))
        })

        output$lipMessage <- renderText({
          diseaseMatchMessage
        })

        if (!is.null(unmatchedDiseases)) {
          output$unmatched <- renderText({
            unmatchedDiseases
          })
        }

        if (!is.null(matchedDiseases) && length(matchedDiseases) < 1){
          shinyjs::alert("Analysis failed: You need at least 1 diseases (default parameter) matched with the database. Please check the input and additional options.")
        } else{
          if (is.null(newDF) || isEmpty(newDF)) {
            output$errorMessage <- renderText({
              paste("ERROR: No gene was associated with citations more than", minCitations, "(minCitations)")
            })
          } else{
            tableToPrint_html <- tableToPrint
            # Add a column with the count of PMIDs (for sorting purposes)
            tableToPrint_html$n_pmid <- sapply(tableToPrint_html$pmid, function(x) length(unlist(strsplit(x, ";"))))
            tableToPrint_html$pmid <- sapply(tableToPrint_html$pmid, generatePubmedLinks)
            tableToPrint_html$disease_mesh_id <- sapply(tableToPrint_html$disease_mesh_id, generateDiseaseIDLinks)
            tableToPrint_html$disease_mesh_term <- sapply(tableToPrint_html$disease_mesh_term, generateDiseaseLinks)
            tableToPrint_html$gene_id <- sapply(tableToPrint_html$gene_id, generateGeneLinks)
            tableToPrint_html$gene_ensembl <- sapply(tableToPrint_html$gene_ensembl, generateGeneEnsemblLinks)
            # Show the "Drugs for Input Diseases" table (and its download button)
            # only when the table actually contains rows
            diseaseDrugTableReady(
              exists("diseaseDrugTable") &&
                !is.null(diseaseDrugTable) &&
                nrow(diseaseDrugTable) > 0
            )
            toggleState("downloadDiseaseDrugs", diseaseDrugTableReady())

# Disease-Drug Table
output$diseaseDrugTableOutput <- DT::renderDataTable({
  req(diseaseDrugTable)
  req(nrow(diseaseDrugTable) > 0)
  
  datatable(
    diseaseDrugTable,
    rownames = FALSE,
    escape = FALSE,
    options = list(
      pageLength = 10,
      dom = 'ftp',
      scrollX = TRUE,
      columnDefs = list(
        list(
          targets = which(colnames(diseaseDrugTable) == "drugs") - 1,
          render = JS(
            "function(data, type, row) {
               if (type === 'display' && data && data.length > 100) {
                 return '<span title=\"' + data + '\">' + 
                        data.substr(0, 100) + '...</span>';
               }
               return data;
             }"
          )
        )
      )
    )
  ) %>%
    formatStyle(
      'phase',
      backgroundColor = styleEqual(
        c("Approved", "Phase III", "Phase II", "Phase I", "Unknown", "Pre-clinical"),
        c("#d4edda", "#fff3cd", "#ffeeba", "#f8d7da", "#e2e3e5", "#e2e3e5")
      ),
      fontWeight = styleEqual("Approved", "bold")
    )
}, server = TRUE)

# Disease-Drug table download (plain text, no HTML links)
output$downloadDiseaseDrugs <- downloadHandler(
  filename = function() {
    paste("gddn_output_disease_drug_", format(Sys.time(), "%m%d%Y_%H%M%S"), ".tsv", sep="")
  },
  content = function(file) {
    write.table(diseaseDrugTable, file, sep = "\t", row.names = FALSE)
  }
)

# Gene Enrichment Table
output$view <- DT::renderDataTable({
  datatable(
    tableToPrint_html,
    rownames = FALSE,
    escape = FALSE,
    options = list(
      scrollX = TRUE,
      columnDefs = list(
        # Hidden n_pmid column for sorting
        list(
          targets = which(names(tableToPrint_html) == "n_pmid") - 1,
          visible = FALSE
        ),
        # Sort pmid column by n_pmid
        list(
          targets = which(names(tableToPrint_html) == "pmid") - 1,
          orderData = which(names(tableToPrint_html) == "n_pmid") - 1
        ),
        # Truncate gene_target_drug with tooltip
        list(
          targets = which(names(tableToPrint_html) == "gene_target_drug") - 1,
          render = JS(
            "function(data, type, row) {
               if (type === 'display' && data && data.length > 80) {
                 return '<span title=\"' + data + '\">' + 
                        data.substr(0, 80) + '...</span>';
               }
               return data;
             }"
          )
        )
      )
    )
  ) %>%
    formatSignif(columns = c('p_val', 'fdr_bh'), digits = 3)
}, server = TRUE)
            # A result table exists -> show the "Enrichment Results" title
            enrichmentTableReady(TRUE)
            
            # Enrichment table download for this analysis
            output$downloadData <- downloadHandler(
              filename = function() {
                paste("gddn_output_enrichment_", format(Sys.time(), "%m%d%Y_%H%M%S"), ".tsv", sep="")
              },
              content = function(file) {
                write.table(tableToPrint, file, sep = "\t", row.names = FALSE)
              }
            )
          }
        }
      })

    }
  })
  observeEvent(input$generate, {
    selectedMesh <<- input$output_disease
    
    withProgress(message = 'Generating the drug network...', value = 15, min = 0, max = 100, {
      generateDrugNetwork(geneDb = gene_db, drugGene = drug_gene, drugDisease = drug_disease, disease_gene = tableToPrint, disease = input$output_disease)
      
      output$drug_network_plot <- renderVisNetwork(drugNetworkPlotTest)
    })
    })
})