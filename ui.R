version_info <- paste0("v3.0 | November 16, 2026")

analysisType <- c("Gene-set enrichment", "Genes to Diseases", "Diseases to Genes")

#### Shiny app #####

ui <- shinyUI(fluidPage(
  
  useShinyjs(),
  
  
  fluidPage(theme = shinytheme("sandstone")),
  
  use_waiter(),                         # include waiter
  # Show animated loader on page load
  waiter_show_on_load(
    html = tagList(
      spin_wobblebar(),
      h4("Loading GeneSetDiseaseDrugNetwork…",
         style = "color: #2c3e50; font-weight: bold;") # 👈 change text color here
    ),
    color = "#f8f9fa"
  ),
  
  tags$style(HTML("
    
    /* Increase overall font size */
    body {
      font-size: 22px;  /* Change this value as needed */
    }
    
    /* Increase heading sizes */
    h1, h2, h3, h4 {
      font-size: 1.5em;  /* Adjust headings */
    }
    
    h5, h6 {
      font-size: 1.0em;  /* Adjust headings */
    }
    
    /* Increase tab label font size */
    .nav-tabs > li > a, .nav-pills > li > a {
      font-size: 22px !important;  /* Adjust as needed */
      padding: 12px 20px;  /* Improves spacing */
    }
    
    #.nav-tabs > li.active > a, 
    #.nav-tabs > li.active > a:focus, 
    #.nav-tabs > li.active > a:hover {
    #  font-size: 18px !important;
    #}
    
    /* Increase navbar font size (if using navbarPage) */
    .navbar-default {
      font-size: 22px;
    }
  ")),
  
  navbarPage(
    title = div(
      "GeneSetDiseaseDrugNetwork",
      # Add a div for the version info, floated to the right
      div(
        version_info,
        style = "float: right; 
                 font-size: 14px; 
                 padding: 16px 0px 16px 15px; 
                 color: #7f8c8d;" # A subtle color
      )
    ),
    theme = "styles.css"
  ), 
  
  sidebarLayout(
    sidebarPanel(
      
      h4("Select analysis type:") %>%
        helper(icon = "info-circle",
               colour = "orange",
               type = "markdown",
               content = "GDDN-Help"),
      
      radioButtons("enrichMethod",
                   label = "",
                   #label = h3("Select normalization method:"),
                   choiceNames = list(p("Gene-set enrichment", a(id = "example1", "(example)")), p("Genes to Diseases", a(id = "example2", "(example)")), p("Diseases to Genes", a(id = "example3", "(example)"))),
                   choiceValues = list("Gene-set enrichment", "Genes to Diseases", "Diseases to Genes"),
                   selected = "Gene-set enrichment"),
      
      
        #selectInput("input_genes2", "Or select genes from the list. Start typing the human gene symbol and then select from the drop-down list:", gene_symbol[!is.na(gene_symbol)], multiple = TRUE),
      
      h4("Input"),
      h5("Option 1:"),

      conditionalPanel(
        condition = "input.enrichMethod=='Gene-set enrichment'",
        selectizeInput("input_genes2", 
                       "Select genes from the list. Start typing the human gene symbol and then select from the drop-down list:", 
                       choices = NULL, 
                       multiple = TRUE)
      ),
      
      conditionalPanel(
        condition = "input.enrichMethod=='Genes to Diseases'",
        selectizeInput("input_genes3", 
                       "Select genes from the list. Start typing the human gene symbol and then select from the drop-down list:", 
                       choices = NULL, 
                       multiple = TRUE)
      ),
      
      conditionalPanel(
        condition = "input.enrichMethod=='Diseases to Genes'",
        selectizeInput("input_genes4", 
                       "Select diseases from the list. Start typing the disease term and then select from the drop-down list:", 
                       choices = NULL, 
                       multiple = TRUE)
      ),
      
      h5("Option 2:"),
      h5("Or paste a list of human/mouse genes or human diseases:"),
      h5("(one entry per line and please only enter ", a('ENTREZ Gene IDs', href='https://www.ncbi.nlm.nih.gov/gene/', target='_blank'), "or", a('Gene SYMBOLS', href='https://www.genenames.org/', target='_blank'), "for genes or ", a('MeSH Unique IDs', href='https://meshb.nlm.nih.gov/search', target='_blank'), "for diseases)"),
      
      textAreaInput("input_genes", label = "", rows = 5),

      #h4("Additional options:"),
      #numericInput("minCitations", "Minimum number of disease-related citations for a lipid or lipid-related citations for a disease (min=2):", value = 5, min = 2),
      #numericInput("minLipids", "For a Lipid-set association, minimum number of lipids significantly associated with a disease:", value = 2, min = 2),
      #numericInput("fdr", "False Discovery Rate (FDR) cutoff:", value = 0.05, min = 0, max = 0.1, step = 0.005),
      
      a(id = "toggleAdvanced", "Additional options:"),
      hidden(
        div(id = "advanced",
            tags$div(style = "margin-top: 12px; margin-bottom: 10px;",
              tags$strong("Gene-disease association settings")),
            div(
                class = "form-group shiny-input-container",
                tags$label(
                  `for` = "minGenes",
                  style = "font-weight: normal;",
                  HTML("Minimum number of genes from the input geneset to be associated with a disease <b>(min=2, default=2)</b> (<u>applicable only to the <b>Gene-set enrichment analysis</b>)</u>:")
                ),
                numericInput("minGenes", NULL, value = 2, min = 2)
              ),

              div(
                class = "form-group shiny-input-container",
                tags$label(
                  `for` = "minCitations",
                  style = "font-weight: normal;",
                  HTML("Minimum number of citations confirming gene-disease association <b>(min=2, default=5)</b>:")
                ),
                numericInput("minCitations", NULL, value = 5, min = 2)
              ),

              div(
                class = "form-group shiny-input-container",
                tags$label(
                  `for` = "fdr",
                  style = "font-weight: normal;",
                  HTML("False Discovery Rate (FDR) cutoff <b>(default=0.05)</b>:")
                ),
                numericInput("fdr", NULL, value = 0.05, min = 0, max = 1, step = 0.005)
              ),
            conditionalPanel(
              condition = "input.enrichMethod=='Gene-set enrichment'",
              tags$div(style = "margin-top: 12px; margin-bottom: 10px;",
                tags$strong("Drug prioritization settings")),
              div(
                class = "form-group shiny-input-container",
                tags$label(
                  `for` = "weightRelevance",
                  style = "font-weight: normal;",
                  HTML("Percentage weight applied to the <b><u>target relevance score</u></b>, measuring how many of the user's input genes are targeted by a drug. <b>(default=20%)</b>:")
                ),
                numericInput("weightRelevance", NULL, value = 20, min = 0, max = 100)
              ),

              div(
                class = "form-group shiny-input-container",
                tags$label(
                  `for` = "weightRegulatory",
                  style = "font-weight: normal;",
                  HTML("Percentage weight applied to the <b><u>drug regulatory target score</u></b>, a binary bonus for drugs hitting regulatory genes (kinases, transcription factors, receptors). <b>(default=5%)</b>:")
                ),
                numericInput("weightRegulatory", NULL, value = 5, min = 0, max = 100)
              ),

              div(
                class = "form-group shiny-input-container",
                tags$label(
                  `for` = "weightSpecificity",
                  style = "font-weight: normal;",
                  HTML("Percentage weight applied to the <b><u>drug target specificity score</u></b>, favoring drugs with fewer total targets. <b>(default=15%)</b>:")
                ),
                numericInput("weightSpecificity", NULL, value = 15, min = 0, max = 100)
              ),

              div(
                class = "form-group shiny-input-container",
                tags$label(
                  `for` = "weightBinding",
                  style = "font-weight: normal;",
                  HTML("Percentage weight applied to the <b><u>drug binding affinity score (pChEMBL)</u> (default=5%)</b>:")
                ),
                numericInput("weightBinding", NULL, value = 5, min = 0, max = 100)
              ),

              div(
                class = "form-group shiny-input-container",
                tags$label(
                  `for` = "weightIndication",
                  style = "font-weight: normal;",
                  HTML("Percentage weight applied to the <b><u>indication phase score</u></b>, reflecting the highest clinical trial phase achieved for the enriched diseases. <b>(default=10%)</b>:")
                ),
                numericInput("weightIndication", NULL, value = 10, min = 0, max = 100)
              ),

              div(
                class = "form-group shiny-input-container",
                tags$label(
                  `for` = "weightDevStage",
                  style = "font-weight: normal;",
                  HTML("Percentage weight applied to the <b><u>drug development stage score</u></b>, based on the overall regulatory approval status (Approved > Phase III > Phase II > Phase I > Pre-clinical). <b>(default=10%)</b>:")
                ),
                numericInput("weightDevStage", NULL, value = 10, min = 0, max = 100)
              ),

              div(
                class = "form-group shiny-input-container",
                tags$label(
                  `for` = "weightTherapeutic",
                  style = "font-weight: normal;",
                  HTML("Percentage weight applied to the <b><u>therapeutic class relevance score</u></b>, indicating whether the drug belongs to an ATC therapeutic class relevant to the enriched diseases (e.g. antineoplastics for cancer). <b>(default=20%)</b>:")
                ),
                numericInput("weightTherapeutic", NULL, value = 20, min = 0, max = 100)
              ),

              div(
                class = "form-group shiny-input-container",
                tags$label(
                  `for` = "weightTargetQuality",
                  style = "font-weight: normal;",
                  HTML("Percentage weight applied to the <b><u>target quality score</u></b>, penalizing drugs whose matched gene targets are hit by many other drugs (promiscuous targets). <b>(default=15%)</b>:")
                ),
                numericInput("weightTargetQuality", NULL, value = 15, min = 0, max = 100)
              ),
            )
        ), br(),
        tags$div(
          style = "margin-top: 10px; padding: 10px; border: 1px solid #ddd; border-radius: 5px;",
          textOutput("weightSumWarning")
        ), br()
      ),
      
      p(""),
      
      actionButton("submit", "Run analysis"),
      actionButton("reset", "Reset")
      
    ),
    mainPanel(
      
      tabsetPanel(type = "tabs", id = "inTabset",
                  tabPanel("Enrichment table",
                    fluidRow(
                      column(10,
                        htmlOutput("paramMessage"),
                        textOutput("lipMessage"),
                        tags$br(),
                        textOutput("unmatched"),
                        textOutput("errorMessage"),
                        tags$br(),
                        
                        # ============================================
                        # Gene Enrichment Table (main table, always)
                        # Title is only shown when there are results
                        # (hidden initially, after Reset and while an
                        # analysis is running / fails)
                        # ============================================
                        conditionalPanel(
                          condition = "output.hasEnrichmentTable",
                          tags$h4(
                            icon("dna"),
                            "Enrichment Results",
                            style = "color: #333333; margin-bottom: 10px;"
                          )
                        ),
                        DTOutput('view')
                      )
                    )
                  ),
                  tabPanel("Enrichment plot", value="plotTab", id="plotTab",
                           conditionalPanel(
                             condition = "input.enrichMethod=='Gene-set enrichment'",
                             sliderInput("height", "height", min = 100, max = 3000, value = 1000),
                             sliderInput("width", "width", min = 100, max = 3000, value = 1500),
                             sliderInput("min_size", "min_size (Minimum number of genes in an intersection)", min = 1, max = 50, value = 1),
                             sliderInput("n_intersections", "n_intersections (Number of gene intersections to be displayed)", min = 2, max = 20, value = 10),
                             #plotlyOutput("myPlot"),
                             plotOutput("myPlot", width = 2000, height = 1000),
                             downloadButton("downloadPlot1", "Download the plot as a PDF file"))
                  ),
                  
                  tabPanel("Drug Prioritization", value="drugTab", id="drugTab",
                           conditionalPanel(
                             condition = "input.enrichMethod=='Gene-set enrichment' || input.enrichMethod=='Diseases to Genes'",
                             fluidRow(
                               
                               column(10,
                                      # ============================================
                                      # Disease-Drug Table (only for disease input,
                                      # i.e. the "Diseases to Genes" analysis)
                                      # ============================================
                                      conditionalPanel(
                                        condition = "output.hasDiseaseDrugTable",
                                        tags$div(
                                          style = "margin-bottom: 20px;",
                                          tags$h4(
                                            icon("pills"),
                                            "Drugs for Input Diseases",
                                            style = "color: #2B6CB0; margin-bottom: 10px;"
                                          ),
                                          DTOutput('diseaseDrugTableOutput'),
                                          tags$hr(
                                            style = "border-top: 2px solid #E0E0E0; margin: 20px 0;"
                                          )
                                        )
                                      ),
                                      
                                      # ============================================
                                      # Drug Prioritization Table
                                      # (only for the "Gene-set enrichment" analysis)
                                      # ============================================
                                      conditionalPanel(
                                        condition = "input.enrichMethod=='Gene-set enrichment'",
                                        DTOutput('viewDrug')
                                      )
                               )
                             ))
                           ),
                  
                  tabPanel("Drug Network", value="drugNet", id="drugNet",
                           conditionalPanel(
                             condition = "input.enrichMethod=='Gene-set enrichment'",
                             selectizeInput("output_disease", 
                                            label = "Select a specific disease from the drop-down list and click 'Generate':", 
                                            choices = NULL, 
                                            multiple = FALSE,
                                            width = "800px"),
                             actionButton("generate", "Generate"),
                             br(), br(),
                             visNetworkOutput("drug_network_plot", width = "100%", height = "1000px"))
                  ),
                  
                  tabPanel("Download",
                           # Each button is only offered when the corresponding
                           # table exists for the CURRENT analysis, so a previous
                           # run's table (or an error page) can never be downloaded
                           conditionalPanel(
                             condition = "output.hasEnrichmentTable",
                             downloadButton("downloadData", "Enrichment table")
                           ),
                           conditionalPanel(
                             condition = "output.hasDrugPrioritizationTable",
                             downloadButton("downloadDrugData", "Drug Prioritization table")
                           ),
                           # Disease-Drug download (only for "Diseases to Genes")
                           conditionalPanel(
                             condition = "output.hasDiseaseDrugTable",
                             downloadButton("downloadDiseaseDrugs", "Disease-Drug table")
                           )
      ),
                  tabPanel("Documentation", fluidPage(includeMarkdown("./helpfiles/GDDN-Documentation.md"))),
                  tabPanel("Version Info", fluidPage(includeMarkdown("./helpfiles/GDDN-Version-Info.md"))),
                  tabPanel("Impressum and privacy", fluidPage(includeMarkdown("./helpfiles/GDDN-Dataprotection.md")))
      )
    )
  )
))