suppressPackageStartupMessages({
  library(shiny)
  library(shinyjs)
  library(shinyhelper)
  library(shinythemes)
  library(markdown)
  library(DT)
  library(tidyverse)
  library(data.table)
  library(plotly)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(ComplexUpset)
  library(ggfittext)
  library(igraph)
  library(visNetwork)
  library(networkD3)
  library(qs2)
  library(scales)
  library(waiter)
})

# Load gene database
gene_db <- qs_read("./datafiles/07_GeneSet2Disease-Gene-Dababase.qs")

# Load pre-compuated gene-disease association table
geneDiseaseAssociationTable <- qs_read("./datafiles/23_DiseaseGeneAssociationTableUnfiltered_HsMm_SYMBOL_Ortho_FINAL_FDR.qs")

# Load ChEMBL data
chembl_data <- qs_read("./datafiles/chembl_37_open_drug_database.qs")
list2env(chembl_data, envir = .GlobalEnv)
rm(chembl_data)

disease_atc_relevance <- list(
  
  # --- NEOPLASMS ---
  "neoplasm" = c(
    "L01",  # Antineoplastic agents
    "L02",  # Endocrine therapy (cancer)
    "L03",  # Immunostimulants
    "L04",  # Immunosuppressants
    "V10"   # Therapeutic radiopharmaceuticals
  ),
  
  # --- INFECTIONS ---
  "bacterial" = c(
    "J01",  # Antibacterials for systemic use
    "J04",  # Antimycobacterials
    "D06",  # Antibiotics for dermatological use
    "A07A"  # Intestinal anti-infectives
  ),
  "viral" = c(
    "J05",  # Antivirals for systemic use
    "D06B"  # Chemotherapeutics for topical use
  ),
  "fungal" = c(
    "J02",  # Antimycotics for systemic use
    "D01"   # Antifungals for dermatological use
  ),
  "parasitic" = c(
    "P01",  # Antiprotozoals
    "P02",  # Anthelmintics
    "P03"   # Ectoparasiticides
  ),
  
  # --- CARDIOVASCULAR ---
  "cardiovascular" = c(
    "C01",  # Cardiac therapy
    "C02",  # Antihypertensives
    "C03",  # Diuretics
    "C04",  # Peripheral vasodilators
    "C05",  # Vasoprotectives
    "C07",  # Beta blocking agents
    "C08",  # Calcium channel blockers
    "C09",  # Agents acting on renin-angiotensin system
    "C10",  # Lipid modifying agents
    "B01"   # Antithrombotic agents
  ),
  
  # --- NERVOUS SYSTEM ---
  "neurological" = c(
    "N01",  # Anesthetics
    "N02",  # Analgesics
    "N03",  # Antiepileptics
    "N04",  # Anti-parkinson drugs
    "N05",  # Psycholeptics
    "N06",  # Psychoanaleptics
    "N07"   # Other nervous system drugs
  ),
  
  # --- PSYCHIATRIC ---
  "psychiatric" = c(
    "N05A", # Antipsychotics
    "N05B", # Anxiolytics
    "N05C", # Hypnotics and sedatives
    "N06A", # Antidepressants
    "N06B", # Psychostimulants (ADHD)
    "N06D", # Anti-dementia drugs
    "N07B"  # Drugs used in addictive disorders
  ),
  
  # --- RESPIRATORY ---
  "respiratory" = c(
    "R01",  # Nasal preparations
    "R02",  # Throat preparations
    "R03",  # Drugs for obstructive airway diseases
    "R05",  # Cough and cold preparations
    "R06",  # Antihistamines for systemic use
    "R07"   # Other respiratory system products
  ),
  
  # --- DIGESTIVE / GASTROINTESTINAL ---
  "digestive" = c(
    "A01",  # Stomatological preparations
    "A02",  # Drugs for acid related disorders
    "A03",  # Drugs for functional GI disorders
    "A04",  # Antiemetics and antinauseants
    "A05",  # Bile and liver therapy
    "A06",  # Drugs for constipation
    "A07",  # Antidiarrheals, intestinal anti-inflammatory
    "A09",  # Digestives, incl. enzymes
    "A16"   # Other alimentary tract products
  ),
  
  # --- HEPATIC / LIVER ---
  "hepatic" = c(
    "A05",  # Bile and liver therapy
    "J05",  # Antivirals (hepatitis)
    "L01",  # Antineoplastic (liver cancer)
    "L04",  # Immunosuppressants (autoimmune hepatitis)
    "V03AB" # Antidotes
  ),
  
  # --- METABOLIC / ENDOCRINE ---
  "metabolic" = c(
    "A10",  # Drugs used in diabetes
    "A16",  # Other alimentary tract (enzyme replacement)
    "C10",  # Lipid modifying agents
    "H01",  # Pituitary and hypothalamic hormones
    "H02",  # Corticosteroids for systemic use
    "H03",  # Thyroid therapy
    "H04",  # Pancreatic hormones
    "H05",  # Calcium homeostasis
    "V03AH" # Drugs for hyperkalaemia
  ),
  
  # --- MUSCULOSKELETAL ---
  "musculoskeletal" = c(
    "M01",  # Anti-inflammatory and antirheumatic
    "M02",  # Topical products for joint/muscular pain
    "M03",  # Muscle relaxants
    "M04",  # Antigout preparations
    "M05",  # Drugs for bone diseases
    "M09"   # Other musculo-skeletal drugs
  ),
  
  # --- AUTOIMMUNE / IMMUNE ---
  "immune" = c(
    "L04",  # Immunosuppressants
    "L03",  # Immunostimulants
    "M01",  # Anti-inflammatory
    "H02",  # Corticosteroids
    "A07E"  # Intestinal anti-inflammatory (IBD)
  ),
  
  # --- DERMATOLOGICAL ---
  "dermatological" = c(
    "D01",  # Antifungals for dermatological use
    "D02",  # Emollients and protectives
    "D03",  # Preparations for wounds and ulcers
    "D04",  # Antipruritics
    "D05",  # Antipsoriatics
    "D06",  # Antibiotics and chemotherapeutics (topical)
    "D07",  # Corticosteroids, dermatological
    "D08",  # Antiseptics and disinfectants
    "D10",  # Anti-acne preparations
    "D11"   # Other dermatological preparations
  ),
  
  # --- HEMATOLOGICAL ---
  "hematological" = c(
    "B01",  # Antithrombotic agents
    "B02",  # Antihemorrhagics
    "B03",  # Antianemic preparations
    "B05",  # Blood substitutes and perfusion solutions
    "B06",  # Other hematological agents
    "L01",  # Antineoplastic (leukemia, lymphoma)
    "L03",  # Immunostimulants
    "L04"   # Immunosuppressants
  ),
  
  # --- RENAL / UROGENITAL ---
  "renal" = c(
    "C03",  # Diuretics
    "C09",  # RAS agents (renal protection)
    "G04",  # Urologicals
    "V03AE" # Drugs for hyperkalaemia/hyperphosphatemia
  ),
  "urogenital" = c(
    "G01",  # Gynecological antiinfectives
    "G02",  # Other gynecologicals
    "G03",  # Sex hormones
    "G04"   # Urologicals
  ),
  
  # --- OPHTHALMOLOGICAL ---
  "ophthalmological" = c(
    "S01",  # Ophthalmologicals
    "S03"   # Ophthalmological and otological preparations
  ),
  
  # --- OTOLOGICAL ---
  "otological" = c(
    "S02",  # Otologicals
    "S03"   # Ophthalmological and otological preparations
  ),
  
  # --- PAIN ---
  "pain" = c(
    "N02",  # Analgesics
    "M01",  # Anti-inflammatory and antirheumatic
    "M02",  # Topical for joint/muscular pain
    "N01B"  # Local anesthetics
  ),
  
  # --- TRANSPLANT ---
  "transplant" = c(
    "L04",  # Immunosuppressants
    "J01",  # Antibacterials (prophylaxis)
    "J02",  # Antimycotics (prophylaxis)
    "J05"   # Antivirals (prophylaxis)
  ),
  
  # --- GENETIC / RARE ---
  "genetic" = c(
    "A16",  # Other alimentary (enzyme replacement)
    "L01",  # Gene therapy
    "L04",  # Immunomodulators
    "V03"   # All other therapeutic products
  ),
  
  # --- DEFAULT: no filtering ---
  "default" = NULL
)

# Map MeSH tree numbers to disease categories
# MeSH IDs starting with C04 = Neoplasms, etc.
get_disease_category <- function(mesh_ids, mesh_headings) {
  categories <- character(0)
  all_names <- tolower(paste(mesh_headings, collapse = " "))
  
  # --- Neoplasms ---
  if (grepl(paste(
    "neoplas", "carcinom", "tumor", "tumour", "cancer",
    "lymphoma", "leukemia", "leukaemia", "melanoma",
    "glioma", "sarcoma", "blastoma", "myeloma",
    "adenoma", "mesothelioma", "metast",
    sep = "|"), all_names)) {
    categories <- c(categories, "neoplasm")
  }
  
  # --- Infections ---
  if (grepl("bacteri|streptococc|staphylococc|tuberculosis|sepsis|abscess|pneumonia", 
            all_names)) {
    categories <- c(categories, "bacterial")
  }
  if (grepl("virus|viral|hepatitis|hiv|herpes|influenza|covid|sars|dengue|ebola", 
            all_names)) {
    categories <- c(categories, "viral")
  }
  if (grepl("fung|mycosis|aspergill|candid", all_names)) {
    categories <- c(categories, "fungal")
  }
  if (grepl("parasit|malaria|leishman|trypanosom|helminth|schistosom", 
            all_names)) {
    categories <- c(categories, "parasitic")
  }
  
  # --- Cardiovascular ---
  if (grepl(paste(
    "heart", "cardiac", "coronary", "vascular", "hypertens",
    "atheroscl", "arrhythm", "ischemi", "infarct",
    "stroke", "aneurysm", "thrombos", "embolism",
    "cardiomyopath", "angina", "aort",
    sep = "|"), all_names)) {
    categories <- c(categories, "cardiovascular")
  }
  
  # --- Neurological ---
  if (grepl(paste(
    "neural", "brain", "neuro", "epilep", "parkinson",
    "alzheimer", "dement", "multiple sclerosis",
    "neuropath", "encephalit", "meningit", "seizure",
    "cerebr", "spinal cord", "huntington", "ataxia",
    sep = "|"), all_names)) {
    categories <- c(categories, "neurological")
  }
  
  # --- Psychiatric ---
  if (grepl(paste(
    "depress", "anxiety", "schizophren", "bipolar",
    "psychos", "psychot", "autis", "adhd",
    "obsessive", "panic", "phobia", "ptsd",
    "addiction", "substance", "alcohol",
    sep = "|"), all_names)) {
    categories <- c(categories, "psychiatric")
  }
  
  # --- Respiratory ---
  if (grepl(paste(
    "pulmonary", "respiratory", "asthma", "copd",
    "bronchi", "pneumon", "lung fibrosis",
    "cystic fibrosis", "emphysema", "pleur",
    sep = "|"), all_names)) {
    categories <- c(categories, "respiratory")
  }
  
  # --- Digestive / GI ---
  if (grepl(paste(
    "gastri", "intestin", "colon", "bowel", "crohn",
    "colitis", "celiac", "esophag", "pancreati",
    "gastroenter", "dyspepsia", "ulcer",
    "irritable bowel",
    sep = "|"), all_names)) {
    categories <- c(categories, "digestive")
  }
  
  # --- Hepatic / Liver ---
  if (grepl(paste(
    "liver", "hepat", "cirrho", "fatty liver",
    "biliary", "cholang", "jaundice",
    sep = "|"), all_names)) {
    categories <- c(categories, "hepatic")
  }
  
  # --- Metabolic / Endocrine ---
  if (grepl(paste(
    "diabet", "metabol", "obes", "lipid", "cholesterol",
    "thyroid", "adrenal", "pituitary", "insulin",
    "hyperglycem", "dyslipid", "gout",
    "osteopor", "paget",
    sep = "|"), all_names)) {
    categories <- c(categories, "metabolic")
  }
  
  # --- Musculoskeletal ---
  if (grepl(paste(
    "arthrit", "osteoarth", "rheumat", "musculoskelet",
    "bone", "fracture", "fibromyalg", "myosit",
    "tendin", "spondyl", "lupus",
    sep = "|"), all_names)) {
    categories <- c(categories, "musculoskeletal")
  }
  
  # --- Autoimmune / Immune ---
  if (grepl(paste(
    "autoimmun", "lupus", "rheumatoid", "sclerosis",
    "psoria", "crohn", "immunodeficien",
    "sjogren", "vasculit", "sarcoidosis",
    "allerg", "anaphyla", "hypersensit",
    sep = "|"), all_names)) {
    categories <- c(categories, "immune")
  }
  
  # --- Dermatological ---
  if (grepl(paste(
    "skin", "dermat", "eczema", "psoria", "acne",
    "urticaria", "wound", "burn", "alopecia",
    "vitiligo", "pemphig",
    sep = "|"), all_names)) {
    categories <- c(categories, "dermatological")
  }
  
  # --- Hematological ---
  if (grepl(paste(
    "anemia", "anaemia", "hemolyti", "thrombocytop",
    "coagulat", "bleeding", "hemophilia",
    "polycythemia", "myelodysplast", "neutropeni",
    "pancytopeni",
    sep = "|"), all_names)) {
    categories <- c(categories, "hematological")
  }
  
  # --- Renal ---
  if (grepl(paste(
    "renal", "kidney", "nephri", "nephrot",
    "glomerul", "dialysis", "uremia",
    sep = "|"), all_names)) {
    categories <- c(categories, "renal")
  }
  
  # --- Urogenital ---
  if (grepl(paste(
    "urinar", "bladder", "prostat", "uterine",
    "ovarian", "endometri", "cervical",
    "infertil", "erectile",
    sep = "|"), all_names)) {
    categories <- c(categories, "urogenital")
  }
  
  # --- Ophthalmological ---
  if (grepl(paste(
    "eye", "ocular", "optic", "retina", "glaucoma",
    "cataract", "macular", "conjunctiv", "uveitis",
    sep = "|"), all_names)) {
    categories <- c(categories, "ophthalmological")
  }
  
  # --- Otological ---
  if (grepl("ear|hearing|tinnitus|otitis|deafness|vestibul", 
            all_names)) {
    categories <- c(categories, "otological")
  }
  
  # --- Pain ---
  if (grepl("pain|migraine|headache|neuralgi|fibromyalg", 
            all_names)) {
    categories <- c(categories, "pain")
  }
  
  # --- Transplant ---
  if (grepl("transplant|graft|rejection", all_names)) {
    categories <- c(categories, "transplant")
  }
  
  # --- Genetic / Rare ---
  if (grepl(paste(
    "genetic", "hereditar", "congenital", "inborn",
    "syndrome", "dystrophy", "storage disease",
    sep = "|"), all_names)) {
    categories <- c(categories, "genetic")
  }
  
  # --- Default fallback ---
  if (length(categories) == 0) categories <- "default"
  
  return(unique(categories))
}

source("geneset-enrichment-cbdm-shiny.R")