library(dplyr)
library(ggplot2)
library(gridExtra)
library(tidyverse)
library(RColorBrewer)
library(ggpattern)
library(grid)
library(Cairo)
library(cowplot)
library(scales)
library(ggbreak)
library(ggnewscale)
library(patchwork)
library(tidyr)
library(stringr)
library(rdflib)
library(stringr)
library(jsonlite)

################################################################################################################################################
# working directory
setwd("~/Documents/GitHub/arg_compare/")


# OLS
# lower ontology is the preferred level, for example 
# anything within (with lower ontology) antibiotic target modifying enzyme 
# ARO:3000519 will be assigned ARO:3000519, except for 
# Erm 23S ribosomal RNA methyltransferase ARO:3000560

higher_ontology <- paste0("ARO:", c("3000557", "0000010", "3000519", "3000185", "3000381", "3000159", "3000012"))
lowest_ontology <- c(paste0("ARO:", c("3000341", "3000322", "3000345", "3004257", "3007419", "3004276", "3004275", "3000229", "3000225", "3000228",
                                      "3000128", "3000127", "3000126", "3000155", "3000151", "3000154", "3000153", "3004260", "3000078", "3000004", 
                                      "3000076", "3000075", "3007074", "3000122", "3000249", "3004467", "3004064", "3000342", "3003025", "3000221", 
                                      "3000320", "3000458", "3000333", "3007103", "3000576", "3000233", "3000869", "3000036", "3004261", "3000231", 
                                      "3000234", "3007428", "0000031", "3000560", "3004469", "3000419", "3000507", "3005086", "0000002", "3003425", 
                                      "3001208", "3000210", "3004238", "3003040", "0016002", "3003580", "3003768", "3001207", "3000492", "3007610", 
                                      "3000160", "3007429", "3000270", "3000451", "3002976", "3007425", "3004916", "3004268")))

ontologies <- c(lowest_ontology, higher_ontology)
### short read analysis 

g <- rdf_parse("data/aro.owl", format = "rdfxml")
# necessary namespaces
rdfs_ns <- "http://www.w3.org/2000/01/rdf-schema#"

# Parent-Child Relationships**
query_parents <- paste0("PREFIX rdfs: <", rdfs_ns, "> ",
                        "SELECT ?child ?parent WHERE { ?child rdfs:subClassOf ?parent }")
parent_map <- rdf_query(g, query_parents)  # DataFrame with columns "child" and "parent"

# Convert URIs to ARO:XXXX format
parent_map <- parent_map %>%
  mutate(Child_ID = str_extract(child, "ARO_[0-9]+") %>% str_replace_all("_", ":"),
         Parent_ID = str_extract(parent, "ARO_[0-9]+") %>% str_replace_all("_", ":")) %>%
  dplyr::select(Child_ID, Parent_ID) %>%
  filter(!is.na(Child_ID) & !is.na(Parent_ID))  # Remove NA values

# Preload Labels**
query_labels <- paste0("PREFIX rdfs: <", rdfs_ns, "> ",
                       "SELECT ?term ?label WHERE { ?term rdfs:label ?label }")
label_map <- rdf_query(g, query_labels)

# Convert URIs to ARO format
label_map <- label_map %>%
  mutate(Term_ID = str_extract(term, "ARO_[0-9]+") %>% str_replace_all("_", ":"),
         Term_Label = label) %>%
  dplyr::select(Term_ID, Term_Label) %>%
  filter(!is.na(Term_ID))

get_parents_fast <- function(term_id, parent_map) {
  parents <- parent_map %>% filter(Child_ID == term_id) %>% pull(Parent_ID)
  all_parents <- parents
  while (length(parents) > 0) {
    parents <- parent_map %>% filter(Child_ID %in% parents) %>% pull(Parent_ID)
    all_parents <- unique(c(all_parents, parents))
  }
  return(all_parents)
}

process_terms_fast <- function(term_list, parent_map, label_map) {
  results <- data.frame(Term_ID = character(), Term_Label = character(),
                        Parent_ID = character(), Parent_Label = character(),
                        stringsAsFactors = FALSE)
  for (term_id in term_list) {
    term_label <- label_map %>% filter(Term_ID == term_id) %>% pull(Term_Label)
    term_label <- ifelse(length(term_label) > 0, term_label, "Unknown")
    parents <- get_parents_fast(term_id, parent_map)
    for (parent_id in parents) {
      parent_label <- label_map %>% filter(Term_ID == parent_id) %>% pull(Term_Label)
      parent_label <- ifelse(length(parent_label) > 0, parent_label, "Unknown")
      results <- rbind(results, data.frame(Term_ID = term_id, Term_Label = term_label,
                                           Parent_ID = parent_id, Parent_Label = parent_label,
                                           stringsAsFactors = FALSE))
    }
  }
  return(results)
}


options(dplyr.summarise.inform = FALSE)
source("code_R_analysis/helper.R")

# Sourced gene classes 

general_size <- 6
lab_fn <- function(x) {
  x <- gsub("-", "-\n", x)
  x <- gsub(" ", "\n", x)
  x <- gsub("/", "/\n", x)
  x
}

# FORMAT PLOTS 
pal_7 <- brewer.pal(8, "Dark2")
pal_7 <- pal_7[-8]
pal_7 <- pal_7[c(1,2,3,4,6,5,7)]

pal_10_q <- pal_7[c(1,2,3,4,5,5,6,6,7,7)]
pal_10_q <- pal_7[c(5,5,6,6,7,7,3,4,2,1)]

pal_7 <- pal_7[c(5,6,7,3,4,2,1)]
#pal_10_complete <- brewer.pal(7, "Dark2")
pal_10_complete <- pal_7

# pattern for plots

pattern_density <- 0.001 
pattern_spacing <- 0.025
pattern_fill <- "black"
pattern_size <- 0.12

# all HABITATS
EN <- c("human gut", "human oral",  "human skin", 
        "human nose", "human vagina", 
        "dog gut", "cat gut", "mouse gut", 
        "pig gut", "wastewater", "marine", 
        "freshwater", "soil" )

# SOURCE FOR EACH HABITAT

SO <- c(rep("humans", 5), rep("mammals", 4),  
        "wastewater", "marine", "freshwater", "soil")

names(SO) <- EN

# tools compared in the paper 

basic_tools <- c(
  "RGI-DIAMOND", "ABRicate-CARD","AMRFinderPlus", "ABRicate-NCBI",
  "ResFinder", "ABRicate-ResFinder", 
  "ABRicate-ARGANNOT", "ABRicate-MEGARes", "fARGene", "DeepARG" )

basic_tools <- c(
  "RGI-DIAMOND", "ABRicate-CARD","AMRFinderPlus", "ABRicate-NCBI",
  "ResFinder", "ABRicate-ResFinder",
  "ABRicate-ARGANNOT", "ABRicate-MEGARes", "fARGene", "DeepARG")

# all tool levels
tools_levels <- c(
  "RGI-DIAMOND", "ABRicate-CARD","AMRFinderPlus", "ABRicate-NCBI",
  "ResFinder", "ABRicate-ResFinder", "ABRicate-ARGANNOT", "ABRicate-MEGARes", "fARGene", "DeepARG",
  "DeepARG70","DeepARG80","DeepARG90",
  "RGI-DIAMOND70","RGI-DIAMOND80","RGI-DIAMOND90",
  "DeepARG-aa", "RGI-BLAST", "RGI-DIAMOND-aa", "fARGene-aa", "AMRFinderPlus-nt")

# tag reference genes 

tag_to_tool <- c(
  "resfinder"          = "ResFinder",
  "abricate-resfinder" = "ABRicate-ResFinder",
  "abricate-argannot"  = "ABRicate-ARGANNOT",
  "abricate-megares"   = "ABRicate-MEGARes",
  "abricate-card"      = "ABRicate-CARD",
  "abricate-ncbi"      = "ABRicate-NCBI",
  "deeparg"            = "DeepARG",
  "rgi-card"           = "RGI-DIAMOND",
  "amrfinderplus"      = "AMRFinderPlus",
  "fargene" = "fARGene"
)


tool_map <- c(
  "abricate-argannot" = "ABRicate-ARGANNOT" ,
  "abricate-card"      = "ABRicate-CARD",
  "abricate-megares"   = "ABRicate-MEGARes",
  "abricate-ncbi"      =  "ABRicate-NCBI",
  "abricate-resfinder" = "ABRicate-ResFinder",
  "amrfinderplus"      = "AMRFinderPlus",
  "deeparg"            = "DeepARG",
  "resfinder"          = "ResFinder",
  "rgi-card"        = "RGI-DIAMOND",
  "fargene" = "fARGene"
)

tool_map_all <- c(
  "abricate.argannot.norm"  = "ABRicate-ARGANNOT",
  "abricate.card.norm"      = "ABRicate-CARD",
  "abricate.megares.norm"   = "ABRicate-MEGARes",
  "abricate.ncbi.norm"      = "ABRicate-NCBI",
  "abricate.resfinder.norm" = "ABRicate-ResFinder",
  "deeparg.norm"            = "DeepARG",
  "resfinder.norm"          = "ResFinder",
  "rgi.diamond"             = "RGI-DIAMOND",
  "fargene"                 = "fARGene",
  "amrfinder.norm.prot"     = "AMRFinderPlus",
  "amrfinder.norm"          = "AMRFinderPlus (nt)",
  "deeparg.norm.prot"       = "DeepARG (aa)",
  "rgi.diamond.prot"        = "RGI-DIAMOND (aa)",
  "rgi.blast"               = "RGI-BLAST",
  "fargene.prot"            = "fARGene (aa)",
  # unions
  "union_rgi"               = "RGI (all setups)",
  "union_abricate_all"      = "ABRicate (all 5 databases)",
  "union_abricate_noMEGA"   = "ABRicate (excl. MEGARes)"
)


# add the name of each tool to the color palet 
names(pal_10_q) <- basic_tools

# repeat the color for the different thresholds in deeparg and rgi

da <- rep(pal_10_q["DeepARG"],3)
names(da) <- c("DeepARG70","DeepARG80","DeepARG90")
rgi <- rep(pal_10_q["RGI-DIAMOND"],3)
names(rgi) <- c("RGI-DIAMOND70","RGI-DIAMOND80","RGI-DIAMOND90")
other <- c(pal_10_q["DeepARG"], pal_10_q["RGI-DIAMOND"],
           pal_10_q["RGI-DIAMOND"],pal_10_q["fARGene"],pal_10_q["AMRFinderPlus"])
names(other) <- c("DeepARG-aa", "RGI-BLAST", 
                  "RGI-DIAMOND-aa", "fARGene-aa","AMRFinderPlus-nt")

pal_10_q <- c(pal_10_q, da, rgi, other)
rm(da, rgi, other)

# The name of eaach pipeline in the plots
tools_labels <- c(
  "RGI", "ABRicate-\nCARD", "AMRFinder-\nPlus", "ABRicate-\nNCBI",
  "ResFinder", "ABRicate-\nResFinder",
  "ABRicate-\nARGANNOT", "ABRicate-\nMEGARes", "fARGene", "DeepARG", 
  "DeepARG-70%","DeepARG-80%","DeepARG-90%","RGI-70%","RGI-80%","RGI-90%",
  "DeepARG-aa", "RGI/nBLAST", "RGI-aa", "fARGene-aa", "AMRFinder-\nPlus-nt")

names(tools_labels) <- tools_levels

# add factor for ordering the tools within plots 

tools_labels_factor <- c(
  "RGI", "ABRicate-\nCARD", "AMRFinder-\nPlus", "ABRicate-\nNCBI",
  "ResFinder", "ABRicate-\nResFinder",
  "ABRicate-\nARGANNOT", "ABRicate-\nMEGARes", "fARGene" , "DeepARG", 
  "DeepARG-70%","DeepARG-80%","DeepARG-90%",
  "RGI-70%","RGI-80%","RGI-90%",
  "DeepARG-aa", "RGI/nBLAST", "RGI-aa", "fARGene-aa", "AMRFinder-\nPlus-nt")

# one space for DeepARG
# two spaces for fARGene

tools_db <- c(  "CARD", "CARD","NCBI","NCBI", 
                "ResFinder","ResFinder","   ", "    ", "  ", " ",
                " "," "," ", "CARD","CARD","CARD",
                " ", "CARD", "CARD", "  ", "NCBI")

# 
# two spaces for fARGene, one space for DeepARG
tools_db_factor <- c("CARD", "NCBI", "ResFinder", "   ", "    ",
                     "  ", " ")

tools_texture <- c("ABRicate-CARD", "ABRicate-NCBI", "ABRicate-ResFinder")

shape_tools <- rep(21, length(tools_labels[tools_levels %in% basic_tools]))
shape_tools[tools_levels[tools_levels %in% basic_tools] %in% tools_texture] <- 24


##


################################################################################################

# vector to encode the texture of the bars - 
# striped for abricate with card, ncbi, and resfinder

tools_texture_code <- rep("none", length(tools_labels))
tools_texture_code[tools_levels %in% tools_texture] <- "stripe"

tool_lv <- c("RGI", "ABRicate-CARD", "AMRFinderPlus", "ABRicate-NCBI", "ResFinder",
             "ABRicate-ResFinder", "ABRicate-ARGANNOT", "ABRicate-MEGARes", "fARGene", "DeepARG")  # your order
pal_tool <- setNames(pal_10_q[seq_along(tool_lv)], tool_lv)
names(pal_tool) <- gsub("^(ABRicate|AMRFinder)-", "\\1-\n", names(pal_tool))
names(pal_tool)[names(pal_tool) == "AMRFinderPlus"] <- "AMRFinder-\nPlus"


# base format for the plots 

theme1 <- theme_minimal() +
  theme(
    legend.position = "none",
    text = element_text(size = general_size, color = "black"),
    title = element_text(size = general_size + 2, face = "bold"),
    axis.title = element_text(size = general_size , face = "bold"),
    strip.text = element_text(size = general_size, angle = 0),
    panel.background = element_blank(),
    axis.text.x = element_text(size = general_size, angle = 90,
                               vjust = 0.5, hjust = 1),
    axis.text.y = element_text(size = general_size),
    panel.border = element_rect(color =  "black"),
    plot.margin = margin(0, 0, 0, 0, unit = "pt"),
    legend.box.margin = margin(0, 0, 0, 0, unit = "pt"),
    legend.margin = margin(0, 0, 0, 0, unit = "pt"),
    panel.spacing = unit(0, "pt"),
    legend.text = element_text(size = general_size),
    panel.grid.minor.y = element_blank(),
    legend.spacing.y = unit(0, "cm"),
    legend.spacing.x = unit(0.1, "cm"),
    legend.key.height = unit(0.35, "cm"),
    legend.key.width  = unit(0.35, "cm"),
    legend.box.spacing = unit(0.1, "cm"))



################################################################################
################################################################################
## DATASETS 
unigenes_per_habitat <-  read.delim("data/abundances/args_by_habitat.tsv")

# gene classes 

ARO <- read.csv("code_R_analysis/output_abundance_diversity_resistome/conversion_ARO_parent_new_level.csv")

# results per individual tool 

#lst0 <- readRDS("code_R_analysis/output_abundance_diversity_resistome/results_tools_all_GMGC.rds")
lst <- readRDS("code_R_analysis/output_abundance_diversity_resistome/results_tools.rds")
lst <- lst[c(1,4,6,9,10,11,12,13,14,15)]

# metagenomes' metadata
metadata1 <- read.delim("data/metadata_GMGC10.sample.meta.tsv")
metadata <- read.delim("data/metadata_GMGC10.sample.meta.tsv")
metadata <- metadata %>% filter(!habitat %in% c("amplicon", "isolate", "built-environment"))

# metadata0 will be merged with abundance 
metadata0 <- metadata %>% dplyr::select(sample_id, habitat) %>% rename(sample = sample_id)

abundance <- readRDS("code_R_analysis/output_abundance_diversity_resistome/abundance_diversity.rds")
#abundance <- abundance %>% filter(tool %in% basic_tools)

# convert MFS to efflux pump
abundance <- abundance %>% mutate(gene = ifelse(gene == "MFS efflux pump", "efflux pump", gene),
                                  new_level = ifelse(new_level == "MFS efflux pump", "efflux pump", new_level))
abundance <- abundance %>% group_by(sample, gene, aggregation, tool, new_level) %>% 
  summarise(richness = sum(richness), abundance = sum(abundance), richness_no_rarified = sum(richness_no_rarified))

metadata0 <- metadata0 %>% left_join(abundance, by = "sample")

# we add one class to avoid NA values and to be able to "complete" for all classes later
# we add one tool to avoid NA values and to be able to "complete" for all tools later

metadata0$gene[is.na(metadata0$gene)] <- "efflux pump"
metadata0$tool[is.na(metadata0$tool)] <- "DeepARG"
metadata0$abundance[is.na(metadata0$abundance)] <- 0
metadata0$richness[is.na(metadata0$richness)] <- 0
metadata0$richness_no_rarified[is.na(metadata0$richness_no_rarified)] <- 0


abundance <- metadata0 %>%
  mutate(habitat = factor(habitat, levels = EN),
         tool = factor(tool, levels = tools_levels)) %>%
  mutate(tools_labels = factor(tools_labels[tool], levels = tools_labels_factor),
         texture = ifelse(tool %in% tools_texture, "yes", "no"),
         tools_db = factor(tools_db[tool], levels = tools_db_factor)) 


## unigenes identified by tool

unigenes <- tibble(readRDS(file = "code_R_analysis/output_abundance_diversity_resistome/unigenes_per_tool.rds")) %>% 
  # convert MFS to efflux pump
  mutate(gene_class = ifelse(new_level == "MFS efflux pump", "efflux pump", new_level)) %>%  
  mutate(tool = factor(tool, levels = tools_levels)) %>%
  mutate(tools_labels = factor(tools_labels[tool], levels = tools_labels_factor),
         texture = ifelse(tool %in% tools_texture, "yes", "no"),
         tools_db = factor(tools_db[tool], levels = tools_db_factor)) %>% 
  filter(tool %in% basic_tools)



#######

################################################################################################
# 0. RGI table
################################################################################################

#rgi_genes <- read.delim("short_reads/results/rgi_gene_all.tsv.gz")
rgi <- read.delim("short_reads/results/rgi_allele_all.tsv.gz")
rgi <- rgi %>% select(-c(Consensus.Sequence.Protein, Consensus.Sequence.DNA))

count_diff <- function(s){
  if (is.na(s) || s == "") return(NA_real_)
  x   <- strsplit(s, "; ", fixed = TRUE)[[1]]
  x   <- x[!grepl("<->", x, fixed = TRUE)]                 # indel entries left out
  ref <- substr(x, 1, 1); alt <- toupper(substring(x, nchar(x)))
  sum(grepl("^[ACGT]$", ref) & grepl("^[ACGT]$", alt) & ref != alt)   # base differs from reference
}

rgi_n_diff   <- vapply(rgi$SNPs, count_diff, numeric(1), USE.NAMES = FALSE)
rgi_identity <- 100 * (1 - rgi_n_diff / rgi$Length.Coverage..bp.)

rgi$identity <- rgi_identity

rgi <- rgi[, -25]
rgi$original_name <- rgi$sample
rgi$sample <- metadata1$sample_id[match(rgi$original_name, metadata1$original_name)]
rgi$ARO.Accession <- paste0("ARO:", rgi$ARO.Accession)



################################################################################################
# 1. card.json: model order + AMR Gene Family flag
################################################################################################
card <- fromJSON("check_missing_annot/card.json", simplifyVector = FALSE)
card <- card[!grepl("^_", names(card))]

card_tbl <- tibble(
  pos = seq_along(card),
  ARO = paste0("ARO:", vapply(card, function(x) x$ARO_accession, "")),
  has_family = vapply(card, function(x)
    any(vapply(x$ARO_category, function(k) identical(k$category_aro_class_name, "AMR Gene Family"), logical(1))),
    logical(1)))

card_first <- card_tbl %>% filter(has_family) %>% group_by(ARO) %>%
  summarise(card_pos = min(pos), .groups = "drop")

pick_aro_card <- function(tbl) tbl %>%
  left_join(card_first, by = "ARO") %>%
  group_by(gene) %>%
  arrange(is.na(card_pos), card_pos, desc(n_entries), ARO, .by_group = TRUE) %>%
  summarise(ARO = first(ARO), n_candidates = n(), n_in_card = sum(!is.na(card_pos)), .groups = "drop")

################################################################################################
# 2. DeepARG: gene table (merged.quant), depth from mapping.ARG, ARO from lst then the mapping
################################################################################################

deep <- read.delim("short_reads/results/deeparg_all.tsv.gz")          # merged.quant: used for gene lengths and the gene list
deep$original_name <- deep$sample
deep$sample <- metadata1$sample_id[match(deep$original_name, metadata1$original_name)]

# NEW: depth from mapping.ARG = aligned amino acids / gene length (amino acids)
deeparg_map <- read.delim("short_reads/results/deeparg_map_all.tsv.gz")
deeparg_map$original_name <- deeparg_map$sample
deeparg_map$sample <- metadata1$sample_id[match(deeparg_map$original_name, metadata1$original_name)]


#chk <- deeparg_map %>% mutate(gene = toupper(gene)) %>% group_by(sample, gene) %>%
#  summarise(reads_map = sum(reads), .groups = "drop") %>%
#  full_join(deep %>% mutate(gene = toupper(gene)) %>% select(sample, gene, reads_q = reads), by = c("sample", "gene"))
#
#chk %>% summarise(both = sum(!is.na(reads_map) & !is.na(reads_q)),
#                  only_map = sum(is.na(reads_q)), only_quant = sum(is.na(reads_map)),
#                  equal = sum(reads_map == reads_q, na.rm = TRUE))
#
#chk %>% filter(reads_map != reads_q) %>% mutate(d = reads_map - reads_q) %>% summarise(n = n(), min = min(d), max = max(d))


deeparg_len <- deep %>% distinct(gene, gene_length_aa)
deep %>% group_by(gene) %>% summarise(n = n_distinct(gene_length_aa)) %>% filter(n > 1)   # should be empty

deeparg_map <- deeparg_map %>% left_join(deeparg_len, by = "gene") %>%
  mutate(depth = aligned_aa / gene_length_aa)      # per best hit: sum per sample and gene for gene depth
sum(is.na(deeparg_map$depth))      # genes without a length


deeparg_map <- deeparg_map %>%
  left_join(deep %>% mutate(gene = toupper(gene)) %>%
              select(sample, original_name, gene, covered_aa, covered_fraction),
            by = c("sample", "original_name", "gene"))
sum(is.na(deeparg_map$covered_fraction)) 


m <- bind_rows(read_tsv("short_reads/results/deeparg_ARO_mapping.tsv", show_col_types = FALSE) %>%
                 mutate(ARO = paste0("ARO:", ARO)),
               read_tsv("short_reads/results/deeparg_curation.tsv", show_col_types = FALSE) %>%
                 mutate(ARO = paste0("ARO:", ARO)))

# changed: ARO by exact reference header instead of by gene name
deep_aro <- bind_rows(
  lst$deeparg.norm %>% filter(!is.na(ARO)) %>% distinct(best_hit = best.hit, ARO) %>% mutate(aro_source = "lst$deeparg.norm"),
  m %>% filter(!is.na(ARO)) %>% distinct(best_hit = `Original ID`, ARO) %>% mutate(aro_source = "deeparg_ARO_mapping")) %>%
  distinct(best_hit, .keep_all = TRUE)
deep_aro %>% count(best_hit) %>% filter(n > 1)                 # expect 0 rows

deeparg_map <- deeparg_map %>% left_join(deep_aro, by = "best_hit")
sum(is.na(deeparg_map$ARO))



################################################################################################
# 3. Ontology (aro.owl), ancestor lookup, and the ARO2 helper
################################################################################################

g <- rdf_parse("data/aro.owl", format = "rdfxml")

parent_map <- rdf_query(g, "PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#> SELECT ?child ?parent WHERE { ?child rdfs:subClassOf ?parent }") %>%
  mutate(Child_ID  = str_extract(child,  "ARO_[0-9]+") %>% str_replace_all("_", ":"),
         Parent_ID = str_extract(parent, "ARO_[0-9]+") %>% str_replace_all("_", ":")) %>%
  dplyr::select(Child_ID, Parent_ID) %>%
  filter(!is.na(Child_ID) & !is.na(Parent_ID)) %>% distinct()

label_map <- rdf_query(g, "PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#> SELECT ?term ?label WHERE { ?term rdfs:label ?label }") %>%
  mutate(Term_ID = str_extract(term, "ARO_[0-9]+") %>% str_replace_all("_", ":"), Label = label) %>%
  dplyr::select(Term_ID, Label) %>% filter(!is.na(Term_ID)) %>% distinct(Term_ID, .keep_all = TRUE)

ancestors_dist <- function(term, parent_map){
  frontier <- term; seen <- term
  out <- tibble(Parent_ID = character(), dist = integer()); d <- 0
  while(length(frontier) > 0){
    d <- d + 1
    nxt <- parent_map %>% filter(Child_ID %in% frontier) %>% pull(Parent_ID) %>% unique() %>% setdiff(seen)
    if(length(nxt) == 0) break
    out <- bind_rows(out, tibble(Parent_ID = nxt, dist = d)); seen <- c(seen, nxt); frontier <- nxt
  }
  out
}

add_to_ARO2 <- function(aros, ARO2, ARO, parent_map, label_map){
  aros <- unique(aros)
  aros <- aros[!is.na(aros) & aros != "ARO:NA"]
  todo <- setdiff(aros, c(ARO$Term_ID, ARO2$Term_ID))
  if(length(todo) == 0){ message("nothing new"); return(ARO2) }
  nearest <- bind_rows(lapply(todo, function(a) ancestors_dist(a, parent_map) %>% mutate(Term_ID = a))) %>%
    filter(Parent_ID %in% unique(ARO$Parent_ID)) %>%
    group_by(Term_ID) %>% filter(dist == min(dist)) %>% ungroup()
  rows <- nearest %>% arrange(Term_ID, Parent_ID) %>% group_by(Term_ID) %>% slice(1) %>% ungroup() %>%
    left_join(label_map %>% rename(Term_Label = Label), by = "Term_ID") %>%
    left_join(label_map %>% rename(Parent_ID = Term_ID, Parent_Label = Label), by = "Parent_ID") %>%
    dplyr::select(Term_ID, Term_Label, Parent_ID, Parent_Label)
  rows$new_level <- ARO$new_level[match(rows$Parent_ID, ARO$Parent_ID)]
  for (cn in setdiff(names(ARO), names(rows))) rows[[cn]] <- rep(ARO[[cn]][NA_integer_], nrow(rows))
  rows <- rows[, names(ARO)]
  ties <- nearest %>% count(Term_ID) %>% filter(n > 1) %>% pull(Term_ID)
  message(length(todo), " new AROs; ", nrow(rows), " got a parent; no parent: ",
          paste(setdiff(todo, rows$Term_ID), collapse = ", "),
          "; tied parents (first kept): ", paste(ties, collapse = ", "))
  bind_rows(ARO2, rows)
}

################################################################################################
# 4. Update ARO2, one tool at a time (ARO2 only; ARO is never touched)
################################################################################################
ARO2 <- ARO[0, ]        # start empty with the same columns as ARO; run this line once

ARO2 <- add_to_ARO2(deeparg_map$ARO,     ARO2, ARO, parent_map, label_map)   # DeepARG
ARO2 <- add_to_ARO2(rgi$ARO.Accession, ARO2, ARO, parent_map, label_map)   # RGI

################################################################################################
# 5. ResFinder: ARO from lst, then argNorm, then manual lists, then card.json
################################################################################################

resfinder <- read.delim("~/Documents/GitHub/arg_compare/short_reads/results/resfinder_hits.tsv.gz")
resfinder <- resfinder %>% 
  filter(!ref_acc %in% "CP000029") %>%  # WGS
  filter(!ref_acc %in% "ACHE01000077") # WGS gene not present in resfinder database

resfinder$original_name <- resfinder$sample
resfinder$sample <- metadata1$sample_id[match(resfinder$original_name, metadata1$original_name)]
sum(is.na(resfinder$depth))
sum(!(resfinder$depth[resfinder$identity>=80 & resfinder$coverage >= 60]))

res_key <- function(x) sub("^(.*?)_[0-9]+_(.+)$", "\\1_\\2", x)   # gene_N_accession -> gene_accession

# 1. lst$resfinder.norm: exact gene_accession, else gene name if it maps to one ARO
lst_res <- lst$resfinder.norm %>%
  mutate(key = paste0(gene, "_", Accession.no.)) %>%
  filter(!is.na(ARO), ARO != "") %>%
  distinct(key, ARO)
lst_res %>% count(key) %>% filter(n > 1)        # should be empty

lst_name <- lst_res %>% mutate(name = sub("_.*", "", key)) %>% distinct(name, ARO)

exact <- setNames(lst_res$ARO, lst_res$key)
uniq  <- lst_name %>% group_by(name) %>% filter(n() == 1) %>% ungroup()
resfinder$ARO <- coalesce(unname(exact[paste0(resfinder$name, "_", resfinder$ref_acc)]),
                          uniq$ARO[match(resfinder$name, uniq$name)])
resfinder$aro_source <- ifelse(!is.na(resfinder$ARO), "lst$resfinder.norm", NA)

# 2. argNorm / curation: Original ID is gene_N_accession -> gene_accession
rf_map <- bind_rows(
  read_tsv("short_reads/results/resfinder_curation.tsv",    show_col_types = FALSE) %>% mutate(ARO = paste0("ARO:", ARO)),
  read_tsv("short_reads/results/resfinder_ARO_mapping.tsv", show_col_types = FALSE) %>% mutate(ARO = paste0("ARO:", ARO))) %>%
  filter(!is.na(ARO), ARO != "ARO:NA")
rf_map <- rf_map %>% distinct(`Original ID`, .keep_all = TRUE)    # curation comes first, so it wins
rf_map$key <- res_key(rf_map$`Original ID`)
miss <- is.na(resfinder$ARO)
resfinder$ARO[miss] <- rf_map$ARO[match(paste0(resfinder$name[miss], "_", resfinder$ref_acc[miss]), rf_map$key)]
resfinder$aro_source[miss & !is.na(resfinder$ARO)] <- "argNorm"

# 2b. remaining: match on accession only (ref_acc can carry the variant number, and the name can lack the _PT/_PA part)
rf_acc <- sub("^.*_", "", rf_map$`Original ID`)
miss <- is.na(resfinder$ARO)
resfinder$ARO[miss] <- rf_map$ARO[match(sub("^[0-9]+_", "", resfinder$ref_acc[miss]), rf_acc)]
resfinder$aro_source[miss & !is.na(resfinder$ARO)] <- "argNorm (accession)"

# 3. colistin (mcr) by gene name; the table has no template column, so the _N suffix is dropped from the bases
colistin <- cbind(c("mcr-3.38", "mcr-3.36", "mcr-8.2", "mcr-3.33", "mcr-10.2"),
                  c("ARO:3007251", "ARO:3007257", "ARO:3007229", "ARO:3007248", "ARO:3007277"))
colistin_abricate <- cbind(c("mcr-3.38_1", "mcr-8.2_1", "mcr-3.33_1", "mcr-10.2", "mcr-3.27_1", "mcr-9.1_1", "mcr-9.3_1", "mcr-9_1"),
                           c("ARO:3007251", "ARO:3007229", "ARO:3007248", "ARO:3007277", "ARO:3007253", "ARO:3004684", "ARO:3004684", "ARO:3004684"))
col_map <- tibble(base = sub("_[0-9]+$", "", c(colistin[, 1], colistin_abricate[, 1])),
                  ARO  = c(colistin[, 2], colistin_abricate[, 2])) %>% distinct()
miss <- is.na(resfinder$ARO)
resfinder$ARO[miss] <- col_map$ARO[match(resfinder$name[miss], col_map$base)]
resfinder$aro_source[miss & !is.na(resfinder$ARO)] <- "manual colistin list"

# 4. card.json by name
mcr_card <- c("mcr-1.15" = "ARO:3007279", "mcr-1.26" = "ARO:3007280", "mcr-10.3" = "ARO:3007275",
              "mcr-3.35" = "ARO:3007267", "mcr-1.24" = "ARO:3007243", "mcr-4.7"  = "ARO:3007533",
              "mcr-5.4"  = "ARO:3007281")
miss <- is.na(resfinder$ARO)
resfinder$ARO[miss] <- unname(mcr_card[resfinder$name[miss]])
resfinder$aro_source[miss & !is.na(resfinder$ARO)] <- "card.json by name"

# 5. card.json stand-in (neighbouring variant)
mcr_stand_in <- c("mcr-3.30" = "ARO:3007272", "mcr-3.42" = "ARO:3005221", "mcr-8.5" = "ARO:3007228")
miss <- is.na(resfinder$ARO)
resfinder$ARO[miss] <- unname(mcr_stand_in[resfinder$name[miss]])
resfinder$aro_source[miss & !is.na(resfinder$ARO)] <- "card.json stand-in (neighbouring variant)"

sum(is.na(resfinder$ARO))
table(resfinder$aro_source, useNA = "ifany")

resfinder.norm <- resfinder
rm(resfinder)
ARO2 <- add_to_ARO2(resfinder.norm$ARO, ARO2, ARO, parent_map, label_map)   # ResFinder

# manual parent (user decision): EstDL136_1_JN242251, ARO:3000557, class phenicol -> parent ARO:3000270
manual_row <- tibble(
  Term_ID      = "ARO:3000557",
  Term_Label   = label_map$Label[match("ARO:3000557", label_map$Term_ID)],
  Parent_ID    = "ARO:3000270",
  Parent_Label = ARO$Parent_Label[match("ARO:3000270", ARO$Parent_ID)],
  new_level    = ARO$new_level[match("ARO:3000270", ARO$Parent_ID)])
for (cn in setdiff(names(ARO), names(manual_row))) manual_row[[cn]] <- rep(ARO[[cn]][NA_integer_], 1)
manual_row <- manual_row[, names(ARO)]
if (!"ARO:3000557" %in% c(ARO$Term_ID, ARO2$Term_ID)) ARO2 <- bind_rows(ARO2, manual_row)

################################################################################################
# 6. Final check, then merge
################################################################################################

all_aro <- unique(c(deeparg_map$ARO, rgi$ARO.Accession, resfinder.norm$ARO))
all_aro <- all_aro[!is.na(all_aro) & all_aro != "ARO:NA"]
setdiff(all_aro, c(ARO$Term_ID, ARO2$Term_ID))     # should be character(0)

ARO_all <- bind_rows(ARO, ARO2) %>% distinct()
ARO_all %>% count(Term_ID) %>% filter(n > 1)       # only marA (ARO:3000263) expected
sum(ARO2$Term_ID %in% ARO$Term_ID)                 # should be 0
setdiff(ARO2$Parent_ID, ARO$Parent_ID)             # should be character(0)

################################################################################################
# 7. Parent ARO per tool (the term-level ARO is kept in ARO_term / ARO.Accession)
################################################################################################

rgi.norm <- rgi
rm(rgi)
rgi.norm$ARO <- ARO_all$Parent_ID[match(rgi.norm$ARO.Accession, ARO_all$Term_ID)]
sum(is.na(rgi.norm$ARO))

deeparg_map$ARO_term <- deeparg_map$ARO
deeparg_map$ARO      <- ARO_all$Parent_ID[match(deeparg_map$ARO_term, ARO_all$Term_ID)]
sum(is.na(deeparg_map$ARO))

resfinder.norm$ARO_term <- resfinder.norm$ARO
resfinder.norm$ARO      <- ARO_all$Parent_ID[match(resfinder.norm$ARO_term, ARO_all$Term_ID)]
sum(is.na(resfinder.norm$ARO))

################################################################################################
# 8. new_level (your vector, unchanged)
################################################################################################
new_level <- c("MCR phosphoethanolamine transferase", "mcr",
               "chloramphenicol phosphotransferase", "cpt",
               "ciprofloxacin phosphotransferase", "crpP",
               "viomycin phosphotransferase", "vph",
               "major facilitator superfamily (MFS) antibiotic efflux pump", "MFS efflux pump",
               "class C beta-lactamase", "class C beta-lactamase",
               "aminoglycoside bifunctional resistance protein", "bifunctional aminoglycoside",
               "streptothricin acetyltransferase (SAT)", "sat",
               "AAC(2')", "aac",
               "AAC(6')", "aac",
               "AAC(3)", "aac",
               "APH(3')", "aph",
               "APH(6)" , "aph",
               "class A beta-lactamase", "class A beta-lactamase",
               "macrolide phosphotransferase (MPH)", "mph",
               "class B (metallo-) beta-lactamase", "class B beta-lactamase",
               "class D beta-lactamase", "class D beta-lactamase",
               "quinolone resistance protein (qnr)", "qnr",
               "Erm 23S ribosomal RNA methyltransferase", "erm",
               "APH(2'')", "aph",
               "tetracycline inactivation enzyme", "tet enzyme",
               "tetracycline-resistant ribosomal protection protein", "tet RPG",
               "gene(s) or protein(s) associated with a glycopeptide resistance cluster", "van",
               "protein(s) and two-component regulatory system modulating antibiotic efflux", "efflux pump",
               "fosfomycin inactivation enzyme", "fos",
               "antibiotic resistant dihydrofolate reductase", "dfr",
               "rifampin-resistant RNA polymerase-binding protein", "rifampin Rbp",
               "antibiotic resistant gene variant or mutant", "variant or mutant",
               "gene involved in antibiotic sequestration", "antibiotic sequestration",
               "gene modulating beta-lactam resistance", "beta-lactam modulation resistance",
               "rifampin inactivation enzyme", "rifampin inactivation enzyme",
               "nitroimidazole reductase", "nim",
               "cpa acetyltransferase", "cpa",
               "protein(s) conferring resistance via host-dependent nutrient acquisition", "host-dependent nutrient acquisition",
               "protein modulating permeability to antibiotic", "permeability modulation",
               "chloramphenicol acetyltransferase (CAT)", "cat",
               "streptogramin inactivation enzyme", "vat",
               "gene altering cell wall charge", "cell wall charge",
               "ANT(2'')", "ant",
               "ANT(9)", "ant",
               "ANT(4')", "ant",
               "APH(3'')", "aph",
               "lincosamide nucleotidyltransferase (LNU)", "lnu",
               "ANT(3'')", "ant",
               "gene involved in self-resistance to antibiotic", "self-resistance",
               "ANT(6)", "ant",
               "APH(9)", "aph",
               "APH(7'')", "aph",
               "sulfonamide resistant sul", "sul",
               "ABC-F ATP-binding cassette ribosomal protection protein", "abcF",
               "macrolide glycosyltransferase", "mgt",
               "macrolide esterase", "mel",
               "fusidic acid inactivation enzyme", "fai",
               "Bah amidohydrolase", "bah",
               "Target protecting FusB-type protein conferring resistance to Fusidic acid", "fusB-type",
               "APH(4)", "aph",
               "gene conferring resistance via absence", "resistance by absence",
               "glycopeptide resistance gene cluster", "van",
               "beta-lactam resistant penicillin-binding proteins", "PBP",
               "Edeine acetyltransferase", "edeQ",
               "rifamycin-resistant beta-subunit of RNA polymerase (rpoB)", "rpoB",
               "efflux pump complex or subunit conferring antibiotic resistance", "efflux pump",
               "protein(s) conferring antibiotic resistance via molecular bypass", "molecular bypass",
               "antibiotic target modifying enzyme", "target-modifying enzyme",
               "antibiotic inactivation enzyme", "antibiotic inactivation enzyme",
               "capreomycin phosphotransferase", "cph")

odd_vals  <- new_level[seq(1, length(new_level), by = 2)]
even_vals <- new_level[seq(2, length(new_level), by = 2)]
new_level_df <- data.frame(old = odd_vals, new = even_vals)
rm(new_level, even_vals, odd_vals)

ARO_all <- ARO_all %>% mutate(new_level = new_level_df$new[match(Parent_Label, new_level_df$old)])

id_wide <- unigenes %>%
  rename(gene = new_level) %>% 
  mutate(tool = as.character(tool),
         tool = ifelse(tool == "RGI-DIAMOND", "RGI", tool)) %>%
  group_by(tool, gene) %>%
  summarise(idmean = mean(id), idmedian = median(id), .groups = "drop") %>%
  pivot_wider(names_from = tool, values_from = c(idmean, idmedian),
              names_glue = "{tool}_{.value}")

################################################################################################
# 9. NEW: DeepARG per-sample table with the depth from mapping.ARG and the parent ARO
################################################################################################
deep.norm2 <- deeparg_map
nrow(deep.norm2)
sum(is.na(deep.norm2$depth))      # genes without a length
sum(is.na(deep.norm2$ARO))        # genes without an ARO (MVAT and TETU should now have one if you assigned it)
sum(is.na(deep.norm2$sample))     # folder names not found in metadata1

##

fargene <- read.delim("~/Documents/GitHub/arg_compare/short_reads/results/fargene_all.tsv.gz")

fargene2ARO <- c(
  aac2p        = "ARO:3000341",
  aac3_1       = "ARO:3000322", aac3_2   = "ARO:3000322",
  aac6p_1      = "ARO:3000345", aac6p_2  = "ARO:3000345", aac6p_3 = "ARO:3000345",
  aph2b        = "ARO:3000128",
  aph3p        = "ARO:3000126",
  aph6         = "ARO:3000151",
  class_a      = "ARO:3000078",
  class_b1_b2  = "ARO:3000004", class_b3 = "ARO:3000004",
  class_c      = "ARO:3000076",
  class_d1     = "ARO:3000075", class_d2 = "ARO:3000075",
  erm_1        = "ARO:3000560", erm_2    = "ARO:3000560",
  mph          = "ARO:3000333",
  qnr          = "ARO:3000419",
  tet_efflux   = "ARO:0010002",
  tet_enzyme   = "ARO:3000036",
  tet_rpg      = "ARO:0000002")

fargene$original_name <- fargene$sample
fargene$sample <- metadata1$sample_id[match(fargene$original_name, metadata1$original_name)]
fargene$ARO <- unname(fargene2ARO[fargene$model])
fargene$new_level <- ARO_all$new_level[match(fargene$ARO, ARO_all$Parent_ID)]
fargene$habitat <- metadata$habitat[match(fargene$sample, metadata$sample_id)]

################################################################################################
# 10. One table for the three tools (replaces the old section 10)
################################################################################################
db_cluster <- read_csv(file = "code_R_analysis/output_abundance_diversity_resistome/reference_database_clustering.csv")
db_cluster <- db_cluster %>% 
  mutate(gene_revised = ifelse(tool %in% c("resfinder") & grepl("VanHAX_DQ018710", gene_revised), sub("VanHAX_DQ018710", "VanHAX_1_DQ018710", gene_revised), gene_revised)) %>%
  mutate(gene_revised = ifelse(tool %in% c("resfinder") & grepl("VanHAX_AY926880", gene_revised), sub("VanHAX_AY926880", "VanHAX_2_AY926880", gene_revised), gene_revised))


short <- bind_rows(
  rgi.norm       %>% transmute(sample, tool = "RGI-DIAMOND",       
                               gene = as.character(sub(".*\\|ID:([0-9]+)\\|.*", "\\1", Reference.Sequence)), 
                               aro_term = ARO.Accession,
                               depth = Depth, length_bp = Reference.Length, ARO,
                               coverage = Percent.Coverage),
  deep.norm2     %>% transmute(sample, tool = "DeepARG",   gene = best_hit,     aro_term = ARO_term,
                               depth = depth, length_bp = 3 * gene_length_aa, ARO,
                               coverage = covered_fraction * 100),
  resfinder.norm %>% transmute(sample, tool = "ResFinder", gene = paste(name, ref_acc, sep = "_"), 
                               aro_term = ARO_term,
                               depth = depth, length_bp = ref_seq_length, ARO,
                               coverage = coverage),
  fargene %>% filter(!is.na(reads_R1), !is.na(reads_R2)) %>% transmute(sample, tool = "fARGene", gene = new_level, 
                        aro_term = ARO,
                        depth = reads_R1 + reads_R2, length_bp = NA, ARO,
                        coverage = NA)) %>%
  filter(!is.na(sample))

short$new_level <- ARO_all$new_level[match(short$ARO, ARO_all$Parent_ID)]
short <- short %>% mutate(new_level = ifelse(new_level == "MFS efflux pump", "efflux pump", new_level))
short$insertsHQ     <- metadata1$insertsHQ[match(short$sample, metadata1$sample_id)]
short$basepairsHQ <- metadata1$basepairsHQ[match(short$sample, metadata1$sample_id)]
short$bp_per_insert <- short$basepairsHQ / short$insertsHQ
#short$abundance     <- short$depth / short$insertsHQ * 1e6
short$abundance <- short$depth * short$length_bp / short$bp_per_insert / short$insertsHQ* 1e6
short <- short %>% 
  mutate(abundance = ifelse(tool == "fARGene", sqrt(depth / insertsHQ)*1e3, abundance))

# total abundance per sample
########################################################################
########################################################################

abundance_tool_sample <- abundance %>% 
  ungroup() %>%
  group_by(tool, sample, habitat) %>%  
  summarise(abundance = sum(abundance), richness_no_rarified = sum(richness_no_rarified)) %>% 
  ungroup() %>% 
  complete(sample, tool) %>% # complete all samples for all tools with NAs
  left_join(abundance %>% dplyr::select(sample, habitat) %>% 
              distinct(), by = "sample") %>% 
  mutate(habitat  = coalesce(habitat.x, habitat.y)) %>%
  dplyr::select(-habitat.x, -habitat.y) %>% 
  mutate(abundance = replace_na(abundance, 0)) %>%  
  mutate(richness_no_rarified = replace_na(richness_no_rarified, 0)) %>% 
  arrange(tool, sample) %>%
  mutate(tools_labels = factor(tools_labels[tool], levels = tools_labels_factor),
         texture = ifelse(tool %in% tools_texture, "yes", "no"),
         tools_db = factor(tools_db[tool], levels = tools_db_factor))

# abundance per sample and gene class

abundance_class <- abundance %>% 
  ungroup() %>% 
  mutate(gene = factor(gene, levels = unique(ARO_all$new_level)[unique(ARO_all$new_level) != "MFS efflux pump"]), sample = factor(sample), 
         tool = factor(tool, levels = tools_levels)) %>%
  complete( sample, gene, tool, 
            fill = list(abundance = 0,  richness = 0, richness_no_rarified = 0)) %>% 
  mutate(gene = as.character(gene),
         habitat = metadata$habitat[match(sample, metadata$sample_id)])  #%>%

abundance_class <- abundance_class %>% 
  ungroup() %>% 
  mutate(tools_labels = factor(tools_labels[as.character(tool)], levels = tools_labels_factor),
         texture = ifelse(tool %in% tools_texture, "yes", "no"),
         tools_db = factor(tools_db[tool], levels = tools_db_factor)) 

########################################################################
########################################################################


short <- short %>% 
  filter(sample %in% abundance_class$sample) %>% 
  filter(sample %in% metadata$sample_id) %>% 
  mutate(habitat = metadata1$habitat[match(sample, metadata1$sample_id)])

short_abundance_class <- short %>%
  group_by(sample, tool, new_level, habitat) %>%
  summarise(abundance = sum(abundance, na.rm = TRUE),
            richness_no_rarified = n_distinct(gene), .groups = "drop") 

short_abundance <- short %>%
  group_by(sample, tool, habitat) %>%
  summarise(abundance = sum(abundance, na.rm = TRUE),
            richness_no_rarified = n_distinct(gene), .groups = "drop") 


abundance_tool_class_both <-  abundance_class %>% 
  mutate(new_level = gene) %>% 
  select(sample,  tool, habitat, new_level, abundance, tools_labels, texture ) %>% 
  filter(paste(tool, sample) %in% paste(short$tool, short$sample)) %>% 
  rename(unigenes = abundance) %>%
  left_join(short_abundance_class %>% 
              select(sample, tool, new_level, abundance) %>% 
              rename(shortread = abundance) , 
            by = c("sample", "tool", "new_level")) %>% 
  mutate(shortread = ifelse(is.na(shortread), 0, shortread))

abundance_tool_class_both_long <-  abundance_tool_class_both %>% 
  select(sample, tool, habitat, new_level, unigenes, tools_labels, texture) %>% 
  rename(abundance = unigenes) %>% 
  mutate(datainput = "unigenes") %>% 
  bind_rows(abundance_tool_class_both %>% 
              select(sample, tool, habitat, new_level, shortread, tools_labels, texture) %>% 
              mutate(texture = "yes",
                     datainput = "short reads") %>% 
              rename(abundance = shortread))

abundance_tool_both <-  abundance_tool_class_both %>% 
  group_by(sample, tool, habitat, tools_labels, texture) %>% 
  summarise(unigenes = sum(unigenes), shortread = sum(shortread)) %>% 
  mutate(tools_labels = case_when(
    tool == "ResFinder" ~ "ResFinder",
    tool == "RGI-DIAMOND" ~ "RGI",
    tool == "DeepARG" ~ "DeepARG",
    tool == "fARGene" ~ "fARGene"))

abundance_tool_both_long <- abundance_tool_class_both_long %>% 
  group_by(sample, tool, habitat, tools_labels, texture, datainput) %>% 
  summarise(abundance = sum(abundance))

#################################################################################
#################################################################################

unisample <- readRDS("code_R_analysis/output_abundance_diversity_resistome/unigenes_per_sample.rds")
unisample <- unisample %>% filter(tool %in% c("DeepARG","RGI-DIAMOND","ResFinder"))


count(unisample, tool)    # check the name of the RGI tool; I assume "RGI-DIAMOND"
lst$rgi.diamond %>% count(query) %>% filter(n > 1)    # should be empty, otherwise the join duplicates rows


rgi_best <- unisample %>%
  filter(paste(sample, tool) %in% paste(abundance_tool_class_both$sample, abundance_tool_class_both$tool)) %>% 
  filter(tool == "RGI-DIAMOND") %>%
  select(sample, unigenes_raw) %>%
  tidyr::unnest(unigenes_raw) %>%
  distinct() %>%
  left_join(lst$rgi.diamond %>% select(query, Model_ID, Best_Hit_ARO, ARO, cluster_99_cov90),
            by = c("unigenes_raw" = "query")) %>% 
  mutate(tool = "RGI-DIAMOND",
         Model_ID = as.character(Model_ID)) %>%
  rename(gene  = Model_ID) 

resfinder_best <- unisample %>%
  filter(paste(sample, tool) %in% paste(abundance_tool_class_both$sample, abundance_tool_class_both$tool)) %>% 
  filter(tool == "ResFinder") %>%
  select(sample, unigenes_raw) %>%
  tidyr::unnest(unigenes_raw) %>%
  distinct() %>%
  left_join(lst$resfinder.norm %>% select(query, gene, Accession.no., ARO, cluster_99_cov90),
            by = c("unigenes_raw" = "query")) %>% 
  mutate(tool = "ResFinder") %>%
  mutate(gene = paste(gene, Accession.no., sep = "_"))

deeparg_best <- unisample %>%
  filter(paste(sample, tool) %in% paste(abundance_tool_class_both$sample, abundance_tool_class_both$tool)) %>% 
  filter(tool == "DeepARG") %>%
  select(sample, unigenes_raw) %>%
  tidyr::unnest(unigenes_raw) %>%
  distinct() %>%
  left_join(lst$deeparg.norm %>% select(query, best.hit, ARO, cluster_99_cov90),
            by = c("unigenes_raw" = "query")) %>% 
  rename(gene = best.hit) %>%
  mutate(tool = "DeepARG") 


un_gene <- bind_rows(
  rgi_best, 
  resfinder_best, 
  deeparg_best) %>% 
  ungroup() %>% 
  group_by(tool, sample) %>% 
  summarise(uniterm = list(unique(gene)),
            cluster_99 = list(unique(cluster_99_cov90)),
            richnessuni = length(unique(gene)),
            richnesscluster = length(unique(cluster_99_cov90)))

#deeparg_best %>% filter(sample %in% "SAMEA1906415") %>% 
#  summarise(ng = n_distinct(gene2), nc = n_distinct(cluster_99_cov90))

db_cluster <- db_cluster %>% 
  mutate(tool = ifelse(tool == "deeparg", "DeepARG",
                       ifelse(tool == "resfinder", "ResFinder",
                              ifelse(tool == "rgi-card","RGI-DIAMOND", tool)))) 

short2 <- short %>% 
  filter(!tool %in% "fARGene") %>% 
  distinct(tool, sample, gene) %>% 
  left_join(db_cluster %>% 
              filter(tool %in% unique(short$tool)) %>% 
              select(tool, gene_revised, cluster_99_cov90) %>% 
              mutate(gene = gene_revised), by = c("tool", "gene"))

short2 <- short2 %>% 
  ungroup() %>% 
  group_by(tool, sample) %>% 
  summarise(unitermsr = list(unique(gene_revised)),
            cluster_99sr = list(unique(cluster_99_cov90)),
            richnessunisr = length(unique(gene_revised)),
            richnessclustersr = length(unique(cluster_99_cov90)))


refdetected <- un_gene %>% left_join(short2)

refdetected <- refdetected %>% ungroup() %>%
  mutate(intergene       = purrr::map2(uniterm, unitermsr, intersect),
         intercluster    = purrr::map2(cluster_99, cluster_99sr, intersect),
         onlyunigene     = purrr::map2(uniterm, unitermsr, setdiff),
         onlyunicluster  = purrr::map2(cluster_99, cluster_99sr, setdiff),
         onlysrgene      = purrr::map2(unitermsr, uniterm, setdiff),
         onlysrcluster   = purrr::map2(cluster_99sr, cluster_99, setdiff),
         ungene          = purrr::map2(unitermsr, uniterm, union),
         uncluster       = purrr::map2(cluster_99sr, cluster_99, union)) %>%
  mutate(nintergene     = lengths(intergene),
         nintercluster  = lengths(intercluster),
         nonlyunigene   = lengths(onlyunigene),
         nonlyunicluster = lengths(onlyunicluster),
         nonlysrgene    = lengths(onlysrgene),
         nonlysrcluster = lengths(onlysrcluster),
         nungene        = lengths(ungene),
         nuncluster     = lengths(uncluster)) 
  
  
refdetected <- refdetected %>% 
  mutate(habitat = metadata$habitat[match(sample, metadata$sample)],
         tools_labels = abundance$tools_labels[match(tool, abundance$tool)])


#################################################################################
#################################################################################

abundance_tool_both_long$tool <- factor(abundance_tool_both_long$tool, levels = tools_levels)
abundance_tool_both_long$tools_labels <- factor(abundance_tool_both_long$tools_labels, levels = tools_labels_factor)



lims_abundance <- abundance_tool_both_long %>%
  group_by(tool, habitat, datainput, tools_labels, texture) %>% 
  summarise(
    median = ifelse(quantile(abundance, 0.5) < 0, 0, quantile(abundance, 0.5)),
    q25 = ifelse(quantile(abundance, 0.25) < 0, 0, quantile(abundance, 0.25)),
    q75 = ifelse(quantile(abundance, 0.75) < 0, 0, quantile(abundance, 0.75)),
    w1 = ifelse(quantile(abundance, 0.25) - 1.5*IQR(abundance)<0,0,
                quantile(abundance, 0.25) - 1.5*IQR(abundance)),
    w2 = ifelse(quantile(abundance, 0.75) + 1.5*IQR(abundance)<0,0,
                quantile(abundance, 0.75) + 1.5*IQR(abundance))) 


abu_plots <- list()

set.seed(2026)

for(j in 1:length(EN)){
  
  # calculate total number of observations per habitat, and per tools and habitat
  df_plot <- abundance_tool_both_long %>%
    filter(habitat %in% EN[j]) %>% 
    group_by(habitat, datainput) %>% 
    mutate(N = n_distinct(sample),
           abundance = abundance)
  
  # select the observations to plot as dots, keeping them below 1.5IQR for visualization
  df_jitter <- df_plot %>% 
    ungroup() %>%
    group_by(habitat, tool, datainput) %>% 
    filter(abundance < quantile(abundance, 0.75) + 1.5*IQR(abundance))
  
  # filter the limits for the tools and habitat 
  
  lims_abundance_max = lims_abundance %>%
    filter(habitat %in% EN[j]) %>%
    ungroup() %>% summarise(max(w2)) %>% pull()
  
  # correlation
  cor_lab <- abundance_tool_both %>% ungroup() %>%
    filter(habitat %in% EN[j]) %>%
    group_by(tools_labels) %>%
    summarise(n = n(),
              r = if (n() >= 3) cor(unigenes, shortread, method = "spearman") else NA_real_,
              .groups = "drop") %>%
    mutate(label = paste0("n = ", n,
                          ifelse(is.na(r), "", paste0("\n\u03c1 = ", formatC(r, digits = 2, format = "f")))))
  
  # plot 
  abu_plots[[j]] <- lims_abundance %>%
    filter(habitat %in% EN[j]) %>%
    #mutate(habitat_label = paste0(habitat, "\n(n = ", scales::comma(df_plot$N[1]), ")")) %>%
    mutate(habitat_label = habitat) %>%
    ggplot(aes(x = tools_labels, y=median, fill = tools_labels))  + 
    geom_boxplot_pattern(aes(ymin = w1, lower = q25, middle = median, upper = q75, ymax = w2, pattern = texture), stat = "identity",
                         position = position_dodge2(preserve = "single", width = 0.3, padding = 0), 
                         width = .8, pattern_color = "black", pattern_fill = "black", pattern_density = 0.00001,
                         pattern_spacing = 0.15,
                         pattern_size =  0.4, color = "black", outliers = FALSE, outlier.shape = NA, linewidth = 0.15) +
    scale_x_discrete(expand = expansion(add = 1)) +
    geom_jitter(data = df_jitter %>%
                  slice_sample(n = min(100, df_jitter$N[1])), 
                aes(y = abundance),
                width = 0.35, size = 0.4, alpha = 0.1) + 
    facet_grid(habitat_label ~ tools_labels  , scales = "free_x", space = "free_x") +
    scale_y_continuous(labels = scales::comma, limits = c(0, lims_abundance_max + 2)) + 
    scale_fill_manual(values = pal_7[c(1,3, 6, 7)]) +
    xlab("") + 
    ylab("") + 
    scale_pattern_manual(values = c('no' = 'none', 'yes' = 'stripe')) +
    theme1 + 
    theme(#panel.border = element_blank(),
          strip.text.x = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.minor.x = element_blank(),
          plot.margin = margin(1, 1, 1, 1, unit = "pt"),
          axis.text.x = element_blank()) +
    geom_text(data = cor_lab, aes(x = tools_labels, y = Inf, label = label),
              inherit.aes = FALSE, vjust = 1.3, size = general_size / ggplot2::.pt) 
}


tools_leg <- c("RGI", "ResFinder", "fARGene", "DeepARG")


leg_df <- tidyr::expand_grid(i = 1:4, data = c("Unigenes", "Short reads")) %>%
  mutate(tool = tools_leg[i],
         fill = pal_7[c(1, 3, 6, 7)][i],
         x = 2 + 1.1 * (i - 1),
         y = ifelse(data == "Unigenes", 2, 1),
         pat = ifelse(data == "Unigenes", "none", "stripe"))

plot_for_legend_abundance <- ggplot(leg_df) +
  geom_tile_pattern(aes(x = x, y = y, pattern = pat, fill = fill), color = "black",
                    pattern_color = "black", pattern_fill = "black",
                    pattern_density = 0.05, pattern_spacing = 0.08, pattern_angle = 45,
                    width = 0.5, height = 0.4, linewidth = 0.15) +
  geom_text(data = distinct(leg_df, data, y), aes(x = 1.6, y = y, label = data),
            hjust = 1, size = general_size / ggplot2::.pt) +
  geom_text(data = distinct(leg_df, tool, x), aes(x = x, y = 2.7, label = tool),
            fontface = "bold", size = general_size / ggplot2::.pt) +
  scale_fill_identity() + scale_pattern_identity() +
  coord_cartesian(xlim = c(0, 6), ylim = c(0.5, 3)) +
  theme_void()




txt_plot <- ggplot() +
  annotate("text", x = 0, y = c(1.6, 1.3, 1), hjust = 0, size = general_size / ggplot2::.pt,
           label = c("\u2022 Unigenes (aligned reads per million)",
                     "\u2022 Short reads (estimated aligned reads per million)",
                     "\u2022 Short reads fARGene (square-root transformed)")) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.8, 1.8), clip = "off") +
  theme_void()


rho_habitat <- abundance_tool_both %>% ungroup() %>%
  tidyr::complete(tidyr::nesting(sample, tool, habitat),  fill = list(unigenes = 0, shortread = 0)) %>%
  group_by(tool, habitat, tools_labels) %>%
  summarise(n = n(), rho = suppressWarnings(cor(unigenes, shortread, method = "spearman")), .groups = "drop") %>%
  arrange(rho) %>% 
  mutate(tools_labels = factor(tools_labels, levels = tools_labels_factor))


habs <- levels(factor(rho_habitat$habitat))
sep <- data.frame(habitat = habs[-1], xint = 0.5)


cor_habitat_plot <- rho_habitat %>%
  ggplot(aes(x = tools_labels, y = rho)) +
  geom_vline(data = sep, aes(xintercept = xint), linewidth = 0.3) +
  geom_point(aes(fill = tools_labels), size = 1.2, shape = 21, stroke = 0.3) +
  facet_grid(. ~ habitat, switch = "x") +
  scale_fill_manual(values = pal_7[c(1,3,6,7)]) +
  scale_x_discrete(expand = expansion(add = 0.8)) +
  theme1 +
  labs(fill = "") +
  theme(axis.text.x = element_blank(),
        legend.position = "bottom",
        strip.placement = "outside",
        axis.title.x = element_blank(),
        panel.spacing.x = unit(3, "pt"),
        panel.border = element_blank(),
        strip.text.x = element_text(hjust = 1, size = general_size,
                                    color = "black", angle = 90,
                                    margin = margin(t = 1, b = 0))) +
  xlab("") +
  ylab("Abundance correlation") +
  scale_y_continuous(breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1),
                     limits = c(0, 1),
                     expand = c(0, 0.01))


abundance_habitat <- ((abu_plots[[1]] + ggtitle("a")) | abu_plots[[6]] | abu_plots[[10]]) /
  (abu_plots[[2]] | abu_plots[[7]] | abu_plots[[11]]) / 
  (abu_plots[[3]] + ylab("Abundace") | abu_plots[[8]] | abu_plots[[12]]) / 
  (abu_plots[[4]] | abu_plots[[9]] | abu_plots[[13]]) /
  (abu_plots[[5]] | (plot_for_legend_abundance / txt_plot) |  
     (cor_habitat_plot + ggtitle("b") + theme(legend.position = "none")) )

plots_all <- list(
  abu_plots[[1]] + ggtitle("a"),  abu_plots[[6]],  abu_plots[[10]],
  abu_plots[[2]],  abu_plots[[7]],  abu_plots[[11]],
  abu_plots[[3]] + ylab("Abundance"), abu_plots[[8]], abu_plots[[12]],
  abu_plots[[4]],  abu_plots[[9]],  abu_plots[[13]],
  abu_plots[[5]],  plot_for_legend_abundance / txt_plot)

abundance_habitat_final <- patchwork::wrap_plots(plots_all, ncol = 3)

##


prop <- abundance_tool_class_both %>% ungroup() %>%
  tidyr::complete(tidyr::nesting(sample, tool, habitat), new_level,
                  fill = list(unigenes = 0, shortread = 0)) %>%
  group_by(sample, tool) %>%
  filter(sum(unigenes) > 0, sum(shortread) > 0) %>%
  mutate(pu = unigenes / sum(unigenes), ps = shortread / sum(shortread)) %>%
  ungroup()


res <- prop %>% group_by(tool, tools_labels, new_level) %>%
  summarise(n_samples = n(),
            n_detected = sum(pu > 0 | ps > 0),
            median_diff = median(ps - pu),
            p = if (any(ps != pu)) wilcox.test(ps, pu, paired = TRUE, exact = FALSE)$p.value else NA_real_,
            .groups = "drop") %>%
  group_by(tool) %>% mutate(q = p.adjust(p, method = "BH")) %>% ungroup()


eps <- 0
eff <- prop %>% group_by(tool, tools_labels, new_level) %>%
  summarise(mean_u = mean(pu), mean_s = mean(ps),
            log2fc = log2((mean_s + eps) / (mean_u + eps)), 
            .groups = "drop") 

res2 <- res %>% left_join(eff, by = c("tool", "new_level", "tools_labels"))

vol <- res2 %>% filter(is.finite(log2fc), !is.na(q)) %>%
  mutate(nlq = -log10(pmax(q, .Machine$double.xmin)))

thres <- 1e-9
lab_sig <- paste("q <", thres)
lab_ns  <- paste("q >=", thres)

dot <- res2 %>%
  filter(is.finite(log2fc), !is.na(q)) %>%
  mutate(
    share = (mean_s),
    signif = if_else(q < thres, lab_sig, lab_ns)
  )


#idsummary <- unigenes %>% 
#  filter(tool %in% c("DeepARG", "RGI-DIAMOND","ResFinder")) %>%
#  group_by(tool, new_level) %>% 
#  summarise(idmedian = median(id),
#            idmean = mean(id))

dot <- dot %>% 
  #left_join(idsummary, by = c("tool", "new_level")) %>% 
  mutate(sign = ifelse(log2fc < 0, "Higher in unigenes",
         "Higher in short reads"))



lab_fn <- function(x) {
  italic_g <- c("rpoB", "bah", "mgt", "van", "fos", "erm", "cat", "aph", "ant", "aac", "lnu", "nim", "vat", "mph", "qnr")
  q <- function(s) encodeString(s, quote = '"')
  stack <- function(w) if (length(w) == 1) paste0("displaystyle(", q(w), ")") else
    paste0("displaystyle(atop(displaystyle(", q(w[1]), "), ", stack(w[-1]), "))")
  unname(vapply(x, function(z) {
    if (z %in% italic_g) paste0("italic(", q(z), ")")
    else if (z == "abcF") q("ABC-F")
    else stack(strsplit(z, " ", fixed = TRUE)[[1]])
  }, character(1)))
}


lab_fn_y <- function(x) {
  italic_g <- c("rpoB", "bah", "mgt", "van", "fos", "erm", "cat", "aph", "ant", "aac", "lnu", "nim", "vat", "mph", "qnr")
  q <- function(s) encodeString(s, quote = '"')
  unname(vapply(x, function(z) {
    if (z %in% italic_g) paste0("italic(", q(z), ")")
    else if (z == "abcF") q("ABC-F")
    else q(z)
  }, character(1)))
}

dot <- dot %>% mutate(new_level = gsub(" beta-lactamase","", new_level)) %>%
  mutate(new_level = gsub("rifampin inactivation enzyme","RIF-inact. enz.", new_level)) %>%
  mutate(new_level = gsub("MFS efflux pump","MFS efflux", new_level)) %>%
  mutate(new_level = gsub("efflux pump","efflux", new_level)) %>%
  mutate(new_level = gsub("beta-lactam modulation resistance","beta-lactam mod.", new_level)) %>%
  mutate(new_level = gsub("target-modifying enzyme","target-modification enz.", new_level)) %>%
  #mutate(new_level = gsub("RIF-inact.", "RIF-inact.\nenz.",new_level)) %>%
  mutate(new_level = gsub("antibiotic inactivation enzyme","AB inactivation enz.", new_level)) %>%
  mutate(new_level = gsub("self-resistance", "self-resistance",new_level)) %>%
  mutate(new_level = gsub("cell wall charge","cell wall charge", new_level)) %>%
  mutate(new_level = gsub("self-resistance","self-resistance", new_level)) %>%
  mutate(new_level = gsub("bifunctional aminoglycoside","bifunct. aminoglyc.", new_level)) %>%
  mutate(new_level = gsub("host-dependent nutrient acquisition","nutrient acquisition", new_level)) %>%
  mutate(new_level = gsub("permeability modulation","permeability mod.", new_level)) %>% 
  mutate(new_level = gsub("antibiotic sequestration","AB sequestration", new_level)) %>% 
  mutate(new_level = gsub("resistance by absence","RES by absence", new_level))

fc_plot <- ggplot(dot %>% ungroup() %>% group_by(new_level) %>%
                    filter(!tool %in% "fARGene") %>% 
                    filter(max(abs(log2fc)) >= 2),
                  aes(x = abs(log2fc), shape = sign, y = tools_labels)) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_hline(yintercept = 0.5, linewidth = 0.3) +
  geom_point(aes(fill = tools_labels), size = 1.2, color = "black", stroke = 0.3) +
  scale_shape_manual(name = NULL,
                     values = c("Higher in unigenes" = 24,
                                "Higher in short reads" = 25),
                     labels = c("Higher in unigenes" = "Higher in\nunigenes",
                                "Higher in short reads" = "Higher in\nshort reads")) +
  scale_fill_manual(name = NULL,
                    values = setNames(pal_7[c(1, 3, 6, 7)], c("RGI", "ResFinder", "fARGene","DeepARG"))) +
  labs(x = "Absolute log2 fold-change\n(short reads / unigenes)", y = "") +
  #scale_y_discrete(expand = expansion(add = 0.5), labels = function(x) parse(text = lab_fn_y(x))) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03))) +
  facet_grid(reorder(new_level, -abs(log2fc)) ~ ., switch = "y",
             labeller = labeller(.rows = as_labeller(lab_fn_y, default = label_parsed))) +
  #facet_grid(reorder(new_level, -abs(log2fc)) ~ tools_labels, switch = "y",
  #           labeller = labeller(.rows = as_labeller(lab_fn_y, default = label_parsed))) +
  theme1 +
  theme(axis.text.y = element_blank(),
        panel.border = element_blank(),
        strip.placement = "outside",
        strip.text.y.left = element_text(size = general_size, angle = 0, hjust = 1, color = "black"),
        legend.position = "bottom",
        legend.box = "vertical",
        legend.title = element_blank(),
        panel.spacing.x = unit(2, "pt")) +
  guides(shape = guide_legend(nrow = 1, byrow = TRUE, order = 1),
         fill  = guide_legend(nrow = 1, order = 2,
                              override.aes = list(shape = 21, color = "black")))



largestnewlevel <- dot %>% 
  group_by(tool) %>%   
  arrange(desc(abs(log2fc))) %>% 
  filter(n_detected > 100) %>% 
  slice_head(n = 5) %>% 
    select(tool, new_level, n_detected) 

n_hab <- abundance_tool_class_both_long %>% ungroup() %>%
  distinct(tool, habitat, sample) %>% count(tool, habitat, name = "n_samples") %>%
  mutate(habitat_label = paste0(habitat, " (n = ", scales::comma(n_samples), ")"))

abun_dif_list = list()


lab_fn <- function(x) {
  italic_g <- c("rpoB", "bah", "mgt", "van", "fos", "erm", "cat", "aph", "ant", "aac", "lnu", "nim", "vat", "mph", "qnr")
  q <- function(s) encodeString(s, quote = '"')
  two_lines <- function(w) {
    if (length(w) == 1) return(q(w))
    k <- ceiling(length(w) / 2)
    paste0("atop(", q(paste(w[1:k], collapse = " ")), ", ", q(paste(w[-(1:k)], collapse = " ")), ")")
  }
  unname(vapply(x, function(z) {
    if (z %in% italic_g) paste0("italic(", q(z), ")")
    else if (z == "abcF") q("ABC-F")
    else two_lines(strsplit(z, " ", fixed = TRUE)[[1]])
  }, character(1)))
}


abundance_tool_class_both_long2 <- abundance_tool_class_both_long %>% mutate(new_level = gsub(" beta-lactamase","", new_level)) %>%
  mutate(new_level = gsub("rifampin inactivation enzyme","RIF-inact. enz.", new_level)) %>%
  mutate(new_level = gsub("MFS efflux pump","MFS efflux", new_level)) %>%
  mutate(new_level = gsub("efflux pump","efflux", new_level)) %>%
  mutate(new_level = gsub("beta-lactam modulation resistance","beta-lactam mod.", new_level)) %>%
  mutate(new_level = gsub("target-modifying enzyme","target-modification enz.", new_level)) %>%
  #mutate(new_level = gsub("RIF-inact.", "RIF-inact.\nenz.",new_level)) %>%
  mutate(new_level = gsub("antibiotic inactivation enzyme","AB inactivation enz.", new_level)) %>%
  mutate(new_level = gsub("self-resistance", "self-resistance",new_level)) %>%
  mutate(new_level = gsub("cell wall charge","cell wall charge", new_level)) %>%
  mutate(new_level = gsub("bifunctional aminoglycoside","bifunct. aminoglyc.", new_level)) %>%
  mutate(new_level = gsub("host-dependent nutrient acquisition","nutrient acquisition", new_level)) %>%
  mutate(new_level = gsub("permeability modulation","permeability mod.", new_level)) %>% 
  mutate(new_level = gsub("antibiotic sequestration","AB sequestration", new_level)) %>% 
  mutate(new_level = gsub("resistance by absence","RES by absence", new_level)) 
  

abun_dif_list[[1]] <- abundance_tool_class_both_long2 %>% ungroup() %>%
  left_join(n_hab, by = c("habitat","tool")) %>%
  filter(tool == "RGI-DIAMOND") %>% 
  group_by(tool, new_level, tools_labels, texture, datainput) %>%
  filter(new_level %in%  largestnewlevel$new_level[largestnewlevel$tool == "RGI-DIAMOND"]) %>% 
  ggplot(aes(x = abundance, y = habitat_label, shape = datainput, pattern = texture, fill = tools_labels)) +
  geom_boxplot_pattern(outliers = F, 
                       position = position_dodge2(preserve = "single", width = 0.3, padding = 0), 
                       width = .9, pattern_color = "black", pattern_fill = "black", pattern_density = 0.1,
                       pattern_spacing = 0.05,
                       pattern_size =  0.4, color = "black", outlier.shape = NA, linewidth = 0.3)  +
  scale_pattern_manual(name = "",
                       values = c("no" = "none", "yes" = "stripe"),
                       labels = c("no" = "Short reads", "yes" = "Unigenes")) +
  guides(fill = "none", shape = "none", pattern = guide_legend(override.aes = list(fill = pal_7[1],
                                                    pattern = c("none", "stripe"),
                                                    pattern_color = "black", pattern_fill = "black",
                                                    pattern_size =  0.08,
                                                    pattern_density = 0.4, pattern_spacing = 0.01))) +
  scale_fill_manual(values = pal_7[c(1)]) +
  facet_grid(tools_labels ~ new_level, scales = "free",
             labeller = labeller(new_level = as_labeller(lab_fn, default = label_parsed))) +
  theme1 + theme(legend.position = "right") +
  theme(legend.position = "right", panel.spacing.x = unit(2, "pt")) +
  ylab("") +
  xlab("Relative abundance") 


abun_dif_list[[2]] <- abundance_tool_class_both_long2 %>% ungroup() %>%
  left_join(n_hab, by = c("habitat","tool")) %>%
  filter(tool == "ResFinder") %>% 
  group_by(tool, new_level, tools_labels, texture, datainput) %>%
  filter(new_level %in%  largestnewlevel$new_level[largestnewlevel$tool == "ResFinder"]) %>% 
  ggplot(aes(x = abundance, y = habitat_label, shape = datainput, pattern = texture, fill = tools_labels)) +
  geom_boxplot_pattern(outliers = F, 
                       position = position_dodge2(preserve = "single", width = 0.3, padding = 0), 
                       width = .9, pattern_color = "black", pattern_fill = "black", pattern_density = 0.1,
                       pattern_spacing = 0.05,
                       pattern_size =  0.4, color = "black", outlier.shape = NA, linewidth = 0.3)  +
  scale_pattern_manual(name = "",
                       values = c("no" = "none", "yes" = "stripe"),
                       labels = c("no" = "Short reads", "yes" = "Unigenes")) +
  guides(fill = "none", shape = "none", pattern = guide_legend(override.aes = list(fill = pal_7[3],
                                                                                   pattern = c("none", "stripe"),
                                                                                   pattern_color = "black", pattern_fill = "black",
                                                                                   pattern_size =  0.08,
                                                                                   pattern_density = 0.4, pattern_spacing = 0.01))) +
  scale_fill_manual(values = pal_7[c(3)]) +
  facet_grid(tools_labels ~ new_level, scales = "free",
             labeller = labeller(new_level = as_labeller(lab_fn, default = label_parsed))) +
  theme1 + theme(legend.position = "right") +
  theme(legend.position = "right", panel.spacing.x = unit(2, "pt")) +
  ylab("") +
  xlab("Relative abundance") 

abun_dif_list[[3]] <- abundance_tool_class_both_long2 %>% ungroup() %>%
  left_join(n_hab, by = c("habitat","tool")) %>%
  filter(tool == "DeepARG") %>% 
  group_by(tool, new_level, tools_labels, texture, datainput) %>%
  filter(new_level %in%  largestnewlevel$new_level[largestnewlevel$tool == "DeepARG"]) %>% 
  ggplot(aes(x = abundance, y = habitat_label, shape = datainput, pattern = texture, fill = tools_labels)) +
  geom_boxplot_pattern(outliers = F, 
                       position = position_dodge2(preserve = "single", width = 0.3, padding = 0), 
                       width = .9, pattern_color = "black", pattern_fill = "black", pattern_density = 0.1,
                       pattern_spacing = 0.05,
                       pattern_size =  0.4, color = "black", outlier.shape = NA, linewidth = 0.3)  +
  scale_pattern_manual(name = "",
                       values = c("no" = "none", "yes" = "stripe"),
                       labels = c("no" = "Short reads", "yes" = "Unigenes")) +
  guides(fill = "none", shape = "none", pattern = guide_legend(override.aes = list(fill = pal_7[7],
                                                                                   pattern = c("none", "stripe"),
                                                                                   pattern_color = "black", pattern_fill = "black",
                                                                                   pattern_size =  0.08,
                                                                                   pattern_density = 0.4, pattern_spacing = 0.01))) +
  scale_fill_manual(values = pal_7[c(7)]) +
  facet_grid(tools_labels ~ new_level, scales = "free",
             labeller = labeller(new_level = as_labeller(lab_fn, default = label_parsed))) +
  theme1 + theme(legend.position = "right") +
  theme(legend.position = "right", panel.spacing.x = unit(2, "pt")) +
  ylab("") +
  xlab("Relative abundance") 


abun_dif_list[[4]] <- abundance_tool_class_both_long2 %>% ungroup() %>%
  left_join(n_hab, by = c("habitat","tool")) %>%
  filter(tool == "fARGene") %>% 
  group_by(tool, new_level, tools_labels, texture, datainput) %>%
  filter(new_level %in%  largestnewlevel$new_level[largestnewlevel$tool == "fARGene"]) %>% 
  ggplot(aes(x = abundance, y = habitat_label, shape = datainput, pattern = texture, fill = tools_labels)) +
  geom_boxplot_pattern(outliers = F, 
                       position = position_dodge2(preserve = "single", width = 0.3, padding = 0), 
                       width = .9, pattern_color = "black", pattern_fill = "black", pattern_density = 0.1,
                       pattern_spacing = 0.05,
                       pattern_size =  0.4, color = "black", outlier.shape = NA, linewidth = 0.3)  +
  scale_pattern_manual(name = "",
                       values = c("no" = "none", "yes" = "stripe"),
                       labels = c("no" = "Short reads", "yes" = "Unigenes")) +
  guides(fill = "none", shape = "none", pattern = guide_legend(override.aes = list(fill = pal_7[1],
                                                                                   pattern = c("none", "stripe"),
                                                                                   pattern_color = "black", pattern_fill = "black",
                                                                                   pattern_size =  0.08,
                                                                                   pattern_density = 0.4, pattern_spacing = 0.01))) +
  scale_fill_manual(values = pal_7[c(6)]) +
  facet_grid(tools_labels ~ new_level, scales = "free",
             labeller = labeller(new_level = as_labeller(lab_fn, default = label_parsed))) +
  theme1 + theme(legend.position = "right") +
  theme(legend.position = "right", panel.spacing.x = unit(2, "pt")) +
  ylab("") +
  xlab("Relative abundance") 


p_class_habitat <- ((abun_dif_list[[1]] + ggtitle("b") + theme(legend.position = "none") +xlab(""))/
(abun_dif_list[[2]] + theme(legend.position = "none") + xlab("")) /
  #(abun_dif_list[[4]] + theme(legend.position = "none") + xlab("")) /
(abun_dif_list[[3]] + theme(legend.position = "none"))) 

#/
#(plot_for_legend_abundance  | txt_plot)) + patchwork::plot_layout(heights = c(4,4,4,2))


plot_class <- (((fc_plot + ggtitle("a") + theme(legend.position = "none"))| p_class_habitat ) + 
                 patchwork::plot_layout(widths = c(3,5))) /
((patchwork::wrap_elements(g_legend(fc_plot)) | (plot_for_legend_abundance | txt_plot)) +
  patchwork::plot_layout(widths = c(3, 5))) + 
  patchwork::plot_layout(heights = c(6,1))



ggsave("short_reads/plots/abundance_habitat_cor_with_fargene.svg", abundance_habitat_final, width = 180, height = 200, unit = "mm")
ggsave("short_reads/plots/difference_class_with_fargene.svg", plot_class, width = 180, height = 200, unit = "mm")



################################################################################
################################################################################
################################################################################


refdetected_sum2 <- refdetected %>%
  select(sample, habitat, tool, tools_labels, nintergene, nonlysrgene, nonlyunigene,
         nintercluster, nonlysrcluster, nonlyunicluster, nuncluster, nungene) %>%
  mutate(pintergene   = nintergene / nungene,
         punigene     = nonlyunigene / nungene,
         psrgene      = nonlysrgene / nungene,
         pintercluster = nintercluster / nuncluster,
         punicluster   = nonlyunicluster / nuncluster,
         psrcluster    = nonlysrcluster / nuncluster)

refdetected_sum1 <- refdetected %>%
  select(sample, habitat, tool, tools_labels, nintergene, nonlysrgene, nonlyunigene,
         nintercluster, nonlysrcluster, nonlyunicluster) %>%
  mutate(nunigene = nintergene + nonlyunigene,
         nsr = nintergene + nonlysrgene,
         nunigenecluster = nintercluster + nonlyunicluster,
         nsrcluster = nintercluster + nonlysrcluster) 

cor_lab2 <- refdetected_sum1 %>%
  select(sample, habitat, tools_labels, nunigene, nsr) %>%
  inner_join(refdetected_sum2 %>% select(sample, habitat, tools_labels, pintergene),
             by = c("sample", "habitat", "tools_labels")) %>%
  group_by(tools_labels, habitat) %>%
  summarise(n = n(),
            rho = if (n() >= 3) suppressWarnings(cor(nunigene, nsr, method = "spearman")) else NA_real_,
            med = median(pintergene, na.rm = TRUE) * 100,
            .groups = "drop") %>%
  mutate(label = paste0("n = ", scales::comma(n),
                        ifelse(is.na(rho), "", paste0("\n\u03c1 = ", formatC(rho, digits = 2, format = "f"))),
                        "\n",  "J.I. = ", round(med), "%"))


box_stats <- function(x) {
  q <- quantile(x, c(.25, .5, .75), na.rm = TRUE); iqr <- q[3] - q[1]
  tibble(w1 = min(x[x >= q[1] - 1.5 * iqr], na.rm = TRUE), q25 = q[1], med = q[2], q75 = q[3],
         w2 = max(x[x <= q[3] + 1.5 * iqr], na.rm = TRUE))
}

bx <- refdetected_sum1 %>%
  pivot_longer(c(nunigene, nsr), names_to = "inputdata", values_to = "n") %>%
  mutate(inputdata = recode(inputdata, nsr = "short reads", nunigene = "unigenes"),
         texture = ifelse(inputdata == "short reads", "yes", "no")) %>%
  group_by(habitat, tools_labels, inputdata, texture) %>%
  reframe(box_stats(n))

txt <- cor_lab2 %>%
  left_join(bx %>% group_by(tools_labels) %>% summarise(wmax = max(w2), .groups = "drop"),
            by = "tools_labels")


bx <- bx %>% 
  mutate(habitat = gsub(" ", "\n", habitat))

txt <- txt %>% 
  mutate(habitat = gsub(" ", "\n", habitat))



ref_genes_plot <- ggplot(bx, aes(x = inputdata, fill = tools_labels, pattern = texture)) +
  geom_boxplot_pattern(aes(ymin = w1, lower = q25, middle = med, upper = q75, ymax = w2),
                       stat = "identity",
                       position = position_dodge2(preserve = "single", width = 0.3, padding = 0),
                       width = .9, pattern_color = "black", pattern_fill = "black", pattern_density = 0.1,
                       pattern_spacing = 0.05, pattern_size = 0.4, color = "black", linewidth = 0.3) +
  geom_text(data = txt, aes(x = 1.5, y = wmax, label = label), inherit.aes = FALSE,
            hjust = 0.5, vjust = 0, size = general_size / ggplot2::.pt) +
  scale_fill_manual(values = setNames(pal_7[c(1, 3, 7)], c("RGI", "ResFinder", "DeepARG"))) +
  scale_pattern_manual(name = "", values = c("no" = "none", "yes" = "stripe"),
                       labels = c("no" = "Unigenes", "yes" = "Short reads")) +
  scale_x_discrete(expand = expansion(add = 0.6)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.4))) +
  facet_grid(tools_labels ~ habitat, scales = "free_y") +
  theme1 +
  theme(axis.text.x = element_blank(), legend.position = "none",
        strip.text.y = element_blank()) +
  xlab("") + ylab("Reference genes reported")



coverage_plot <- short %>%
  mutate(tools_labels = unname(tools_labels[tool])) %>%
  ggplot(aes(x = coverage, color = tools_labels)) +
  stat_ecdf(linewidth = 1) +
  scale_color_manual(values = setNames(pal_7[c(1, 3, 7)], c("RGI", "ResFinder", "DeepARG"))) +
  facet_grid(tools_labels ~ .) +
  labs(x = "Coverage of \nreference gene (%) \n by reads", y = "Cumulative proportion of hits") +
  theme1 +
  coord_cartesian(xlim = c(0, 103), expand = FALSE) +
  ylab("Empirical Cumulative \nDistribution Function") 

coverage_plot2 <- short %>%
  mutate(tools_labels = unname(tools_labels[tool])) %>%
  ggplot(aes(x = coverage, fill = tools_labels)) +
  geom_histogram(binwidth = 2, color = "black", linewidth = 0.2) +
  scale_fill_manual(values = setNames(pal_7[c(1, 3, 7)], c("RGI", "ResFinder", "DeepARG"))) +
  facet_grid(tools_labels ~ ., scales = "free_y") +
  labs(x = "Coverage of \nreference gene (%) \n by reads", y = "Number of hits") +
  theme1 +
  coord_cartesian(xlim = c(0, 103), expand = FALSE)

srfargene <- read.delim("short_reads/results/fargene_orfs.tsv")
srfargene$ARO <- unname(fargene2ARO[srfargene$class])
srfargene$new_level <- ARO_all$new_level[match(srfargene$ARO, ARO_all$Parent_ID)]
srfargene$original_name <- srfargene$sample
srfargene$sample <- metadata1$sample_id[match(srfargene$original_name, metadata1$original_name)]
srfargene$habitat <- metadata1$habitat[match(srfargene$sample, metadata1$sample_id)]

fg_number_genes <- abundance_class %>% filter(tool %in% "fARGene") %>% 
  filter(sample %in% fargene$sample) %>%
  mutate(new_level = gene) %>% 
  select(sample, tool, habitat, new_level, richness_no_rarified, tools_labels, texture) %>% 
  rename(n = richness_no_rarified) %>% 
  filter(sample %in% fargene$sample) %>% 
  mutate(inputdata = "Unigenes") %>% 
  bind_rows(srfargene %>% 
              filter(sample %in% fargene$sample) %>% 
              select(-c(ARO, class, original_name)) %>% 
              rename(n = n_orfs) %>% 
              mutate(tools_labels = "fARGene", texture = "yes") %>% 
              mutate(inputdata = "Short reads"))
  

fg <- fg_number_genes %>% group_by(sample, habitat, inputdata, texture) %>% summarise(n = sum(n), .groups = "drop") %>%
  tidyr::complete(tidyr::nesting(sample, habitat), inputdata, fill = list(n = 0)) %>%
  mutate(habitat = gsub(" ", "\n", habitat)) %>% 
  mutate(texture = ifelse(inputdata %in% "Short reads", "no", "yes"))


fgplot <- ggplot(fg, aes(x = inputdata, y = n, pattern = inputdata)) +
  geom_boxplot_pattern(outliers = FALSE, fill = pal_7[6],
                       position = position_dodge2(preserve = "single", width = 0.3, padding = 0),
                       width = .9, pattern_color = "black", pattern_fill = "black", pattern_density = 0.1,
                       pattern_spacing = 0.05, pattern_size = 0.4, color = "black", linewidth = 0.3) +
  geom_text(data = fg %>% pivot_wider(id_cols = c(sample, habitat), names_from = inputdata,
                                      values_from = n, values_fill = 0) %>%
              group_by(habitat) %>%
              summarise(label = paste0("n = ", scales::comma(n()),
                                       "\n\u03c1 = ", formatC(cor(Unigenes, `Short reads`, method = "spearman"),
                                                              digits = 2, format = "f"))),
            aes(x = 1.5, y = Inf, label = label), inherit.aes = FALSE,
            vjust = 1.1, size = general_size / ggplot2::.pt) +
  scale_pattern_manual(values = c("Unigenes" = "none", "Short reads" = "stripe")) +
  scale_x_discrete(expand = expansion(add = 0.6)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.3))) +
  facet_grid(. ~ habitat) +
  theme1 +
  theme(axis.text.x = element_blank(), legend.position = "none") +
  xlab("") + ylab("fARGene genes reported")

leg_fg <- ggplot(data.frame(y = c(2, 1), pat = c("none", "stripe"),
                            lab = c("Unigenes", "Assembled genes from short reads"))) +
  geom_tile_pattern(aes(x = 1, y = y, pattern = pat), fill = pal_7[6], color = "black",
                    pattern_color = "black", pattern_fill = "black",
                    pattern_density = 0.05, pattern_spacing = 0.08, pattern_angle = 45,
                    width = 0.5, height = 0.4, linewidth = 0.15) +
  geom_text(aes(x = 1.4, y = y, label = lab), hjust = 0, size = general_size / ggplot2::.pt) +
  scale_pattern_identity() +
  coord_cartesian(xlim = c(0.6, 6), ylim = c(0.5, 2.5)) +
  theme_void()

fgplot / leg_fg + patchwork::plot_layout(heights = c(10, 1))



alignfg <- read.delim("short_reads/results/fargene_orfs_from_short_reads_vs_unigenes.tsv",header = F)
names(alignfg) <- c("qseqid", "sseqid", "pident", "length", "qlen", "slen", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qcovhsp")
head(alignfg)
hist(alignfg$pident)

alignfg_plot <- alignfg %>% mutate(tools_labels = "fARGene") %>% 
  ggplot(aes(x = pident)) +
  stat_ecdf(linewidth = 1, color = pal_7[6]) +
  facet_grid(tools_labels ~ .) +
  labs(x = "Identity of assembled ORF \nfrom short reads to\nARGs from unigenes (%)", y = "Cumulative proportion of hits") +
  theme1 +
  coord_cartesian(xlim = c(min(alignfg$pident)-1, 101), expand = FALSE) +
  ylab("Empirical Cumulative \nDistribution Function") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
           label = paste0("n = ", scales::comma(nrow(alignfg)), "\ngenes"),
           size = general_size / ggplot2::.pt) 

alignfg_plot2 <- alignfg %>% mutate(tools_labels = "fARGene") %>%
  ggplot(aes(x = pident)) +
  geom_histogram(binwidth = 1, fill = pal_7[6], color = "black", linewidth = 0.2) +
  facet_grid(tools_labels ~ .) +
  labs(x = "Identity of assembled ORF \nfrom short reads to\nARGs from unigenes (%)",
       y = "Number of assembled ORFs") +
  theme1 +
  coord_cartesian(xlim = c(min(alignfg$pident) - 1, 101), expand = FALSE)


ref_genes_plots <- (((ref_genes_plot + ggtitle("a"))  | 
                      (coverage_plot + ggtitle("b"))) + 
  patchwork::plot_layout(widths = c(10,1)))

ref_genes_plots2 <- patchwork::wrap_plots(
  patchwork::wrap_plots(
  ref_genes_plots,
    patchwork::wrap_plots(fgplot + ggtitle("c") + theme(strip.text.x = element_blank(), legend.position = "none"), 
                          alignfg_plot + ggtitle("d"),
                          nrow = 1, widths = c(10, 1)), ncol = 1, heights = c(3, 1)),
  plot_for_legend_abundance,
  ncol = 1, heights = c(10, 1))


ggsave("short_reads/plots/ref_genes_plots_with_fargene.svg", ref_genes_plots2, width = 180, height = 180, unit = "mm")

# refdetected_sum2 %>%
#   pivot_longer(c(pintergene, punigene, psrgene), names_to = "refgenes", values_to = "p") %>%
#   mutate(refgenes = factor(recode(refgenes,
#                                   punigene   = "only unigenes",
#                                   pintergene = "intercept",
#                                   psrgene    = "only short reads"),
#                            levels = c("only unigenes", "intercept", "only short reads"))) %>%
#   ggplot(aes(x = refgenes, y = p, fill = tools_labels)) +
#   geom_boxplot(outliers = FALSE, linewidth = 0.3, width = 0.8) +
#   scale_fill_manual(values = setNames(pal_7[c(1, 3, 7)], c("RGI", "ResFinder", "DeepARG"))) +
#   scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
#   facet_grid(tools_labels ~ habitat) +
#   theme1 +
#   theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
#         legend.position = "none") +
#   xlab("") +
#   ylab("Proportion of genes reported")


# refdetected_sum1 %>%
#   pivot_longer(c(nunigenecluster, nsrcluster), names_to = "inputdata", values_to = "n") %>%
#   mutate(inputdata = recode(inputdata,
#                             nsrcluster      = "short reads",
#                             nunigenecluster = "unigenes"),
#          texture = ifelse(inputdata == "short reads", "yes", "no")) %>%
#   ggplot(aes(x = inputdata, y = n, fill = tools_labels, pattern = texture)) +
#   geom_boxplot_pattern(outliers = F,
#                        position = position_dodge2(preserve = "single", width = 0.3, padding = 0),
#                        width = .9, pattern_color = "black", pattern_fill = "black", pattern_density = 0.1,
#                        pattern_spacing = 0.05,
#                        pattern_size = 0.4, color = "black", outlier.shape = NA, linewidth = 0.3) +
#   scale_fill_manual(values = setNames(pal_7[c(1, 3, 7)], c("RGI", "ResFinder", "DeepARG"))) +
#   scale_pattern_manual(name = "",
#                        values = c("no" = "none", "yes" = "stripe"),
#                        labels = c("no" = "Unigenes", "yes" = "Short reads")) +
#   facet_grid(tools_labels ~ habitat, scales = "free_y") +
#   theme1 +
#   theme(axis.text.x = element_blank(),
#         legend.position = "none") +
#   xlab("") +
#   ylab("Reference clusters reported")


# refdetected_sum2 %>%
#   pivot_longer(c(pintercluster, punicluster, psrcluster), names_to = "refclusters", values_to = "p") %>%
#   mutate(refclusters = factor(recode(refclusters,
#                                      punicluster   = "only unigenes",
#                                      pintercluster = "intercept",
#                                      psrcluster    = "only short reads"),
#                               levels = c("only unigenes", "intercept", "only short reads"))) %>%
#   ggplot(aes(x = refclusters, y = p, fill = tools_labels)) +
#   geom_boxplot(outliers = FALSE, linewidth = 0.3, width = 0.8) +
#   scale_fill_manual(values = setNames(pal_7[c(1, 3, 7)], c("RGI", "ResFinder", "DeepARG"))) +
#   scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
#   facet_grid(tools_labels ~ habitat) +
#   theme1 +
#   theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
#         legend.position = "none") +
#   xlab("") +
#   ylab("Proportion of reference clusters reported")
