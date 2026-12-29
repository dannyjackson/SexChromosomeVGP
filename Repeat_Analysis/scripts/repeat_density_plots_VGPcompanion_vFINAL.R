#### Sex Chr Repeat Density Plots
library(ggplot2)
library(reshape2)
library(tidyverse)
library(dplyr)
library(viridis)
library(readr)
library(purrr)
library(data.table)
library(patchwork)
library(cowplot)
library(gridExtra)
library(ggdist)
library(ggrain)
library(ggh4x)
library(forcats)

###################

seq_report_dir      <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/seq_report_tsv/"
repeats_per_chr_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/repeats_per_chr/v2_summary_TSVs/"

## "full": strip GCA_/GCF_ prefix only, KEEP version.
## Used to match a seq_report file to the EXACT assembly build that was
## annotated for repeats 
normalize_acc_full <- function(x) str_replace(x, "^(GCA|GCF)_", "")

## "core": strip prefix AND version.
## Used ONLY to attach taxonomic metadata (Lineage, Group, Karyotype, etc.) from the curated sheet 
normalize_acc_core <- function(x) {
  x %>% str_replace("^(GCA|GCF)_", "") %>% str_replace("\\.\\d+$", "")
}

## =====================================================================
## STEP 0: Load repeat annotation TSVs 
## =====================================================================
special_hap2_species <- c(
  "Narcine_bancroftii", "Lepisosteus_oculatus", "Bos_taurus",
  "Lycaon_pictus", "Dama_dama", "Panthera_onca", "Aulostomus_maculatus", "Anniella_stebbinsi"
)

repeat_files <- list.files(repeats_per_chr_dir,
                           pattern = "_perchr_repeats_(v2|bedtools)\\.tsv$",
                           full.names = TRUE)

repeat_df <- repeat_files %>%
  set_names(basename(.)) %>%
  map_dfr(~ suppressWarnings(read_tsv(.x, col_types = cols(
    .default = col_double(),
    Species = col_character(), Accession = col_character(), Haplotype = col_character(),
    Annotation = col_character(), Repeat_type = col_character(), TE_Family = col_character()
  ))), .id = "Source_file")

## Fix parsing issue for hap2 species names & accessions (old v2 files)
repeat_df <- repeat_df %>%
  mutate(
    .broken   = Accession %in% c("hap1", "hap2"),
    Haplotype = if_else(.broken, Accession, Haplotype),
    Accession = if_else(.broken, str_extract(Species, "(GCA|GCF)_[0-9]+\\.[0-9]+"), Accession),
    Species   = if_else(.broken, str_remove(Species, "_(GCA|GCF)_[0-9]+\\.[0-9]+$"), Species)
  ) %>%
  dplyr::select(-.broken)

## One file per Species x Haplotype: EarlGrey > new-pipeline RepeatMasker > old v2
if (!"Annotation" %in% names(repeat_df)) repeat_df$Annotation <- NA_character_
repeat_df <- repeat_df %>% mutate(Annotation = coalesce(Annotation, "rmsk_v2"))

repeat_file_pick <- repeat_df %>%
  distinct(Species, Haplotype, Accession, Annotation, Source_file) %>%
  mutate(pref = case_when(Annotation == "earlgrey" ~ 1L,
                          Annotation == "rmsk"     ~ 2L,
                          Annotation == "rmsk_v2"  ~ 3L,
                          TRUE                     ~ 99L)) %>%
  group_by(Species, Haplotype) %>%
  arrange(pref, .by_group = TRUE) %>%
  mutate(n_files = n(), keep = row_number() == 1) %>%
  ungroup()

repeat_file_pick %>%
  filter(n_files > 1) %>%
  dplyr::select(Species, Haplotype, Accession, Annotation, keep, Source_file) %>%
  print(n = Inf)

repeat_df <- repeat_df %>%
  semi_join(filter(repeat_file_pick, keep), by = "Source_file")

repeat_df_filtered <- repeat_df %>%
  filter(Haplotype == "hap1" | Species %in% special_hap2_species)

repeat_acc_lookup <- repeat_df_filtered %>%
  distinct(Species, Haplotype, Accession) %>%
  mutate(Acc_core = normalize_acc_core(Accession))

## Should be empty now
repeat_acc_lookup %>% count(Species, Haplotype) %>% filter(n > 1)

## =====================================================================
## STEP 1: Select seq_report files that match the repeat-TSV accession 
## =====================================================================
select_seq_report_files_by_repeat_acc <- function(dir, hap_suffix, repeat_acc_lookup) {
  pattern <- paste0("\\.", hap_suffix, "_seq_report\\.tsv$")
  files <- list.files(dir, pattern = pattern, full.names = TRUE)
  
  tbl <- tibble(file = files) %>%
    mutate(
      base      = basename(file),
      Accession = str_extract(base, "GC[AF]_\\d+\\.\\d+"),
      Species   = str_remove(base, paste0("_", Accession, "\\.", hap_suffix, "_seq_report\\.tsv$")),
      Acc_core  = normalize_acc_core(Accession),
      Acc_full  = normalize_acc_full(Accession),               # number + version, no prefix
      Version   = as.integer(str_extract(Accession, "\\d+$"))
    )
  
  repeat_lookup_hap <- repeat_acc_lookup %>%
    filter(Haplotype == hap_suffix) %>%
    transmute(
      Species,
      Accession_repeat = Accession,
      Acc_core_repeat  = normalize_acc_core(Accession),
      Acc_full_repeat  = normalize_acc_full(Accession),
      Version_repeat   = as.integer(str_extract(Accession, "\\d+$"))
    )
  
  # candidates = same species AND same accession number (any prefix, any version)
  selected <- tbl %>%
    inner_join(repeat_lookup_hap, by = c("Species", "Acc_core" = "Acc_core_repeat")) %>%
    mutate(
      match_type = case_when(
        Accession == Accession_repeat ~ "exact",
        Acc_full  == Acc_full_repeat  ~ "gca_gcf_twin",
        TRUE                          ~ "other_version"
      ),
      match_rank = match(match_type, c("exact", "gca_gcf_twin", "other_version")),
      version_gap = abs(Version - Version_repeat)
    ) %>%
    arrange(Species, match_rank, version_gap, desc(Version),
            Accession != Accession_repeat & str_sub(Accession, 1, 3) != str_sub(Accession_repeat, 1, 3)) %>%
    distinct(Species, .keep_all = TRUE)
  
  fallback <- selected %>% filter(match_type != "exact")
  if (nrow(fallback) > 0) {
    message(nrow(fallback), " species (", hap_suffix,
            ") using a seq_report that is NOT the exact repeat accession:")
    print(fallback %>%
            dplyr::select(Species, Accession_repeat, Seq_report_used = Accession, match_type),
          n = Inf)
  }
  
  no_seqreport <- repeat_lookup_hap %>% filter(!Species %in% selected$Species)
  if (nrow(no_seqreport) > 0) {
    message(nrow(no_seqreport), " species (", hap_suffix,
            ") have repeat annotations but no seq_report with that accession number in any version:")
    print(no_seqreport %>% dplyr::select(Species, Accession_repeat), n = Inf)
  }
  
  selected %>% rename(Seq_report_accession = Accession)
}

read_seq_report <- function(file, species, accession_repeat, seq_report_accession = NA_character_) {
  df <- read_tsv(file, col_names = TRUE, show_col_types = FALSE,
                 col_types = cols(.default = col_character()))
  if (!"Seq length" %in% names(df)) {
    warning("No 'Seq length' column for ", species, " (", basename(file), ")")
    df <- df %>% mutate(`Seq length` = NA_real_)
  } else {
    df <- df %>% mutate(`Seq length` = as.numeric(`Seq length`))
  }
  df %>% mutate(
    Seq_report_accession = seq_report_accession,   # what was actually read
    `Assembly Accession` = accession_repeat        # relabel to ground truth (repeat accession)
  )
}

hap1_selected <- select_seq_report_files_by_repeat_acc(seq_report_dir, "hap1", repeat_acc_lookup)

VGP_seq_report_df <- hap1_selected %>%
  dplyr::select(file, Species, Accession_repeat, Seq_report_accession) %>%
  purrr::pmap_dfr(function(file, Species, Accession_repeat, Seq_report_accession) {
    read_seq_report(file, Species, Accession_repeat, Seq_report_accession) %>%
      mutate(Species = Species, Haplotype = "hap1")
  })

hap2_selected <- select_seq_report_files_by_repeat_acc(seq_report_dir, "hap2", repeat_acc_lookup) %>%
  filter(Species %in% special_hap2_species)

hap2_seq_report_df <- hap2_selected %>%
  dplyr::select(file, Species, Accession_repeat) %>%
  purrr::pmap_dfr(function(file, Species, Accession_repeat) {
    read_seq_report(file, Species, Accession_repeat) %>%
      mutate(Species = Species, Haplotype = "hap2")
  })


## Make sure no duplicates
VGP_seq_report_df %>%
  distinct(Species, `Assembly Accession`) %>%
  count(`Assembly Accession`) %>%
  filter(n > 1)

VGP_sex_df_curated <- as.data.frame(read_tsv("~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/spreadsheets/VGP_OrdinalList_Phase1Freeze_v1.2_Sept.30.2025_sex_chrs_HalfDeep_SCINKD_v2.tsv", col_names = T))
VGP_sex_df_curated <- VGP_sex_df_curated %>%
  mutate(Accession_for_main_haplotype.vFinal = if_else(
    Scientific.Name == "Macaca fascicularis" & is.na(Accession_num_main_haplotype),
    "GCF_037993035.2", Accession_num_main_haplotype))

non_sex_limited_patterns <- c("^X$", "^Z$", "^X[0-9]+$", "^Z[0-9]+$")
sex_limited_patterns     <- c("^Y$", "^W$", "^Y[0-9]+$", "^W[0-9]+$")
all_sex_patterns <- c(non_sex_limited_patterns, sex_limited_patterns)
all_sex_regex <- paste(all_sex_patterns, collapse = "|")

VGP_seq_report_all_sex_chr <- VGP_seq_report_df %>%
  filter(str_detect(`Chromosome name`, all_sex_regex))

#write_tsv(VGP_seq_report_all_sex_chr, file = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/VGP_freeze_hap1_combined_sexchroms_seq_reports.tsv")

VGP_seq_report_combined <- bind_rows(
  VGP_seq_report_df,
  hap2_seq_report_df
)
VGP_seq_report_combined %>% filter(Species == "Panthera_onca" & `Chromosome name` == "Y")
VGP_seq_report_combined %>% filter(Species == "Zootoca_vivipara" & `Chromosome name` == "W")
VGP_seq_report_combined %>% filter(Species == "Anniella_stebbinsi" & `Chromosome name` == "Z")

VGP_seq_report_combined <- VGP_seq_report_combined %>%
  mutate(
    `Chromosome name` = case_when(
      Species == "Narcine_bancroftii" & Haplotype == "hap2" & `Chromosome name` == "12" ~ "Y",
      Species == "Narcine_bancroftii" & Haplotype == "hap1" & `Chromosome name` == "12" ~ "X",
      Species == "Lepisosteus_oculatus" & Haplotype == "hap2" & `Chromosome name` == "14" ~ "X1",
      Species == "Lepisosteus_oculatus" & Haplotype == "hap2" & `Chromosome name` == "18" ~ "X2",
      Species == "Lepisosteus_oculatus" & Haplotype == "hap1" & `Chromosome name` == "14" ~ "Y1",
      Species == "Lepisosteus_oculatus" & Haplotype == "hap1" & `Chromosome name` == "18" ~ "Y2",
      Species == "Aulostomus_maculatus" & Haplotype == "hap2" & `Chromosome name` == "14" ~ "Z",
      Species == "Aulostomus_maculatus" & Haplotype == "hap1" & `Chromosome name` == "14" ~ "W",
      TRUE ~ `Chromosome name`
    )
  )

VGP_seq_report_combined %>% filter(Species == "Panthera_onca" & `Chromosome name` == "Y")
VGP_seq_report_combined %>% filter(Species == "Myotis_myotis" & `Chromosome name` == "X")

VGP_seq_report_combined %>% filter(Species == "Aquila_chrysaetos_chrysaetos" & `Chromosome name` == "Z")

VGP_seq_report_combined_filt <- VGP_seq_report_combined %>%
  dplyr::filter(`Assembly Accession` !="GCA_047715975.1") %>% ## Bradypodion (no sex chr annot)
  #dplyr::filter(`Assembly Accession` !="GCA_024139225.1") %>% # Sorex
  #dplyr::filter(`Assembly Accession` !="GCA_041834305.1")  %>% ## Megaptera_novaeanglia
  dplyr::filter(`Assembly Accession` !="GCA_017639515.1")  %>%## Carcharodon because "X and Y' not homologous chrs
  dplyr::filter(!Species %in% c("Ornithorhynchus_anatinus", "Tachyglossus_aculeatus", "Bradypodion_pumilum",
                                "Carcharodon_carcharias")) #%>%
  #dplyr::filter(!(`Seq length` < 3e6)) 

## Add hap 2 sex chrs to combined df
hap2_map <- VGP_sex_df_curated %>%
  dplyr::select(Accession_num_main_haplotype, Accession_nums_other_high_quality_haplotypes) %>%
  dplyr::filter(!is.na(Accession_nums_other_high_quality_haplotypes),
                Accession_nums_other_high_quality_haplotypes != "") %>%
  separate_rows(Accession_nums_other_high_quality_haplotypes, sep = "[,; ]+") %>%
  rename(Accession_num_hap2 = Accession_nums_other_high_quality_haplotypes) %>%
  mutate(
    Acc_core_main = normalize_acc_core(Accession_num_main_haplotype),
    Acc_core_hap2 = normalize_acc_core(Accession_num_hap2)
  )
hap2_map
# Function to get sum of chromosome lengths by pattern type
sum_chr_lengths_by_type <- function(df, chr_col, len_col, patterns) {
  pattern_regex <- paste(patterns, collapse = "|")
  df %>%
    filter(str_detect(!!sym(chr_col), pattern_regex)) %>%
    group_by(`Assembly Accession`) %>%
    summarise(TotalLength = sum(!!sym(len_col), na.rm = TRUE), .groups = "drop") %>%
    mutate(Acc_core = normalize_acc_core(`Assembly Accession`))
}

# Get lengths for non-sex-limited and sex-limited chromosomes
non_sex_limited <- sum_chr_lengths_by_type(VGP_seq_report_combined_filt, "Chromosome name", "Seq length", non_sex_limited_patterns) %>%
  rename(NonSexLimitedChrLength = TotalLength)

sex_limited <- sum_chr_lengths_by_type(VGP_seq_report_combined_filt, "Chromosome name", "Seq length", sex_limited_patterns) %>%
  rename(SexLimitedChrLength = TotalLength)


chrom_total_lengths <- VGP_seq_report_combined %>%
  dplyr::filter(Role %in% c("assembled-molecule", "unlocalized-scaffold")) %>%
  dplyr::group_by(Species, `Assembly Accession`, Haplotype, `Chromosome name`) %>%
  dplyr::summarise(Total_length = sum(`Seq length`, na.rm = TRUE), .groups = "drop")

VGP_seq_report_combined <- VGP_seq_report_combined %>%
  dplyr::filter(`Chromosome name` != "MT")
VGP_seq_report_combined %>% filter(Species == "Aquila_chrysaetos_chrysaetos" & `Chromosome name` == "Z")


VGP_seq_report_combined_4Mb <- chrom_total_lengths %>%
  dplyr::filter(Total_length < 4e6)

#view(VGP_seq_report_combined_4Mb)

#write_tsv(VGP_seq_report_combined_4Mb, file = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/VGP_seq_reports_4Mb_chrs_removed_from_analyses.tsv")

# Hap2 non-sex-limited (e.g. Lepisosteus X1/X2 in hap2)
hap2_non_sex_for_main <- hap2_map %>%
  left_join(non_sex_limited, by = c("Acc_core_hap2" = "Acc_core")) %>%
  group_by(Accession_num_main_haplotype) %>%
  summarise(NonSexLimitedChrLength_hap2 = sum(NonSexLimitedChrLength, na.rm = TRUE), .groups = "drop")
hap2_non_sex_for_main

hap2_sex_for_main <- hap2_map %>%
  left_join(sex_limited, by = c("Acc_core_hap2" = "Acc_core")) %>%
  group_by(Accession_num_main_haplotype) %>%
  summarise(SexLimitedChrLength_hap2 = sum(SexLimitedChrLength, na.rm = TRUE), .groups = "drop")

hap2_sex_for_main
#view(VGP_seq_report_combined_filt)


# Load your curated metadata
# Replace this with your actual dataframe if already in memory
# VGP_sex_df_curated <- read_csv("your_curated_file.csv") # if needed

# Ensure numeric Assembly.Size
VGP_sex_df_curated <- VGP_sex_df_curated %>%
  mutate(Assembly.Size = as.numeric(gsub(",", "", Assembly.Size)))

########## Old code:

Patagioenas_fasciata_refseq_tsv <- read_tsv("~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Patagioenas_fasciata_GCF_037038585.1.hap1_seq_report.tsv",
                                           col_names = TRUE)

# species you want to replace in the combined df
swap_species <- c("Patagioenas_fasciata")

# 1) remove their current (GenBank-based) rows from the combined hap1 df
VGP_seq_report_df_hap1_swapped <- VGP_seq_report_df %>%
  filter(!Species %in% swap_species)

# 2) take the RefSeq TSVs, add Species/Haplotype, and make columns match the combined df
#scyl_refseq_hap1 <- Scyliorhinus_canicula_refseq_tsv %>%
#  mutate(Species = "Scyliorhinus_canicula", Haplotype = "hap1")

pata_refseq_hap1 <- read_seq_report(
  file             = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Patagioenas_fasciata_GCF_037038585.1.hap1_seq_report.tsv",
  species          = "Patagioenas_fasciata",
  accession_repeat = "GCF_037038585.1"
) %>%
  mutate(Species = "Patagioenas_fasciata", Haplotype = "hap1")

# If combined df has extra columns (e.g. 17 vs 15), align them safely:
refseq_rows <- bind_rows(pata_refseq_hap1) %>%
  # keep only columns that exist in the combined df
  dplyr::select(any_of(names(VGP_seq_report_df_hap1_swapped))) %>%
  # add any missing columns (present in combined df but absent in refseq tsvs) as NA
  { 
    missing <- setdiff(names(VGP_seq_report_df_hap1_swapped), names(.))
    if (length(missing)) mutate(., across(all_of(missing), ~NA))
    else .
  } %>%
  # reorder columns to match
  dplyr::select(all_of(names(VGP_seq_report_df_hap1_swapped)))

# 3) bind back in
VGP_seq_report_df_hap1_swapped <- bind_rows(
  VGP_seq_report_df_hap1_swapped,
  refseq_rows
)
# Join and calculate percentages
VGP_sex_df_merged <- VGP_sex_df_curated %>%
  mutate(Acc_core = normalize_acc_core(Accession_num_main_haplotype)) %>%
  left_join(non_sex_limited %>% dplyr::select(-`Assembly Accession`), by = "Acc_core") %>%
  left_join(sex_limited %>% dplyr::select(-`Assembly Accession`), by = "Acc_core") %>%
  left_join(hap2_non_sex_for_main, by = "Accession_num_main_haplotype") %>%
  left_join(hap2_sex_for_main, by = "Accession_num_main_haplotype") %>%
  dplyr::mutate(
    NonSexLimitedChrLength = coalesce(NonSexLimitedChrLength, 0) + coalesce(NonSexLimitedChrLength_hap2, 0),
    SexLimitedChrLength    = coalesce(SexLimitedChrLength, 0)    + coalesce(SexLimitedChrLength_hap2, 0),
    NonSexLimitedPct = round(100 * NonSexLimitedChrLength / Assembly.Size, 3),
    SexLimitedPct    = round(100 * SexLimitedChrLength / Assembly.Size, 3)
  ) %>%
  dplyr::select(-NonSexLimitedChrLength_hap2, -SexLimitedChrLength_hap2)

VGP_sex_df_merged <- VGP_sex_df_merged %>%
  dplyr::mutate(
    Group = case_when(
      Lineage %in% c("Mammals") ~ "Mammals",
      Lineage %in% c("Birds") ~ "Birds",
      #Lineage %in% c("Amphibians") ~ "Amphibians",
      Lineage %in% c("Invertebrates") ~ "Invertebrates",
      #Superorder %in% c("Testudines (Cryptodira)", "Testudines (Pleurodira)", "Crocodylia") ~ "Turtles &\nCrocodilians",
      Superorder %in% c("Actinopterygii-Ray-finned fishes") ~ "Ray-finned Fishes",
      Superorder %in% c("Chondrichthyes-Cartilaginous fishes") ~ "Cartilaginous Fishes",
      Superorder %in% c("Squamata") ~ "Lepidosaurs",
      TRUE ~ "Other"
    )
  )

# View result
glimpse(VGP_sex_df_merged)
group_order <- c("Mammals", "Birds", "Lepidosaurs", "Ray-finned Fishes", "Cartilaginous Fishes", 
                 "Invertebrates", "Other")

VGP_sex_df_merged <- VGP_sex_df_merged %>%
  mutate(Group = factor(Group, levels = group_order))


VGP_sex_df_filtered_merged <- VGP_sex_df_merged %>% 
  dplyr::filter(!NonSexLimitedChrLength == 0) 

VGP_sex_df_filtered_merged %>% filter(Scientific.Name == "Aquila chrysaetos")

###############################
## Repeats per chromosome:

sex_chr_regex <- "^(Chr)?(X|Y|Z|W)[0-9]*$"


## Reorder repeat category:
repeat_order <- c(
  "allRepeats", "LINEs/PLEs", "SINEs", "LTRs", "DNA", "RC",
  "Unknown", "Satellite", "Simple_repeat", "Low_complexity", "Structural_RNAs"
)
## Convert df from wide to long format
repeat_long <- repeat_df_filtered %>%
  pivot_longer(
    cols = starts_with("Chr"),
    names_to = "Chromosome",
    values_to = "RepeatPercent"
  ) %>%
  dplyr::filter(!is.na(RepeatPercent)) #%>%
  #dplyr::mutate(
   # Repeat_type = recode(Repeat_type, allRepeats = "Total_Repeats"),
  #  Repeat_type = factor(Repeat_type, levels = recode(repeat_order, allRepeats = "Total_Repeats"))
  #)


# 1) Renames
rename_rules <- tibble::tribble(
  ~Species,               ~hap,   ~from_chr, ~to_chr,
  "Narcine_bancroftii",   "hap1", "Chr12",   "ChrX",
  "Lepisosteus_oculatus", "hap1", "Chr14",   "ChrY1",
  "Lepisosteus_oculatus", "hap1", "Chr18",   "ChrY2",
  "Aulostomus_maculatus", "hap1", "Chr14",   "ChrW",
)

#swap_rules <- tibble::tribble( ~Species,              ~hap,   ~chr_a,  ~chr_b,
#  "Acanthisitta_chloris","hap1", "ChrZ",  "ChrW")

# 2) Overlays: take ONLY these donor-hap chromosomes and move them onto hap1
overlay_rules <- tibble::tribble(
  ~Species,               ~donor_hap, ~target_hap, ~from_chr, ~to_chr,
  "Narcine_bancroftii",   "hap2",     "hap1",      "Chr12",   "ChrY",
  "Lepisosteus_oculatus", "hap2",     "hap1",      "Chr14",   "ChrX1",
  "Lepisosteus_oculatus", "hap2",     "hap1",      "Chr18",   "ChrX2",
  "Aulostomus_maculatus", "hap2",     "hap1",      "Chr14",   "ChrZ",
  "Panthera_onca",        "hap2",     "hap1",      "ChrX",    "ChrX",
  "Panthera_onca",        "hap2",     "hap1",      "ChrY",    "ChrY",
  "Dama_dama",            "hap2",     "hap1",      "ChrY",    "ChrY",
  "Lycaon_pictus",        "hap2",     "hap1",      "ChrY",    "ChrY",
  "Bos_taurus",           "hap2",     "hap1",      "ChrY",    "ChrY",
  "Anniella_stebbinsi",   "hap2",     "hap1",      "ChrZ",    "ChrZ"
)

apply_chr_swaps <- function(df, swap_rules) {
  
  if (nrow(swap_rules) == 0) return(df)
  
  # attach rules (chr_a/chr_b) onto each row
  df2 <- df %>%
    left_join(swap_rules, by = c("Species" = "Species", "Haplotype" = "hap"))
  
  # do the swap only when BOTH exist in that Species+Haplotype
  df2 %>%
    group_by(Species, Haplotype) %>%
    dplyr::mutate(
      .do_swap = !is.na(first(chr_a)) & !is.na(first(chr_b)) &
        any(Chromosome == first(chr_a), na.rm = TRUE) &
        any(Chromosome == first(chr_b), na.rm = TRUE),
      
      Chromosome = case_when(
        .do_swap & Chromosome == first(chr_a) ~ "__SWAP_TMP__",
        .do_swap & Chromosome == first(chr_b) ~ first(chr_a),
        TRUE ~ Chromosome
      ),
      Chromosome = case_when(
        Chromosome == "__SWAP_TMP__" ~ first(chr_b),
        TRUE ~ Chromosome
      )
    ) %>%
    ungroup() %>%
    dplyr::select(-any_of(c("hap", "chr_a", "chr_b", ".do_swap")))
}


apply_rename_and_overlay <- function(repeat_long, rename_rules, overlay_rules, hap2_map = NULL, swap_rules = NULL) {
  # Ensure Len_hap exists (for pre-overlay rows)
  if (!"Len_hap" %in% names(repeat_long)) {
    repeat_long <- repeat_long %>% mutate(Len_hap = Haplotype)
  }
  
  # A) in-place renames
  out <- repeat_long %>%
    left_join(
      rename_rules,
      by = c("Species" = "Species", "Haplotype" = "hap", "Chromosome" = "from_chr")
    ) %>%
    dplyr::mutate(Chromosome = if_else(!is.na(to_chr), to_chr, Chromosome)) %>%
    dplyr::select(-any_of(c("hap", "to_chr", "from_chr")))
  
  # A2) swaps
  if (!is.null(swap_rules)) {
    out <- apply_chr_swaps(out, swap_rules)
  }
  
  # default: lengths come from the same hap as the plotted row
  out <- out %>% mutate(Len_hap = Haplotype)
  
  # B) overlays: donor hap rows moved onto hap1, but lengths must be looked up on donor hap
  if (nrow(overlay_rules) > 0) {
    
    rules2 <- overlay_rules %>%
      distinct(Species, donor_hap, from_chr, to_chr, target_hap) %>%
      rename(to_chr_rule = to_chr, target_hap_rule = target_hap)
    
    donor_rows <- out %>%
      inner_join(
        rules2,
        by = c("Species" = "Species", "Haplotype" = "donor_hap", "Chromosome" = "from_chr")
      ) %>%
      mutate(
        Chromosome = to_chr_rule,
        Len_hap    = Haplotype,        # <- lengths come from hap2
        Haplotype  = target_hap_rule   # <- plotted on hap1
      ) %>%
      dplyr::select(-any_of(c("from_chr", "to_chr_rule", "target_hap_rule")))
    
    # Map donor accession -> main accession 
    ## Relabel donor rows to the TARGET haplotype's accession for that species.
    ## hap2_map first (if provided), then fall back to the accession already on
    ## the target-hap rows -- so species missing from the metadata sheet
    ## (e.g. Anniella) still collapse into one Acc_core.
    ## Relabel donor rows to the TARGET haplotype's accession for that species.
    ## hap2_map first (if provided), then fall back to the accession already on
    ## the target-hap rows -- so species missing from the metadata sheet
    ## (e.g. Anniella) still collapse into one Acc_core.
    if (!is.null(hap2_map)) {
      donor_rows <- donor_rows %>%
        left_join(dplyr::select(hap2_map, Accession_num_hap2, Accession_num_main_haplotype),
                  by = c("Accession" = "Accession_num_hap2")) %>%
        mutate(Accession = coalesce(Accession_num_main_haplotype, Accession)) %>%
        dplyr::select(-Accession_num_main_haplotype)
    }
    
    target_acc <- out %>%
      anti_join(overlay_rules %>% distinct(Species, donor_hap),
                by = c("Species" = "Species", "Haplotype" = "donor_hap")) %>%
      distinct(Species, Haplotype, Accession) %>%
      group_by(Species, Haplotype) %>%
      summarise(Accession_target = first(Accession), .groups = "drop")
    
    donor_rows <- donor_rows %>%
      left_join(target_acc, by = c("Species", "Haplotype")) %>%   # Haplotype is already target_hap here
      mutate(Accession = coalesce(Accession_target, Accession)) %>%
      dplyr::select(-Accession_target)
    
    donor_species_haps <- overlay_rules %>% distinct(Species, donor_hap)
    
    out_no_donor <- out %>%
      anti_join(donor_species_haps, by = c("Species" = "Species", "Haplotype" = "donor_hap"))
    
    out <- bind_rows(out_no_donor, donor_rows)
  }
  
  out
}

repeat_df %>%
  filter(Species == "Panthera_onca") %>%
  count(Accession, Haplotype)
repeat_df %>%
  filter(Species == "Lepisosteus_oculatus") #%>% count(Accession, Haplotype)

repeat_df %>% filter(Species == "Aquila_chrysaetos")
repeat_df %>% filter(Species == "Anniella_stebbinsi")

repeat_long <- apply_rename_and_overlay(
  repeat_long   = repeat_long,
  rename_rules  = rename_rules,
  overlay_rules = overlay_rules,
  hap2_map      = hap2_map,
  swap_rules    = NULL          # <- changed from swap_rules
)
print(repeat_long %>%
  filter(Species == "Acanthisitta_chloris", Haplotype == "hap1"), n = 40)

print(repeat_long %>%
        filter(Species == "Lepisosteus_oculatus", Haplotype == "hap1"), n = 40)
print(repeat_long %>%
        filter(Species == "Anniella_stebbinsi", Haplotype == "hap1", Chromosome == "ChrZ"), n = 40)

is_major <- function(x) is.na(x) | x == "NA"

repeat_long_major <- repeat_long %>%
  filter(is_major(TE_Family))

##########################################

## 1) Chromosome lengths 
## Real lengths for every chromosome, including small ones (unfiltered source)
VGP_seq_report_combined_raw <- bind_rows(VGP_seq_report_df, hap2_seq_report_df)

chrom_lengths_raw <- VGP_seq_report_combined_raw %>%
  dplyr::filter(Role %in% c("assembled-molecule", "unlocalized-scaffold")) %>%   # added
  transmute(
    Species,
    Accession  = `Assembly Accession`,
    Haplotype,
    Chromosome = paste0("Chr", `Chromosome name`),
    Seq_length = as.numeric(`Seq length`)
  ) %>%
  group_by(Species, Accession, Haplotype, Chromosome) %>%
  summarise(Seq_length = sum(Seq_length, na.rm = TRUE), .groups = "drop")   # max() -> sum()

## Run it through the SAME rename/overlay pipeline used for repeat_long_boxp,
## so Acc_core/Len_hap end up in identical key-space on both sides.
## (apply_rename_and_overlay only touches Species/Haplotype/Chromosome/Accession
## internally, so it works fine on a lengths-only table -- no Repeat_type/TE_Family needed.)
chrom_lengths_all <- apply_rename_and_overlay(
  repeat_long   = chrom_lengths_raw %>% rename(RepeatPercent = Seq_length),  # reuse the function's expected column name
  rename_rules  = rename_rules,
  overlay_rules = overlay_rules,
  hap2_map      = hap2_map,
  swap_rules    = NULL
) %>%
  rename(Seq_length = RepeatPercent) %>%
  mutate(Acc_core = normalize_acc_core(Accession)) %>%
  filter(Haplotype == "hap1") %>%                       # match repeat_long_boxp's own filter
  distinct(Species, Acc_core, Len_hap, Chromosome, Seq_length)

#print(chrom_lengths_raw %>% dplyr::filter(Species == "Acanthisitta_chloris") %>% dplyr::select(Chromosome, Seq_length), n = 40)  # pre-swap
#print(chrom_lengths_all %>% dplyr::filter(Species == "Acanthisitta_chloris") %>% dplyr::select(Chromosome, Seq_length), n = 40)   # post-swap

print(chrom_lengths_all %>% dplyr:: filter(Species == "Panthera_onca"), n = 30)
print(chrom_lengths_all %>% dplyr:: filter(Species == "Aquila_chrysaetos"), n = 40)


repeat_df_filtered_major <- repeat_df_filtered %>%
  filter(is_major(TE_Family)) %>%
  filter(Haplotype == "hap1" | Species %in% special_hap2_species) %>%  # <-- keep donor hap2
  mutate(Acc_core = normalize_acc_core(Accession))

# BEFORE: raw wide-format repeat TSV, look at the ChrZ/ChrW columns directly
repeat_df_filtered_major %>%
  dplyr::filter(Species == "Acanthisitta_chloris", Repeat_type == "allRepeats") %>%
  dplyr::select(Species, Accession, Haplotype, ChrZ, ChrW)

#view(repeat_df_filtered_major)
repeat_long_boxp <- repeat_df_filtered_major %>%
  pivot_longer(
    cols      = starts_with("Chr"),
    names_to  = "Chromosome",
    values_to = "RepeatPercent"
  ) %>%
  dplyr::filter(!is.na(RepeatPercent)) %>%
  dplyr::mutate(
    #Repeat_type = recode(Repeat_type, allRepeats = "Total_Repeats"),
    #Repeat_type = factor(Repeat_type, levels = recode(repeat_order, allRepeats = "Total_Repeats")),
    Acc_core    = normalize_acc_core(Accession),
    Len_hap     = Haplotype              # <- default: lengths come from same hap
  )

repeat_long_boxp %>% filter(Species== "Narcine_bancroftii" & Chromosome == "ChrY")
print(repeat_long_boxp %>% dplyr:: filter(Species == "Aquila_chrysaetos"), n = 40)

## Add sex chrs from hap2s and rename previously unassigned sex chrs
## repeat_long_boxp 
repeat_long_boxp <- apply_rename_and_overlay(
  repeat_long   = repeat_long_boxp,
  rename_rules  = rename_rules,
  overlay_rules = overlay_rules,
  hap2_map      = hap2_map,
  swap_rules    = NULL          # <- changed from swap_rules
) %>%
  mutate(Acc_core = normalize_acc_core(Accession)) %>%
  filter(Haplotype == "hap1")

repeat_long_boxp %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")
repeat_long_boxp %>% filter(Species== "Narcine_bancroftii" & Chromosome == "ChrY")

repeat_long_boxp %>%
  dplyr::filter(Species == "Acanthisitta_chloris", Repeat_type == "allRepeats", Chromosome %in% c("ChrZ", "ChrW")) %>%
  dplyr::select(Chromosome, RepeatPercent)

accession_to_group_u <- VGP_sex_df_merged %>%   # <-- recommend unfiltered
  transmute(
    Acc_core = normalize_acc_core(Accession_num_main_haplotype),
    Group,
    Lineage
  ) %>%
  distinct(Acc_core, Group, Lineage) %>%
  group_by(Acc_core) %>%
  summarise(Group = first(Group), Lineage = first(Lineage), .groups = "drop")

accession_to_group_u2 <- accession_to_group_u %>%
  rename(Group_acc = Group, Lineage_acc = Lineage)


#view(species_to_group_u)
species_to_group_u <- VGP_sex_df_merged %>%
  transmute(
    Species = str_replace_all(str_trim(Scientific.Name), "\\s+", "_"),
    Group,
    Lineage
  ) %>%
  distinct(Species, Group, Lineage) %>%
  group_by(Species) %>%
  summarise(Group = first(Group), Lineage = first(Lineage), .groups = "drop")

species_to_group_u2 <- species_to_group_u %>%
  rename(Group_sp = Group, Lineage_sp = Lineage)

repeat_long_anno <- repeat_long_boxp %>%
  left_join(
    chrom_lengths_all,
    by = c("Species", "Acc_core", "Len_hap", "Chromosome"),
    relationship = "many-to-one"
  )
#repeat_long_anno %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")

# 3) Join with controlled suffixes + coalesce
repeat_long_anno <- repeat_long_anno %>%
  left_join(accession_to_group_u2, by = "Acc_core", relationship = "many-to-one") %>%
  left_join(species_to_group_u2,   by = "Species",  relationship = "many-to-one") %>%
  mutate(
    Group   = coalesce(Group_acc, Group_sp),
    Lineage = coalesce(Lineage_acc, Lineage_sp),
    Group   = factor(Group, levels = group_order),
    IsSexChr = str_detect(Chromosome, sex_chr_regex),
    Type     = if_else(IsSexChr, "SexChr", "Autosome")
  ) %>%
  dplyr::select(-any_of(c("Group_acc","Lineage_acc","Group_sp","Lineage_sp")))

## ---- Drop sex-limited chrs < 4 Mb (assembled + unlocalized) ----
MIN_SL_BP    <- 4e6
sl_regex_chr <- "^(Chr)?(Y|W)[0-9]*$"

sl_check <- repeat_long_anno %>%
  filter(str_detect(Chromosome, sl_regex_chr)) %>%
  distinct(Species, Acc_core, Group, Chromosome, Len_hap, Seq_length)

sl_dropped <- sl_check %>%
  filter(!is.na(Seq_length), Seq_length < MIN_SL_BP) %>%
  mutate(Mb = round(Seq_length / 1e6, 2)) %>%
  arrange(Group, Species)
message(nrow(sl_dropped), " sex-limited chr(s) < ", MIN_SL_BP / 1e6,
        " Mb removed (rest of each genome kept):")
print(sl_dropped, n = Inf)

sl_no_len <- sl_check %>% filter(is.na(Seq_length))
if (nrow(sl_no_len) > 0) {
  message(nrow(sl_no_len), " sex-limited chr(s) with no Seq_length -- KEPT, check length join:")
  print(sl_no_len, n = Inf)
}

repeat_long_anno <- repeat_long_anno %>%
  filter(!(str_detect(Chromosome, sl_regex_chr) &
             !is.na(Seq_length) & Seq_length < MIN_SL_BP))


repeat_long_anno %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")
repeat_long_anno %>% filter(Species== "Anniella_stebbinsi" & Chromosome == "ChrZ")

#view(repeat_long_anno)
## Chroms less than 3Mb already filtered from size df, now just NAs. Filter length NAs:

anti_join(
  repeat_long_anno %>% distinct(Acc_core),
  accession_to_group_u %>% distinct(Acc_core),
  by = "Acc_core"
) %>% print(n = 50)
# repeat_df_filtered is your wide TSV (still has "Autosomes")
is_major <- function(x) is.na(x) | x == "NA"

auto_from_tsv <- repeat_df_filtered %>%
  filter(is_major(TE_Family)) %>%
  filter(Haplotype == "hap1") %>%
  mutate(
    Acc_core = normalize_acc_core(Accession),
    #Repeat_type = recode(Repeat_type, allRepeats = "Total_Repeats"),
    #Repeat_type = factor(Repeat_type, levels = recode(repeat_order, allRepeats = "Total_Repeats")),
    AutoMean = as.numeric(Autosomes)
  ) %>%
  distinct(Species, Acc_core, Haplotype, Repeat_type, AutoMean)
auto_from_tsv %>% filter(Species== "Anniella_stebbinsi" & Haplotype == "hap1")

non_sex_limited_chr_regex <- "^(Chr)?(X|Z)[0-9]*$"
sex_limited_chr_regex     <- "^(Chr)?(Y|W)[0-9]*$"


repeat_long_anno %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")
repeat_long_anno %>% filter(Species== "Meles_meles" & Chromosome == "ChrY")
repeat_long_anno %>% filter(Species== "Corynorhinus_townsendii" & Chromosome == "ChrY")
#repeat_long_anno %>% filter(Species== "Aquila_chrysaetos" & Chromosome == "ChrZ")
# Confirm no unexplained NAs remain 
print(repeat_long_anno %>% filter(IsSexChr, is.na(Seq_length)) %>% distinct(Species, Chromosome), n = 30)


metrics_df <- repeat_long_anno %>%
  group_by(Species, Acc_core, Haplotype, Repeat_type, Group, Lineage) %>%
  summarise(
    NonSexLimitedMean = {
      v <- RepeatPercent[str_detect(Chromosome, non_sex_limited_chr_regex)]
      if (length(v) == 0 || all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)
    },
    SexLimitedMean = {
      v <- RepeatPercent[str_detect(Chromosome, sex_limited_chr_regex)]
      if (length(v) == 0 || all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)
    },
    .groups = "drop"
  ) %>%
  left_join(
    auto_from_tsv,
    by = c("Species", "Acc_core", "Haplotype", "Repeat_type"),
    relationship = "many-to-one"
  ) %>%
  filter(!is.na(Group)) %>% dplyr::filter(!is.na(NonSexLimitedMean))

metrics_df %>% filter(Species== "Anniella_stebbinsi" & Haplotype == "hap1")

plot_df_long <- metrics_df %>%
  pivot_longer(
    cols = c(AutoMean, NonSexLimitedMean, SexLimitedMean),
    names_to  = "ChrCategory",
    values_to = "Percent"
  ) %>%
  dplyr::mutate(
    ChrCategory = dplyr::recode(
      ChrCategory,
      AutoMean          = "Autosomal\nmean",
      NonSexLimitedMean = "Non-sex-limited chr",
      SexLimitedMean    = "Sex-limited chr"
    ),
    ChrCategory = factor(
      ChrCategory,
      levels = c("Autosomal\nmean", "Non-sex-limited chr", "Sex-limited chr")
    )
  ) %>%
  dplyr::filter(!is.na(Percent)) 

#################################
plot_df_long <- plot_df_long %>%
  dplyr::filter(!Species %in% c("Bradypodion_pumilum",
                                "Carcharodon_carcharias", "Ornithorhynchus_anatinus", "Tachyglossus_aculeatus"))

plot_df_long %>% filter(Species== "Corynorhinus_townsendii" )
## Filter out missing species for now:
plot_df_long %>%
  dplyr::filter(Group == "Cartilaginous Fishes") %>%
  dplyr::summarise(n_species = dplyr::n_distinct(Species))
print(plot_df_long %>%
  dplyr::filter(Group == "Birds") %>%
    filter(ChrCategory == "Sex-limited chr") %>%
  dplyr::distinct(Species) %>%
  dplyr::arrange(Species), n = 102)

print(plot_df_long %>%
        dplyr::filter(Group == "Mammals") %>%
        filter(ChrCategory == "Sex-limited chr") %>%
        dplyr::distinct(Species) %>%
        dplyr::arrange(Species), n = 92)

print(plot_df_long %>%
        dplyr::filter(Group == "Lepidosaurs") %>%
        filter(ChrCategory == "Sex-limited chr") %>%
        dplyr::distinct(Species) %>%
        dplyr::arrange(Species), n = 20)

plot_df_long %>%
  dplyr::filter(Group == "Cartilaginous Fishes") %>%
  dplyr::distinct(Species) %>%
  dplyr::arrange(Species)

plot_df_long_boxp_bytaxa <- plot_df_long %>%
  dplyr::filter(!Repeat_type %in% c("Low_complexity", "Structural_RNAs", "Satellite"))

glimpse(plot_df_long_boxp_bytaxa)

sex_chr_zero_profile <- repeat_long_anno %>%
  filter(IsSexChr) %>%
  group_by(Species, Acc_core, Haplotype, Chromosome) %>%
  summarise(
    n_repeat_types   = n(),
    n_zero           = sum(RepeatPercent == 0, na.rm = TRUE),
    pct_zero         = n_zero / n_repeat_types,
    total_repeats_val = RepeatPercent[Repeat_type == "allRepeats"][1],  # sanity cross-check
    .groups = "drop"
  ) %>%
  arrange(desc(pct_zero))

repeat_type_order <- c("Total Repeats", "LINEs/PLEs", "SINEs", "LTRs", "DNA", "RC", "Unknown", "Simple_repeat")

plot_df_long_boxp_bytaxa <- plot_df_long_boxp_bytaxa %>%
  mutate(
    Repeat_type = dplyr::recode(Repeat_type, allRepeats = "Total Repeats"),
    Repeat_type = factor(Repeat_type, levels = repeat_type_order)
  ) %>%
  filter(!is.na(Repeat_type)) %>%   # removes the NA facet panels
  droplevels()

plot_df_long_boxp_bytaxa %>% filter(Species== "Acanthisitta_chloris" & ChrCategory == "Sex-limited chr")
plot_df_long_boxp_bytaxa %>% filter(Species== "Aulostomus_maculatus" & ChrCategory == "Sex-limited chr")
plot_df_long_boxp_bytaxa %>% filter(Species== "Lepisosteus_oculatus" & ChrCategory == "Sex-limited chr")
plot_df_long_boxp_bytaxa %>% filter(Species== "Narcine_bancroftii" & ChrCategory == "Sex-limited chr")


# Chromosomes where EVERY repeat category reported 0 -- almost certainly an
# annotation/assembly failure for that chromosome, not genuine biology
sex_chr_zero_profile %>% filter(pct_zero == 1) %>% print(n = 50)

############### Colors:
custom_colors_VGPgroups <- c(
  "Mammals" = "#E69F00",  # Okabe–Ito Orange
  "Birds" = "#00796B",    # Teal 700
  #"Crocodiles" = "#009688",# Teal 500
  #"Turtles &\nCrocodilians" = "#4DB6AC",  # Teal 300
  "Lepidosaurs" = "#80CBC4", # Teal 200
  #"Amphibians" = "#984EA3",   # Purple
  #"Lobe-finned fishes" = "#A6761D", # Brown
  "Ray-finned Fishes" = "#56B4E9",  # Okabe–Ito Sky Blue
  "Cartilaginous Fishes" = "#0072B2" # Okabe–Ito Blue
  #"Cyclostomes" = "#CC79A7", # Okabe–Ito Magenta
  #"Other\nDeuterostomes" = "#999999"
)  # Neutral Gray
## 1) group colors (your scheme)
lighten_hex <- function(hex, amount = 0.35) {
  rgb <- grDevices::col2rgb(hex) / 255
  rgb2 <- rgb + (1 - rgb) * amount
  grDevices::rgb(rgb2[1,], rgb2[2,], rgb2[3,])
}

#grp_levels <- levels(droplevels(plot_df_long$Group))
#grp_cols   <- setNames(viridis::viridis(length(grp_levels), option = "D"), grp_levels)

# Use VGP custom colors, keeping only groups present in plot_df_long
grp_levels <- names(custom_colors_VGPgroups)
grp_levels <- grp_levels[grp_levels %in% unique(as.character(plot_df_long$Group))]

# For coord_flip(): reverse factor order so Mammals appears at top
grp_levels_plot <- rev(grp_levels)

grp_cols <- custom_colors_VGPgroups[grp_levels_plot]

## 2) shade map for ChrCategory (same hue, different lightness)
shade_amount <- c(
  "Autosomal\nmean"     = 0.80,  # base (darkest)
  "Non-sex-limited chr" = 0.00,  # medium
  "Sex-limited chr"     = 0.4   # lightest
)

## 3) build palette for Group x ChrCategory
fill_levels <- expand.grid(
  Group = grp_levels_plot,
  ChrCategory = names(shade_amount),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    fill_key = paste(Group, ChrCategory, sep = "___"),
    col = mapply(
      function(g, ccat) {
        lighten_hex(grp_cols[[g]], amount = shade_amount[[ccat]])
      },
      Group,
      ChrCategory
    )
  )

fill_values <- fill_levels$col
names(fill_values) <- fill_levels$fill_key

fill_values <- fill_levels$col
names(fill_values) <- fill_levels$fill_key

plot_group_box <- function(group_name) {
  df_g <- plot_df_long_boxp_bytaxa %>%
    filter(Group == group_name)
  
  if (nrow(df_g) == 0) {
    message("No data for group: ", group_name)
    return(NULL)
  }
  
  n_by_cat <- df_g %>%
    group_by(ChrCategory) %>%
    summarise(n = n_distinct(Acc_core), .groups = "drop")
  
  base_labels <- c(
    "Autosomal\nmean"      = "Autosomal\nmean",
    "Non-sex-limited chr" =
      if (group_name == "Birds") "Z"
    else if (group_name == "Mammals") "X"
    else if (group_name == "Cartilaginous Fishes") "X"
    else if (group_name == "Lepidosaurs") "X/Z"
    else if (group_name == "Ray-finned Fishes") "X/Z"
    else "Non-sex-limited chr",
    "Sex-limited chr" =
      if (group_name == "Birds") "W"
    else if (group_name == "Mammals") "Y"
    else if (group_name == "Cartilaginous Fishes") "Y"
    else if (group_name == "Lepidosaurs") "Y/W"
    else if (group_name == "Ray-finned Fishes") "Y/W"
    else "Sex-limited chr"
  )
  
  all_levels <- levels(df_g$ChrCategory)
  axis_labels <- setNames(base_labels[all_levels], all_levels)
  
  for (i in seq_len(nrow(n_by_cat))) {
    cat_i <- as.character(n_by_cat$ChrCategory[i])
    n_i   <- n_by_cat$n[i]
    if (!is.na(axis_labels[cat_i])) {
      axis_labels[cat_i] <- paste0(axis_labels[cat_i], "\n(n = ", n_i, ")")
    }
  }
  
  ## NEW: combined Group x ChrCategory key so fill pulls the group-specific shade
  df_g <- df_g %>%
    mutate(fill_key = paste(Group, ChrCategory, sep = "___"))
  
  ggplot(df_g,
         aes(x = ChrCategory, y = Percent, fill = fill_key)) +
    geom_boxplot(outlier.size = 0.15, linewidth = 0.2, fatten = 1) +
    facet_wrap(~ Repeat_type, scales = "free_y", ncol = 8) +
    ggh4x::facetted_pos_scales(
      y = list(
        Repeat_type %in% c("Total Repeats", "LINEs/PLEs", "LTRs", "Unknown") ~
          scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.05))),
        Repeat_type %in% c("SINEs","DNA", "RC") ~
          scale_y_continuous(limits = c(0, 25), expand = expansion(mult = c(0, 0.05))),
        Repeat_type %in% c("Simple_repeat") ~
          scale_y_continuous(limits = c(0, 50), expand = expansion(mult = c(0, 0.05)))
      )
    ) +
    scale_fill_manual(values = fill_values) +   # <- group-shaded palette, not the flat 3-color one
    scale_x_discrete(labels = axis_labels) +
    theme_bw() +
    theme(
      axis.text.x     = element_text(size = 3.75),
      axis.text.y     = element_text(size = 5),
      axis.title = element_text(size = 4),
      legend.position = "none",
      strip.text      = element_text(size = 4, margin = margin(t = 1, b = 1, l = 1, r = 1)),
      plot.title      = element_text(hjust = 0.5, size = 4, face = "bold"),
      aspect.ratio    = 0.8
    ) +
    labs(
      x = NULL,
      y = "% Repeats",
      title = group_name
    )
}

######### Supp Fig:
## Page 1: Mammals, Birds, Lepidosaurs
page1_groups <- c("Mammals", "Birds", "Lepidosaurs", "Ray-finned Fishes", "Cartilaginous Fishes")

page1_plots <- purrr::map(page1_groups, plot_group_box) %>%
  purrr::compact()

page1_boxp <- patchwork::wrap_plots(page1_plots, ncol = 1)
page1_boxp

ggsave("ExtendedDataFig_VertGroups_autosomalavg_sex_repeats_boxp_v6.pdf",
       path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
       plot = page1_boxp, width = 6.5, height = 6, units = "in")


###
# Make Fig.3c) 

## 4) x-axis labels with n (you already had this pattern)
taxa_group_counts <- plot_df_long %>%
  mutate(Group = factor(Group, levels = grp_levels_plot)) %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(n = dplyr::n_distinct(Species), .groups = "drop") %>%
  dplyr::arrange(Group)
taxa_group_counts
group_labels <- setNames(
  paste0(taxa_group_counts$Group, "\n(n = ", taxa_group_counts$n, ")"),
  taxa_group_counts$Group
)
group_labels
## 5) plot only Total_Repeats, all Groups in one panel
df_total <- plot_df_long %>%
  dplyr::filter(Repeat_type == "allRepeats") %>%
  dplyr::mutate(
    Group = factor(Group, levels = grp_levels_plot),
    ChrCategory = factor(ChrCategory, levels = names(shade_amount)),
    fill_key = paste(as.character(Group), as.character(ChrCategory), sep = "___")
  )
df_total

Fig3c_p_total_groups <- ggplot(df_total, aes(x = Group, y = Percent, fill = fill_key)) +
  geom_boxplot(
    position = position_dodge2(width = 0.85, padding = 0.2),
    outlier.size = 0.125, linewidth = 0.2
  ) +
  scale_x_discrete(labels = group_labels) +
  scale_fill_manual(values = fill_values, guide = "none") +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.05))) +
  theme_bw() +
  coord_flip()+
  theme(
    axis.text.x = element_text(size = 6, face = "bold"),
    plot.title  = element_text(hjust = 0.5, size = 6), 
    axis.title.x = element_text(size = 5),
    axis.text.y = element_blank(), aspect.ratio = 1.5,
    panel.grid.major.y = element_line(color = "grey80", linewidth = 0.3),
    panel.grid.minor.y = element_line(color = "grey90", linewidth = 0.2)
    
  ) +
  labs(
    x = NULL,
    y = "Repeat Density (%)",
    title = "Repeat density:\nAutosomal mean, X/Z, Y/W"
  )

Fig3c_p_total_groups
ggsave("Fig3d_AllGroups_TotalRepeats_boxplot_v6.pdf", Fig3c_p_total_groups, 
       path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
       width=2, height=4, units="in", dpi=300, device = "pdf")

################################################
# 0. Regex for sex chr names in seq_report (no "Chr" prefix there)
seq_report_sex_regex <- "^(X|Y|Z|W)[0-9]*$"

# 1. Start from your raw combined seq_report (before any 3e6 filtering)
chrom_lengths_pre <- VGP_seq_report_combined_filt %>%   # this still has all chrs
  transmute(
    Species,
    Accession   = `Assembly Accession`,
    Haplotype,
    ChromName   = `Chromosome name`,
    Seq_length  = `Seq length`
  ) %>%
  left_join(accession_to_group, by = "Accession")        # adds Group + Lineage
chrom_lengths_pre
# 2. Bird sex chromosomes < 3Mb (pre-filter)
birds_small_auto_pre <- chrom_lengths_pre %>%
  filter(
    Lineage == "Birds",
    !str_detect(ChromName, seq_report_sex_regex), 
    !is.na(Seq_length),
    Seq_length < 3e6
  ) %>%
  distinct(Species, Accession, Haplotype, ChromName, Seq_length) %>%
  arrange(Species, ChromName)

birds_small_auto_pre
write_delim(birds_small_auto_pre, file = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/filtered_bird_dotchroms_VGP.tsv")

#############################

auto_avg_mammals_boxp <- plot_group_box("Mammals")
auto_avg_mammals_boxp
ggsave("Mammals_autosomalavg_sex_repeats_boxp_v4.pdf", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", plot =auto_avg_mammals_boxp, width = 6.5, height = 9, units = "in")
ggsave("Mammals_autosomalavg_sex_repeats_boxp_v4.png", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", plot =auto_avg_mammals_boxp, width = 6.5, height = 9, units = "in", device = "png")

auto_avg_birds_boxp <- plot_group_box("Birds")
auto_avg_birds_boxp
ggsave("Birds_autosomalavg_sex_repeats_boxp_v4.pdf", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", plot =auto_avg_birds_boxp, width = 6.5, height = 9, units = "in")
ggsave("Birds_autosomalavg_sex_repeats_boxp_v4.png", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", plot =auto_avg_birds_boxp, width = 6.5, height = 9, units = "in", device = "png")

#auto_avg_birds_boxp

auto_avg_squamates_boxp <- plot_group_box("Lepidosaurs")
auto_avg_squamates_boxp
ggsave("Squamates_autosomalavg_sex_repeats_boxp_v4.pdf", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", 
       plot =auto_avg_squamates_boxp, width = 6.5, height = 9, units = "in")
ggsave("Squamates_autosomalavg_sex_repeats_boxp_v4.png", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", 
       plot =auto_avg_squamates_boxp, width = 6.5, height = 9, units = "in", device = "png")

auto_avg_rayfinned.fish_boxp <- plot_group_box("Ray-finned\nFishes")
auto_avg_rayfinned.fish_boxp
ggsave("RayFinnedFish_autosomalavg_sex_repeats_boxp_v4.pdf", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", plot =auto_avg_rayfinned.fish_boxp, width = 6.5, height = 9, units = "in")
ggsave("RayFinnedFish_autosomalavg_sex_repeats_boxp_v4.png", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", plot =auto_avg_rayfinned.fish_boxp, width = 6.5, height = 9, units = "in", device = "png")

auto_avg_cartilaginous.fish_boxp <- plot_group_box("Cartilaginous\nFishes")
auto_avg_cartilaginous.fish_boxp
ggsave("CartilaginousFish_autosomalavg_sex_repeats_boxp_v4.pdf", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", 
       plot =auto_avg_cartilaginous.fish_boxp, width = 6.5, height = 9, units = "in", device = "pdf")
ggsave("CartilaginousFish_autosomalavg_sex_repeats_boxp_v4.png", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", 
       plot =auto_avg_cartilaginous.fish_boxp, width = 6.5, height = 9, units = "in", device = "png")

#####################
custom_colors_VGPgroups <- c(
  "Mammals" = "#E69F00",  # Okabe–Ito Orange
  "Birds" = "#00796B",    # Teal 700
  #"Crocodiles" = "#009688",# Teal 500
  #"Turtles &\nCrocodilians" = "#4DB6AC",  # Teal 300
  "Lepidosaurs" = "#80CBC4", # Teal 200
  #"Amphibians" = "#984EA3",   # Purple
  #"Lobe-finned fishes" = "#A6761D", # Brown
  "Ray-finned\nFishes" = "#56B4E9",  # Okabe–Ito Sky Blue
  "Cartilaginous\nFishes" = "#0072B2" # Okabe–Ito Blue
  #"Cyclostomes" = "#CC79A7", # Okabe–Ito Magenta
  #"Other\nDeuterostomes" = "#999999"
)  # Neutral Gray

###### Individual species plots:

## Reorder 
plot_species_repeats <- function(df, species_name, accession = NA_character_, min_threshold = 0.5) {
  
  df_species <- df %>% 
    filter(Species == species_name)
  
  # --------------------------------------------------
  # 1) Remove Repeat_types where ALL chromosomes < threshold
  # --------------------------------------------------
  df_species <- df_species %>%
    group_by(Repeat_type) %>%
    filter(max(RepeatPercent, na.rm = TRUE) >= min_threshold) %>%
    ungroup()
  
  # If nothing remains after filtering, exit gracefully
  if (nrow(df_species) == 0) {
    message(paste("No Repeat_types >= ", min_threshold, "% for", species_name))
    return(NULL)
  }
  
  # --------------------------------------------------
  # Chromosome ordering logic 
  # --------------------------------------------------
  chr_order <- df_species %>% 
    distinct(Chromosome) %>% 
    pull(Chromosome)
  
  is_sex <- str_detect(chr_order, sex_chr_regex)
  
  autosomes <- chr_order[!is_sex]
  sex_chrs  <- chr_order[is_sex]
  
  if (length(sex_chrs) > 0) {
    sex_chrs <- sex_chrs[order(
      dplyr::case_when(
        str_starts(sex_chrs, "ChrX") ~ 1L,
        str_starts(sex_chrs, "ChrZ") ~ 2L,
        str_starts(sex_chrs, "ChrY") ~ 3L,
        str_starts(sex_chrs, "ChrW") ~ 4L,
        TRUE                         ~ 5L
      ),
      suppressWarnings(as.integer(str_extract(sex_chrs, "[0-9]+")))
    )]
  }
  
  chr_levels <- c(autosomes, sex_chrs)
  
  df_species <- df_species %>%
    mutate(
      Chromosome = factor(Chromosome, levels = chr_levels),
      ymax = case_when(
        Repeat_type %in% c("Satellite", "Simple_repeat", "RC") ~ 50,
        TRUE ~ 100
      )
    )
  
  # --------------------------------------------------
  # 2) Plot with strip labels on the RIGHT
  # --------------------------------------------------
  
  ggplot(df_species, aes(x = Chromosome, y = RepeatPercent, fill = Repeat_type)) +
    geom_col() +
    geom_blank(aes(y = ymax)) +
    scale_fill_viridis_d(option = "plasma", direction = -1, end = 0.95) +
    facet_wrap(
      ~ Repeat_type,
      scales = "free_y",
      ncol = 1,
      strip.position = "right"
    ) +
    theme_bw() +
    theme(
      strip.background.y = element_rect(
        fill = "grey85",      # default-ish grey
        color = "black",
        linewidth = 0.5
      ),
      strip.placement = "outside",
      strip.text.y.right = element_text(
        angle = 90,       # ← vertical like default facet labels
        vjust = 0.5,
        hjust = 0.5,
        face = "bold", size = 7     # optional but looks good in multi-panel stacks
      ),
      axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8),
      plot.title = element_text(size = 9, hjust = 0.5),
      legend.position = "none"
    ) +
    labs(
      title = paste("Repeats % Per Chromosome:", species_name),
      y = "% Repeats"
    )
}


# Example:
# where to save PDFs
sex_figures_out_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/sex_chr_barp_v2"
nosex_figures_out_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/nosex_chr_barp_v2"

Acanthisitta_chloris_barp <- plot_species_repeats(repeat_long_major, "Acanthisitta_chloris")
Acanthisitta_chloris_barp
#view(repeat_long)
Lepisosteus_oculatus_barp <- plot_species_repeats(repeat_long_major, "Lepisosteus_oculatus")
Lepisosteus_oculatus_barp
#ggsave("Lepisosteus_oculatus_repeats_per_chr_scaled_barp_v2.pdf", path = sex_figures_out_dir, plot = Lepisosteus_oculatus_barp , width = 8, height = 14, units = "in")

Narcine_bancroftii_barp <- plot_species_repeats(repeat_long_major, "Narcine_bancroftii")
Narcine_bancroftii_barp
#ggsave("Narcine_bancroftii_repeats_per_chr_scaled_barp.pdf", path = sex_figures_out_dir, plot = Narcine_bancroftii_barp , width = 8, height = 14, units = "in")

Dama_dama_barp<- plot_species_repeats(repeat_long_major, "Dama_dama")
Dama_dama_barp
#ggsave("Dama_dama_repeats_per_chr_scaled_barp_v2.pdf", path = sex_figures_out_dir, plot = Dama_dama_barp , width = 8, height = 14, units = "in")

Lycaon_pictus_barp <- plot_species_repeats(repeat_long_major, "Lycaon_pictus")
Lycaon_pictus_barp
#ggsave("Lycaon_pictus_repeats_per_chr_scaled_barp_v2.pdf", path = sex_figures_out_dir, plot = Lycaon_pictus_barp , width = 8, height = 14, units = "in")

Lynx_canadensis_barp <- plot_species_repeats(repeat_long_major, "Lynx_canadensis")
Lynx_canadensis_barp
#ggsave("Lynx_canadensis_repeats_per_chr_scaled_barp_v2.pdf", path = sex_figures_out_dir, 
#       plot = Lynx_canadensis_barp , width = 8, height = 14, units = "in")

Pongo_pygmaeus_barp <- plot_species_repeats(repeat_long_major, "Pongo_pygmaeus")
Pongo_pygmaeus_barp
#ggsave("Pongo_pygmaeus_repeats_per_chr_scaled_barp_v2.pdf", path = sex_figures_out_dir, plot = Pongo_pygmaeus_barp , width = 8, height = 14, units = "in")

Pan_troglodytes_barp <- plot_species_repeats(repeat_long_major, "Pan_troglodytes")
Pan_troglodytes_barp
#ggsave("Pan_troglodytes_repeats_per_chr_scaled_barp_v2.pdf", path = sex_figures_out_dir, 
#       plot = Pan_troglodytes_barp , width = 8, height = 14, units = "in")

Panthera_onca_barp <- plot_species_repeats(repeat_long_major, "Panthera_onca")
Panthera_onca_barp
#ggsave("Panthera_onca_repeats_per_chr_scaled_barp_v2.pdf", path = sex_figures_out_dir, 
#       plot = Panthera_onca_barp , width = 8, height = 14, units = "in")

Bos_taurus_barp <- plot_species_repeats(repeat_long_major, "Bos_taurus")
Bos_taurus_barp
#ggsave("Bos_taurus_repeats_per_chr_scaled_barp_v2.pdf", path = sex_figures_out_dir, 
#       plot = Bos_taurus_barp , width = 8, height = 14, units = "in")

Canis_lupus_barp <- plot_species_repeats(repeat_long_major, "Canis_lupus_baileyi")
Canis_lupus_barp
#ggsave("Canis_lupus_repeats_per_chr_scaled_barp_v2.pdf", path = sex_figures_out_dir, 
#       plot = Canis_lupus_barp , width = 8, height = 14, units = "in")
# Optional: only keep species that you actually have repeat data for
#sex_species <- intersect(sex_species, unique(repeat_long$Species))
#sex_species
normalize_species <- function(x) {
  str_replace_all(x, "[^A-Za-z0-9]+", "_")
}

acc_lookup_norm <- VGP_sex_df_filtered_merged %>%
  transmute(
    Species_norm = normalize_species(Scientific.Name),
    Accession = Accession_num_main_haplotype
  ) %>%
  filter(!is.na(Accession), Accession != "") %>%
  distinct(Species_norm, Accession)

sex_species_norm <- VGP_sex_df_filtered_merged %>%
  distinct(Scientific.Name) %>%
  pull(Scientific.Name) %>%
  normalize_species()


walk(species_list, function(sp) {
  
  sp_norm <- normalize_species(sp)
  
  acc <- acc_lookup_norm %>%
    filter(Species_norm == sp_norm) %>%
    pull(Accession) %>%
    unique()
  
  # choose one accession deterministically (first non-empty)
  acc <- if (length(acc) >= 1) acc[1] else NA_character_
  
  p <- plot_species_repeats(repeat_long_major, sp, accession = acc)
  
  if (is.null(p)) return(invisible(NULL))
  
  safe_name <- sp_norm
  safe_acc  <- if (!is.na(acc) && acc != "") normalize_species(acc) else "NA"
  
  outdir <- if (sp_norm %in% sex_species_norm) sex_figures_out_dir else nosex_figures_out_dir
  
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  outfile <- file.path(outdir, paste0(safe_name, "_", safe_acc, "_repeats_per_chr_scaled_barp_v2.pdf"))
  
  message("Saving: ", outfile)
  ggsave(outfile, plot = p, width = 6.5, height = 11, units = "in")
})

######################## Both haplotypes:
species_with_both_haps <- repeat_df %>%
  distinct(Species, Haplotype) %>%
  group_by(Species) %>%
  summarise(
    has_hap1 = any(Haplotype == "hap1"),
    has_hap2 = any(Haplotype == "hap2"),
    .groups = "drop"
  ) %>%
  filter(has_hap1 & has_hap2) %>%
  pull(Species)

repeat_df_both <- repeat_df %>%
  filter(Species %in% species_with_both_haps,
         Haplotype %in% c("hap1","hap2"))

## Pivot long with both haps
repeat_long_both <- repeat_df_both %>%
  pivot_longer(
    cols = starts_with("Chr"),
    names_to = "Chromosome",
    values_to = "RepeatPercent"
  ) %>%
  filter(!is.na(RepeatPercent))

repeat_order <- c("allRepeats","LINEs/PLEs","SINEs","LTRs","DNA","RC","Unknown","Satellite","Low_complexity", "Simple_repeat")

repeat_long_both <- repeat_long_both %>%
  mutate(
    Repeat_type = recode(Repeat_type, allRepeats = "Total_Repeats"),
    Repeat_type = factor(Repeat_type, levels = recode(repeat_order, allRepeats = "Total_Repeats")),
    Haplotype   = factor(Haplotype, levels = c("hap1","hap2"))
  )


plot_species_repeats_18panels <- function(df_long, species_name){
  
  df_species <- df_long %>%
    dplyr::filter(Species == species_name) %>%
    dplyr::mutate(
      Haplotype = factor(Haplotype, levels = c("hap1", "hap2"))
    )
  
  # chromosome order for this species (keep your existing sex-chr ordering logic)
  chr_order <- df_species %>% dplyr::distinct(Chromosome) %>% dplyr::pull(Chromosome)
  
  is_sex <- stringr::str_detect(chr_order, sex_chr_regex)
  autosomes <- chr_order[!is_sex]
  sex_chrs  <- chr_order[is_sex]
  
  if (length(sex_chrs) > 0) {
    sex_chrs <- sex_chrs[order(
      dplyr::case_when(
        stringr::str_starts(sex_chrs, "ChrX") | sex_chrs == "X" ~ 1L,
        stringr::str_starts(sex_chrs, "ChrZ") | sex_chrs == "Z" ~ 2L,
        stringr::str_starts(sex_chrs, "ChrY") | sex_chrs == "Y" ~ 3L,
        stringr::str_starts(sex_chrs, "ChrW") | sex_chrs == "W" ~ 4L,
        TRUE ~ 5L
      ),
      suppressWarnings(as.integer(stringr::str_extract(sex_chrs, "[0-9]+")))
    )]
  }
  
  chr_levels <- c(autosomes, sex_chrs)
  
  df_species <- df_species %>%
    dplyr::mutate(
      Chromosome = factor(Chromosome, levels = chr_levels),
      # panel-specific upper bound helper (optional; keeps tiny categories readable)
      ymax = dplyr::case_when(
        Repeat_type %in% c("Satellite", "Simple_repeat", "RC") ~ 50,
        TRUE ~ 100
      )
    )
  
  ggplot2::ggplot(df_species,
                  ggplot2::aes(x = Chromosome, y = RepeatPercent, fill = Repeat_type)) +
    ggplot2::geom_col(width = 0.9) +
    ggplot2::geom_blank(ggplot2::aes(y = ymax)) +
    ggplot2::facet_grid(Repeat_type ~ Haplotype, scales = "free_y") +
    ggplot2::scale_fill_viridis_d(option = "plasma", direction = -1, end = 0.95) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, size = 6),
      axis.title.x = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(size = 10, hjust = 0.5),
      legend.position = "none",
      strip.text.x = ggplot2::element_text(size = 7),
      strip.text.y = ggplot2::element_text(size = 7)
    ) +
    ggplot2::labs(
      title = paste("Repeats % Per Chromosome:", species_name),
      y = "% Repeats"
    )
}

Lepisosteus_oculatus_hap1.2_barp <- plot_species_repeats_18panels(repeat_long_both, "Lepisosteus_oculatus")
Lepisosteus_oculatus_hap1.2_barp
ggsave("Lepisosteus_oculatus_repeats_hap1.2_per_chr_scaled_barp.pdf", path = sex_figures_out_dir, plot = Lepisosteus_oculatus_hap1.2_bar , width = 8, height = 14, units = "in")

Aulostomus_hap1.2_barp <- plot_species_repeats_18panels(repeat_long_both, "Lepisosteus_oculatus")
Aulostomus_hap1.2_barp

##############################
## Plot total repeats only (Fig. 3)
plot_species_total_repeats <- function(df, species_name){
  
  df_species <- df %>% 
    filter(Species == species_name) %>%
    filter(Repeat_type== "Total_Repeats")
  
  # existing chromosome order for this species
  chr_order <- df_species %>% 
    distinct(Chromosome) %>% 
    pull(Chromosome)
  
  # identify sex chromosomes
  is_sex <- str_detect(chr_order, sex_chr_regex)
  
  autosomes <- chr_order[!is_sex]
  sex_chrs  <- chr_order[is_sex]
  
  # optional: sort sex chromosomes (X, Z, Y, W)
  if (length(sex_chrs) > 0) {
    sex_chrs <- sex_chrs[order(
      dplyr::case_when(
        str_starts(sex_chrs, "ChrX") ~ 1L,
        str_starts(sex_chrs, "ChrZ") ~ 2L,
        str_starts(sex_chrs, "ChrY") ~ 3L,
        str_starts(sex_chrs, "ChrW") ~ 4L,
        TRUE                         ~ 5L
      ),
      suppressWarnings(as.integer(str_extract(sex_chrs, "[0-9]+")))
    )]
  }
  
  chr_levels <- c(autosomes, sex_chrs)
  
  df_species <- df_species %>%
    mutate(
      Chromosome = factor(Chromosome, levels = chr_levels),
      # facet-specific y axis upper bound
      ymax = case_when(
        Repeat_type %in% c("Satellite", "Simple_repeat", "RC") ~ 50,
        TRUE ~ 100
      )
    )
  
  ggplot(df_species, aes(x = Chromosome, y = RepeatPercent, fill = Repeat_type)) +
    geom_col() +
    # Trick: geom_blank() forces facet-specific axis limits
    geom_blank(aes(y = ymax)) +
    scale_fill_viridis_d(option = "viridis") +
    facet_wrap(~ Repeat_type, scales = "free_y", ncol = 1) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, size =8),
      axis.text.y = element_text(size =8),
      axis.title.y = element_text(size =8),
      plot.title = element_text(size = 8, hjust = 0.5),
      legend.position = "none"
    ) +
    labs(
      title = paste("", species_name),
      y = "% Repeats"
    )
}

Lepisosteus_oculatus_hap1_Fig3_barp <- plot_species_total_repeats(repeat_long, "Lepisosteus_oculatus")
Lepisosteus_oculatus_hap1_Fig3_barp
ggsave("Lepisosteus_oculatus_repeats_hap1_per_chr_total_scaled_barp.pdf", 
       path = sex_figures_out_dir, plot = Lepisosteus_oculatus_hap1_Fig3_barp, 
       width = 12, height = 6, units = "in")

Aulostomus_maculatus_hap1_Fig4_barp <- plot_species_total_repeats(repeat_long, "Aulostomus_maculatus")
Aulostomus_maculatus_hap1_Fig4_barp
ggsave("Aulostomus_maculatus_repeats_hap1_per_chr_total_scaled_barp.pdf", 
       path = sex_figures_out_dir, plot = Aulostomus_maculatus_hap1_Fig4_barp, 
       width = 12, height = 6, units = "in")

Pempheris_klunzingeri_hap1_SuppFig_barp <- plot_species_total_repeats(repeat_long, "Pempheris_klunzingeri")
Pempheris_klunzingeri_hap1_SuppFig_barp
ggsave("Pempheris_klunzingeri_repeats_hap1_per_chr_total_scaled_barp.pdf", 
       path = sex_figures_out_dir, plot = Pempheris_klunzingeri_hap1_SuppFig_barp, 
       width = 6.5, height = 3, units = "in")

coqui_hap1_SuppFig_barp <- plot_species_total_repeats(repeat_long, "Eleutherodactylus_coqui")
coqui_hap1_SuppFig_barp
ggsave("Eleutherodactylus_coqui_repeats_hap1_per_chr_total_scaled_barp.pdf", 
       path = sex_figures_out_dir, plot = coqui_hap1_SuppFig_barp, 
       width = 6.5, height = 3, units = "in")
