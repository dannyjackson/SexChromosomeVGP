## VGP Sex Chr Companion Paper : Permutation Tests
### 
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

#VGP_seq_report_df <- read_tsv("~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/VGP_freeze_hap1_combined_chroms_seq_reports.tsv",
#  col_names = TRUE) %>% mutate(Haplotype = "hap1")  # mark all existing rows as hap1

seq_report_dir      <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/seq_report_tsv/"
repeats_per_chr_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/repeats_per_chr/v2_summary_TSVs/"

## "full": strip GCA_/GCF_ prefix only, KEEP version
## Used to match a seq_report file to the EXACT assembly build that was
## annotated for repeats 
normalize_acc_full <- function(x) str_replace(x, "^(GCA|GCF)_", "")

## "core": strip prefix AND version. Used ONLY to attach taxonomic metadata (Lineage, Group, Karyotype, etc.)
## from the curated sheet
normalize_acc_core <- function(x) {
  x %>% str_replace("^(GCA|GCF)_", "") %>% str_replace("\\.\\d+$", "")
}

## =====================================================================
## STEP 0: Load repeat annotation TSVs FIRST. Only one assembly version
## per species x haplotype actually has repeat annotations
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

## Fix parsing issue for hap2 species names & accessions
repeat_df <- repeat_df %>%
  mutate(
    .broken   = Accession %in% c("hap1", "hap2"),
    Haplotype = if_else(.broken, Accession, Haplotype),
    Accession = if_else(.broken, str_extract(Species, "(GCA|GCF)_[0-9]+\\.[0-9]+"), Accession),
    Species   = if_else(.broken, str_remove(Species, "_(GCA|GCF)_[0-9]+\\.[0-9]+$"), Species)
  ) %>%
  dplyr::select(-.broken)

## One file per Species x Haplotype: EarlGrey > new RepeatMasker > old v2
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
  mutate(keep = row_number() == 1) %>%
  ungroup()

repeat_df <- repeat_df %>% semi_join(filter(repeat_file_pick, keep), by = "Source_file")

repeat_df_filtered <- repeat_df %>%
  filter(Haplotype == "hap1" | Species %in% special_hap2_species)

repeat_acc_lookup <- repeat_df_filtered %>%
  distinct(Species, Haplotype, Accession) %>%
  mutate(Acc_core = normalize_acc_core(Accession))

## Should be empty -- if not, two repeat-annotation runs exist for the same
## species/haplotype; pick which is authoritative
repeat_acc_lookup %>% count(Species, Haplotype) %>% filter(n > 1)

## =====================================================================
## STEP 1: Select seq_report files that EXACTLY match the repeat-TSV
## accession (same prefix, same version) -- chromosome names/lengths must
## come from the identical assembly build used for repeat annotation.
## =====================================================================
select_seq_report_files_by_repeat_acc <- function(dir, hap_suffix, repeat_acc_lookup) {
  pattern <- paste0("\\.", hap_suffix, "_seq_report\\.tsv$")
  files <- list.files(dir, pattern = pattern, full.names = TRUE)
  
  tbl <- tibble(file = files) %>%
    mutate(
      base      = basename(file),
      Accession = str_extract(base, "GC[AF]_\\d+\\.\\d+"),
      Species   = str_remove(base, paste0("_", Accession, "\\.", hap_suffix, "_seq_report\\.tsv$"))
    )
  
  repeat_lookup_hap <- repeat_acc_lookup %>%
    filter(Haplotype == hap_suffix) %>%
    dplyr::select(Species, Accession_repeat = Accession)
  
  joined <- tbl %>%
    inner_join(repeat_lookup_hap, by = "Species") %>%
    mutate(exact_match = Accession == Accession_repeat)
  
  selected <- joined %>%
    arrange(Species, desc(exact_match)) %>%
    distinct(Species, .keep_all = TRUE)
  
  mismatched <- selected %>% filter(!exact_match)
  if (nrow(mismatched) > 0) {
    message(nrow(mismatched), " species (", hap_suffix,
            ") have repeat annotations but NO seq_report file at that exact accession/version:")
    print(mismatched %>% dplyr::select(Species, Accession, Accession_repeat))
  }
  
  no_seqreport <- repeat_lookup_hap %>% filter(!Species %in% tbl$Species)
  if (nrow(no_seqreport) > 0) {
    message(nrow(no_seqreport), " species (", hap_suffix,
            ") have repeat annotations but no seq_report file for that species at all:")
    print(no_seqreport)
  }
  
  selected %>% filter(exact_match)   
}

read_seq_report <- function(file, species, accession_repeat) {
  df <- read_tsv(file, col_names = TRUE, show_col_types = FALSE,
                 col_types = cols(.default = col_character()))
  if (!"Seq length" %in% names(df)) {
    warning("No 'Seq length' column for ", species, " (", basename(file), ")")
    df <- df %>% mutate(`Seq length` = NA_real_)
  } else {
    df <- df %>% mutate(`Seq length` = as.numeric(`Seq length`))
  }
  df %>% mutate(`Assembly Accession` = accession_repeat)  # relabel 
}

hap1_selected <- select_seq_report_files_by_repeat_acc(seq_report_dir, "hap1", repeat_acc_lookup)

VGP_seq_report_df <- hap1_selected %>%
  dplyr::select(file, Species, Accession_repeat) %>%
  purrr::pmap_dfr(function(file, Species, Accession_repeat) {
    read_seq_report(file, Species, Accession_repeat) %>%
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

VGP_seq_report_combined_filt <- VGP_seq_report_combined %>%
  dplyr::filter(`Assembly Accession` !="GCA_047715975.1") %>% ## Bradypodion (no sex chr annot)
  #dplyr::filter(`Assembly Accession` !="GCA_024139225.1") %>% # Sorex
  #dplyr::filter(`Assembly Accession` !="GCA_041834305.1")  %>% ## Megaptera_novaeanglia
  dplyr::filter(`Assembly Accession` !="GCA_017639515.1")  %>%## Carcharodon because "X and Y' not homologous chrs
  dplyr::filter(!Species %in% c(
                                "Ornithorhynchus_anatinus", "Tachyglossus_aculeatus", "Bradypodion_pumilum",
                                "Carcharodon_carcharias", "Urocitellus_parryii")) %>%
  dplyr::filter(!(`Seq length` < 4e6)) 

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

hap2_map_extra <- repeat_acc_lookup %>%
  dplyr::filter(Species %in% special_hap2_species) %>%
  dplyr::select(Species, Haplotype, Accession) %>%
  tidyr::pivot_wider(names_from = Haplotype, values_from = Accession) %>%
  dplyr::filter(!is.na(hap1), !is.na(hap2)) %>%
  dplyr::transmute(Accession_num_main_haplotype = hap1, Accession_num_hap2 = hap2) %>%
  dplyr::anti_join(hap2_map, by = "Accession_num_hap2") %>%
  dplyr::mutate(Acc_core_main = normalize_acc_core(Accession_num_main_haplotype),
                Acc_core_hap2 = normalize_acc_core(Accession_num_hap2))

message(nrow(hap2_map_extra), " hap2 -> hap1 pair(s) added from the repeat TSVs:")
print(hap2_map_extra)
hap2_map <- dplyr::bind_rows(hap2_map, hap2_map_extra)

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


VGP_seq_report_combined_4Mb <- VGP_seq_report_combined %>%
  dplyr::filter(`Seq length`< 4e6 & Role == "assembled-molecule")
#view(VGP_seq_report_combined_3Mb)

#write_tsv(VGP_seq_report_combined_4Mb, file = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/VGP_seq_reports_3Mb_chrs_removed_from_analyses_v2.tsv")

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

# Ensure numeric Assembly.Size
VGP_sex_df_curated <- VGP_sex_df_curated %>%
  mutate(Assembly.Size = as.numeric(gsub(",", "", Assembly.Size)))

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
  filter(!is.na(NonSexLimitedPct)) %>%
  dplyr::filter(!NonSexLimitedChrLength == 0)

taxa_group_counts <- VGP_sex_df_filtered_merged %>%
  group_by(Group) %>%
  summarise(n = n())
group_labels <- paste0(taxa_group_counts$Group, "\n(n = ", taxa_group_counts$n, ")")
names(group_labels) <- taxa_group_counts$Group

taxa_het_group_counts <- VGP_sex_df_filtered_merged %>% 
  filter(!SexLimitedPct == 0) %>%
  group_by(Group) %>%
  summarise(n = n())
het_group_labels <- paste0(taxa_het_group_counts$Group, "\n(n = ", taxa_het_group_counts$n, ")")
names(het_group_labels) <- taxa_het_group_counts$Group

VGP_sex_df_filtered_merged_sexlim <- VGP_sex_df_filtered_merged %>% 
  filter(!SexLimitedPct == 0)

###### Heterogametic sex chr size ratio:
# Add heterogamety label, then ratio
VGP_sex_df_merged <- VGP_sex_df_merged %>%
  dplyr::mutate(
    Heterogamety = case_when(
      str_detect(coalesce(Karyotype, ""), regex("\\bZW\\b", ignore_case = TRUE)) ~ "ZW",
      str_detect(coalesce(Karyotype, ""), regex("\\bXY\\b", ignore_case = TRUE)) ~ "XY",
      str_detect(coalesce(Expected_sex_chromosomes, ""), regex("\\bZW\\b", ignore_case = TRUE)) ~ "ZW",
      str_detect(coalesce(Expected_sex_chromosomes, ""), regex("\\bXY\\b", ignore_case = TRUE)) ~ "XY",
      TRUE ~ NA_character_
    ),
    HasBothHetChrs = !is.na(NonSexLimitedChrLength) & NonSexLimitedChrLength > 0 &
      !is.na(SexLimitedChrLength)     & SexLimitedChrLength     > 0,
    HetRatio = if_else(HasBothHetChrs & (SexLimitedChrLength > 0),
                       NonSexLimitedChrLength / SexLimitedChrLength,
                       as.numeric(NA)),
    HetRatio_which = case_when(
      !is.na(HetRatio) & Heterogamety == "XY" ~ "X/Y",
      !is.na(HetRatio) & Heterogamety == "ZW" ~ "Z/W",
      TRUE ~ NA_character_
    ),
    HetRatio_Inverse = if_else(
      HasBothHetChrs & NonSexLimitedChrLength > 0,
      SexLimitedChrLength / NonSexLimitedChrLength,
      NA_real_
    ),
    
    HetRatio_Inverse_which = case_when(
      !is.na(HetRatio_Inverse) & Heterogamety == "XY" ~ "Y/X",
      !is.na(HetRatio_Inverse) & Heterogamety == "ZW" ~ "W/Z",
      TRUE ~ NA_character_
    )
  )

# If you're plotting from the filtered version, mirror the new columns there too:
VGP_sex_df_filtered_merged <- VGP_sex_df_filtered_merged %>%
  left_join(
    VGP_sex_df_merged %>%
      dplyr::select(Accession_num_main_haplotype,
             Heterogamety, HasBothHetChrs, HetRatio, HetRatio_which, HetRatio_Inverse, HetRatio_Inverse_which),
    by = "Accession_num_main_haplotype"
  )

VGP_sex_df_filtered_merged
#################################################

sex_chr_regex <- "^(Chr)?(X|Y|Z|W)[0-9]*$"


## Convert df from wide to long format
repeat_long <- repeat_df_filtered %>%
  pivot_longer(
    cols = starts_with("Chr"),
    names_to = "Chromosome",
    values_to = "RepeatPercent",
    values_drop_na = TRUE
  ) %>%
  mutate(RepeatPercent = as.numeric(RepeatPercent))

## Reorder repeat category:
repeat_order <- c(
  "allRepeats", "LINEs/PLEs", "SINEs", "LTRs", "DNA", "RC",
  "Unknown", "Satellite", "Simple_repeat", "Low_complexity", "Structural_RNAs"
)

repeat_long <- repeat_long %>%
  dplyr::mutate(
    Repeat_type = dplyr::recode(Repeat_type, allRepeats = "Total_Repeats"),
    Repeat_type = factor(Repeat_type, levels = dplyr::recode(
      repeat_order,
      allRepeats = "Total_Repeats"
    ))
  )

repeat_long %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")
repeat_long %>% filter(Species== "Anniella_stebbinsi" & Chromosome == "ChrZ")

repeat_long_rename_hap2_sexchrs <- repeat_long %>%
  mutate(
    Chromosome = case_when(
      # Narcine bancroftii: hap2 Chr12 → Y
      Species == "Narcine_bancroftii" & Haplotype == "hap2" & Chromosome == "Chr12" ~ "Y",
      Species == "Narcine_bancroftii" & Haplotype == "hap1" & Chromosome == "Chr12" ~ "X",
      
      # Lepisosteus oculatus: hap2 Chr14 → X1
      Species == "Lepisosteus_oculatus" & Haplotype == "hap2" & Chromosome == "Chr14" ~ "X1",
      Species == "Lepisosteus_oculatus" & Haplotype == "hap1" & Chromosome == "Chr14" ~ "Y1",
      # Lepisosteus oculatus: hap2 Chr18 → X2
      Species == "Lepisosteus_oculatus" & Haplotype == "hap2" & Chromosome == "Chr18" ~ "X2",
      Species == "Lepisosteus_oculatus" & Haplotype == "hap1" & Chromosome == "Chr18" ~ "Y2",
      
      Species == "Aulostomus_maculatus" & Haplotype == "hap2" & Chromosome == "Chr14" ~ "Z",
      Species == "Aulostomus_maculatus" & Haplotype == "hap1" & Chromosome == "Chr14" ~ "W",
      
      TRUE ~ Chromosome
    )
  )

repeat_long_rename_hap2_sexchrs %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")

# "Bos_taurus", "Lycaon_pictus", "Dama_dama", "Panthera_onca"
repeat_long_rename_filter <- repeat_long_rename_hap2_sexchrs %>%
  filter(
    # keep everything that is NOT hap2 autosomes for these species
    !(Species == "Narcine_bancroftii" & Haplotype == "hap2" & Chromosome != "Y"),
    !(Species == "Lepisosteus_oculatus" & Haplotype == "hap2" & !Chromosome %in% c("X1", "X2")),
      !(Species == "Aulostomus_maculatus" & Haplotype == "hap2" & Chromosome != "Z"),
    !(Species == "Bos_taurus" & Haplotype == "hap2" & Chromosome != "ChrY"),
    !(Species == "Lycaon_pictus" & Haplotype == "hap2" & Chromosome != "ChrY"),
    !(Species == "Dama_dama" & Haplotype == "hap2" & Chromosome != "ChrY"),
    !(Species == "Panthera_onca" & Haplotype == "hap2" & !Chromosome %in% c("ChrX", "ChrY")),
      !(Species == "Anniella_stebbinsi" & Haplotype == "hap2" & Chromosome != "ChrZ")
  )

repeat_long_rename_filter %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")

repeat_long_rename_joined <- repeat_long_rename_filter %>%
  left_join(hap2_map, by = c("Accession" = "Accession_num_hap2")) %>%
  mutate(
    # Move hap2 sex chromosomes onto the main hap accession
    Accession = case_when(
      Species %in% c("Narcine_bancroftii", "Lepisosteus_oculatus", "Aulostomus_maculatus",
                     "Bos_taurus", "Lycaon_pictus", "Dama_dama", "Panthera_onca", "Anniella_stebbinsi") &
        !is.na(Accession_num_main_haplotype) &
        Haplotype == "hap2" &
        Chromosome %in% c("Y", "X1", "X2", "Z", "Y", "Y", "Y", "X", "Y", "Z") ~ Accession_num_main_haplotype,
      TRUE ~ Accession
    ),
    # Treat those hap2 sex chromosomes as hap1 for plotting
    Haplotype = case_when(
      Species %in% c("Narcine_bancroftii", "Lepisosteus_oculatus", "Aulostomus_maculatus",
                     "Bos_taurus", "Lycaon_pictus", "Dama_dama", "Panthera_onca", "Anniella_stebbinsi") &
        !is.na(Accession_num_main_haplotype) &
        Haplotype == "hap2" &
        Chromosome %in% c("Y", "X1", "X2", "Z","ChrY", "ChrY", "ChrY", "ChrX", "ChrY", "ChrZ") ~ "hap1",
      TRUE ~ Haplotype
    )
  ) %>%
  # optional: drop the helper columns so you’re back to a clean structure
  dplyr::select(-Accession_num_main_haplotype)

repeat_long_rename_joined %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")


##########################################
### Drop any chromosomes <3Mb
normalize_acc <- function(x) {
  x %>%
    # drop prefix GCA_ / GCF_
    str_replace("^(GCA|GCF)_", "") %>%
    # drop version suffix .1 / .2 / etc.
    str_replace("\\.\\d+$", "")
}
std_chr <- function(x) {
  if_else(str_detect(x, "^Chr"), x, paste0("Chr", x))
}

sex_keep_tbl <- tibble::tribble(
  ~Species,                ~Chromosome,
  "Narcine_bancroftii",    "ChrY",
  "Lepisosteus_oculatus",  "ChrX1",
  "Lepisosteus_oculatus",  "ChrX2",
  "Aulostomus_maculatus",  "ChrZ",
  "Bos_taurus",            "ChrY",
  "Lycaon_pictus",         "ChrY",
  "Dama_dama",             "ChrY",
  "Panthera_onca",         "ChrX",
  "Panthera_onca",         "ChrY",
  "Anniella_stebbinsi",     "ChrZ"
)

remapped_hap2_species <- c(
  "Narcine_bancroftii",
  "Lepisosteus_oculatus",
  "Aulostomus_maculatus", "Bos_taurus", "Lycaon_pictus", "Dama_dama", "Panthera_onca", "Anniella_stebbinsi"
)

## 1) Chromosome lengths 
chrom_lengths <- VGP_seq_report_combined_filt %>%
  transmute(
    Species,
    Accession = `Assembly Accession`,
    Haplotype,
    Chromosome = std_chr(`Chromosome name`),
    Seq_length = as.numeric(`Seq length`)
  )

chrom_lengths %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")
VGP_seq_report_combined_filt %>% filter(Species== "Panthera_onca" & `Chromosome name` == "Y")
VGP_seq_report_combined_filt %>% filter(Species== "Anneilla_stebbinsi" & `Chromosome name` == "Z")

## 1) Chromosome lengths: assembled molecule + ALL its unlocalized scaffolds
EXCL_ACC <- c("GCA_047715975.1",   # Bradypodion, no sex chr annot
              "GCA_017639515.1")   # Carcharodon, X/Y not homologous
EXCL_SP  <- c("Ornithorhynchus_anatinus", "Tachyglossus_aculeatus",
              "Bradypodion_pumilum", "Carcharodon_carcharias")

chrom_lengths_joined <- VGP_seq_report_combined %>%         
  dplyr::filter(!`Assembly Accession` %in% EXCL_ACC,
                !Species %in% EXCL_SP,
                Role %in% c("assembled-molecule", "unlocalized-scaffold"),
                !is.na(`Chromosome name`),
                !`Chromosome name` %in% c("na", "NA", "Un", "MT", "")) %>%
  transmute(Species, Accession = `Assembly Accession`, Haplotype, Role,
            Chromosome = std_chr(`Chromosome name`),
            Seq_length = as.numeric(`Seq length`)) %>%
  mutate(Chromosome = case_when(
    Species == "Narcine_bancroftii"   & Haplotype == "hap2" & Chromosome == "Chr12" ~ "ChrY",
    Species == "Narcine_bancroftii"   & Haplotype == "hap1" & Chromosome == "Chr12" ~ "ChrX",
    Species == "Lepisosteus_oculatus" & Haplotype == "hap2" & Chromosome == "Chr14" ~ "ChrX1",
    Species == "Lepisosteus_oculatus" & Haplotype == "hap2" & Chromosome == "Chr18" ~ "ChrX2",
    Species == "Lepisosteus_oculatus" & Haplotype == "hap1" & Chromosome == "Chr14" ~ "ChrY1",
    Species == "Lepisosteus_oculatus" & Haplotype == "hap1" & Chromosome == "Chr18" ~ "ChrY2",
    Species == "Aulostomus_maculatus" & Haplotype == "hap2" & Chromosome == "Chr14" ~ "ChrZ",
    Species == "Aulostomus_maculatus" & Haplotype == "hap1" & Chromosome == "Chr14" ~ "ChrW",
    TRUE ~ Chromosome
  )) %>%
  ## one row per chromosome per ORIGINAL haplotype (before any hap2 -> hap1 move)
  group_by(Species, Accession, Haplotype, Chromosome) %>%
  summarise(
    unloc_bp   = sum(Seq_length[Role == "unlocalized-scaffold"], na.rm = TRUE),
    n_unloc    = sum(Role == "unlocalized-scaffold"),
    Seq_length = sum(Seq_length, na.rm = TRUE),             # assembled + unlocalized
    .groups = "drop"
  ) %>%
  ## 3 Mb floor on the whole chromosome
  filter(Seq_length >= 3e6) %>%
  mutate(Acc_core = normalize_acc_core(Accession)) %>%
  left_join(hap2_map, by = c("Acc_core" = "Acc_core_hap2")) %>%
  mutate(
    remap_this = Haplotype == "hap2" &
      paste(Species, Chromosome) %in% paste(sex_keep_tbl$Species, sex_keep_tbl$Chromosome) &
      !is.na(Accession_num_main_haplotype),
    Accession = if_else(remap_this, Accession_num_main_haplotype, Accession),
    Haplotype = if_else(remap_this, "hap1", Haplotype),
    Acc_core  = normalize_acc_core(Accession)
  ) %>%
  ## if a sex chr was taken from hap2, drop the native hap1 copy of the same name
  group_by(Species, Haplotype, Chromosome) %>%
  filter(remap_this | !any(remap_this)) %>%
  ungroup() %>%
  dplyr::select(Species, Accession, Acc_core, Haplotype, Chromosome,
                Seq_length, unloc_bp, n_unloc) %>%
  distinct()

## Must be empty: exactly one length per chromosome
chrom_lengths_joined %>% count(Species, Haplotype, Chromosome) %>% filter(n > 1)

chrom_lengths %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")

chrom_lengths_joined %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")
## 2) Accession → Group + Lineage, using your *existing* groups
accession_to_group <- VGP_sex_df_filtered_merged %>%
  dplyr::select(Accession_num_main_haplotype, Group, Lineage, Infraclass,
                Orders_Scientific_Name_50MYA, Family.Scientific.Name) %>%
  transmute(
    Accession_raw = Accession_num_main_haplotype,
    Acc_core      = normalize_acc_core(Accession_num_main_haplotype),
    Group, Lineage, Infraclass, Orders_Scientific_Name_50MYA, Family.Scientific.Name
  )

repeat_long_rename_joined <- repeat_long_rename_filter %>%
  mutate(Acc_core = normalize_acc_core(Accession)) %>%
  left_join(hap2_map, by = c("Acc_core" = "Acc_core_hap2")) %>%
  mutate(
    Accession = case_when(
      Species %in% special_hap2_species & !is.na(Accession_num_main_haplotype) &
        Haplotype == "hap2" ~ Accession_num_main_haplotype,
      TRUE ~ Accession
    ),
    Haplotype = case_when(
      Species %in% special_hap2_species & !is.na(Accession_num_main_haplotype) &
        Haplotype == "hap2" ~ "hap1",
      TRUE ~ Haplotype
    )
  ) %>%
  dplyr::select(-Accession_num_main_haplotype, -Acc_core)

## 3) Join lengths + Group/Lineage onto repeat_long
repeat_long_perm <- repeat_long_rename_joined %>%
  dplyr::mutate(
    Chromosome = std_chr(Chromosome),
    Repeat_type = dplyr::recode(Repeat_type, allRepeats = "Total_Repeats")
  ) %>%
  dplyr::mutate(
    Chromosome = case_when(
      Species == "Narcine_bancroftii"   & Haplotype == "hap2" & Chromosome == "Chr12" ~ "ChrY",
      Species == "Narcine_bancroftii"   & Haplotype == "hap1" & Chromosome == "Chr12" ~ "ChrX",
      
      Species == "Lepisosteus_oculatus" & Haplotype == "hap2" & Chromosome == "Chr14" ~ "ChrX1",
      Species == "Lepisosteus_oculatus" & Haplotype == "hap2" & Chromosome == "Chr18" ~ "ChrX2",
      Species == "Lepisosteus_oculatus" & Haplotype == "hap1" & Chromosome == "Chr14" ~ "ChrY1",
      Species == "Lepisosteus_oculatus" & Haplotype == "hap1" & Chromosome == "Chr18" ~ "ChrY2",
      
      Species == "Aulostomus_maculatus" & Haplotype == "hap2" & Chromosome == "Chr14" ~ "ChrZ",
      Species == "Aulostomus_maculatus" & Haplotype == "hap1" & Chromosome == "Chr14" ~ "ChrW",
      
      TRUE ~ Chromosome
    )
  ) %>%
  # keep all hap1 rows; for hap2 keep only the sex chromosomes you want to fold in
  dplyr::filter(
    Haplotype == "hap1" |
      (Haplotype == "hap2" &
         paste(Species, Chromosome) %in% paste(sex_keep_tbl$Species, sex_keep_tbl$Chromosome))
  ) %>%
  left_join(hap2_map, by = c("Accession" = "Accession_num_hap2")) %>%
  dplyr::mutate(
    remap_this = Haplotype == "hap2" &
      paste(Species, Chromosome) %in% paste(sex_keep_tbl$Species, sex_keep_tbl$Chromosome) &
      !is.na(Accession_num_main_haplotype),
    
    Accession = if_else(remap_this, Accession_num_main_haplotype, Accession),
    Haplotype = if_else(remap_this, "hap1", Haplotype),
    Acc_core  = normalize_acc(Accession)
  ) %>%
  dplyr::select(-Accession_num_main_haplotype, -remap_this)

repeat_long_perm %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")
repeat_long_perm %>% filter(Species== "Panthera_onca" & Chromosome == "Chr1")
repeat_long_perm %>% filter(Species== "Anniella_stebbinsi" & Chromosome == "ChrZ")

repeat_long_anno <- repeat_long_perm %>%
  left_join(
    chrom_lengths_joined %>%
      dplyr::select(Species, Haplotype, Chromosome, Seq_length) %>%
      distinct(),
    by = c("Species", "Haplotype", "Chromosome")
  ) %>%
  left_join(
    accession_to_group,
    by = "Acc_core"
  ) %>%
  dplyr::mutate(Group = factor(Group, levels = group_order))

repeat_long_anno %>% filter(Species== "Panthera_onca" & Chromosome == "ChrY")
repeat_long_anno %>% filter(Species== "Narcine_bancroftii" & Chromosome == "ChrY")
repeat_long_anno %>% filter(Species== "Macropus_eugenii" & Chromosome == "ChrY")

## Flag sex vs autosome (keep everything)
repeat_long_anno <- repeat_long_anno %>%
  mutate(
    IsSexChr = str_detect(Chromosome, sex_chr_regex),
    Type     = if_else(IsSexChr, "SexChr", "Autosome")
  )

## Print any chrs shorter than 4Mb
repeat_long_anno_3Mb <- repeat_long_anno %>%
  dplyr::filter(( Seq_length < 4e6))
repeat_long_anno_3Mb

## Sex vs autosome flag
repeat_long_anno <- repeat_long_anno %>%
  mutate(
    IsSexChr = str_detect(Chromosome, sex_chr_regex),
    Type     = if_else(IsSexChr, "SexChr", "Autosome")
  )

non_sex_limited_chr_regex <- "^(Chr)?(X|Z)[0-9]*$"
sex_limited_chr_regex     <- "^(Chr)?(Y|W)[0-9]*$"


##########################
## Permutation tests of Sex Chr TE % vs Autosomal TE %
library("lmPerm")
library("coin")
library("gtools")

## Per-species permutation test : 
## If any chromosome could be a sex chromosome, how extreme is the observed one?

## Define sex chr type from "Chromosome":
repeat_long_anno2 <- repeat_long_anno %>%
  mutate(
    ChrName = str_remove(Chromosome, "^Chr"),
    SexClass = case_when(
      str_detect(ChrName, "^(X|Z)[0-9]*$") ~ "XZ",
      str_detect(ChrName, "^(Y|W)[0-9]*$") ~ "YW",
      TRUE ~ "AUTO"
    )
  )
repeat_long_anno %>% filter(Species == "Panthera_onca" & Chromosome == "ChrY")
repeat_test_df1 <- repeat_long_anno2 %>%
  mutate(
    ChrName = str_remove(Chromosome, "^Chr"),
    SexChrType = case_when(
      str_detect(ChrName, "^(X|Z)[0-9]*$") ~ "XZ",
      str_detect(ChrName, "^(Y|W)[0-9]*$") ~ "YW",
      TRUE ~ "AUTO"
    ),
    AnalysisLevel = case_when(
      is.na(TE_Family) ~ "Major",
      !is.na(TE_Family) ~ "Family"
    ),
    AnalysisLabel = case_when(
      AnalysisLevel == "Major"  ~ Repeat_type,
      AnalysisLevel == "Family" ~ TE_Family
    ),
    ParentRepeatType = Repeat_type
  )

repeat_test_df1 %>% filter(Species == "Panthera_onca" & Chromosome == "ChrY")

auto_from_tsv <- repeat_df_filtered %>%
  # for species where hap2 sex chromosomes were moved onto hap1/main accession,
  # use the hap1 autosome value 
  dplyr::filter(!(Species %in% remapped_hap2_species & Haplotype == "hap2")) %>%
  dplyr::mutate(
    Repeat_type = dplyr::recode(Repeat_type, allRepeats = "Total_Repeats"),
    AnalysisLevel = if_else(is.na(TE_Family), "Major", "Family"),
    AnalysisLabel = if_else(AnalysisLevel == "Major",
                            as.character(Repeat_type),
                            TE_Family),
    ParentRepeatType = as.character(Repeat_type),
    AutoMean = as.numeric(Autosomes)
  ) %>%
  dplyr::select(
    Species, Accession, Haplotype,
    AnalysisLevel, AnalysisLabel, ParentRepeatType, AutoMean
  ) %>%
  distinct()

auto_from_tsv %>% filter(Species == "Panthera_onca")

repeat_test_df2 <- repeat_test_df1 %>%
  dplyr::select(-any_of("AutoMean")) %>%
  left_join(
    auto_from_tsv,
    by = c(
      "Species", "Accession", "Haplotype",
      "AnalysisLevel", "AnalysisLabel", "ParentRepeatType"
    )
  )

repeat_test_df2 %>% filter(Species == "Panthera_onca" & Chromosome == "ChrY")

repeat_test_df3 <- repeat_test_df2 %>%
  filter(
    !is.na(AnalysisLabel),
    !(AnalysisLevel == "Family" & Repeat_type == "allRepeats")
  )
repeat_test_df3 %>% filter(Species == "Panthera_onca" & Chromosome == "ChrY")
repeat_test_df3 %>% filter(Species == "Narcine_bancroftii" & Chromosome == "ChrY")
repeat_test_df3 %>% filter(Species == "Dromaius_novaehollandiae" & Chromosome == "ChrZ")
repeat_test_df3 %>% filter(Species == "Anniella_stebbinsi" & Chromosome == "ChrZ")

repeat_test_df3 <- repeat_test_df3 %>%
  distinct()

write.csv(repeat_test_df3, file = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/VGP_repeats_per_chr_df_v3.csv")
############################################################
## Complete absent repeat-family rows as true zeroes
############################################################

## 1) Define all repeat labels observed within each taxonomic group.
## e.g. if Dada transposon is observed in at least one mammal, every mammal
## with the relevant sex-chromosome bucket gets a Dada row, with 0s
## where that family was absent.
label_universe_by_group <- repeat_test_df3 %>%
  filter(
    !is.na(Group),
    !is.na(AnalysisLevel),
    !is.na(ParentRepeatType),
    !is.na(AnalysisLabel)
  ) %>%
  mutate(
    AnalysisLevel    = as.character(AnalysisLevel),
    ParentRepeatType = as.character(ParentRepeatType),
    AnalysisLabel    = as.character(AnalysisLabel)
  ) %>%
  distinct(Group, AnalysisLevel, ParentRepeatType, AnalysisLabel) %>%
  mutate(
    Repeat_type = factor(
      ParentRepeatType,
      levels = levels(repeat_long$Repeat_type)
    ),
    TE_Family = if_else(
      AnalysisLevel == "Family",
      AnalysisLabel,
      NA_character_
    )
  )


## 2) Make the chromosome dataframe: every chromosome that should be
## considered for each species
chrom_skeleton <- chrom_lengths_joined %>%
  filter(Haplotype == "hap1") %>%
  left_join(accession_to_group, by = "Acc_core") %>%
  filter(
    !is.na(Group),
    is.finite(Seq_length)
  ) %>%
  mutate(
    Group = factor(Group, levels = group_order),
    ChrName = str_remove(Chromosome, "^Chr"),
    SexChrType = case_when(
      str_detect(ChrName, "^(X|Z)[0-9]*$") ~ "XZ",
      str_detect(ChrName, "^(Y|W)[0-9]*$") ~ "YW",
      TRUE ~ "AUTO"
    ),
    SexClass = SexChrType,
    IsSexChr = SexChrType %in% c("XZ", "YW"),
    Type = if_else(IsSexChr, "SexChr", "Autosome")
  )


## 3) Existing chromosome-level repeat values
repeat_values <- repeat_test_df3 %>%
  dplyr::mutate(
    AnalysisLevel    = as.character(AnalysisLevel),
    ParentRepeatType = as.character(ParentRepeatType),
    AnalysisLabel    = as.character(AnalysisLabel)
  ) %>%
  dplyr::select(
    Species, Accession, Haplotype, Chromosome,
    AnalysisLevel, ParentRepeatType, AnalysisLabel,
    RepeatPercent
  ) %>%
  distinct()


## 4) Existing autosomal means from repeat TSVs.
## Missing species × repeat-family autosomal means are true 0s.
auto_values <- auto_from_tsv %>%
  dplyr::mutate(
    AnalysisLevel    = as.character(AnalysisLevel),
    ParentRepeatType = as.character(ParentRepeatType),
    AnalysisLabel    = as.character(AnalysisLabel),
    AutoMean         = as.numeric(AutoMean)
  ) %>%
  dplyr::select(
    Species, Accession, Haplotype,
    AnalysisLevel, ParentRepeatType, AnalysisLabel,
    AutoMean
  ) %>%
  distinct()


## 5) Full completed table.
repeat_test_df3_complete <- chrom_skeleton %>%
  inner_join(label_universe_by_group, by = "Group") %>%
  mutate(
    AnalysisLevel    = as.character(AnalysisLevel),
    ParentRepeatType = as.character(ParentRepeatType),
    AnalysisLabel    = as.character(AnalysisLabel)
  ) %>%
  left_join(repeat_values, by = c("Species","Accession","Haplotype","Chromosome",
                                  "AnalysisLevel","ParentRepeatType","AnalysisLabel")) %>%
  left_join(auto_values,  by = c("Species","Accession","Haplotype",
                                 "AnalysisLevel","ParentRepeatType","AnalysisLabel")) %>%
  mutate(
    imputed_chr  = is.na(RepeatPercent),   
    imputed_auto = is.na(AutoMean),        
    RepeatPercent = replace_na(as.numeric(RepeatPercent), 0),
    AutoMean      = replace_na(as.numeric(AutoMean), 0)
  ) %>%
  distinct()

# how bad is it, by Group?
repeat_test_df3_complete %>%
  group_by(Group, AnalysisLevel) %>%
  summarise(pct_imputed = mean(imputed_chr), n = n(), .groups = "drop") %>%
  arrange(desc(pct_imputed))

species_major_imputation <- repeat_test_df3_complete %>%
  filter(AnalysisLevel == "Major") %>%
  group_by(Species, Accession, Group, ParentRepeatType) %>%
  summarise(
    n_chr           = n(),
    n_chr_real      = sum(!imputed_chr),
    n_chr_imputed   = sum(imputed_chr),
    pct_chr_imputed = mean(imputed_chr),
    auto_real       = any(!imputed_auto),   # does this species have a genuine TSV-derived autosomal mean?
    fully_missing   = all(imputed_chr) & !auto_real,  # NO real data anywhere for this species x repeat type
    .groups = "drop"
  )


## Name the actual species so you can go check their source TSVs
species_fully_missing_major <- species_major_imputation %>%
  dplyr::filter(fully_missing) %>%
  arrange(Group, ParentRepeatType, Species) %>%
  dplyr::select(Group, ParentRepeatType, Species, Accession)

print(species_fully_missing_major, n = 200)


### Permutation tests function:
# function that performs a permutation test for one grouped
# sex-chromosome category within a species.
#   focal_sexchr = "XZ" will combine all X / Z-like chromosomes
#   focal_sexchr = "YW" will combine all Y / W-like chromosomes
#
# (for complex systems like X1/X2 or Y1/Y2)
# Arguments:
#   dat_sp        = one species × accession × repeat-label subset
#   focal_sexchr  = which grouped sex-chromosome class to test ("XZ" or "YW")
#   nperm         = number of permutations to run
#   seed          = random seed for reproducibility
#
# Returns:
#   a one-row tibble with the observed effect size and permutation p-value

perm_sexChrType_delta_fast <- function(dat_sp, focal_sexchr, nperm = 2000) {
  ok <- is.finite(dat_sp$RepeatPercent) & is.finite(dat_sp$Seq_length)
  d  <- dat_sp[ok, c("SexChrType", "ChrName", "RepeatPercent", "Seq_length"), drop = FALSE]
  
  is_auto <- d$SexChrType == "AUTO"
  is_foc  <- d$SexChrType == focal_sexchr
  if (sum(is_foc) < 1 || sum(is_auto) < 3) return(NULL)
  
  auto_mean_tsv <- unique(dat_sp$AutoMean[is.finite(dat_sp$AutoMean)])
  if (length(auto_mean_tsv) != 1) return(NULL)
  
  pool <- d[is_auto | is_foc, , drop = FALSE]
  r <- pool$RepeatPercent; w <- pool$Seq_length
  n <- length(r);          k <- sum(is_foc)
  foc_idx <- which(pool$SexChrType == focal_sexchr)
  
  sex_val  <- sum(r[foc_idx] * w[foc_idx]) / sum(w[foc_idx])
  auto_med <- median(r[-foc_idx])
  delta_obs <- sex_val - auto_mean_tsv        # <- using autosomal mean here
  
  exact  <- choose(n, k) <= nperm
  combos <- if (exact) utils::combn(n, k) else replicate(nperm, sample.int(n, k))
  combos <- matrix(combos, nrow = k)          # k x m, also when k == 1
  
  perm_sex <- colSums(matrix(r[combos] * w[combos], nrow = k)) /
    colSums(matrix(w[combos], nrow = k))
  perm_med <- apply(combos, 2, function(ix) median(r[-ix]))
  perm_delta <- perm_sex - perm_med
  
  hits    <- sum(abs(perm_delta) >= abs(delta_obs) - 1e-12)
  p_delta <- if (exact) hits / ncol(combos) else (hits + 1) / (nperm + 1)
  
  tibble::tibble(
    focal_sexchr      = focal_sexchr,
    focal_chromosomes = paste(sort(unique(pool$ChrName[foc_idx])), collapse = ","),
    sex_te = sex_val, auto_median = auto_med, auto_mean_tsv = auto_mean_tsv,
    delta_obs = delta_obs, p_delta = p_delta,
    n_auto = n - k, n_focal_chr = k,
    nperm = ncol(combos), p_method = if (exact) "exact" else "sampled"
  )
}

## Save results: 
out_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/spreadsheets/permutation_results/"
## per-species results for grouped multi sex-shared & sex-limited cases
grp_vars <- c("Species", "Accession", "Group", "Lineage", "Infraclass",
              "Orders_Scientific_Name_50MYA", "Family.Scientific.Name",
              "AnalysisLevel", "ParentRepeatType", "AnalysisLabel")

## Species x accession with >1 chromosome in an X/Z or Y/W bucket
multi_species <- repeat_test_df3_complete %>%
  dplyr::filter(SexChrType %in% c("XZ", "YW")) %>%
  dplyr::distinct(Species, Accession, SexChrType, ChrName) %>%
  dplyr::count(Species, Accession, SexChrType) %>%
  dplyr::filter(n > 1) %>%
  dplyr::distinct(Species, Accession)
print(multi_species, n = Inf)

run_bucket_tests <- function(df, nperm = 2000) {
  df %>%
    dplyr::filter(!is.na(Repeat_type)) %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(grp_vars))) %>%
    dplyr::group_modify(function(dat_sp, key) {
      focals <- intersect(c("XZ", "YW"), unique(dat_sp$SexChrType))
      purrr::map_dfr(focals, ~ perm_sexChrType_delta_fast(dat_sp, .x, nperm = nperm))
    }) %>%
    dplyr::ungroup() %>%
    dplyr::rename(focal_bucket = focal_sexchr)
}

## ---- reuse earlier results for single-chromosome species ----
prev_file <- file.path(out_dir, "per_species_perm_results_v8.tsv")
prev <- if (file.exists(prev_file)) readr::read_tsv(prev_file, show_col_types = FALSE) else NULL
prev <- NULL   # uncomment after `prev <- if (file.exists(...))` line to overwrite previous runs

species_now <- repeat_test_df3_complete %>% dplyr::distinct(Species, Accession)

to_run <- if (is.null(prev)) species_now else
  dplyr::bind_rows(
    multi_species,                                                    
    dplyr::anti_join(species_now, dplyr::distinct(prev, Species, Accession),
                     by = c("Species", "Accession"))                  # new / changed accession
  ) %>% dplyr::distinct()

message(nrow(to_run), " species/accessions to (re)run; ",
        nrow(species_now) - nrow(to_run), " reused from ", basename(prev_file))

set.seed(1)
new_results <- repeat_test_df3_complete %>%
  dplyr::semi_join(to_run, by = c("Species", "Accession")) %>%
  run_bucket_tests()

per_species_results_sexChrType <- dplyr::bind_rows(
  if (!is.null(prev)) dplyr::anti_join(prev, to_run, by = c("Species", "Accession")),
  new_results
)

## Step 3:
## Single-chromosome species: per-chr result 
per_chr_single <- per_species_results_sexChrType %>%
  dplyr::anti_join(multi_species, by = c("Species", "Accession")) %>%
  dplyr::rename(focal_sexchr = focal_bucket)

## Multi-chromosome species: test each chromosome on its own (X1, X2, Y1...)
set.seed(1)
per_chr_multi <- repeat_test_df3_complete %>%
  dplyr::semi_join(multi_species, by = c("Species", "Accession")) %>%
  dplyr::filter(!is.na(Repeat_type)) %>%
  dplyr::group_by(dplyr::across(dplyr::all_of(grp_vars))) %>%
  dplyr::group_modify(function(dat_sp, key) {
    chrs <- unique(dat_sp$ChrName[dat_sp$SexChrType %in% c("XZ", "YW")])
    purrr::map_dfr(chrs, function(ch) {
      ## Treat this one chromosome as the focal set
      bucket <- dat_sp$SexChrType[dat_sp$ChrName == ch][1]
      d1 <- dat_sp %>%
        dplyr::filter(SexChrType == "AUTO" | ChrName == ch) %>%
        dplyr::mutate(SexChrType = dplyr::if_else(ChrName == ch, "FOCAL", SexChrType))
      out <- perm_sexChrType_delta_fast(d1, "FOCAL")
      if (!is.null(out)) out$focal_sexchr <- ch
      out
    })
  }) %>%
  dplyr::ungroup()

per_species_results_chr <- dplyr::bind_rows(per_chr_single, per_chr_multi)

## Across taxonomic groups: e.g. Do mammals tend to have TE-enriched X chromosomes vs autosomes?
# Stouffer’s Z (directional)

stouffer_directional <- function(delta_obs, p, w = NULL) {
  ok <- is.finite(delta_obs) & is.finite(p) & p > 0 & p <= 1
  delta_obs <- delta_obs[ok]
  p <- p[ok]
  
  if (length(delta_obs) < 3) return(NA_real_)
  
  if (is.null(w)) {
    w <- rep(1, length(delta_obs))
  } else {
    w <- w[ok]
  }
  
  # one-sided p in the observed direction
  p_one <- ifelse(delta_obs >= 0, p/2, 1 - p/2)
  
  # Code to avoid Inf if p_one becomes 0 or 1
  p_one <- pmax(pmin(p_one, 1 - 1e-15), 1e-300)
  
  z_i <- qnorm(1 - p_one)
  z <- sum(w * z_i) / sqrt(sum(w^2))
  
  # two-sided p for "any directional trend"
  2 * (1 - pnorm(abs(z)))
}

group_meta <- per_species_results_sexChrType %>%
  group_by(Group, AnalysisLevel, ParentRepeatType, AnalysisLabel, focal_bucket) %>%
  # Group the per-species results 
  #
  # Each row of the final output will represent one test like, e.g.,:
  #   Mammals × Family × LINEs/PLEs × CR1 × XZ
  # Within each such group, multiple species contribute their own delta_obs
  # and p_delta values.
  
  summarise(
    n = dplyr::n_distinct(paste(Species, Accession)),
    # Count how many distinct species-accessions contribute to this meta-analysis.
    # (prevents complex systems from contributing multiple times if they have
    # multiple sex chromosomes that were already collapsed)
    
    mean_delta = mean(delta_obs, na.rm = TRUE),
    # Compute mean of the observed effect sizes across species.
    # (average direction and magnitude of repeat enrichment/depletion across contributing species)
    
    median_delta = median(delta_obs, na.rm = TRUE),
    # Compute the median effect size across species.

    p_stouffer = stouffer_directional(delta_obs, p_delta),
    # Combine the per-species p-values into one group-level meta-analysis p-value
    # using Stouffer's Z method.
    #
    # This function uses both:
    #   - delta_obs (to know the direction of the effect in each species)
    #   - p_delta   (the within-species permutation p-value)
    # tests whether there is a consistent directional trend across
    # species in this group.
    
    ## sex chromosomes
    mean_sex_te = mean(sex_te, na.rm = TRUE),
    sd_sex_te   = sd(sex_te, na.rm = TRUE),
    
    ## autosomes 
    mean_auto_tsv = mean(auto_mean_tsv, na.rm = TRUE),
    sd_auto_tsv   = sd(auto_mean_tsv, na.rm = TRUE),
    .groups = "drop"
    # After summarising, remove the grouped data-frame structure.
  ) %>%
  filter(n >= 3, !is.na(p_stouffer)) %>%
  # Keep only rows where at least 3 species contributed and a valid Stouffer p-value could be calculated
  mutate(p_fdr = p.adjust(p_stouffer, method = "BH"))
# Apply Benjamini-Hochberg FDR correction across all remaining group-level meta-analysis tests

group_meta

taxonomic_family_group_meta <- per_species_results_sexChrType %>%
  group_by(
          Family.Scientific.Name, AnalysisLevel, ParentRepeatType, AnalysisLabel, focal_bucket) %>%
  
  summarise(
    n = dplyr::n_distinct(paste(Species, Accession)),
    
    mean_delta = mean(delta_obs, na.rm = TRUE),
    median_delta = median(delta_obs, na.rm = TRUE),
    
    p_stouffer = stouffer_directional(delta_obs, p_delta),

    mean_sex_te = mean(sex_te, na.rm = TRUE),
    sd_sex_te   = sd(sex_te, na.rm = TRUE),
    
    ## autosomal avg
    mean_auto_tsv = mean(auto_mean_tsv, na.rm = TRUE),
    sd_auto_tsv   = sd(auto_mean_tsv, na.rm = TRUE),

    .groups = "drop"
  ) %>%
  filter(n >= 3, !is.na(p_stouffer)) %>%

  mutate(p_fdr = p.adjust(p_stouffer, method = "BH"))
# Benjamini-Hochberg FDR correction 
taxonomic_family_group_meta

taxonomic_infraclass_group_meta <- per_species_results_sexChrType %>%
  group_by(
    Infraclass, AnalysisLevel, ParentRepeatType, AnalysisLabel, focal_bucket) %>%

  summarise(
    n = dplyr::n_distinct(paste(Species, Accession)),

    mean_delta = mean(delta_obs, na.rm = TRUE),
    
    median_delta = median(delta_obs, na.rm = TRUE),
    
    p_stouffer = stouffer_directional(delta_obs, p_delta),

    mean_sex_te = mean(sex_te, na.rm = TRUE),
    sd_sex_te   = sd(sex_te, na.rm = TRUE),
    
    mean_auto_tsv = mean(auto_mean_tsv, na.rm = TRUE),
    sd_auto_tsv   = sd(auto_mean_tsv, na.rm = TRUE),
    
    .groups = "drop"
  
  ) %>%
  filter(n >= 3, !is.na(p_stouffer)) %>%

  mutate(p_fdr = p.adjust(p_stouffer, method = "BH"))
# Benjamini-Hochberg FDR correction 

taxonomic_infraclass_group_meta

# VGP Orders 50MYA divergence
taxonomic_order_group_meta <- per_species_results_sexChrType %>%
  group_by(
    Orders_Scientific_Name_50MYA, AnalysisLevel, ParentRepeatType, AnalysisLabel, focal_bucket) %>%
  
  summarise(
    n = dplyr::n_distinct(paste(Species, Accession)),
    
    mean_delta = mean(delta_obs, na.rm = TRUE),
    
    median_delta = median(delta_obs, na.rm = TRUE),
    
    p_stouffer = stouffer_directional(delta_obs, p_delta),
 
    mean_sex_te = mean(sex_te, na.rm = TRUE),
    sd_sex_te   = sd(sex_te, na.rm = TRUE),
    
    mean_auto_tsv = mean(auto_mean_tsv, na.rm = TRUE),
    sd_auto_tsv   = sd(auto_mean_tsv, na.rm = TRUE),
    
    .groups = "drop"

  ) %>%
  filter(n >= 3, !is.na(p_stouffer)) %>%
  
  mutate(p_fdr = p.adjust(p_stouffer, method = "BH"))
# Benjamini-Hochberg FDR correction 

taxonomic_order_group_meta

### Look at subsets: 
per_species_results_sexChrType %>%
  filter(
    Group == "Mammals",
    AnalysisLevel == "Family",
    ParentRepeatType == "Satellite",
    AnalysisLabel == "centr",
    focal_bucket == "YW"
  ) %>%
  distinct(Species, Accession) %>%
  arrange(Species)

per_species_results_sexChrType %>%
  filter(Group == "Mammals",
         focal_bucket == "XZ",
         ParentRepeatType == "Total_Repeats") %>%
  ggplot(aes(x = delta_obs)) +
  geom_histogram(bins = 40, fill = "grey70", color = "black") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(
    x = "X − autosomal median (Total Repeats, % points)",
    y = "Number of species",
    title = "Mammalian X chromosomes are repeat-enriched"
  ) +
  theme_bw()

#dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Per-species results
write_tsv(per_species_results_sexChrType, file.path(out_dir, "per_species_perm_results_v8.tsv"))

# Across-group results
write_tsv(group_meta, file.path(out_dir, "group_meta_perm_results_v8.tsv"))
write_tsv(taxonomic_infraclass_group_meta, file.path(out_dir, "infraclass_group_meta_perm_results_v8.tsv"))
write_tsv(taxonomic_family_group_meta, file.path(out_dir, "taxonomicfamily_group_meta_perm_results_v8.tsv"))
write_tsv(taxonomic_order_group_meta, file.path(out_dir, "taxonomic_order_group_meta_perm_results_v8.tsv"))

##############################
### visualize these results:
repeat_order <- c("Total_Repeats","LINEs/PLEs","SINEs","LTRs","DNA","RC","Unknown","Satellite", "Simple_repeat", "Low_complexity", "Structural_RNAs")

gm_plot <- group_meta %>%
  mutate(
    Repeat_type = factor(as.character(ParentRepeatType), levels = repeat_order),
    neglog10_fdr = -log10(pmax(p_fdr, 1e-300)),  # avoid Inf from zeros
    sig = p_fdr < 0.05
  )

gm_heat <- gm_plot %>%
  mutate(star = ifelse(p_fdr < 0.05, "*", ""))

p_heat <- ggplot(gm_heat, aes(x = focal_sexchr, y = Group, fill = mean_delta)) +
  geom_tile(color = "white") +
  geom_text(aes(label = star), size = 5) +
  facet_wrap(~ Repeat_type, ncol = 3) +
  scale_fill_gradient2(midpoint = 0) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Mean Δ (pp)",
    title = "Across-group mean Δ by repeat type (* FDR < 0.05)"
  ) +
  theme_bw() +
  theme(
    strip.text = element_text(size = 9),
    axis.text.x = element_text(angle = 0)
  )

p_heat

########### get averages for groups:

sexchr_means_per_species <- repeat_test_df3 %>%
  filter(!is.na(Group), !is.na(Repeat_type)) %>%
  group_by(Species, Accession, Group, Repeat_type, SexChrType) %>%
  summarise(
    mean_repeat   = mean(RepeatPercent, na.rm = TRUE),
    median_repeat = median(RepeatPercent, na.rm = TRUE),
    n_chr         = n(),
    .groups = "drop"
  )

group_sexchr_means <- sexchr_means_per_species %>%
  filter(SexChrType %in% c("AUTO", "XZ", "YW")) %>%
  group_by(Group, Repeat_type, SexChrType) %>%
  summarise(
    n_species = n(),  # number of species contributing a value
    mean_of_species_means   = mean(mean_repeat, na.rm = TRUE),
    median_of_species_means = median(mean_repeat, na.rm = TRUE),
    .groups = "drop"
  )

group_meta2 <- group_meta %>%
  left_join(
    group_sexchr_means %>%
      filter(SexChrType %in% c("XZ", "YW")) %>%
      transmute(
        Group,
        Repeat_type,
        focal_sexchr = SexChrType,                 # rename to match group_meta
        mean_repeat_sexchr = mean_of_species_means,
        median_repeat_sexchr = median_of_species_means,
        n_species_sexchr = n_species
      ),
    by = c("Group", "Repeat_type", "focal_sexchr")
  ) %>%
  # also add autosome mean for context
  left_join(
    group_sexchr_means %>%
      filter(SexChrType == "AUTO") %>%
      transmute(
        Group,
        Repeat_type,
        mean_repeat_auto = mean_of_species_means,
        median_repeat_auto = median_of_species_means,
        n_species_auto = n_species
      ),
    by = c("Group", "Repeat_type")
  )
view(group_meta2)

############################################
library(ggpubr)
library(ape)
library(phylolm)
library(stringr)

## 0. Config
## ---------------------------------------------------------------------------
phylo_tree_file <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/roadies_v1.1.16b.numbers.scientific_sexchrpaper_PGLS.nwk"

MIN_SEXLIM_BP <- 4e6        # drop species whose (summed) Y/W is < 4 Mb

## Assemblies with quality issues 
EXCLUDE_SPECIES <- c(
  "Urocitellus_parryii",
  "Carcharodon_carcharias",
  "Bradypodion_pumilum"
)

## TRUE  = both panels use the same heterogametic species (X/Z AND Y/W present,
##         Y/W >= 4 Mb) 
## FALSE = X/Z panel keeps every species with an assembled X/Z.
HETEROGAMETIC_ONLY <- TRUE

LOG_X <- TRUE               # log10 chromosome length (because sizes span ~2 orders of magnitude)

PER_GROUP_MIN_N <- 10       # run per-group PGLS only where n >= this

## Group colours (same as the box plots); falls back to viridis if missing
#grp_cols <- if (exists("custom_colors_VGPgroups")) custom_colors_VGPgroups else NULL
grp_cols <- c(
  "Mammals"              = "#E69F00",
  "Birds"                = "#00796B",
  "Lepidosaurs"          = "#80CBC4",
  "Ray-finned Fishes"    = "#56B4E9",
  "Cartilaginous Fishes" = "#0072B2"
)

## ---------------------------------------------------------------------------
## 0b. One row per species x sex-chr type (X/Z or Y/W)
##     Built here so this block only needs repeat_test_df3_complete.
##     X1/X2, Y1/Y2 etc.: lengths summed, repeat % length-weighted.
## ---------------------------------------------------------------------------
stopifnot(exists("repeat_test_df3_complete"))

sexchr_summary <- repeat_test_df3_complete %>%
  filter(
    AnalysisLevel == "Major",
    ParentRepeatType == "Total_Repeats",
    SexChrType %in% c("XZ", "YW"),
    !imputed_chr                      # drop chromosomes with no repeat annotation
  ) %>%
  distinct(Species, Accession, Group, SexChrType, Chromosome, Seq_length, RepeatPercent) %>%
  group_by(Species, Accession, Group, SexChrType) %>%
  summarise(
    SexChrLength_bp = sum(Seq_length, na.rm = TRUE),
    TotalRepeatPct  = weighted.mean(RepeatPercent, w = Seq_length, na.rm = TRUE),
    n_chr           = n(),
    .groups = "drop"
  ) %>%
  mutate(SexChrLength_Mb = SexChrLength_bp / 1e6)

sexshared_df  <- sexchr_summary %>% filter(SexChrType == "XZ")   # X / Z
sexlimited_df <- sexchr_summary %>% filter(SexChrType == "YW")   # Y / W

## ---------------------------------------------------------------------------
## 1. Species filters
## ---------------------------------------------------------------------------
.binomial_key <- function(x) {
  toks <- str_split(tolower(str_replace_all(str_trim(x), "[^A-Za-z0-9]+", "_")), "_")
  vapply(toks, function(t) paste(head(t[nzchar(t)], 2), collapse = "_"), character(1))
}

exclude_keys <- .binomial_key(EXCLUDE_SPECIES)

small_sexlim <- sexlimited_df %>%
  filter(SexChrLength_bp < MIN_SEXLIM_BP) %>%
  pull(Species)
message(length(small_sexlim), " species dropped for Y/W < ", MIN_SEXLIM_BP / 1e6, " Mb: ",
        paste(small_sexlim, collapse = ", "))

het_species <- intersect(sexshared_df$Species, sexlimited_df$Species)

filter_species <- function(df) {
  df %>%
    filter(!Species %in% small_sexlim,
           !.binomial_key(Species) %in% exclude_keys,
           is.finite(TotalRepeatPct), SexChrLength_bp > 0) %>%
    { if (HETEROGAMETIC_ONLY) filter(., Species %in% het_species) else . }
}

sexshared_pgls_df  <- filter_species(sexshared_df)
sexlimited_pgls_df <- filter_species(sexlimited_df)

message("After filters: X/Z n = ", nrow(sexshared_pgls_df),
        "; Y/W n = ", nrow(sexlimited_pgls_df))

## ---------------------------------------------------------------------------
## 2. Tree: one tip per genus_species
## ---------------------------------------------------------------------------
VGP_roadies <- ape::read.tree(phylo_tree_file)

tree_bin <- VGP_roadies
tree_bin$tip.label <- .binomial_key(tree_bin$tip.label)
dup_tips <- duplicated(tree_bin$tip.label)
if (any(dup_tips)) {
  message(sum(dup_tips), " duplicate genus_species tip(s) in tree -- keeping the first: ",
          paste(unique(tree_bin$tip.label[dup_tips]), collapse = ", "))
  tree_bin <- ape::drop.tip(tree_bin, which(dup_tips))
}

## Match a data frame to the tree; returns pruned tree + data with rownames = tips
match_to_tree <- function(df, tree) {
  df <- df %>% mutate(tip = .binomial_key(Species))
  
  dup_dat <- df$tip[duplicated(df$tip)]
  if (length(dup_dat)) {
    message("Multiple assemblies share a genus_species (keeping the first): ",
            paste(unique(dup_dat), collapse = ", "))
    df <- df %>% distinct(tip, .keep_all = TRUE)
  }
  
  not_in_tree <- setdiff(df$tip, tree$tip.label)
  if (length(not_in_tree)) {
    message(length(not_in_tree), " species not in tree -- dropped from PGLS: ",
            paste(not_in_tree, collapse = ", "))
  }
  
  df <- df %>% filter(tip %in% tree$tip.label) %>% as.data.frame()
  rownames(df) <- df$tip
  tr <- ape::keep.tip(tree, df$tip)
  list(df = df, tree = tr)
}

## ---------------------------------------------------------------------------
## 3. Fit OLS + PGLS for any x variable
## ---------------------------------------------------------------------------
fit_pgls <- function(df, tree, xvar, log_x = LOG_X) {
  m <- match_to_tree(df, tree)
  d <- m$df
  d$x <- if (log_x) log10(d[[xvar]]) else d[[xvar]]
  d   <- d[is.finite(d$x) & is.finite(d$TotalRepeatPct), , drop = FALSE]
  tr  <- ape::keep.tip(m$tree, rownames(d))
  
  pg  <- phylolm::phylolm(TotalRepeatPct ~ x, data = d, phy = tr, model = "lambda")
  ols <- lm(TotalRepeatPct ~ x, data = d)
  
  cf_pg  <- summary(pg)$coefficients
  cf_ols <- summary(ols)$coefficients
  
  list(
    fit  = pg,
    data = d,
    xvar = xvar,
    log_x = log_x,
    stats = tibble::tibble(
      x_var        = xvar,
      x_scale      = if (log_x) "log10" else "linear",
      n            = nrow(d),
      lambda       = unname(pg$optpar),
      pgls_int     = cf_pg["(Intercept)", "Estimate"],
      pgls_slope   = cf_pg["x", "Estimate"],
      pgls_se      = cf_pg["x", "StdErr"],
      pgls_t       = cf_pg["x", "t.value"],
      pgls_p       = cf_pg["x", "p.value"],
      pgls_r2      = pg$r.squared,
      ols_int      = cf_ols["(Intercept)", "Estimate"],
      ols_slope    = cf_ols["x", "Estimate"],
      ols_se       = cf_ols["x", "Std. Error"],
      ols_p        = cf_ols["x", 4],
      ols_r2       = summary(ols)$r.squared
    )
  )
}

## ---- size ratio table: one row per heterogametic species ----------------
## HetSizeRatio = X/Z length / Y/W length (> 1 = sex-limited chr is smaller).
## Response = repeat % of the chromosome named in RATIO_RESPONSE:
##   "YW" -> do more degraded (relatively smaller) Y/W carry more repeats?
##   "XZ" -> same, but for the X/Z
RATIO_RESPONSE <- "YW"

sexratio_pgls_df <- dplyr::inner_join(
  sexshared_pgls_df  %>% dplyr::select(Species, Group,
                                       XZ_bp = SexChrLength_bp, XZ_repeat = TotalRepeatPct),
  sexlimited_pgls_df %>% dplyr::select(Species,
                                       YW_bp = SexChrLength_bp, YW_repeat = TotalRepeatPct),
  by = "Species"
) %>%
  dplyr::mutate(
    HetSizeRatio   = XZ_bp / YW_bp,
    TotalRepeatPct = if (RATIO_RESPONSE == "YW") YW_repeat else XZ_repeat
  )

res_shared  <- fit_pgls(sexshared_pgls_df,  tree_bin, "SexChrLength_Mb")
res_limited <- fit_pgls(sexlimited_pgls_df, tree_bin, "SexChrLength_Mb")
res_ratio   <- fit_pgls(sexratio_pgls_df,   tree_bin, "HetSizeRatio")

pgls_overall <- dplyr::bind_rows(
  res_shared$stats  %>% dplyr::mutate(Test = "X/Z size vs X/Z repeat %",  .before = 1),
  res_limited$stats %>% dplyr::mutate(Test = "Y/W size vs Y/W repeat %",  .before = 1),
  res_ratio$stats   %>% dplyr::mutate(Test = paste0("X/Z:Y/W size ratio vs ",
                                                    RATIO_RESPONSE, " repeat %"), .before = 1)
)
print(pgls_overall, width = Inf)

## Per-group fits (lambda re-estimated within each group, n >= PER_GROUP_MIN_N)
per_group <- function(df, xvar) {
  df %>%
    dplyr::group_by(Group) %>%
    dplyr::filter(dplyr::n() >= PER_GROUP_MIN_N) %>%
    dplyr::group_modify(~ tryCatch(fit_pgls(.x, tree_bin, xvar)$stats,
                                   error = function(e) tibble::tibble(error = conditionMessage(e)))) %>%
    dplyr::ungroup()
}
pgls_by_group <- dplyr::bind_rows(
  per_group(sexshared_pgls_df,  "SexChrLength_Mb") %>% dplyr::mutate(Test = "X/Z size",  .before = 1),
  per_group(sexlimited_pgls_df, "SexChrLength_Mb") %>% dplyr::mutate(Test = "Y/W size",  .before = 1),
  per_group(sexratio_pgls_df,   "HetSizeRatio")    %>% dplyr::mutate(Test = "Size ratio", .before = 1)
)
print(pgls_by_group, width = Inf)

pgls_out_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/spreadsheets/permutation_results/"
readr::write_tsv(pgls_overall,  file.path(pgls_out_dir, "sexchr_size_vs_repeats_OLS_PGLS_overall_v3.tsv"))
readr::write_tsv(pgls_by_group, file.path(pgls_out_dir, "sexchr_size_vs_repeats_OLS_PGLS_by_group_v3.tsv"))

## ---------------------------------------------------------------------------
## 4. Plot: one panel per test, OLS (dashed) + PGLS (solid) on the same axes,
##    stats in the subtitle above the plot area
## ---------------------------------------------------------------------------
fmt_p <- function(p) if (p < 0.001) "p < 0.001" else paste0("p = ", signif(p, 2))

plot_ols_pgls <- function(res, title, xlab, ylab = "Total repeat content (%)") {
  d <- res$data
  s <- res$stats
  
  stats_lab <- paste0(
    "OLS (dashed): slope = ", signif(s$ols_slope, 3), ", ", fmt_p(s$ols_p),
    ", R² = ", round(s$ols_r2, 3), "\n",
    "PGLS (solid): slope = ", signif(s$pgls_slope, 3), ", ", fmt_p(s$pgls_p),
    ", R² = ", round(s$pgls_r2, 3), ", λ = ", round(s$lambda, 2),
    "  |  n = ", s$n
  )
  
  ggplot(d, aes(x = .data[[res$xvar]], y = TotalRepeatPct)) +
    geom_point(aes(color = Group), alpha = 0.75, size = 1.8) +
    ## geom_abline works on the transformed axis: with a log10 x scale it draws
    ## y = a + b*log10(x), which is exactly the fitted model.
    geom_abline(intercept = s$ols_int,  slope = s$ols_slope,
                colour = "grey30", linewidth = 0.6, linetype = "dashed") +
    geom_abline(intercept = s$pgls_int, slope = s$pgls_slope,
                colour = "black",  linewidth = 0.7, linetype = "solid") +
    { if (res$log_x) scale_x_log10() else scale_x_continuous() } +
    { if (!is.null(grp_cols)) scale_color_manual(values = grp_cols, drop = TRUE)
      else scale_color_viridis_d() } +
    labs(x = xlab, y = ylab, color = NULL, title = title, subtitle = stats_lab) +
    theme_bw() +
    theme(plot.title    = element_text(size = 9, hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(size = 6.5, hjust = 0.5, lineheight = 1.1),
          axis.title    = element_text(size = 8),
          axis.text     = element_text(size = 7)) +
    guides(color = guide_legend(nrow = 1, override.aes = list(size = 3, alpha = 1))) +
    theme(legend.position  = "bottom",
          legend.direction = "horizontal",
          aspect.ratio = 1,
          legend.text      = element_text(size = 8))
}

xlab_size  <- if (LOG_X) "Chromosome length (Mb, log scale)" else "Chromosome length (Mb)"
xlab_ratio <- if (LOG_X) "X/Z length ÷ Y/W length (log scale)" else "X/Z length ÷ Y/W length"

p_shared <- plot_ols_pgls(res_shared,  "Sex-shared chromosomes (X / Z)", xlab_size)
p_limit  <- plot_ols_pgls(res_limited, "Sex-limited chromosomes (Y / W)", xlab_size)
p_ratio  <- plot_ols_pgls(res_ratio,   "Sex-chromosome size ratio", xlab_ratio,
                          ylab = paste0(if (RATIO_RESPONSE == "YW") "Y/W" else "X/Z",
                                        " total repeat content (%)"))

## Ratio = 1 (equal sizes) reference line
p_ratio <- p_ratio + geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3, linetype = "dotted")

## Avoid `&` (breaks with ggplot2 >= 4.0 + patchwork < 1.3.1): legend position
## goes through the annotation theme.
sexchr_size_repeat_fig <- (p_shared | p_limit | p_ratio) +
  patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(tag_levels = "a",
                             theme = theme(legend.position = "bottom"))
sexchr_size_repeat_fig

ggsave("ExtendDataFig4_sexchr_size_repeats_OLS_PGLS_v2.pdf",
       path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
       plot = sexchr_size_repeat_fig, width = 10, height = 6, units = "in")
#ggsave("ExtendDataFig4_sexchr_size_repeats_OLS_PGLS_v2.png",
#       path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
#       plot = sexchr_size_repeat_fig, width = 10, height = 6, units = "in", dpi = 600)

