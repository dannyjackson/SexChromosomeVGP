#########
## VGP Sex Chr Companion Paper Analyses

#lmer(TE_length ~ total_length * category + (1 | species))
### Sex Chr Size and Genomic Content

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


######################################
base_dir <- "/Users/sgable3/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper"

# Per-assembly seq_report TSVs, searched in this order (first hit wins)
seq_report_dirs <- c(
  file.path(base_dir, "seq_report_tsv"),
  file.path(base_dir, "seq_report_tsv", "chr_level_ncbi", "NCBI_refs_reports"),
  file.path(base_dir, "seq_report_tsv","NCBI_refs_reports")
)

#metadata_path <- "/Users/sgable3/Desktop/Harris_Wilson_Lab/VGP_Projects/VGP_OrdinalList_Phase1Freeze_v1.2_Sept.30.2025_sex_chrs_HalfDeep_SCINKD_v2.tsv"
metadata_path <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/spreadsheets/VGP_Ordinal_List_Phase1_final_07.28.26_sex_chrs_HalfDeep_SCINKD.csv"

VGP_sex_df_curated <- as.data.frame(read_csv(metadata_path, col_names = TRUE, show_col_types = FALSE))

VGP_sex_df_curated <- VGP_sex_df_curated %>%
  dplyr::filter(!Scientific_Name.vFinal %in% c(
                                "Carcharodon carcharias", "Ornithorhynchus anatinus", "Tachyglossus aculeatus", "Dasyurus maculatus", "Urocitellus_parryii"))
## Settings
allow_gca_gcf_swap <- TRUE  # if the exact accession isn't in either dir, try its GCA<->GCF twin (same version)
min_chr_len        <- 4e6   # floor for an assembled sex chr to count in the numerator (old global Seq length filter); 0 = off
count_own_unloc    <- TRUE  # add a sex chr's own unlocalized scaffolds to its numerator

non_sex_limited_patterns <- c("^X$", "^Z$", "^X[0-9]+$", "^Z[0-9]+$")
sex_limited_patterns     <- c("^Y$", "^W$", "^Y[0-9]+$", "^W[0-9]+$")
all_sex_patterns <- c(non_sex_limited_patterns, sex_limited_patterns)
all_sex_regex    <- paste(all_sex_patterns, collapse = "|")
nsl_regex        <- paste(non_sex_limited_patterns, collapse = "|")
sl_regex         <- paste(sex_limited_patterns, collapse = "|")

hap2_species_to_use <- c("Lepisosteus_oculatus", "Narcine_bancroftii", "Bos_taurus", "Lycaon_pictus",
                         "Dama_dama", "Panthera_onca", "Aulostomus_maculatus", "Anniella_stebbinsi")

## ============================================================================
## 1) Index every seq_report file on disk
##    Filenames: <Species>_<GCA|GCF_#########.#>.<hapN>_seq_report.tsv
## ============================================================================
seq_report_index <- purrr::map_dfr(seq_along(seq_report_dirs), function(i) {
  f <- list.files(seq_report_dirs[i], pattern = "_seq_report\\.tsv$", full.names = TRUE)
  m <- str_match(basename(f), "^(.+)_(GC[AF]_[0-9]+\\.[0-9]+)\\.(hap[0-9]+)_seq_report\\.tsv$")
  tibble(
    path           = f,
    Source_dir     = seq_report_dirs[i],
    dir_rank       = i,
    Species_file   = m[, 2],
    Accession_file = m[, 3],
    Hap_file       = m[, 4]
  )
})

unparsed <- seq_report_index %>% filter(is.na(Accession_file))
if (nrow(unparsed) > 0) {
  warning(nrow(unparsed), " seq_report file(s) did not match the naming pattern and are ignored:\n  ",
          paste(basename(unparsed$path), collapse = "\n  "))
}
seq_report_index <- seq_report_index %>% filter(!is.na(Accession_file))

## ============================================================================
## 2) Accessions to load: every main haplotype + hap2s for the chosen species
## ============================================================================
hap2_map <- VGP_sex_df_curated %>%
  dplyr::select(Accession_for_main_haplotype.vFinal,
                Accession_s_other_high_quality_haplotypes) %>%
  dplyr::filter(
    !is.na(Accession_s_other_high_quality_haplotypes ),
    Accession_s_other_high_quality_haplotypes != ""
  ) %>%
  separate_rows(Accession_s_other_high_quality_haplotypes, sep = "[,; ]+") %>%
  dplyr::filter(Accession_s_other_high_quality_haplotypes  != "") %>%
  rename(Accession_num_hap2 = Accession_s_other_high_quality_haplotypes) %>%
  distinct()

accessions_to_load <- bind_rows(
  VGP_sex_df_curated %>%
    dplyr::filter(!is.na(Accession_for_main_haplotype.vFinal), Accession_for_main_haplotype.vFinal != "") %>%
    transmute(Requested_Accession = Accession_for_main_haplotype.vFinal,
              Main_Accession      = Accession_for_main_haplotype.vFinal,
              Haplotype           = "hap1"),     # role label (main haplotype), used by the renames below
  hap2_map %>%
    transmute(Requested_Accession = Accession_num_hap2,
              Main_Accession      = Accession_for_main_haplotype.vFinal,
              Haplotype           = "hap2")
) %>%
  distinct()

## ============================================================================
## 3) Resolve accession -> file
##    exact accession in dir 1, then dir 2; then GCA<->GCF twin in dir 1, then dir 2.
##    Exact string equality (no regex) on accession.version.
## ============================================================================
gca_gcf_twin <- function(acc) {
  case_when(
    startsWith(acc, "GCA_") ~ paste0("GCF_", substring(acc, 5)),
    startsWith(acc, "GCF_") ~ paste0("GCA_", substring(acc, 5)),
    TRUE ~ NA_character_
  )
}

resolve_seq_report <- function(acc) {
  candidates <- c(exact = acc)
  if (allow_gca_gcf_swap && !is.na(gca_gcf_twin(acc))) candidates <- c(candidates, twin = gca_gcf_twin(acc))
  for (k in names(candidates)) {
    hit <- seq_report_index %>%
      dplyr::filter(Accession_file == candidates[[k]]) %>%
      arrange(dir_rank)
    if (nrow(hit) > 0) {
      n_same_dir <- sum(hit$dir_rank == hit$dir_rank[1])
      return(hit %>%
               slice(1) %>%
               transmute(path, Source_dir, Species_file, Hap_file,
                         Matched_Accession = Accession_file,
                         Matched_via       = paste0(k, "_dir", dir_rank),
                         n_candidate_files = n_same_dir))
    }
  }
  tibble(path = NA_character_, Source_dir = NA_character_, Species_file = NA_character_,
         Hap_file = NA_character_, Matched_Accession = NA_character_,
         Matched_via = "not_found", n_candidate_files = 0L)
}

seq_report_manifest <- accessions_to_load %>%
  mutate(hit = purrr::map(Requested_Accession, resolve_seq_report)) %>%
  tidyr::unnest(hit) %>%
  # hap2 only for the species you chose to pull hap2 sex chrs from
  dplyr::filter(Haplotype == "hap1" | Species_file %in% hap2_species_to_use)

# --- resolution report ---
print(count(seq_report_manifest, Haplotype, Matched_via))
seq_report_missing <- seq_report_manifest %>% dplyr::filter(Matched_via == "not_found")
if (nrow(seq_report_missing) > 0) {
  message(nrow(seq_report_missing), " accession(s) with no seq_report in either dir (dropped):")
  print(seq_report_missing %>% dplyr::select(Requested_Accession, Main_Accession, Haplotype), n = Inf)
}
seq_report_missing %>%
  dplyr::left_join(
    VGP_sex_df_curated %>% dplyr::distinct(Accession_for_main_haplotype.vFinal, Scientific_Name.vFinal ),
    by = c("Main_Accession" = "Accession_for_main_haplotype.vFinal")
  ) %>%
  dplyr::mutate(
    acc_core = str_remove(str_remove(Requested_Accession, "^GC[AF]_"), "\\.[0-9]+$"),
    on_disk_other_versions = purrr::map_chr(acc_core, function(core) {
      hits <- seq_report_index$Accession_file[
        str_remove(str_remove(seq_report_index$Accession_file, "^GC[AF]_"), "\\.[0-9]+$") == core
      ]
      if (length(hits) == 0) NA_character_ else paste(unique(hits), collapse = ", ")
    })
  ) %>%
  dplyr::select(Scientific_Name.vFinal, Requested_Accession, Haplotype, on_disk_other_versions) %>%
  print(n = Inf)

seq_report_multi <- seq_report_manifest %>% dplyr::filter(n_candidate_files > 1)
if (nrow(seq_report_multi) > 0) {
  warning("Multiple files for the same accession in one dir; first was used: ",
          paste(seq_report_multi$Requested_Accession, collapse = ", "))
}

## ============================================================================
## 4) Read the resolved seq_reports
## ============================================================================
read_one_seq_report <- function(path, Requested_Accession, Main_Accession, Haplotype,
                                Species_file, Matched_Accession, Matched_via, ...) {
  read_tsv(path, col_types = cols(.default = col_character()), show_col_types = FALSE) %>%
    dplyr::mutate(
      `Seq length`         = as.numeric(`Seq length`),
      File_Accession       = `Assembly Accession`,  # what's actually in the file (may be the GCA/GCF twin)
      `Assembly Accession` = Requested_Accession,   # key everything on the metadata accession
      Main_Accession       = Main_Accession,
      Species              = Species_file,
      Haplotype            = Haplotype,
      Matched_via          = Matched_via
    )
}

VGP_seq_report_combined <- seq_report_manifest %>%
  dplyr::filter(!is.na(path)) %>%
  purrr::pmap_dfr(read_one_seq_report)

# Role column (assembled-molecule / unlocalized-scaffold / unplaced-scaffold).
# For any report lacking Role, infer from Sequence name: "..._unloc_..." = unlocalized,
# otherwise a row with a real Chromosome name = assembled. Role_inferred flags these.
for (col in c("Role", "Sequence name")) {
  if (!col %in% names(VGP_seq_report_combined)) VGP_seq_report_combined[[col]] <- NA_character_
}
VGP_seq_report_combined <- VGP_seq_report_combined %>%
  dplyr::mutate(
    Role_inferred = is.na(Role),
    Role_std = case_when(
      !is.na(Role) ~ Role,
      str_detect(coalesce(`Sequence name`, ""), regex("unloc", ignore_case = TRUE)) ~ "unlocalized-scaffold",
      !is.na(`Chromosome name`) & !(`Chromosome name` %in% c("Un", "na", "NA", "")) ~ "assembled-molecule",
      TRUE ~ "Uncaught"
    )
  )
if (any(VGP_seq_report_combined$Role_inferred)) {
  message("Role inferred from Sequence name for: ",
          paste(unique(VGP_seq_report_combined$`Assembly Accession`[VGP_seq_report_combined$Role_inferred]), collapse = ", "))
}

## Manual sex chr assignments (applies to unlocalized scaffolds of these chrs too)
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
    ),
    SexType = case_when(
      str_detect(coalesce(`Chromosome name`, ""), nsl_regex) ~ "NonSexLimited",
      str_detect(coalesce(`Chromosome name`, ""), sl_regex)  ~ "SexLimited",
      TRUE ~ "Other"
    )
  )

# Exclusions (whole assemblies/species). NOTE: the old global `Seq length < 3e6` filter
# is gone. It would have removed the unlocalized scaffolds needed below; it's now
# min_chr_len, applied only to assembled sex chrs in the numerator.
VGP_seq_report_combined_filt <- VGP_seq_report_combined %>%
  dplyr::filter(`Assembly Accession` != "GCA_047715975.1") %>%  ## Bradypodion (no sex chr annot)
  #dplyr::filter(`Assembly Accession` != "GCA_024139225.1") %>% # Sorex
  #dplyr::filter(`Assembly Accession` != "GCA_041834305.1") %>% # Megaptera_novaeanglia
  dplyr::filter(`Assembly Accession` != "GCA_017639515.1") %>%  ## Carcharodon because "X and Y' not homologous chrs
  dplyr::filter(!(Species %in% c("Aquila_chrysaetos",
                                 "Ornithorhynchus_anatinus", "Tachyglossus_aculeatus", "Bradypodion_pumilum",
                                 "Carcharodon_carcharias")))

VGP_seq_report_all_sex_chr <- VGP_seq_report_combined_filt %>%
  dplyr::filter(SexType != "Other")
#write_tsv(VGP_seq_report_all_sex_chr, file = file.path(base_dir, "VGP_freeze_combined_sexchroms_seq_reports.tsv"))

# Sanity check: what kinds of sequences carry sex chr names?
print(count(VGP_seq_report_all_sex_chr, SexType, Role_std, Role_inferred))
uncaught_sex <- VGP_seq_report_all_sex_chr %>% dplyr::filter(Role_std == "Uncaught")
if (nrow(uncaught_sex) > 0) {
  warning(nrow(uncaught_sex), " sex-chr rows have no usable Role; they count in neither numerator nor subtraction. ",
          "Inspect `uncaught_sex`.")
}

## ============================================================================
## ============================================================================
## ============================================================================
## 5) Per-assembly (per-haplotype) lengths
##
##   Sex chr length = assembled chr + its unlocalized scaffolds; min_chr_len applied to that sum
##   AutoUnplaced   = assembly total - ALL sex chr sequence (assembled + unloc, any length)
##                    = autosomes + unplaced scaffolds/contigs (+ MT etc.)
## ============================================================================
# Per sex chromosome: assembled chr + its own unlocalized scaffolds summed FIRST,
# then min_chr_len is applied to that combined length.
# (Unloc scaffolds whose chromosome has no assembled molecule never pass.)
sex_chr_totals <- VGP_seq_report_combined_filt %>%
  dplyr::filter(SexType != "Other",
                Role_std %in% c("assembled-molecule", "unlocalized-scaffold")) %>%
  group_by(`Assembly Accession`, `Chromosome name`, SexType) %>%
  summarise(
    has_assembled      = any(Role_std == "assembled-molecule"),
    assembled_len      = sum(`Seq length`[Role_std == "assembled-molecule"], na.rm = TRUE),
    unloc_len          = sum(`Seq length`[Role_std == "unlocalized-scaffold"], na.rm = TRUE),
    chr_len_with_unloc = assembled_len + unloc_len,
    .groups = "drop"
  ) %>%
  mutate(passes_floor = has_assembled & chr_len_with_unloc >= min_chr_len)

per_assembly_sex <- VGP_seq_report_combined_filt %>%
  group_by(`Assembly Accession`, Main_Accession, Species, Haplotype, Matched_via) %>%
  summarise(
    AssemblyTotalLength = sum(`Seq length`, na.rm = TRUE),
    AllSexSeq_len       = sum(`Seq length`[SexType != "Other" &
                                             Role_std %in% c("assembled-molecule", "unlocalized-scaffold")], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    sex_chr_totals %>%
      group_by(`Assembly Accession`) %>%
      summarise(
        NonSexLimited_num = sum(chr_len_with_unloc[SexType == "NonSexLimited" & passes_floor]),
        SexLimited_num    = sum(chr_len_with_unloc[SexType == "SexLimited"    & passes_floor]),
        # all Y/W (assembled + unloc, no floor) -> used by the species-level drop
        SL_total_len      = sum(chr_len_with_unloc[SexType == "SexLimited" & has_assembled]),
        .groups = "drop"
      ),
    by = "Assembly Accession"
  ) %>%
  mutate(
    across(c(NonSexLimited_num, SexLimited_num, SL_total_len), ~ coalesce(.x, 0)),
    # autosomes + unplaced = everything that isn't sex chr sequence (any length, assembled + unloc)
    AutoUnplaced_len = AssemblyTotalLength - AllSexSeq_len
  )

## ============================================================================
## 6) Collapse hap1/hap2 to one value per main accession
##    Main haplotype is used when it has that chr type; hap2 only fills gaps.
##    If BOTH haplotypes have the same type, main is used and the conflict is
##    flagged in-cell (NonSexLimited_conflict / SexLimited_conflict).
## ============================================================================
sex_chr_long <- per_assembly_sex %>%
  dplyr::select(Main_Accession, Haplotype, `Assembly Accession`, NonSexLimited_num, SexLimited_num) %>%
  pivot_longer(c(NonSexLimited_num, SexLimited_num),
               names_to = c("Type", ".value"), names_sep = "_")

sex_chr_pick <- sex_chr_long %>%
  group_by(Main_Accession, Type) %>%
  mutate(
    conflict = if_else(sum(num > 0) > 1,
                       paste0("present in: ", paste(Haplotype[num > 0], collapse = "+")),
                       NA_character_)
  ) %>%
  arrange(desc(num > 0), Haplotype != "hap1", .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  rename(source = `Assembly Accession`)

# Autosomes + unplaced from the MAIN haplotype only
main_auto <- per_assembly_sex %>%
  dplyr::filter(Haplotype == "hap1") %>%
  dplyr::select(Main_Accession, MainHap_AutoUnplaced_len = AutoUnplaced_len,
                MainHap_TotalLength = AssemblyTotalLength)

sex_chr_summary <- sex_chr_pick %>%
  pivot_wider(id_cols = Main_Accession, names_from = Type,
              values_from = c(num, source, conflict), names_glue = "{Type}_{.value}") %>%
  rename(
    NonSexLimitedChrLength = NonSexLimited_num,
    SexLimitedChrLength    = SexLimited_num,
    NonSexLimitedSource    = NonSexLimited_source,
    SexLimitedSource       = SexLimited_source
  ) %>%
  left_join(main_auto, by = "Main_Accession")

if (any(!is.na(sex_chr_summary$NonSexLimited_conflict) | !is.na(sex_chr_summary$SexLimited_conflict))) {
  message("Same sex chr type found in >1 haplotype (main used). See *_conflict columns:")
  print(sex_chr_summary %>%
          dplyr::filter(!is.na(NonSexLimited_conflict) | !is.na(SexLimited_conflict)) %>%
          dplyr::select(Main_Accession, NonSexLimited_conflict, SexLimited_conflict))
}

## ============================================================================
## 7) Merge with metadata and compute percentages (same denominator per species)
##
##   Denom          = autosomes + unplaced (main hap) + sex-shared (X/Z + unloc)
##   % sex-shared   = X/Z (+ unloc) / Denom
##   % sex-limited  = Y/W (+ unloc) / Denom
##
## Sex-shared in the denominator comes from whichever haplotype supplied it
## (e.g. Lepisosteus X1/X2 from hap2), so the denominator is always one
## haploid genome with one copy of the sex-shared chr.
## ============================================================================
VGP_sex_df_curated <- VGP_sex_df_curated %>%
  mutate(Assembly.Size = as.numeric(gsub(",", "", Assembly_Size)))

VGP_sex_df_curated %>% dplyr::filter(Scientific_Name.vFinal == "Macaca fascicularis")


VGP_sex_df_merged <- VGP_sex_df_curated %>%
  left_join(sex_chr_summary, by = c("Accession_for_main_haplotype.vFinal" = "Main_Accession")) %>%
  dplyr::mutate(
    NonSexLimitedChrLength = coalesce(NonSexLimitedChrLength, 0),
    SexLimitedChrLength    = coalesce(SexLimitedChrLength, 0),
    SexChrPctDenom         = MainHap_AutoUnplaced_len + NonSexLimitedChrLength,
    NonSexLimitedPct       = round(100 * NonSexLimitedChrLength / SexChrPctDenom, 3),
    SexLimitedPct          = round(100 * SexLimitedChrLength    / SexChrPctDenom, 3)
  )

## ============================================================================
## Drop species whose assembled sex-limited chromosome(s) total < min_sl_species_len
## ============================================================================
## ============================================================================
## Report Y/Ws excluded by min_chr_len (assembled + unloc < cutoff).
## Species are KEPT: their X/Z still plots; only the Y/W is left out of Fig 3ab.
## ============================================================================
short_sl_chrs <- sex_chr_totals %>%
  dplyr::filter(SexType == "SexLimited", has_assembled, !passes_floor) %>%
  dplyr::left_join(
    per_assembly_sex %>% dplyr::distinct(`Assembly Accession`, Main_Accession, Species, Haplotype),
    by = "Assembly Accession"
  ) %>%
  dplyr::transmute(Species, Haplotype, `Assembly Accession`, `Chromosome name`,
                   assembled_Mb = round(assembled_len / 1e6, 2),
                   unloc_Mb     = round(unloc_len / 1e6, 2),
                   total_Mb     = round(chr_len_with_unloc / 1e6, 2))

message(nrow(short_sl_chrs), " Y/W chromosome(s) < ", min_chr_len / 1e6,
        " Mb (incl. unloc) excluded from Fig 3ab; species kept:")
print(short_sl_chrs, n = Inf)


# Check: seq_report total vs metadata Assembly.Size for the main haplotype (>1% off)
assembly_size_check <- per_assembly_sex %>%
  dplyr::filter(Haplotype == "hap1") %>%
  dplyr::select(`Assembly Accession`, Species, Matched_via, AssemblyTotalLength) %>%
  left_join(VGP_sex_df_curated %>% as_tibble() %>% distinct(Accession_for_main_haplotype.vFinal, Assembly.Size),
            by = c("Assembly Accession" = "Accession_for_main_haplotype.vFinal")) %>%
  mutate(pct_diff = round(100 * (AssemblyTotalLength - Assembly.Size) / Assembly.Size, 2)) %>%
  dplyr::filter(abs(pct_diff) > 1)
if (nrow(assembly_size_check) > 0) {
  message(nrow(assembly_size_check), " main assemblies whose seq_report total differs from Assembly.Size by >1%:")
  print(assembly_size_check, n = Inf)
}


###############################################

VGP_sex_df_merged <- VGP_sex_df_merged %>%
  mutate(
    Group = case_when(
      Lineage %in% c("Mammals") ~ "Mammals",
      Lineage %in% c("Birds") ~ "Birds",
      #Lineage %in% c("Amphibians") ~ "Amphibians",
      #Lineage %in% c("Invertebrates") ~ "Invertebrates",
      #Superorder %in% c("Testudines (Cryptodira)", "Testudines (Pleurodira)", "Crocodylia") ~ "Turtles &\nCrocodilians",
      Superorder %in% c("Actinopterygii-Ray-finned fishes") ~ "Ray-finned\nFishes",
      Superorder %in% c("Chondrichthyes-Cartilaginous fishes") ~ "Cartilaginous\nFishes",
      Superorder %in% c("Squamata") ~ "Lepidosaurs"
    )
  )

# View result
glimpse(VGP_sex_df_merged)
group_order <- rev(c("Mammals", "Birds", "Lepidosaurs", "Ray-finned\nFishes", "Cartilaginous\nFishes"))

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

VGP_sex_df_merged <- VGP_sex_df_merged %>%
  mutate(Group = factor(Group, levels = group_order))

VGP_sex_df_filtered_merged <- VGP_sex_df_merged %>% 
  filter(!is.na(NonSexLimitedPct)) %>%
  dplyr::filter(!NonSexLimitedChrLength == 0) 

VGP_sex_df_filtered_merged %>% dplyr::filter(Scientific_Name.vFinal == "Macaca fascicularis")

taxa_group_counts <- VGP_sex_df_filtered_merged %>%
  group_by(Group) %>%
  summarise(n = n())
group_labels <- paste0(taxa_group_counts$Group, "\n(n = ", taxa_group_counts$n, ")")
names(group_labels) <- taxa_group_counts$Group
group_labels
################################
# --- helper to lighten a hex color by mixing with white  ---
lighten_hex <- function(hex, amount = 0.35) {
  rgb <- grDevices::col2rgb(hex) / 255
  rgb2 <- rgb + (1 - rgb) * amount
  grDevices::rgb(rgb2[1,], rgb2[2,], rgb2[3,])
}

## make fill_vals for violin and rainclouds
sex_levels <- c("Sex-shared (X/Z)", "Sex-limited (Y/W)")
groupsex_levels <- as.vector(t(outer(group_order, sex_levels, paste, sep = " | ")))

#group_cols <- viridis::viridis(
#  length(group_order), option = "D")
group_cols <- custom_colors_VGPgroups[group_order]

names(group_cols) <- group_order
fill_vals <- purrr::map_dfr(group_order, function(g) {
  tibble::tibble(
    GroupSex = paste(g, sex_levels, sep = " | "),
    fill = c(
      group_cols[[g]],
      lighten_hex(group_cols[[g]])
    )
  )
}) %>%
  filter(GroupSex %in% groupsex_levels) %>%
  tibble::deframe()

# 1) make a long df with TWO categories per group
VGP_sex_df_filtered_merged_long <- VGP_sex_df_filtered_merged %>%
  transmute(
    Group,
    SexType = "Sex-shared (X/Z)",
    Percent = NonSexLimitedPct
  ) %>%
  bind_rows(
    VGP_sex_df_filtered_merged %>%
      filter(SexLimitedPct != 0) %>%   
      transmute(
        Group,
        SexType = "Sex-limited (Y/W)",
        Percent = SexLimitedPct
      )
  ) %>%
  filter(!is.na(Percent))

VGP_sex_df_filtered_merged_long <- VGP_sex_df_filtered_merged_long %>%
  dplyr::filter(!Group == c("Invertebrates", "Other"))
# 2) set order 

VGP_sex_df_filtered_merged_long <- VGP_sex_df_filtered_merged_long %>%
  mutate(
    Group   = factor(Group, levels = group_order),
    SexType = factor(SexType, levels = sex_levels),
    GroupSex = interaction(Group, SexType, sep = " | ", drop = TRUE),
    GroupSex = paste(as.character(Group), as.character(SexType), sep = " | "),
    GroupSex = factor(GroupSex, levels = groupsex_levels)
  )

# 3) build fill colors: viridis per Group, lighter for sex-limited
# IMPORTANT: set GroupSex levels explicitly so they appear as:
# Mammals X/Z, Mammals Y/W, Birds X/Z, Birds Y/W, ...
groupsex_levels <- as.vector(t(outer(group_order, sex_levels, paste, sep = " | ")))
groupsex_levels <- groupsex_levels[groupsex_levels %in% levels(droplevels(VGP_sex_df_filtered_merged_long$GroupSex))]

VGP_sex_df_filtered_merged_long <- VGP_sex_df_filtered_merged_long %>%
  mutate(GroupSex = factor(GroupSex, levels = groupsex_levels))


# --- 4) x-axis labels with per-SexType sample sizes ---
# n for X/Z: count unique assemblies contributing NonSexLimitedPct
n_xz <- VGP_sex_df_filtered_merged %>%
  filter(NonSexLimitedPct != 0) %>%
  group_by(Group) %>%
  summarise(n_xz = n_distinct(Scientific_Name.vFinal), .groups = "drop")
n_xz
# n for Y/W: count unique assemblies where SexLimitedPct != 0 (your filter)
n_yw <- VGP_sex_df_filtered_merged %>%
  filter(SexLimitedPct != 0) %>%
  group_by(Group) %>%
  summarise(n_yw = n_distinct(Scientific_Name.vFinal), .groups = "drop")
n_yw
n_lookup <- full_join(n_xz, n_yw, by = "Group")

setdiff(unique(VGP_sex_df_filtered_merged_long$Group), group_order)
setdiff(group_order, unique(VGP_sex_df_filtered_merged_long$Group))

# Did factoring create NA Groups?
VGP_sex_df_filtered_merged_long %>%
  mutate(Group_f = factor(Group, levels = group_order)) %>%
  summarise(n_na = sum(is.na(Group_f)))

x_labs <- VGP_sex_df_filtered_merged_long %>%
  distinct(Group, SexType, GroupSex) %>%
  left_join(n_lookup, by = "Group") %>%
  mutate(
    short = if_else(SexType == "Sex-shared (X/Z)", "X/Z", "Y/W"),
    n_use = if_else(SexType == "Sex-shared (X/Z)", n_xz, n_yw),
    lbl   = paste0(as.character(Group), "\n", short, "\n(n = ", n_use, ")")
  ) %>%
  { setNames(.$lbl, as.character(.$GroupSex)) }

# 5) plot: 10 separate categories on x (no dodge)

VGP_sex_df_filtered_merged %>%
  dplyr::filter(Group == "Cartilaginous\nFishes") %>%
  dplyr::distinct(Scientific_Name.vFinal ) %>%
  dplyr::arrange(Scientific_Name.vFinal )

VGP_sex_df_filtered_merged %>%
  dplyr::filter(Group == "Mammals") %>%
  dplyr::distinct(Scientific_Name.vFinal ) %>%
  dplyr::arrange(Scientific_Name.vFinal )

VGP_sex_df_filtered_merged %>%
  dplyr::filter(Group == "Birds") %>%
  dplyr::distinct(Scientific_Name.vFinal ) %>%
  dplyr::arrange(Scientific_Name.vFinal )

VGP_sex_df_filtered_merged %>%
  dplyr::filter(Group == "Lepidosaurs") %>%
  dplyr::distinct(Scientific_Name.vFinal ) %>%
  dplyr::arrange(Scientific_Name.vFinal )

combined_sexpercent_rainp <- ggplot(
  VGP_sex_df_filtered_merged_long,
  aes(x = GroupSex, y = Percent, fill = GroupSex)
) +
  geom_rain(
    alpha = 0.75,
    point.args = list(size = 0.1, stroke = 0.25),
    boxplot.args = list(linewidth = 0.2, outlier.size = 0,outlier.stroke = 0),
    violin.args  = list(linewidth = 0.2)
  ) +
  scale_x_discrete(labels = x_labs, limits = groupsex_levels, drop = F) +
  coord_cartesian(ylim = c(0, 20)) +
  scale_fill_manual(values = fill_vals) +
  
  labs(
    title = "% Genome on Sex Chromosomes (X/Z and Y/W)",
    y = "% Genome", x = ""
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(face = "bold", size = 2),
    plot.title  = element_text(size = 4, hjust = 0.5),
    axis.title  = element_text(size = 4),
    legend.position = "none", aspect.ratio =0.75,
    axis.text.y = element_text(size =3)
  )

combined_sexpercent_rainp

combined_sexpercent_violinjitter <- ggplot(
  dplyr::filter(VGP_sex_df_filtered_merged_long, Percent > 0),
  aes(x = GroupSex, y = Percent, fill = GroupSex)
) +
  geom_violin(trim = T, alpha = 0.75, linewidth = 0.15) +
  geom_jitter(width = 0.25, size = 0.45, alpha = 0.5, stroke = 0) +
  scale_x_discrete(labels = x_labs, limits = groupsex_levels, drop = F) +
  coord_cartesian(ylim = c(0, 20)) +
  coord_flip() +
  scale_fill_manual(values = fill_vals) +
  theme_bw() +
  labs(
    title = "% Genome on Sex Chromosomes (X/Z and Y/W)",
    y = "% Genome", x = ""
  ) +
  theme(axis.text.x = element_text(face = "bold", size = 6),
        plot.title = element_text(size = 6, hjust = 0.5),
        aspect.ratio = 1.25,
        legend.position = "none", 
        axis.title  = element_text(size = 5),
        axis.text.y = element_text(size =5)) 
combined_sexpercent_violinjitter


######################################
###### Heterogametic sex chr size ratio:
# Add heterogamety label (best-effort from your metadata), then ratio
VGP_sex_df_merged_ratios <- VGP_sex_df_merged %>%
  dplyr::mutate(
    Heterogamety = case_when(
      str_detect(coalesce(Sex_chromosomes_main_haploptype.sex1.3, ""), regex("\\bW\\b", ignore_case = TRUE)) ~ "ZW",
      str_detect(coalesce(Sex_chromosomes_main_haploptype.sex1.3, ""), regex("\\bY\\b", ignore_case = TRUE)) ~ "XY",
      #str_detect(coalesce(Expected_sex_chromosomes, ""), regex("\\bZW\\b", ignore_case = TRUE)) ~ "ZW",
      #str_detect(coalesce(Expected_sex_chromosomes, ""), regex("\\bXY\\b", ignore_case = TRUE)) ~ "XY",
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
VGP_sex_df_filtered_merged_ratios <- VGP_sex_df_filtered_merged %>%
  left_join(
    VGP_sex_df_merged_ratios %>%
      dplyr::select(Accession_for_main_haplotype.vFinal,
                    Heterogamety, HasBothHetChrs, HetRatio, HetRatio_which, HetRatio_Inverse, HetRatio_Inverse_which),
    by = "Accession_for_main_haplotype.vFinal", relationship = "many-to-many"
  )
taxa_het_group_counts <- VGP_sex_df_filtered_merged_ratios %>% 
  filter(!SexLimitedPct == 0) %>%
  group_by(Group) %>%
  summarise(n = n())
het_group_labels <- paste0(taxa_het_group_counts$Group, "\n(n = ", taxa_het_group_counts$n, ")")
names(het_group_labels) <- taxa_het_group_counts$Group



inverse_sex_chr_ratio_rainp <- ggplot(dplyr::filter(VGP_sex_df_filtered_merged_ratios, !is.na(HetRatio_Inverse)),
                                      aes(x = Group, y = HetRatio_Inverse, fill = Group)) +
  geom_rain(alpha = 0.75,
            point.args = list(size = 0.35, stroke = 0.1, alpha = 0.5), 
            boxplot.args = list(linewidth = 0.1, outlier.size = 0, outlier.stroke = 0,
                                width = 0.08, alpha = 0.75),
            violin.args  = list(linewidth = 0.1) ) +
  scale_fill_manual(values = group_cols)+
  scale_x_discrete(
    labels = het_group_labels,
    expand = expansion(mult = c(0.02, 0.02))   # reduces whitespace at edges/between groups
  ) +
  coord_flip()+
  labs(title = "Heterogametic Sex Chromosome\nSize Ratio",
       y = "Y/X or W/Z", x = "") +
  theme_bw() +
  theme(
    axis.text.x = element_text(face = "bold", size = 6),
    plot.title = element_text(size = 6, hjust = 0.5),
    axis.title = element_text(size = 5), 
    axis.text.y = element_blank(),
    legend.position = "none",aspect.ratio =1.5
  )
inverse_sex_chr_ratio_rainp

VGP_sex_df_filtered_merged_ratios %>%
  dplyr::filter(Group == "Birds") %>%
  dplyr::distinct(Scientific_Name.vFinal) %>%
  dplyr::arrange(Scientific_Name.vFinal)

#combined_sex_rainclouds <- (nonsexlim_rain | sexlim_rain) / (sex_chr_ratio_rainp | inverse_sex_chr_ratio_rainp)   # Stacks vertically
#combined_sex_rainclouds <- (nonsexlim_rain | sexlim_rain | inverse_sex_chr_ratio_rainp)   # Stacks vertically
#combined_sex_rainclouds
#ggsave("VGP_SexChrom_sizePercent_ratio_rainclouds.pdf", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
#              plot = combined_sex_rainclouds, width = 6.5, height = 7)
#ggsave("VGP_InverseSexChrom_ratio_raincloud_v4.pdf", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/",
#       plot = inverse_sex_chr_ratio_rainp, width = 4, height = 4)
#ggsave("VGP_InverseSexChrom_ratio_raincloud_v4.png", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/",
#       plot = inverse_sex_chr_ratio_rainp, width = 4, height = 4, device = "png")

Fig3_combined_sex_plots <- (combined_sexpercent_violinjitter | inverse_sex_chr_ratio_rainp )   # Stacks horizontally
Fig3_combined_sex_plots
ggsave("Fig3ab_VGP_SexChrom_size_ratio_jitter_v9.pdf", path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
       plot = Fig3_combined_sex_plots, width = 4.5, height = 5)

het_ratio_table <- VGP_sex_df_filtered_merged_ratios %>%
  as_tibble() %>%
  dplyr::filter(!is.na(HetRatio_Inverse)) %>%
  group_by(Group) %>%
  mutate(
    q1 = quantile(HetRatio_Inverse, 0.25),
    q3 = quantile(HetRatio_Inverse, 0.75),
    is_outlier = HetRatio_Inverse < q1 - 1.5 * (q3 - q1) |
      HetRatio_Inverse > q3 + 1.5 * (q3 - q1)
  ) %>%
  ungroup() %>%
  transmute(
    Scientific_Name.vFinal,
    Accession = Accession_for_main_haplotype.vFinal,
    Group, Heterogamety,
    XZ_Mb    = round(NonSexLimitedChrLength / 1e6, 2),
    YW_Mb    = round(SexLimitedChrLength / 1e6, 2),
    YW_over_XZ = round(HetRatio_Inverse, 3),
    XZ_over_YW = round(HetRatio, 3),
    NonSexLimitedSource, SexLimitedSource,
    is_outlier
  ) %>%
  arrange(desc(YW_over_XZ))

# Just the flagged outliers
het_ratio_table %>% dplyr::filter(is_outlier) %>% print(n = Inf, width = Inf)

#########################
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

