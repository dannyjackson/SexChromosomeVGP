######## Plot PAR repeat density

library(tidyverse)
library(patchwork)
library(phangorn)
library(ape)
library(phytools)
library(geiger)
library(caper)



VGP_sex_df_curated <- as.data.frame(read_tsv("~/Desktop/Harris_Wilson_Lab/VGP_Projects/VGP_OrdinalList_Phase1Freeze_v1.2_Sept.30.2025_sex_chrs_HalfDeep_SCINKD_v2.tsv", col_names  = TRUE))

ROADIES_1.1.16b_tree <- read.tree(file = "~/Desktop/Harris_Wilson_Lab/ChromosomeReconstructions/roadies_v1.1.16b.nwk")
ROADIES_1.1.16b_tree
ROADIES_1.1.16b_tree$tip.label
# Remove surrounding single quotes from tip labels
ROADIES_1.1.16b_tree$tip.label <- gsub("^'(.*)'$", "\\1", ROADIES_1.1.16b_tree$tip.label)

## ---- PAR coordinates (mammals + birds), one row per species ----
par_coords_path <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/PAR_Analysis/PARboundaries_mammal_birds_Simone.tsv"

par_coords <- read_tsv(
  par_coords_path,
  skip = 1,                                    # header has duplicate Start_ZX/End_ZX names
  col_names = c("Lineage", "Species",
                "SexShared_Accession",  "SexShared_PAR_start",  "SexShared_PAR_end",
                "SexLimited_Accession", "SexLimited_PAR_start", "SexLimited_PAR_end"),
  col_types = cols(.default = col_character(),
                   SexShared_PAR_start = col_double(),  SexShared_PAR_end = col_double(),
                   SexLimited_PAR_start = col_double(), SexLimited_PAR_end = col_double())
) %>%
  mutate(SexShared_PAR_bp  = SexShared_PAR_end  - SexShared_PAR_start,
         SexLimited_PAR_bp = SexLimited_PAR_end - SexLimited_PAR_start)

par_species <- par_coords$Species
count(par_coords, Lineage)

## ---- Species -> assembly accession (for tree tips) ----
normalize_acc_core <- function(x) x %>% str_replace("^(GCA|GCF)_", "") %>% str_replace("\\.\\d+$", "")

species_acc <- VGP_sex_df_curated %>%
  transmute(Species = str_replace_all(Scientific.Name, " ", "_"),
            Assembly_Accession = Accession_num_main_haplotype) %>%
  filter(!is.na(Assembly_Accession), Assembly_Accession != "") %>%
  distinct(Species, .keep_all = TRUE)

tips_df <- tibble(tip = ROADIES_1.1.16b_tree$tip.label,
                  tip_core = normalize_acc_core(ROADIES_1.1.16b_tree$tip.label))

par_tip_map <- par_coords %>%
  dplyr::select(Lineage, Species) %>%
  left_join(species_acc, by = "Species") %>%
  mutate(Acc_core = normalize_acc_core(Assembly_Accession),
         tip = case_when(
           Assembly_Accession %in% tips_df$tip ~ Assembly_Accession,                 # exact
           TRUE ~ tips_df$tip[match(Acc_core, tips_df$tip_core)]                     # GCA/GCF or version differs
         ),
         tip_match = case_when(is.na(Assembly_Accession) ~ "no_accession_in_metadata",
                               is.na(tip)                ~ "not_in_tree",
                               tip == Assembly_Accession ~ "exact",
                               TRUE                      ~ "core_match"))

# Anything not "exact" is printed 
par_tip_map %>% filter(tip_match != "exact") %>% print(n = Inf)

prune_par_tree <- function(lineage) {
  m <- par_tip_map %>% filter(Lineage == lineage, !is.na(tip))
  tr <- keep.tip(ROADIES_1.1.16b_tree, m$tip)
  tr$tip.label <- m$Species[match(tr$tip.label, m$tip)]
  tr
}

mammal_LASTZ_ROADIES_1.1.16b_tree_pr <- prune_par_tree("Mammals")
bird_LASTZ_ROADIES_1.1.16b_tree_pr   <- prune_par_tree("Birds")
mammal_LASTZ_ROADIES_1.1.16b_tree_pr$tip.label
bird_LASTZ_ROADIES_1.1.16b_tree_pr$tip.label
#write.tree(bird_LASTZ_ROADIES_1.1.16b_tree_pr, file = "~/Desktop/Harris_Wilson_Lab/ChromosomeReconstructions/bird_ROADIES_v1.1.16b_pr_24spp.nwk")

## Autosomal mean density %
repeats_per_chr_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/repeats_per_chr/v2_summary_TSVs/"

repeat_files <- list.files(repeats_per_chr_dir,
                           pattern = "_perchr_repeats_(v2|bedtools)\\.tsv$", full.names = TRUE)
# only read files for PAR species (filename starts with "<Species>_GC")
repeat_files <- repeat_files[str_remove(basename(repeat_files), "_GC[AF]_.*$") %in% par_species]

par_repeat_df <- repeat_files %>%
  set_names(basename(.)) %>%
  map_dfr(~ suppressWarnings(read_tsv(.x, col_types = cols(
    .default = col_double(),
    Species = col_character(), Accession = col_character(), Haplotype = col_character(),
    Annotation = col_character(), Repeat_type = col_character(), TE_Family = col_character()
  ))), .id = "Source_file") %>%
  mutate(.broken   = Accession %in% c("hap1", "hap2"),
         Haplotype = if_else(.broken, Accession, Haplotype),
         Accession = if_else(.broken, str_extract(Species, "(GCA|GCF)_[0-9]+\\.[0-9]+"), Accession),
         Species   = if_else(.broken, str_remove(Species, "_(GCA|GCF)_[0-9]+\\.[0-9]+$"), Species)) %>%
  dplyr::select(-.broken)

if (!"Annotation" %in% names(par_repeat_df)) par_repeat_df$Annotation <- NA_character_
par_repeat_df <- par_repeat_df %>%
  mutate(Annotation = coalesce(Annotation, "rmsk_v2")) %>%
  filter(Haplotype == "hap1")

# One file per species: EarlGrey > rmsk (new pipeline) > rmsk_v2
par_file_pick <- par_repeat_df %>%
  distinct(Species, Accession, Annotation, Source_file) %>%
  mutate(pref = case_when(Annotation == "earlgrey" ~ 1L, Annotation == "rmsk" ~ 2L,
                          Annotation == "rmsk_v2" ~ 3L, TRUE ~ 99L)) %>%
  group_by(Species) %>% arrange(pref, .by_group = TRUE) %>%
  mutate(n_files = n(), keep = row_number() == 1) %>% ungroup()
par_file_pick %>% filter(n_files > 1) %>% print(n = Inf)

auto_mean_lookup <- par_repeat_df %>%
  semi_join(filter(par_file_pick, keep), by = "Source_file") %>%
  filter(is.na(TE_Family) | TE_Family == "NA") %>%                 # major categories only
  transmute(
    Species, Haplotype, Accession, Annotation,
    ParentRepeatType  = Repeat_type,
    AnalysisLabel     = Repeat_type,
    Repeat_key        = if_else(Repeat_type == "allRepeats", "Total Repeats", Repeat_type),
    AnalysisLabel_key = Repeat_key,
    AutoMean_pct      = Autosomes
  )

# PAR species with no repeat TSV 
setdiff(par_species, auto_mean_lookup$Species)

auto_mean_lookup %>% filter(Species == "Homo_sapiens")

auto_mean_lookup

VGP_sex_df_curated <- VGP_sex_df_curated %>%
  mutate(
    Group = case_when(
      Lineage %in% c("Mammals") ~ "Mammals",
      Lineage %in% c("Birds") ~ "Birds",
      Lineage %in% c("Amphibians") ~ "Amphibians",
      Lineage %in% c("Invertebrates") ~ "Invertebrates",
      Superorder %in% c("Testudines (Cryptodira)", "Testudines (Pleurodira)", "Crocodylia") ~ "Turtles &\nCrocodilians",
      Superorder %in% c("Actinopterygii-Ray-finned fishes") ~ "Ray-finned\nFishes",
      Superorder %in% c("Chondrichthyes-Cartilaginous fishes") ~ "Cartilaginous\nFishes",
      Superorder %in% c("Squamata") ~ "Lepidosaurs",
      TRUE ~ "Other"
    )
  )

# View result
glimpse(VGP_sex_df_curated)
group_order <- c("Mammals", "Birds", "Turtles &\nCrocodilians", "Lepidosaurs", "Ray-finned\nFishes", "Cartilaginous\nFishes", 
                 "Invertebrates", "Other")
VGP_sex_df_curated <- VGP_sex_df_curated %>%
  mutate(Group = factor(Group, levels = group_order))

par_repeat_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/PAR_Analysis/PAR_density_out/"

par_density <- read_tsv(
  file.path(par_repeat_dir, "PAR_nonPAR_repeat_density_all_species.tsv"),
  show_col_types = FALSE
)

## Make DF for totals bar charts
repeat_keep_raw <- c(
  "allRepeats",
  "LINEs/PLEs",
  "LTRs",
  "SINEs",
  "DNA",
  "Unknown"
)

repeat_order <- c(
  "Total Repeats",
  "LINEs/PLEs",
  "LTRs",
  "SINEs",
  "DNA",
  "Unknown"
)

region_order <- c("PAR", "non-PAR", "Autosomal mean")

repeat_order <- c("Total Repeats", "LINEs/PLEs", "LTRs", "SINEs", "DNA")
par_role     <- "sex_shared"   # X/Z PAR vs non-PAR; "sex_limited" for Y/W

## PAR / non-PAR from the PAR table
par_sex_rows <- par_density %>%
  filter(Divergence == "All",
         SexChrRole == par_role,
         Region %in% c("PAR", "nonPAR"),
         RepeatSet != "All TEs") %>%                 # no all-autosome equivalent 
  transmute(
    Species, Species_key = Species, Haplotype, Chr, BED_source, Assembly,
    Group        = Lineage,
    Repeat_key   = recode(RepeatSet, "All repeats" = "Total Repeats"),
    Repeat_class = factor(Repeat_key, levels = repeat_order),
    Region_plot  = factor(recode(Region, nonPAR = "non-PAR"), levels = region_order),
    RepeatPct,
    Species_plot = str_replace_all(Species, "_", "\n")
  )

## All-autosome reference from the repeat-per-chr TSVs
## ---- Species-level choices ----
drop_species <- c("Urocitellus_parryii")

# Autosomal reference annotation that should differ from the PAR table's BED_source
auto_annotation_override <- c("Mustela_nivalis_vulgaris" = "repeatMasker")

par_sex_rows <- par_sex_rows %>% filter(!(Species %in% drop_species))

par_bed_source <- par_sex_rows %>%
  distinct(Species, BED_source, Assembly, PAR_haplotype = Haplotype) %>%
  mutate(Auto_source = coalesce(unname(auto_annotation_override[Species]), BED_source),
         Acc_core    = normalize_acc_core(Assembly))

auto_ref <- par_repeat_df %>%
  filter(is.na(TE_Family) | TE_Family == "NA") %>%
  mutate(Auto_source   = if_else(Annotation == "earlgrey", "earlGrey", "repeatMasker"),
         Acc_core_auto = normalize_acc_core(Accession),
         pref          = if_else(Annotation == "rmsk_v2", 2L, 1L)) %>%
  inner_join(par_bed_source, by = c("Species", "Auto_source"), relationship = "many-to-many") %>%
  # hap1 PAR run: same assembly number required; hap2 PAR run: main-hap autosomes by design
  filter(PAR_haplotype == "hap2" | Acc_core_auto == Acc_core) %>%
  group_by(Species) %>% filter(pref == min(pref)) %>% ungroup() %>%
  transmute(Species,
            Repeat_key         = recode(Repeat_type, allRepeats = "Total Repeats"),
            AutoMean_pct       = Autosomes,
            Auto_annotation    = Annotation,
            Auto_accession     = Accession,
            PAR_assembly       = Assembly,
            PAR_haplotype,
            PAR_BED_source     = BED_source,
            Annotation_matched = Auto_source == BED_source) %>%
  filter(Repeat_key %in% repeat_order) %>%
  distinct()

###################
## ---- Mustela: autosomal repeat density directly from its BED ----
mustela_bed <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/RepMasker_BEDs_compressed/Mustela_nivalis_vulgaris_GCA_057128415.1.filteredRepeats.reduced.bed.gz"
mustela_acc <- "GCA_057128415.1"

# seq_report: search the usual dirs, exact accession first
sr_dirs <- file.path("~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper",
                     c("seq_report_tsv", "seq_report_tsv/chr_level_ncbi/NCBI_refs_reports",
                       "seq_report_tsv/NCBI_refs_reports"))
twin <- sub("^GCA_", "GCF_", mustela_acc)
sr_candidates <- c(file.path(sr_dirs, paste0("Mustela_nivalis_vulgaris_", mustela_acc, ".hap1_seq_report.tsv")),
                   file.path(sr_dirs, paste0("Mustela_nivalis_vulgaris_", twin,        ".hap1_seq_report.tsv")))
mustela_sr_path <- sr_candidates[file.exists(path.expand(sr_candidates))][1]
stopifnot("No seq_report found for Mustela" = !is.na(mustela_sr_path))
message("Using seq_report: ", mustela_sr_path)

# Autosomes = assembled chromosomes + their unlocalized scaffolds, excluding sex chrs and MT
mustela_auto_seqs <- read_tsv(mustela_sr_path, col_types = cols(.default = col_character())) %>%
  filter(`Molecule type` == "Chromosome",
         Role %in% c("assembled-molecule", "unlocalized-scaffold"),
         !str_detect(`Chromosome name`, "^[XYZW][0-9]*$"),
         !(`Chromosome name` %in% c("MT", "M", "Mito"))) %>%
  transmute(Chr = `Chromosome name`, Role,
            GenBank = `GenBank seq accession`, RefSeq = `RefSeq seq accession`,
            SeqBP = as.numeric(`Seq length`))

# Repeats
mustela_rep <- read_tsv(mustela_bed, col_names = c("seq", "start", "end", "div", "repeat_type", "id"),
                        col_types = "ciidcc") %>%
  mutate(head = str_remove(str_extract(repeat_type, "^[^/]+"), "\\?$"),
         Repeat_key = case_when(head %in% c("LINE", "PLE") ~ "LINEs/PLEs",
                                head == "LTR"  ~ "LTRs",
                                head == "SINE" ~ "SINEs",
                                head == "DNA"  ~ "DNA",
                                TRUE           ~ NA_character_))

# Which naming scheme does the BED use? (pick the alias column that matches)
alias_col <- if (sum(mustela_auto_seqs$GenBank %in% mustela_rep$seq) >=
                 sum(mustela_auto_seqs$RefSeq  %in% mustela_rep$seq)) "GenBank" else "RefSeq"
mustela_auto_seqs <- mustela_auto_seqs %>% mutate(seq = .data[[alias_col]])
message(sum(mustela_auto_seqs$seq %in% mustela_rep$seq), " of ", nrow(mustela_auto_seqs),
        " autosomal sequences (assembled + unloc) have repeats in the BED (", alias_col, " names)")

# Merge overlapping intervals per sequence, return total merged bp
merged_bp <- function(df) {
  if (nrow(df) == 0) return(0)
  df %>%
    arrange(seq, start) %>%
    group_by(seq) %>%
    mutate(prev_end = lag(cummax(end)),
           block    = cumsum(is.na(prev_end) | start > prev_end)) %>%
    group_by(seq, block) %>%
    summarise(bp = max(end) - min(start), .groups = "drop") %>%
    pull(bp) %>% sum()
}

mustela_auto_rep <- mustela_rep %>% filter(seq %in% mustela_auto_seqs$seq)
auto_bp <- sum(mustela_auto_seqs$SeqBP)

mustela_auto_ref <- bind_rows(
  tibble(Repeat_key = "Total Repeats", RepeatBP = merged_bp(mustela_auto_rep)),
  mustela_auto_rep %>%
    filter(!is.na(Repeat_key)) %>%
    group_split(Repeat_key) %>%
    map_dfr(~ tibble(Repeat_key = .x$Repeat_key[1], RepeatBP = merged_bp(.x)))
) %>%
  mutate(Species            = "Mustela_nivalis_vulgaris",
         AutoMean_pct       = 100 * RepeatBP / auto_bp,
         Auto_annotation    = "earlgrey_bed_direct",
         Auto_accession     = mustela_acc,
         PAR_assembly       = par_sex_rows$Assembly[match(Species, par_sex_rows$Species)],
         PAR_haplotype      = par_sex_rows$Haplotype[match(Species, par_sex_rows$Species)],
         PAR_BED_source     = par_sex_rows$BED_source[match(Species, par_sex_rows$Species)],
         Annotation_matched = PAR_BED_source == "earlGrey") %>%
  filter(Repeat_key %in% repeat_order)

mustela_auto_ref %>% dplyr::select(Repeat_key, RepeatBP, AutoMean_pct)

## Add to auto_ref df
auto_ref <- auto_ref %>%
  filter(Species != "Mustela_nivalis_vulgaris") %>%
  bind_rows(mustela_auto_ref %>% dplyr::select(any_of(names(auto_ref))))
#####################
# Check: one autosomal value per species x repeat class
auto_ref %>% count(Species, Repeat_key) %>% filter(n > 1)

# Check: PAR species with no autosomal info
setdiff(unique(par_sex_rows$Species), auto_ref$Species)

# Accepted with an updated version (eg Meles)
auto_ref %>% distinct(Species, Auto_accession, PAR_assembly) %>%
  filter(Auto_accession != PAR_assembly)

# Autosomal reference from a different annotation than the PAR information
auto_ref %>% filter(!Annotation_matched) %>%
  distinct(Species, PAR_BED_source, Auto_annotation)

## Autosomal-mean rows for the 3-bar species plots
auto_rows <- auto_ref %>%
  inner_join(par_sex_rows %>% distinct(Species, Species_key, Haplotype, Group, Species_plot),
             by = "Species") %>%
  transmute(Species, Species_key, Haplotype, Group, Repeat_key,
            Repeat_class = factor(Repeat_key, levels = repeat_order),
            Region_plot  = factor("Autosomal mean", levels = region_order),
            RepeatPct    = AutoMean_pct, Species_plot)

par_summary_plot <- bind_rows(par_sex_rows, auto_rows)

# Should be empty
par_summary_plot %>% count(Species, Repeat_class, Region_plot) %>% filter(n > 1)


tax_lookup <- VGP_sex_df_curated %>%
  transmute(
    Species_key = str_replace_all(Scientific.Name, " ", "_"),
    Species_name = Scientific.Name,
    Group = Group
  ) %>%
  distinct()
tax_lookup




par_summary_plot_norm <- par_summary_plot %>%
  left_join(auto_ref %>% distinct(Species, Repeat_key, AutoMean_pct, Auto_annotation),
            by = c("Species", "Repeat_key"), relationship = "many-to-one") %>%
  mutate(
    RepeatPct_auto_norm = case_when(
      is.na(AutoMean_pct) | AutoMean_pct == 0 ~ NA_real_,
      Region_plot == "Autosomal mean"         ~ 1,
      TRUE                                    ~ RepeatPct / AutoMean_pct
    )
  )

par_summary_plot_norm %>%
  filter(Region_plot != "Autosomal mean", is.na(AutoMean_pct)) %>%
  distinct(Species, Repeat_key)

# Species missing an autosome information
par_summary_plot_norm %>%
  filter(Region_plot != "Autosomal mean", is.na(AutoMean_pct)) %>%
  distinct(Species, Repeat_key)
######################################

plot_multispecies_PAR_bars <- function(df, lineage_name, species_order_vec, y_col = RepeatPct) {
  
  species_plot_order <- str_replace_all(species_order_vec, "_", "\n")
  
  dat <- df %>%
    filter(Group == lineage_name) %>%
    mutate(
      Species_plot = factor(Species_plot, levels = species_plot_order)
    ) %>%
    filter(!is.na(Species_plot))
  
  ggplot(dat, aes(x = Species_plot, y = {{ y_col }}, fill = Region_plot)) +
    scale_fill_manual(
      values = c("PAR"      = "#8A65B9",
                 "non-PAR" = "#F1E1F9")) +
    geom_col(
      position = position_dodge(width = 0.75),
      width = 0.7,
      color = "black",
      linewidth = 0.2
    ) +
    facet_wrap(
      ~ Repeat_class,
      ncol = 1,
      scales = "free_y"
    ) +
    labs(
      title = paste0(lineage_name, ": PAR & non-PAR repeat density/autosomal mean"),
      x = NULL,
      y = "Repeat density / autosomal mean",
      fill = NULL
    ) +
    geom_hline(
      yintercept = 1,
      linetype = "dashed",
      linewidth = 0.3
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(
        size = 5,
        angle = 90,
        hjust = 0.75,
        vjust = 0.5
      ), 
      axis.text.y = element_text(size = 6),
      axis.title = element_text(size = 6),
      #plot.title = element_text(hjust = 0.5, size = 8),
      plot.title = element_blank(),
      #strip.text = element_text(face = "bold", size = 6),
      strip.text      = element_text(size = 6, face = "bold", margin = margin(t = 1, b = 1, l = 1, r = 1)),
      panel.grid.major.x = element_blank(),
      #aspect.ratio    = 0.1,
      legend.position = "none"
      #legend.position = "top", legend.text = element_text(size = 7)
    )
}

par_summary_plot_norm_no_auto <- par_summary_plot_norm %>%
  filter(Region_plot %in% c("PAR", "non-PAR"))

p_mammals_multispecies_norm <- plot_multispecies_PAR_bars(
  par_summary_plot_norm_no_auto,
  lineage_name = "Mammals",
  species_order_vec = mammal_species_order,
  y_col = RepeatPct_auto_norm
)
p_mammals_multispecies_norm
par_summary_plot_birds_norm_no_auto <- par_summary_plot_norm_no_auto %>%
  filter(!Repeat_class %in% c("SINEs"))

p_birds_multispecies_norm <- plot_multispecies_PAR_bars(
  par_summary_plot_birds_norm_no_auto,
  lineage_name = "Birds",
  species_order_vec = bird_species_order,
  y_col = RepeatPct_auto_norm
)

n_mammal_facets <- n_distinct(
  par_summary_plot_norm_no_auto$Repeat_class[par_summary_plot_norm_no_auto$Group == "Mammals"]
)
n_bird_facets <- n_distinct(
  par_summary_plot_birds_norm_no_auto$Repeat_class[par_summary_plot_birds_norm_no_auto$Group == "Birds"]
)

p_PAR_multispecies_norm <- p_mammals_multispecies_norm / p_birds_multispecies_norm +
  plot_layout(heights = c(n_mammal_facets, n_bird_facets))

p_PAR_multispecies_norm

ggsave(path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
  "ExtendedDataFig_Mammals_multispecies_PAR_nonPAR_norm_repeat_density_v5.pdf",
  p_PAR_multispecies_norm,
  width = 6.5,
  height = 10
)
########################################################
ggsave( path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
  "Birds_multispecies_PAR_nonPAR_norm_repeat_density_v4.pdf",
  p_birds_multispecies_norm,
  width = 7.5,
  height = 9
)

#### VGP Taxa colors
custom_colors_VGPgroups <- c(
  "Mammals" = "#E69F00",
  "Birds"   = "#00796B"
)

group_bg <- tibble(
  Group = factor(c("Mammals", "Birds"), levels = c("Mammals", "Birds")),
  xmin = 0.5,
  xmax = 2.5,
  ymin = -Inf,
  ymax = Inf
)

violin_dat <- par_summary_plot_norm %>%
  dplyr::filter(
    Group %in% c("Birds", "Mammals"),
    Region_plot %in% c("PAR", "non-PAR"),
    !is.na(RepeatPct_auto_norm),
    !is.na(Repeat_class)
  ) %>%
  mutate(
    Group = factor(Group, levels = c("Mammals", "Birds")),
    Region_plot = factor(Region_plot, levels = c("PAR", "non-PAR")),
    Repeat_class = factor(Repeat_class, levels = repeat_order)
  )

p_norm_violin <- ggplot(
  violin_dat,
  aes(
    x = Region_plot,
    y = RepeatPct_auto_norm,
    fill = Region_plot
  )
) +
  geom_rect(
    data = filter(group_bg, Group == "Mammals"),
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    inherit.aes = FALSE,
    fill = custom_colors_VGPgroups["Mammals"],
    alpha = 0.40,
    color = NA
  ) +
  geom_rect(
    data = filter(group_bg, Group == "Birds"),
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    inherit.aes = FALSE,
    fill = custom_colors_VGPgroups["Birds"],
    alpha = 0.40,
    color = NA
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    linewidth = 0.35
  ) +
  geom_violin(
    width = 0.75,
    trim = FALSE,
    linewidth = 0.25,
    alpha = 0.65
  ) +
  geom_jitter(
    width = 0.25,
    height = 0,          # jitter sideways only; keep true y values
    size = 0.6,
    alpha = 0.6,
    stroke = 0.1,
    show.legend = FALSE
  ) +
  #geom_jitter(width = 0.25, size = 0.45, alpha = 0.5, stroke = 0) +
  ggh4x::facet_grid2(
    rows = vars(Group),
    cols = vars(Repeat_class),
    scales = "free_y",
    independent = "y",
    switch = "y"
  )  + 
  scale_fill_manual(
    values = c(
      "PAR" = "#8A65B9",
      "non-PAR" = "#F1E1F9"
    )
  ) +
  scale_color_manual(
    values = c(
      "PAR" = "#8A65B9",
      "non-PAR" = "#F1E1F9"
    )
  ) +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    title = "Normalized PAR & non-PAR Repeat Density %:\nSex-Shared Chr",
    x = NULL,
    y = "Repeat density / autosomal mean",
    fill = NULL,
    color = NULL
  ) +
  theme_bw(base_size = 9) +
  theme(
    strip.text.x = element_text(face = "bold", size = 6),
    strip.text.y.left = element_text(face = "bold", size = 6, angle = 90),
    strip.background.y = element_blank(),
    strip.placement = "outside",
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    axis.text = element_text(size =6),
    plot.title = element_text(hjust = 0.5, size = 6),
    aspect.ratio = 1
  )
  

p_norm_violin

ggsave(
  "EDF6c_mammals_birds_PAR_nonPAR_norm_repeat_density_violins_v6.pdf",
  path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
  p_norm_violin,
  width = 6.5,
  height = 4.5
)
ggsave(
  "EDF6c_mammals_birds_PAR_nonPAR_norm_repeat_density_violins_v6.png",
  device = "png",
  path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
  p_norm_violin,
  width = 6.5,
  height = 4.5, dpi = 600)
##################

## Windows 50kb:
window_files <- list.files(
  par_repeat_dir,
  pattern = "_PAR_nonPAR_50kb_windows.tsv$",
  full.names = TRUE
)
window_files
par_windows <- map_dfr(window_files, ~ read_tsv(.x, col_types = cols()))
par_windows

mammal_species_order <- c("Pseudorca_crassidens",    "Grampus_griseus",         "Inia_geoffrensis",        "Mesoplodon_bidens",       "Balaenoptera_physalus",  
                          "Eubalaena_glacialis",     "Ovis_aries",              "Ovis_canadensis",         "Capra_hircus",            "Camelus_dromedarius",    
                          "Mustela_nivalis_vulgaris","Meles_meles",  "Lycaon_pictus",   "Manis_pentadactyla",      
                          "Molossus_nigricans", "Myotis_nattereri",        "Rhynchonycteris_naso",   
                          "Marmota_flaviventris",    "Urocitellus_parryii",     "Pan_troglodytes",         "Pan_paniscus",            "Homo_sapiens",           
                          "Gorilla_gorilla",         "Pongo_abelii",            "Pongo_pygmaeus",          "Symphalangus_syndactylus","Macaca_nemestrina",      
                          "Callithrix_jacchus",      "Loxodonta_africana",      "Trichechus_inunguis",     "Rhynchocyon_petersi"
)

bird_species_order <- c("Passer_domesticus",         "Taeniopygia_guttata",       "Zosterops_lateralis",       "Poecile_atricapillus",      "Coloeus_monedula",         
                        "Cyanocitta_cristata",       "Dixiphia_pipra",            "Lathamus_discolor",         "Falco_naumanni",            "Colius_striatus",          
                        "Morphnus_guianensis",       "Sarcoramphus_papa",         "Strix_aluco",               "Larus_argentatus",          "Rissa_tridactyla",         
                        "Numenius_arquata",          "Platalea_leucorodia",       "Calonectris_borealis",      "Phaethon_aethereus",        "Opisthocomus_hoazin",      
                        "Columba_livia",             "Patagioenas_fasciata",      "Heliangelus_exortis",       "Aegotheles_albertisi",      "Aythya_marila",            
                        "Aythya_ferina",             "Anas_platyrhynchos",        "Mergus_octosetaceus",       "Cygnus_columbianus",        "Struthio_camelus_australis")



plot_multispecies_PAR_bars <- function(df, lineage_name, species_order_vec) {
  
  species_plot_order <- str_replace_all(species_order_vec, "_", "\n")
  
  dat <- df %>%
    filter(Group == lineage_name) %>%
    mutate(
      Species_plot = factor(Species_plot, levels = species_plot_order)
    ) %>%
    filter(!is.na(Species_plot))
  
  ggplot(dat, aes(x = Species_plot, y = RepeatPct, fill = Region_plot)) +
    geom_col(
      position = position_dodge(width = 0.75),
      width = 0.7,
      color = "black",
      linewidth = 0.2
    ) +
    facet_wrap(
      ~ Repeat_class,
      ncol = 1,
      scales = "free_y"
    ) +
    labs(
      title = paste0(lineage_name, ": PAR, non-PAR, and autosomal repeat density"),
      x = NULL,
      y = "% repeats",
      fill = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(
        size = 7,
        angle = 25,
        hjust = 0.5,
        vjust = 0.75
      ), plot.title = element_text(hjust = 0.5),
      strip.text = element_text(face = "bold"),
      panel.grid.major.x = element_blank(),
      legend.position = "top"
    )
}
## Make 1 pan-mammal and 1 bird bar chart
p_mammals_multispecies <- plot_multispecies_PAR_bars(
  par_summary_plot,
  lineage_name = "Mammals",
  species_order_vec = mammal_species_order
)

par_summary_plot_birds <- par_summary_plot %>%
  dplyr::filter(!Repeat_class %in% c("SINEs", "DNA"))
p_birds_multispecies <- plot_multispecies_PAR_bars(
  par_summary_plot_birds,
  lineage_name = "Birds",
  species_order_vec = bird_species_order
)
p_mammals_multispecies
p_birds_multispecies

setwd("~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/PAR_Analysis/")
ggsave(
  "Mammals_multispecies_PAR_nonPAR_autosome_repeat_density_v3.pdf",
  p_mammals_multispecies,
  width = 14,
  height = 12
)

ggsave(
  "Birds_multispecies_PAR_nonPAR_autosome_repeat_density_v3.pdf",
  p_birds_multispecies,
  width = 16,
  height = 12
)

par_windows_plot <- par_windows %>%
  mutate(
    Species_key = Species,
    TE_Family = as.character(TE_Family),
    TE_Family = replace_na(TE_Family, "NA")
  ) %>%
  filter(
    Repeat_type %in% repeat_keep_raw,
    TE_Family == "NA"
  ) %>%
  mutate(
    Repeat_class = recode(
      Repeat_type,
      allRepeats = "Total Repeats"
    ),
    Repeat_class = factor(Repeat_class, levels = repeat_order),
    
    Window_mid = (Window_start + Window_end) / 2,
    Window_mid_Mb = Window_mid / 1e6,
    Window_start_Mb = Window_start / 1e6,
    Window_end_Mb = Window_end / 1e6,
    
    Species_plot = str_replace_all(Species, "_", " ")
  ) %>%
  left_join(tax_lookup, by = c("Species"= "Species_key"))
par_windows_plot
get_first_autosome <- function(df) {
  df %>%
    filter(Source == "autosome_control", Region == "autosome") %>%
    distinct(Chr) %>%
    mutate(
      Chr_num = parse_number(Chr),
      Chr_num = if_else(is.na(Chr_num), Inf, Chr_num)
    ) %>%
    arrange(Chr_num, Chr) %>%
    slice(1) %>%
    pull(Chr)
}

plot_species_window_all_repeats <- function(df, species_name) {
  
  dat <- df %>%
    filter(Species == species_name) %>%
    mutate(
      Repeat_class = factor(Repeat_class, levels = repeat_order)
    )
  
  if (nrow(dat) == 0) {
    message("No data for: ", species_name)
    return(NULL)
  }
  
  auto1_chr <- get_first_autosome(dat)
  
  sex_dat <- dat %>%
    filter(Source == "sex_chr") %>%
    mutate(
      Panel = "Sex chromosome",
      Position_Mb = Window_mid_Mb
    )
  
  auto_dat <- dat %>%
    filter(
      Source == "autosome_control",
      Chr == auto1_chr
    ) %>%
    mutate(
      Panel = paste0(auto1_chr, " autosome control"),
      Position_Mb = Window_mid_Mb
    )
  
  plot_dat <- bind_rows(sex_dat, auto_dat) %>%
    filter(!is.na(Repeat_class)) %>%
    mutate(
      Panel = factor(
        Panel,
        levels = c("Sex chromosome", paste0(auto1_chr, " autosome control"))
      )
    ) %>%
    arrange(Repeat_class, Panel, Window_start)
  
  par_rect <- sex_dat %>%
    filter(Region == "PAR") %>%
    group_by(Repeat_class) %>%
    summarise(
      xmin = min(Window_start_Mb, na.rm = TRUE),
      xmax = max(Window_end_Mb, na.rm = TRUE),
      ymin = -Inf,
      ymax = Inf,
      .groups = "drop"
    ) %>%
    mutate(
      Panel = factor(
        "Sex chromosome",
        levels = levels(plot_dat$Panel)
      )
    )
  
  species_title <- str_replace_all(species_name, "_", " ")
  
  ggplot(plot_dat, aes(x = Position_Mb, y = RepeatPct, group = 1)) +
    geom_rect(
      data = par_rect,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE,
      alpha = 0.18
    ) +
    geom_vline(
      data = par_rect,
      aes(xintercept = xmin),
      inherit.aes = FALSE,
      linetype = "dashed",
      linewidth = 0.25
    ) +
    geom_vline(
      data = par_rect,
      aes(xintercept = xmax),
      inherit.aes = FALSE,
      linetype = "dashed",
      linewidth = 0.25
    ) +
    geom_line(linewidth = 0.35) +
    facet_grid(
      Repeat_class ~ Panel,
      scales = "free_x"
    ) +
    scale_x_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
      title = paste0(species_title, ": 50 kb repeat-density windows"),
      subtitle = "Shaded region marks the PAR on the sex chromosome",
      x = "Position along chromosome/scaffold (Mb)",
      y = "Repeat density\n(% bp per 50 kb window)"
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.title = element_text(face = "italic"),
      strip.text = element_text(face = "bold", size = 8),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(size = 7),
      axis.text.y = element_text(size = 7)
    )
}

## Test one plot:
plot_species_window_all_repeats(
  par_windows_plot,
  species_name = "Taeniopygia_guttata"
)

## Plot all and save:
window_plot_dir <- "PAR_nonPAR_50kb_window_species_plots"
dir.create(window_plot_dir, showWarnings = FALSE, recursive = TRUE)

sanitize_file <- function(x) {
  x %>%
    str_replace_all("[^A-Za-z0-9._-]+", "_") %>%
    str_replace_all("_+", "_")
}

species_to_plot <- par_windows_plot %>%
  distinct(Species) %>%
  arrange(Species) %>%
  pull(Species)

repeat_classes_to_plot <- repeat_order

for (sp in species_to_plot) {
  for (rt in repeat_classes_to_plot) {
    
    p <- plot_species_window_all_repeats(
      par_windows_plot,
      species_name = sp
    )
    
    if (!is.null(p)) {
      out_file <- file.path(
        window_plot_dir,
        paste0(
          sanitize_file(sp), "_",
          sanitize_file(rt),
          "_sexChr_auto1_50kb_windows.pdf"
        )
      )
      
      ggsave(
        out_file,
        p,
        width = 6.5,
        height = 4.5
      )
    }
  }
}

####################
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
