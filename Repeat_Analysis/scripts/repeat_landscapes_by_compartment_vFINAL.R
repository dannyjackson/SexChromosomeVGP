## ============================================================================
## Repeat landscapes by genomic region
##   autosome  |  sex_shared (X/Z)  |  sex_limited (Y/W)
##
## Inputs
##   - VGP seq_reports
##   - *.repeatMasker.out.bed OR *.filteredRepeats.bed (earlGrey) : one per assembly/haplotype
##
## Output
##   - repeat_landscape_by_compartment.tsv  
##   - compartment_lengths.tsv & bed_qc.tsv
##   - repeat landscapes for autosomal region, sex-shared & sex-limited chrs 
## ============================================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

special_hap2_species <- c(
  "Narcine_bancroftii", "Lepisosteus_oculatus", "Bos_taurus",
  "Lycaon_pictus", "Dama_dama", "Panthera_onca", "Aulostomus_maculatus", "Anniella_stebbinsi"
)

normalize_species <- function(x) {
  x %>%
    str_trim() %>%
    str_replace_all("\\s+", "_") %>%
    str_replace_all("_+", "_")
}
normalize_acc <- function(x) str_replace(x, "^(GCA|GCF)_", "")

seq_report_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/seq_report_tsv/"
bed_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/RepMasker_BEDs_compressed/"

filtered_sub4Mb_chrs <- data.frame(read_tsv(file = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/VGP_seq_reports_4Mb_chrs_removed_from_analyses.tsv"))
glimpse(filtered_sub4Mb_chrs)
#clr_assemblies<- c("Girardinichthys_multiradiatus", "Molossus molossus", "Rousettus aegyptiacus", "Pipistrellus kuhlii", "Myotis myotis")
build_acc_lookup_from_beds <- function(bed_dir, hap_suffix = c("hap1", "hap2"),
                                       source_override = character(0)) {
  hap_suffix <- match.arg(hap_suffix)
  
  extract_species_acc <- function(files, strip_suffix, source_label) {
    if (length(files) == 0) {
      return(tibble(file = character(), Accession = character(),
                    Species = character(), source = character()))
    }
    tibble(file = files) %>%
      mutate(
        base      = basename(file),
        Accession = str_extract(base, "GC[AF]_\\d+\\.\\d+"),
        Species   = base %>%
          str_remove(fixed(Accession)) %>%
          str_remove(fixed(strip_suffix)) %>%
          str_remove("_$") %>%
          normalize_species(),
        source    = source_label
      )
  }
  
  rm_suffix <- paste0("_", hap_suffix, ".repeatMasker.out.reduced.bed.gz")
  rm_files  <- list.files(
    bed_dir,
    pattern = paste0("_", hap_suffix, "\\.repeatMasker\\.out\\.reduced\\.bed\\.gz$"),
    full.names = TRUE
  )
  rm_tbl <- extract_species_acc(rm_files, rm_suffix, "repeatMasker")
  
  ## EarlGrey BEDs can exist for either haplotype (e.g. Anniella_stebbinsi's
  ## hap2 chrZ) -- search per-haplotype just like the RepeatMasker block
  ## above, instead of only ever looking under hap1.
  eg_suffix <- paste0("_", hap_suffix, ".filteredRepeats.reduced.bed.gz")
  ## EarlGrey BEDs: "_hap1"/"_hap2" before the suffix is optional; none = hap1
  eg_files <- list.files(bed_dir, pattern = "\\.filteredRepeats\\.reduced\\.bed\\.gz$", full.names = TRUE)
  eg_hap   <- dplyr::coalesce(str_extract(basename(eg_files), "(?<=_)hap[12](?=\\.filteredRepeats)"), "hap1")
  eg_files <- eg_files[eg_hap == hap_suffix]
  eg_tbl   <- extract_species_acc(eg_files,
                                  paste0("_", hap_suffix, ".filteredRepeats.reduced.bed.gz"),
                                  "earlGrey") %>%
    mutate(Species = Species %>%
             str_remove(fixed(".filteredRepeats.reduced.bed.gz")) %>%
             str_remove("_$"))
  
  all_matches <- bind_rows(rm_tbl, eg_tbl)
  
  bad <- all_matches %>% filter(is.na(Accession))
  if (nrow(bad) > 0) {
    message(nrow(bad), " BED file(s) (", hap_suffix, ") didn't match the expected naming pattern -- skipped:")
    print(bad$file)
  }
  
  combined <- all_matches %>% filter(!is.na(Accession))
  
  dupes <- combined %>% count(Species) %>% filter(n > 1)
  if (nrow(dupes) > 0) {
    overridden <- intersect(dupes$Species, names(source_override))
    default_dupes <- setdiff(dupes$Species, overridden)
    
    if (length(default_dupes) > 0) {
      message(length(default_dupes), " species (", hap_suffix,
              ") have BOTH a RepeatMasker- and an EarlGrey-derived BED -- keeping the RepeatMasker one:")
      print(combined %>% filter(Species %in% default_dupes) %>% dplyr::select(Species, Accession, source))
    }
    if (length(overridden) > 0) {
      message(length(overridden), " species (", hap_suffix,
              ") have BOTH a RepeatMasker- and an EarlGrey-derived BED -- keeping the OVERRIDDEN source per source_override:")
      print(combined %>% filter(Species %in% overridden) %>%
              dplyr::select(Species, Accession, source) %>%
              dplyr::mutate(kept = source_override[Species] == source))
    }
  }
  
  ## Preference: override > annotation source (SOURCE_PREF) > newest assembly > newest version
  SOURCE_PREF <- c("earlGrey", "repeatMasker")     # first = preferred; swap to prefer RepeatMasker
  
  combined <- combined %>%
    mutate(
      acc_num  = as.numeric(str_extract(Accession, "(?<=GC[AF]_)\\d+")),
      version  = as.integer(str_extract(Accession, "(?<=\\.)\\d+$")),
      is_override_match = Species %in% names(source_override) &
        as.character(source) == unname(source_override[Species]),
      src_rank = dplyr::case_when(
        is_override_match                   ~ 0L,
        Species %in% names(source_override) ~ 9L,
        TRUE                                ~ match(as.character(source), SOURCE_PREF)
      )
    ) %>%
    arrange(Species, src_rank, desc(acc_num), desc(version))
  
  ## Show every species where there was a choice, and what was kept
  multi <- combined %>% group_by(Species) %>% filter(n() > 1) %>%
    mutate(kept = row_number() == 1) %>% ungroup()
  if (nrow(multi) > 0) {
    message(n_distinct(multi$Species), " species (", hap_suffix, ") with >1 candidate BED:")
    print(multi %>% dplyr::select(Species, Accession, source, kept), n = Inf)
  }
  
  combined %>%
    distinct(Species, .keep_all = TRUE) %>%
    transmute(Species, Accession_ref = Accession, bed_file = file, bed_source = as.character(source))
}


select_seq_report_files_by_acc <- function(dir, hap_suffix, acc_lookup) {
  pattern <- paste0("\\.", hap_suffix, "_seq_report\\.tsv$")
  files <- list.files(dir, pattern = pattern, full.names = TRUE)
  
  tbl <- tibble(file = files) %>%
    mutate(
      base      = basename(file),
      Accession = str_extract(base, "GC[AF]_\\d+\\.\\d+"),
      Species   = str_remove(base, paste0("_", Accession, "\\.", hap_suffix, "_seq_report\\.tsv$")) %>%
        normalize_species()
    )
  
  acc_lookup <- acc_lookup %>% mutate(Species = normalize_species(Species))
  
  joined <- tbl %>%
    inner_join(acc_lookup, by = "Species") %>%
    mutate(exact_match = normalize_acc(Accession) == normalize_acc(Accession_ref))  # GCA/GCF-agnostic, version-aware
  
  ## How many of a candidate seq_report's own ID columns (GenBank/RefSeq/
  ## Sequence name/UCSC) actually show up as seqnames in the real BED for
  ## this species. Only called for genuinely ambiguous species (see below),
  ## so this doesn't add file reads for the common single-candidate case.
  count_bed_overlap <- function(seqreport_file, bed_file) {
    if (is.na(bed_file) || !file.exists(bed_file)) return(NA_integer_)
    
    df <- suppressWarnings(read_tsv(seqreport_file, col_names = TRUE, show_col_types = FALSE,
                                    col_types = cols(.default = col_character())))
    nm  <- names(df)
    ids <- nm[str_detect(tolower(nm), "genbank|refseq|ucsc|sequence name|seq name") &
                !str_detect(tolower(nm), "assembly|count")]
    if (length(ids) == 0) return(0L)
    
    candidate_names <- df %>%
      dplyr::select(dplyr::all_of(ids)) %>%
      unlist(use.names = FALSE) %>%
      unique()
    candidate_names <- candidate_names[!is.na(candidate_names) & !candidate_names %in% c("na", "NA", "")]
    
    bed_names <- unique(data.table::fread(bed_file, header = FALSE, sep = "\t",
                                          select = 1, col.names = "seqname",
                                          showProgress = FALSE)$seqname)
    
    length(intersect(candidate_names, bed_names))
  }
  
  ## Species where >1 local file ties on exact_match -- same accession core,
  ## different GCA/GCF prefix (or a genuine duplicate). Verify against the
  ## real BED instead of breaking the tie alphabetically.
  ambiguous_species <- joined %>%
    dplyr::filter(exact_match) %>%
    dplyr::count(Species) %>%
    dplyr::filter(n > 1) %>%
    dplyr::pull(Species)
  
  if (length(ambiguous_species) > 0) {
    message(length(ambiguous_species), " species (", hap_suffix,
            ") have multiple seq_report files tied at the reference accession -- verifying against BED seqnames:")
    for (sp in ambiguous_species) {
      bed_file <- acc_lookup$bed_file[acc_lookup$Species == sp][1]
      cand_idx <- which(joined$Species == sp & joined$exact_match)
      overlaps <- purrr::map_int(joined$file[cand_idx], count_bed_overlap, bed_file = bed_file)
      message("  ", sp, ": ",
              paste(basename(joined$file[cand_idx]), "matched", overlaps, "seq(s)", collapse = "; "))
      if (all(overlaps == 0) | all(is.na(overlaps))) {
        message("    none of them matched the BED at all -- leaving all candidates in place for the",
                " accession-mismatch/no-seqreport reporting below, and for the alt-seq_report fallback (3c) to try")
        next
      }
      best      <- cand_idx[which.max(overlaps)]
      drop_idx  <- setdiff(cand_idx, best)
      joined    <- joined[-drop_idx, ]
    }
  }
  
  selected <- joined %>%
    arrange(Species, desc(exact_match)) %>%            # prefer exact when both exist
    distinct(Species, .keep_all = TRUE)
  
  mismatched <- selected %>% filter(!exact_match)
  if (nrow(mismatched) > 0) {
    message(nrow(mismatched), " species (", hap_suffix,
            ") have a seq_report file but not at the reference accession/version:")
    print(mismatched %>% dplyr::select(Species, Accession, Accession_ref))
  }
  
  no_seqreport <- acc_lookup %>% filter(!Species %in% tbl$Species)
  if (nrow(no_seqreport) > 0) {
    message(nrow(no_seqreport), " reference species (", hap_suffix,
            ") have no seq_report file at all:")
    print(no_seqreport)
  }
  
  selected   # best-available per species (see note below)
}


read_seq_report <- function(file, Species, Accession, Haplotype) {
  df <- read_tsv(file, col_names = TRUE, show_col_types = FALSE,
                 col_types = cols(.default = col_character()))
  if (!"Seq length" %in% names(df)) {
    warning("No 'Seq length' column for ", Species, " (", basename(file), ")")
    df <- df %>% mutate(`Seq length` = NA_real_)
  } else {
    df <- df %>% mutate(`Seq length` = as.numeric(`Seq length`))
  }
  df %>% mutate(Species        = Species,
                Accession      = Accession,
                Accession_file = Accession,   # accession as it appears in the filename
                Haplotype      = Haplotype)
}


#acc_lookup_hap1 <- build_acc_lookup_from_beds(bed_dir, "hap1")
bed_source_override <- c(
  Meles_meles = "earlGrey", Urocitellus_parryii = "earlGrey", Anniella_stebbinsi = "earlGrey"
)

acc_lookup_hap1 <- build_acc_lookup_from_beds(bed_dir, "hap1", source_override = bed_source_override)
acc_lookup_hap2 <- build_acc_lookup_from_beds(bed_dir, "hap2")

vert_genome_hap1_selected <- select_seq_report_files_by_acc(seq_report_dir, "hap1", acc_lookup_hap1)
vert_genome_hap2_selected <- select_seq_report_files_by_acc(seq_report_dir, "hap2", acc_lookup_hap2)

hap1_seq_report_df <- vert_genome_hap1_selected %>%
  dplyr::select(file, Species, Accession) %>%
  dplyr::mutate(Haplotype = "hap1") %>%
  purrr::pmap_dfr(read_seq_report)

hap1_seq_report_df %>% filter(Species == "Zootoca_vivipara")

hap2_seq_report_df <- vert_genome_hap2_selected %>%
  dplyr::select(file, Species, Accession) %>%
  dplyr::mutate(Haplotype = "hap2") %>%
  purrr::pmap_dfr(read_seq_report)

vert_genomes_seq_report_df <- dplyr::bind_rows(hap1_seq_report_df, hap2_seq_report_df)

glimpse(vert_genomes_seq_report_df)
## ---------------------------------------------------------------------------
## 0. Config
## ---------------------------------------------------------------------------
## Reduced 6-col BEDs from reduce_repeat_beds.sh:
##   seqname  start  end  perc_div  class/family  element_id   (tab, gzipped)
bed_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/RepMasker_BEDs_compressed/"
out_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/repeat_landscapes"
#dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

MAX_DIV <- 50    # divergence cap (bases above this are lumped into 50)
DIV_BIN <- 1     # bin width, in % divergence

## Roles that contribute sequence to a compartment.
## unlocalized-scaffold carries a `Chromosome name`, so autosomal unlocalized
## scaffolds are picked up automatically. unplaced-scaffold has none -> dropped.
KEEP_ROLES <- c("assembled-molecule", "unlocalized-scaffold")

excluded_species <- c("Ornithorhynchus_anatinus",
                      "Tachyglossus_aculeatus", "Bradypodion_pumilum",
                      "Carcharodon_carcharias", "Urocitellus_parryii")
excluded_accessions <- c("GCA_047715975.1",   # Bradypodion, no sex chr annot
                         "GCA_017639515.1")   # Carcharodon, X/Y not homologous

non_sex_limited_patterns <- c("^X$", "^Z$", "^X[0-9]+$", "^Z[0-9]+$")
sex_limited_patterns     <- c("^Y$", "^W$", "^Y[0-9]+$", "^W[0-9]+$")
non_sex_limited_regex <- paste(non_sex_limited_patterns, collapse = "|")
sex_limited_regex     <- paste(sex_limited_patterns,     collapse = "|")

normalize_acc <- function(x) str_replace(x, "^(GCA|GCF)_", "")

## Include Family in the output table? ~100s of families x 51 bins x 3 regions
## x n species gets large fast. Class head + major category is usually enough.
KEEP_FAMILY <- FALSE


## ---------------------------------------------------------------------------
## 0b. RepeatMasker class/family -> major category
##
## RepeatMasker column 11 is "head/family", e.g. LINE/CR1, LTR/ERVK, SINE/tRNA-V,
## Satellite/centr, or a bare head like Unknown / Simple_repeat / ARTEFACT.
## Everything is decided on the HEAD (token before the first "/"), which is why
## SINE/tRNA-Deu-L2 stays a SINE and does not fall into Structural_RNAs.
##
## Audit your actual inventory before trusting this mapping:
##   cut -f11 *.repeatMasker.out.bed | sed 's/?$//' | sort -u > repeat_classes.txt
## ---------------------------------------------------------------------------
MAJOR_CATEGORIES <- c("LINEs/PLEs", "LTRs", "DNA", "SINEs", "RC", "Retroposon",
                      "Satellite", "Simple_repeat", "Low_complexity",
                      "Structural_RNAs", "Unknown")

STRUCTURAL_RNA_HEADS <- c("RNA", "snRNA", "rRNA", "tRNA", "scRNA", "srpRNA")

## Heads whose bases are discarded entirely (numerator only; denominators are
## sequence lengths and are unaffected).
EXCLUDED_TE_CATEGORIES <- c("Satellite", "Simple_repeat", "Low_complexity", "Structural_RNAs")

DROP_HEADS <- c("ARTEFACT")

HEAD_TO_CATEGORY <- c(
  ## class I
  "line"           = "LINEs/PLEs",
  "ple"            = "LINEs/PLEs",
  "penelope"       = "LINEs/PLEs",
  "ltr"            = "LTRs",
  "sine"           = "SINEs",
  "retroposon"     = "Retroposon",
  ## class II
  "dna"            = "DNA",
  "rc"             = "RC",
  "helitron"       = "RC",
  ## non-TE
  "satellite"      = "Satellite",
  "simple_repeat"  = "Simple_repeat",
  "low_complexity" = "Low_complexity",
  "unknown"        = "Unknown"         # only the literal "Unknown" head now
)
HEAD_TO_CATEGORY <- c(
  HEAD_TO_CATEGORY,
  stats::setNames(rep("Structural_RNAs", length(STRUCTURAL_RNA_HEADS)),
                  tolower(STRUCTURAL_RNA_HEADS))
)

## "LTR/ERV1?" -> "LTR/ERV1"; "DNA?" -> "DNA"
clean_classfam  <- function(x) str_squish(gsub("\\?", "", x))
repeat_head     <- function(x) sub("/.*", "", clean_classfam(x))
repeat_family   <- function(x) {
  cf <- clean_classfam(x)
  ifelse(grepl("/", cf, fixed = TRUE), sub("^[^/]*/", "", cf), cf)
}

## Returns NA for BOTH dropped heads (ARTEFACT) and unrecognised heads.
## Callers distinguish the two -- see is_dropped_head().
classify_repeat <- function(classfam) {
  unname(HEAD_TO_CATEGORY[tolower(repeat_head(classfam))])
}
is_dropped_head <- function(classfam) {
  tolower(repeat_head(classfam)) %in% tolower(DROP_HEADS)
}

## quick self-test
local({
  x <- c("LINE/CR1", "PLE/Penelope", "SINE/tRNA-Deu-L2", "tRNA", "srpRNA",
         "LTR/ERVK?", "RC/Helitron", "Satellite/centr", "ARTEFACT", "Unknown",
         "DNA/hAT-Charlie", "Retroposon/SVA")
  stopifnot(identical(
    classify_repeat(x),
    c("LINEs/PLEs", "LINEs/PLEs", "SINEs", "Structural_RNAs", "Structural_RNAs",
      "LTRs", "RC", "Satellite", NA, "Unknown", "DNA", "Retroposon")
  ))
  stopifnot(is_dropped_head("ARTEFACT"), !is_dropped_head("Unknown"))
})


## ---------------------------------------------------------------------------
## 1. Classify every sequence into a compartment
## ---------------------------------------------------------------------------
stopifnot(all(c("Species", "Haplotype", "Accession_file", "Chromosome name",
                "Seq length", "Role") %in% names(vert_genomes_seq_report_df)))

## Column names vary a little between seq_report vintages -- find them.
nm <- names(vert_genomes_seq_report_df)
## Your reports carry "Molecule type"; older NCBI exports say
## "Assigned molecule location/type". Accept either.
mol_col <- nm[str_detect(tolower(nm), "molecule type|location/type")]
## "Unlocalized Count" / "Assembly Unplaced Count" must not be mistaken for IDs.
seq_id_cols <- nm[str_detect(tolower(nm), "genbank|refseq|ucsc|sequence name|seq name") &
                  !str_detect(tolower(nm), "assembly|count")]
message("Joining BEDs on these sequence-ID columns: ",
        paste(seq_id_cols, collapse = ", "))
stopifnot(length(seq_id_cols) > 0)

## NOTE ON UNLOCALIZED SCAFFOLDS
## NCBI populates `Chromosome name` on unlocalized-scaffold rows with the parent
## chromosome, e.g.
##   JBISEL010000099.1  unlocalized-scaffold  Chromosome name = 1   SUPER_1_unloc_1
## so classifying purely on `Chromosome name` folds them into the right
## compartment automatically -- their bp go into the denominator (step 3) and
## their repeats into the numerator (step 5), with no extra join.
seq_class <- vert_genomes_seq_report_df %>%
  dplyr::filter(Role %in% KEEP_ROLES) %>%
  { if (length(mol_col))
      dplyr::filter(., !str_detect(tolower(dplyr::coalesce(.data[[mol_col[1]]], "")),
                                   "mitochond|plastid|chloroplast|apicoplast|kinetoplast"))
    else . } %>%
  dplyr::mutate(chr = `Chromosome name`) %>%
  dplyr::filter(!is.na(chr), !chr %in% c("na", "NA", "MT", "Un", "")) %>%
  dplyr::mutate(
    compartment = dplyr::case_when(
      str_detect(chr, sex_limited_regex)     ~ "sex_limited",
      str_detect(chr, non_sex_limited_regex) ~ "sex_shared",
      TRUE                                   ~ "autosome"
    ),
    Acc_core = normalize_acc(Accession_file)
  ) %>%
  dplyr::filter(!Species %in% excluded_species,
                !`Assembly Accession` %in% excluded_accessions)

## Sanity: eyeball what got called an autosome. Anything weird (scaffolds named
## "1A", "LG12", "MT_1", ambiguous "W_unloc") shows up here.
seq_class %>% dplyr::count(compartment, chr) %>% dplyr::arrange(compartment, chr) %>% print(n = 60)


## ---------------------------------------------------------------------------
## 2. Decide which haplotype sources each compartment
##    hap1 by default; hap2 only where the compartment exists nowhere else.
##    This is what prevents autosomes being counted twice for the 7 species
##    that have a hap2 assembly loaded.
## ---------------------------------------------------------------------------
build_compartment_and_lookup <- function(seq_class) {
  
  compartment_source <- seq_class %>%
    dplyr::distinct(Species, compartment, Haplotype) %>%
    dplyr::mutate(hap_rank = dplyr::if_else(Haplotype == "hap1", 1L, 2L)) %>%
    dplyr::arrange(Species, compartment, hap_rank) %>%
    dplyr::distinct(Species, compartment, .keep_all = TRUE) %>%
    dplyr::select(-hap_rank)
  
  compartment_source %>%
    dplyr::filter(Haplotype == "hap2") %>%
    print()  # should be: Narcine Y, Lepisosteus X1/X2, Aulostomus Z
  
  ## No length floor: every assembled molecule and unlocalized scaffold that
  ## classified into a compartment contributes its full length to the
  ## denominator and its repeats to the numerator.
  seq_use <- seq_class %>%
    dplyr::semi_join(compartment_source, by = c("Species", "compartment", "Haplotype"))
  
  compartment_len <- seq_use %>%
    dplyr::group_by(Species, compartment) %>%
    dplyr::summarise(
      compartment_bp   = sum(`Seq length`),
      assembled_bp     = sum(`Seq length`[Role == "assembled-molecule"]),
      unlocalized_bp   = sum(`Seq length`[Role == "unlocalized-scaffold"]),
      n_seqs           = dplyr::n(),
      n_unlocalized    = sum(Role == "unlocalized-scaffold"),
      chrs             = paste(sort(unique(chr)), collapse = ","),
      .groups = "drop"
    ) %>%
    dplyr::mutate(frac_unlocalized = unlocalized_bp / compartment_bp)
  
  ## Sex chromosomes are where unlocalized scaffolds matter most -- W/Y
  ## assemblies are often heavily fragmented, so frac_unlocalized can be
  ## non-trivial.
  compartment_len %>%
    dplyr::filter(compartment != "autosome", n_unlocalized > 0) %>%
    dplyr::arrange(desc(frac_unlocalized)) %>%
    print(n = 30)
  
  seq_lookup <- seq_use %>%
    dplyr::select(Species, Haplotype, Acc_core, compartment, dplyr::all_of(seq_id_cols)) %>%
    tidyr::pivot_longer(dplyr::all_of(seq_id_cols),
                        names_to = "id_type", values_to = "seqname") %>%
    dplyr::filter(!is.na(seqname), !seqname %in% c("na", "NA", "")) %>%
    dplyr::distinct(Acc_core, Haplotype, seqname, .keep_all = TRUE)
  
  seq_lookup_idx <- split(seq_lookup, paste(seq_lookup$Acc_core, seq_lookup$Haplotype))
  
  list(
    compartment_source = compartment_source,
    seq_use            = seq_use,
    compartment_len    = compartment_len,
    seq_lookup         = seq_lookup,
    seq_lookup_idx     = seq_lookup_idx
  )
}

## ---- initial build (replaces your original one-shot steps 2-3 code) -------
.lk <- build_compartment_and_lookup(seq_class)
compartment_source <- .lk$compartment_source
seq_use            <- .lk$seq_use
compartment_len    <- .lk$compartment_len
seq_lookup         <- .lk$seq_lookup
seq_lookup_idx     <- .lk$seq_lookup_idx


## ---------------------------------------------------------------------------
## 3a. Flag sex chromosomes under 4 Mb -- likely assembly fragments or
## borderline calls; route these species to a separate output dir
## ---------------------------------------------------------------------------
MIN_SEXCHR_BP <- 4e6

small_sexchrs <- compartment_len %>%
  dplyr::filter(compartment %in% c("sex_shared", "sex_limited"),
                compartment_bp < MIN_SEXCHR_BP) %>%
  dplyr::arrange(compartment_bp)

message(nrow(small_sexchrs), " sex chromosome(s) under ", MIN_SEXCHR_BP / 1e6, " Mb (total):")
print(small_sexchrs, n = Inf)

species_small_sexchr <- unique(small_sexchrs$Species)

## 3b. Fallback seq_report source: for any species/haplotype whose BED
## seqnames don't match the primary seq_report AT ALL, retry against the
## GCF (RefSeq) versions in NCBI_refs_reports before running BED aggregation 
## ---------------------------------------------------------------------------
alt_seq_report_dir <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/seq_report_tsv/chr_level_ncbi/NCBI_refs_reports/"

## Column 1 only, from every reduced BED, keyed by the species token parsed

bed_seqnames_by_species_hap <- list(
  list(pattern = "\\.repeatMasker\\.out\\.reduced\\.bed\\.gz$",
       type_suffix_tpl = ".repeatMasker.out.reduced.bed.gz"),
  list(pattern = "\\.filteredRepeats\\.reduced\\.bed\\.gz$",
       type_suffix_tpl = ".filteredRepeats.reduced.bed.gz")
) %>%
  purrr::map_dfr(function(spec) {
    files <- list.files(bed_dir, pattern = spec$pattern, full.names = TRUE)
    purrr::map_dfr(files, function(f) {
      base <- basename(f)
      hap  <- dplyr::coalesce(str_extract(base, "(?<=_)hap[12](?=\\.)"), "hap1")
      acc  <- str_extract(base, "GC[AF]_\\d+\\.\\d+")
      sp   <- base %>%
        str_remove(fixed(acc)) %>%
        str_remove(fixed(paste0("_", hap, spec$type_suffix_tpl))) %>%
        str_remove(fixed(spec$type_suffix_tpl)) %>%
        str_remove("_$") %>%
        normalize_species()
      seqnames <- tryCatch(
        data.table::fread(f, header = FALSE, sep = "\t", select = 1,
                          col.names = "seqname", showProgress = FALSE)$seqname,
        error = function(e) {
          message("  FAILED to read ", base, ": ", conditionMessage(e))
          character(0)
        }
      )
      if (length(seqnames) == 0) {
        message("  WARNING: 0 seqnames read from ", base)
      }
      tibble::tibble(Species = sp, Haplotype = hap, seqname = unique(seqnames))
    })
  })

## Species with at least one sex chr in assembly
species_with_sexchr <- compartment_len %>%
  dplyr::filter(compartment != "autosome") %>%
  dplyr::distinct(Species) %>%
  dplyr::pull(Species)

## match rate against the CURRENTLY loaded seq_lookup
seq_use_species_lower <- tolower(unique(seq_use$Species))
missing_from_seq_use <- species_with_sexchr[!tolower(species_with_sexchr) %in% seq_use_species_lower]
if (length(missing_from_seq_use) > 0) {
  message(length(missing_from_seq_use), " reference species not found in seq_use at all -- check spelling/capitalization:")
  print(missing_from_seq_use)
}

## restrict to hap1 sequences of species with at least one named sex chromosome
seq_use_hap1 <- seq_use %>%
  dplyr::filter(Haplotype == "hap1", Species %in% species_with_sexchr) %>%
  dplyr::mutate(.row_id = dplyr::row_number())

seq_ids_long_hap1 <- seq_use_hap1 %>%
  dplyr::select(.row_id, Species, Haplotype, Accession, compartment, chr, dplyr::all_of(seq_id_cols)) %>%
  tidyr::pivot_longer(dplyr::all_of(seq_id_cols), names_to = "id_type", values_to = "seqname") %>%
  dplyr::filter(!is.na(seqname), !seqname %in% c("na", "NA", ""))

## The actual "is this seqname present in a hap1 BED for this species" set --
## built from bed_seqnames_by_species_hap above (this was being referenced as
## bed_seqname_set_hap1 without ever being defined).
bed_seqname_set_hap1 <- bed_seqnames_by_species_hap %>%
  dplyr::filter(Haplotype == "hap1") %>%
  dplyr::mutate(in_bed = TRUE)


seq_match_status <- seq_ids_long_hap1 %>%
  dplyr::left_join(bed_seqname_set_hap1, by = c("Species", "Haplotype", "seqname")) %>%
  dplyr::group_by(.row_id, Species, Haplotype, Accession, compartment, chr) %>%
  dplyr::summarise(matched = any(!is.na(in_bed)), .groups = "drop")

match_rate <- seq_match_status %>%
  dplyr::group_by(Species, Haplotype, Accession) %>%
  dplyr::summarise(n_seqs = dplyr::n(), n_matched = sum(matched), .groups = "drop")

match_rate %>% dplyr::filter(n_matched < n_seqs) %>% dplyr::arrange(n_matched / n_seqs) %>% print(n = Inf)

needs_fallback <- match_rate %>% dplyr::filter(n_matched == 0)
message(nrow(needs_fallback), " species/haplotype(s) with ZERO matching seqnames -- trying alt seq_report source:")
print(needs_fallback, n = Inf)

## assemblies with SOME matches and SOME misses (excludes total-failure cases,
## which are already in needs_fallback)
partial_match <- match_rate %>%
  dplyr::filter(n_matched > 0, n_matched < n_seqs) %>%
  dplyr::arrange(Species, Haplotype)

print(partial_match, n = Inf)

## which physical sequences (.row_id) are the unmatched ones, restricted to
## those assemblies
missing_row_ids <- seq_match_status %>%
  dplyr::semi_join(partial_match, by = c("Species", "Haplotype")) %>%
  dplyr::filter(!matched)

## pull every ID alias (GenBank/RefSeq/UCSC accession) tried for each missing
## sequence, alongside the assembly accession and chromosome label
missing_sequences <- seq_ids_long_hap1 %>%
  dplyr::semi_join(missing_row_ids, by = ".row_id") %>%
  dplyr::select(Species, Haplotype, Accession, compartment, chr, id_type, seqname) %>%
  dplyr::arrange(Species, compartment, chr, id_type)

print(missing_sequences, n = Inf)

## (your draft repeated the needs_fallback/message/print block here a second
## time, identically -- removed; `needs_fallback` above is already what
## try_alt_seq_report() uses next)

## Find + load a same-species/haplotype seq_report under a different
## accession in the alt dir. Same filename convention as your primary
## seq_report_dir (period before hap, not underscore).
try_alt_seq_report <- function(sp, hap) {
  pattern <- paste0("^", sp, "_GC[AF]_[0-9.]+\\.", hap, "_seq_report\\.tsv$")
  candidates <- list.files(path.expand(alt_seq_report_dir), pattern = pattern, full.names = TRUE)
  if (length(candidates) == 0) {
    message("  no alt seq_report found for ", sp, " (", hap, ")")
    return(NULL)
  }
  f   <- candidates[1]
  acc <- str_extract(basename(f), "GC[AF]_\\d+\\.\\d+")
  message("  using alt source ", basename(f), " for ", sp, " (", hap, ")")
  read_seq_report(f, sp, acc, hap)
}

alt_raw <- purrr::map2_dfr(needs_fallback$Species, needs_fallback$Haplotype, try_alt_seq_report)

if (nrow(alt_raw) > 0) {
  ## same classification logic as seq_class (step 1), applied to just the
  ## alt rows
  alt_class <- alt_raw %>%
    dplyr::filter(Role %in% KEEP_ROLES) %>%
    { if (length(mol_col))
      dplyr::filter(., !str_detect(tolower(dplyr::coalesce(.data[[mol_col[1]]], "")),
                                   "mitochond"))
      else . } %>%
    dplyr::mutate(chr = `Chromosome name`) %>%
    dplyr::filter(!is.na(chr), !chr %in% c("na", "NA", "MT", "Un", "")) %>%
    dplyr::mutate(
      compartment = dplyr::case_when(
        str_detect(chr, sex_limited_regex)     ~ "sex_limited",
        str_detect(chr, non_sex_limited_regex) ~ "sex_shared",
        TRUE                                   ~ "autosome"
      ),
      Acc_core = normalize_acc(Accession_file)
    )
  
  ## REPLACE, not merge -- don't mix two different accessions' sequence sets
  ## for the same species/haplotype
  seq_class <- seq_class %>%
    dplyr::anti_join(dplyr::distinct(alt_class, Species, Haplotype), by = c("Species", "Haplotype")) %>%
    dplyr::bind_rows(alt_class) %>%
    dplyr::filter(!Species %in% excluded_species,
                  !`Assembly Accession` %in% excluded_accessions)
  
  message(nrow(alt_class %>% dplyr::distinct(Species, Haplotype)),
          " species/haplotype(s) patched with alt seq_report -- rebuilding compartment_source through seq_lookup_idx automatically.")
  
  ## Automatic re-run: no manual step 2/3 re-execution needed.
  .lk <- build_compartment_and_lookup(seq_class)
  compartment_source <- .lk$compartment_source
  seq_use            <- .lk$seq_use
  compartment_len    <- .lk$compartment_len
  seq_lookup         <- .lk$seq_lookup
  seq_lookup_idx     <- .lk$seq_lookup_idx
}

## ---------------------------------------------------------------------------
## 4. Index the BED files
##    RepeatMasker : Zosterops_lateralis_GCA_965231275.1_hap1.repeatMasker.out.reduced.bed.gz
##    EarlGrey     : Rousettus_aegyptiacus_GCA_014176215.2_hap1.filteredRepeats.reduced.bed.gz
## ---------------------------------------------------------------------------
bed_meta_raw <- dplyr::bind_rows(
  tibble::tibble(
    file   = list.files(bed_dir, pattern = "\\.repeatMasker\\.out\\.reduced\\.bed\\.gz$",
                        full.names = TRUE),
    source = "repeatMasker"
  ),
  tibble::tibble(
    file   = list.files(bed_dir, pattern = "\\.filteredRepeats\\.reduced\\.bed\\.gz$",
                        full.names = TRUE),
    source = "earlGrey"
  )
) %>%
  dplyr::mutate(
    base      = basename(file),
    Accession = str_extract(base, "GC[AF]_\\d+\\.\\d+"),
    Haplotype = dplyr::coalesce(str_extract(base, "(?<=_)hap[12](?=\\.)"), "hap1"),
    Acc_core  = normalize_acc(Accession)
  ) %>%
  dplyr::filter(!is.na(Accession), !is.na(Haplotype)) %>%
  ## join on accession + haplotype, NOT on the species token in the filename --
  ## GCA vs GCF and subspecies naming both bite you otherwise
  dplyr::inner_join(dplyr::distinct(seq_lookup, Species, Haplotype, Acc_core),
                    by = c("Acc_core", "Haplotype"))

## If a species/haplotype's Acc_core matches BOTH a RepeatMasker and an
## EarlGrey BED at the same accession version, resolve with
## bed_source_override instead of letting both rows flow into section 5.
bed_dupes <- bed_meta_raw %>% dplyr::count(Species, Haplotype) %>% dplyr::filter(n > 1)
if (nrow(bed_dupes) > 0) {
  message(nrow(bed_dupes), " species/haplotype(s) matched BOTH a RepeatMasker- and an ",
          "EarlGrey-derived BED at the same accession version -- resolving with bed_source_override:")
  print(bed_meta_raw %>% dplyr::semi_join(bed_dupes, by = c("Species", "Haplotype")) %>%
          dplyr::select(Species, Haplotype, Accession, source))
}

bed_meta <- bed_meta_raw %>%
  dplyr::mutate(
    is_override_match = Species %in% names(bed_source_override) &
      source == unname(bed_source_override[Species]),
    pref_rank = dplyr::case_when(
      is_override_match                       ~ 0L,
      Species %in% names(bed_source_override) ~ 9L,
      TRUE                                    ~ match(source, c("earlGrey", "repeatMasker"))
    )
  ) %>%
  dplyr::arrange(Species, Haplotype, pref_rank) %>%
  dplyr::distinct(Species, Haplotype, .keep_all = TRUE) %>%
  dplyr::select(-is_override_match, -pref_rank)

## Which assemblies expected a BED and didn't get one?
seq_lookup %>%
  dplyr::distinct(Species, Haplotype, Acc_core) %>%
  dplyr::anti_join(bed_meta, by = c("Acc_core", "Haplotype")) %>%
  print()

## ---------------------------------------------------------------------------
## 5. Aggregate one BED -> (compartment, Class, Family, div_bin) -> Bases
##
## BED columns (RepeatMasker .out converted):
##   1 seqname  2 start  3 end  4 repeat  5 SW score  6 strand
##   7 %div     8 %del   9 %ins 10 (left) 11 class/family
##   12-14 repeat coords  15 element ID
## ---------------------------------------------------------------------------
summarise_bed <- function(file, Species, Haplotype, Acc_core, ...) {

  keep <- seq_lookup_idx[[paste(Acc_core, Haplotype)]]
  if (is.null(keep) || nrow(keep) == 0L) return(NULL)
  if (nrow(keep) == 0L) return(NULL)
  
  dt <- tryCatch(
    data.table::fread(
      file, header = FALSE, sep = "\t",
      select     = c(1, 2, 3, 4, 5),
      col.names  = c("seqname", "start", "end", "perc_div", "classfam"),
      showProgress = FALSE
    ),
    error = function(e) NULL
  )
  
  if (is.null(dt) || nrow(dt) == 0L) {
    return(list(agg = NULL, qc = data.table::data.table(
      Species = Species, Haplotype = Haplotype,
      bed_bases_total = NA_real_, bed_bases_assigned = NA_real_,
      bed_bases_artefact = NA_real_, unmapped_classes = NA_character_,
      flag = "empty_or_unreadable_bed"
    )))
  }

  total_bases <- sum(dt$end - dt$start)

  cmap <- stats::setNames(keep$compartment, keep$seqname)
  dt[, compartment := cmap[seqname]]
  dt <- dt[!is.na(compartment)]

  if (nrow(dt) == 0L) return(NULL)

  dt[, `:=`(
    bases   = end - start,
    div_bin = pmin(floor(perc_div / DIV_BIN) * DIV_BIN, MAX_DIV)
  )]

  ## Map on the unique class/family strings (a few hundred), not on every row.
  cf <- unique(dt$classfam)
  cat_v      <- classify_repeat(cf)          # NA for ARTEFACT *and* for unmapped
  dropped_v  <- is_dropped_head(cf)
  unmapped   <- cf[is.na(cat_v) & !dropped_v]
  cat_v[is.na(cat_v) & !dropped_v] <- "Unknown"   # fail safe, but report it

  dt[, TE_category := stats::setNames(cat_v, cf)[classfam]]
  dt[, Class       := stats::setNames(repeat_head(cf), cf)[classfam]]
  if (KEEP_FAMILY) dt[, Family := stats::setNames(repeat_family(cf), cf)[classfam]]

  qc <- data.table::data.table(
    Species = Species, Haplotype = Haplotype,
    bed_bases_total    = total_bases,
    bed_bases_assigned = sum(dt$bases),
    bed_bases_artefact = sum(dt$bases[is.na(dt$TE_category)]),
    unmapped_classes   = paste(unmapped, collapse = ";")
  )

  dt <- dt[!is.na(TE_category)]              # ARTEFACT gone
  if (nrow(dt) == 0L) return(list(agg = NULL, qc = qc))

  by_cols <- c("compartment", "TE_category", "Class",
               if (KEEP_FAMILY) "Family", "div_bin")
  agg <- dt[, .(Bases = sum(bases)), by = by_cols]
  agg[, `:=`(Species = Species, Haplotype = Haplotype)]

  list(agg = agg, qc = qc)
}

## Serial. For ~500 assemblies swap in furrr:
##   library(furrr); plan(multisession, workers = 8)
##   res <- furrr::future_pmap(bed_meta, summarise_bed)
res <- purrr::pmap(bed_meta, summarise_bed)
res <- purrr::compact(res)

landscape_raw <- data.table::rbindlist(purrr::map(res, "agg"), fill = TRUE)
bed_qc        <- data.table::rbindlist(purrr::map(res, "qc")) %>%
  dplyr::mutate(frac_assigned = bed_bases_assigned / bed_bases_total,
                frac_artefact = bed_bases_artefact / bed_bases_assigned)

## Low frac_assigned == lots of repeat bases on unplaced scaffolds (expected),
## OR a broken seqname join (not expected). If frac_assigned < ~0.5 on a
## chromosome-level assembly, check that the BED and seq_report agree on
## GenBank vs RefSeq accessions.
bed_qc %>% dplyr::arrange(frac_assigned) %>% head(15) %>% print()

## Every class head that fell through HEAD_TO_CATEGORY. Should be empty. If not,
## add it to the lookup rather than leaving it silently in Unknown.
bed_qc$unmapped_classes %>%
  str_split(";") %>% unlist() %>% discard(~ .x == "") %>% unique() %>% sort() %>% print()


## ---------------------------------------------------------------------------
## ---------------------------------------------------------------------------
## 6. Normalize by compartment length
## ---------------------------------------------------------------------------
landscape <- landscape_raw %>%
  tibble::as_tibble() %>%
  dplyr::inner_join(compartment_len, by = c("Species", "compartment")) %>%
  dplyr::mutate(
    prop_of_compartment = Bases / compartment_bp,
    pct_of_compartment  = 100 * prop_of_compartment,
    TE_category = factor(TE_category, levels = MAJOR_CATEGORIES),
    compartment = factor(compartment,
                         levels = c("autosome", "sex_shared", "sex_limited"),
                         labels = c("Autosomes", "Sex-shared (X/Z)", "Sex-limited (Y/W)"))
  ) %>%
  ## Satellite/Simple_repeat/Low_complexity/Structural_RNAs are dropped here,
  ## once, for good -- not plotted, not counted in "All repeats", not counted
  ## in the "major" category tier. bed_qc (already written) still reflects
  ## them for genome-repetitiveness QC; this table does not.
  dplyr::filter(!TE_category %in% EXCLUDED_TE_CATEGORIES)
stopifnot(!any(is.na(landscape$TE_category)))

readr::write_tsv(landscape, file.path(out_dir, "repeat_landscape_by_compartment_subclasses_v2.tsv"))
readr::write_tsv(compartment_len, file.path(out_dir, "compartment_lengths_v2.tsv"))
readr::write_tsv(bed_qc,          file.path(out_dir, "bed_qc_subclasses_v2.tsv"))

landscape <- landscape_raw %>%
  tibble::as_tibble() %>%
  dplyr::inner_join(compartment_len, by = c("Species", "compartment")) %>%
  dplyr::mutate(
    prop_of_compartment = Bases / compartment_bp,
    pct_of_compartment  = 100 * prop_of_compartment,
    TE_category = factor(TE_category, levels = MAJOR_CATEGORIES),
    #TE_category_grouped = dplyr::case_when(
     # TE_category %in% c("Satellite", "Simple_repeat", "Low_complexity", "Structural_RNAs") ~ "Other repeats",
     # TRUE ~ as.character(TE_category)),
    compartment = factor(compartment,
                         levels = c("autosome", "sex_shared", "sex_limited"),
                         labels = c("Autosomes", "Sex-shared (X/Z)", "Sex-limited (Y/W)"))
  )
stopifnot(!any(is.na(landscape$TE_category)))


## ---------------------------------------------------------------------------
## 7. Plot -- filter classes here, not upstream, so the table stays complete
## ---------------------------------------------------------------------------
## TE-only view. Drop the filter to show all 11 categories -- worth doing at
## least once, since sex-limited chromosomes often differ from autosomes mainly
## in Satellite content, and simple repeats have meaningless "divergence".
plot_categories <- c("LINEs/PLEs", "LTRs", "DNA", "SINEs", "Unknown")

## Unknown gets a fixed neutral grey; every classified bucket gets its own
## viridis color. Named vector so scale_fill_manual matches by name, not
## position -- order-independent and safe if plot_categories changes later.
classified_categories <- setdiff(plot_categories, "Unknown")
te_category_colors <- c(
  setNames(viridisLite::viridis(length(classified_categories)), classified_categories),
  Unknown = "grey70"
)

landscape_plot_df <- landscape %>%
  dplyr::filter(TE_category %in% plot_categories, div_bin <= MAX_DIV) %>%
  dplyr::group_by(Species, compartment, TE_category, div_bin) %>%
  dplyr::summarise(pct = sum(pct_of_compartment), .groups = "drop") %>%
  dplyr::mutate(TE_category = factor(TE_category, levels = plot_categories) %>%
                  forcats::fct_drop())

plot_one_species <- function(sp) {
  df <- dplyr::filter(landscape_plot_df, Species == sp)
  if (nrow(df) == 0) {
    stop("No data for '", sp, "' in landscape_plot_df. Similar names present: ",
         paste(grep(strsplit(sp, "_")[[1]][1], unique(landscape_plot_df$Species),
                    value = TRUE, ignore.case = TRUE), collapse = ", "))
  }
  
  sexchr_code <- dplyr::filter(species_sexchr_code, Species == sp)$sexchr_code
  title_label <- str_replace_all(sp, "_", " ")
  if (length(sexchr_code) && nzchar(sexchr_code)) {
    title_label <- paste0(title_label, " (", sexchr_code, ")")
  }
  
  y_max <- df %>%
    dplyr::group_by(compartment, div_bin) %>%
    dplyr::summarise(stack_height = sum(pct), .groups = "drop") %>%
    dplyr::pull(stack_height) %>%
    max()
  
  ggplot(df, aes(x = div_bin, y = pct, fill = TE_category)) +
    geom_col(width = DIV_BIN) +
    facet_wrap(~ compartment, nrow = 1) +
    coord_cartesian(ylim = c(0, y_max)) +
    scale_fill_manual(values = te_category_colors, drop = FALSE, name = "Repeat class") +
    scale_x_continuous(limits = c(-0.5, MAX_DIV + 0.5), expand = c(0, 0)) +
    labs(title = title_label,
         x = " % Divergence (K2P)",
         y = "Percent of region (%)") +
    theme_bw(base_size = 7) +
    theme(plot.title  = element_text(face = "italic", hjust = 0.5),
          strip.background = element_rect(fill = NA, colour = "black"),
          panel.grid.minor = element_blank(),
          aspect.ratio = 1)
}


## ---------------------------------------------------------------------------
## 7b. Sex-chromosome complement per species (from seq_class, not the plot df)
## ---------------------------------------------------------------------------
sex_chr_labels <- seq_class %>%
  dplyr::filter(compartment != "autosome") %>%
  dplyr::distinct(Species, compartment, chr) %>%
  dplyr::mutate(
    letter = str_extract(chr, "[XYZW]"),
    num    = readr::parse_number(chr)   # "X" -> NA, "X1" -> 1, "X2" -> 2
  )

## Shouldn't happen biologically (a genome shouldn't mix X/Z in one
## compartment) -- surface it rather than silently collapsing.
multi_letter <- sex_chr_labels %>%
  dplyr::distinct(Species, compartment, letter) %>%
  dplyr::count(Species, compartment) %>%
  dplyr::filter(n > 1)
if (nrow(multi_letter) > 0) {
  message(nrow(multi_letter), " species have >1 sex-chromosome letter in one compartment -- check manually:")
  print(multi_letter)
}

species_sexchr_code <- sex_chr_labels %>%
  dplyr::arrange(Species, compartment, letter, num) %>%
  dplyr::group_by(Species, compartment) %>%
  dplyr::summarise(chr_code = paste(chr, collapse = ""), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = compartment, values_from = chr_code) %>%
  dplyr::mutate(
    karyotype = dplyr::case_when(
      !is.na(sex_shared) & !is.na(sex_limited) ~ "heterogametic",
      !is.na(sex_shared) & is.na(sex_limited)   ~ "homogametic",
      TRUE                                      ~ "no_sex_chrs"
    ),
    sexchr_code = dplyr::case_when(
      karyotype == "heterogametic" ~ paste0(sex_shared, sex_limited),   # e.g. "X1X2Y", "ZW1W2"
      karyotype == "homogametic"   ~ sex_shared,                        # e.g. "X1X2"
      TRUE                         ~ ""
    )
  )

## Every species in the plotting table gets a row, even ones with no sex
## chromosomes at all (they won't appear in sex_chr_labels above).
species_sexchr_code <- landscape_plot_df %>%
  dplyr::distinct(Species) %>%
  dplyr::left_join(species_sexchr_code, by = "Species") %>%
  dplyr::mutate(karyotype   = dplyr::coalesce(karyotype, "no_sex_chrs"),
                sexchr_code = dplyr::coalesce(sexchr_code, ""),
                output_dir  = dplyr::if_else(Species %in% species_small_sexchr,
                                             "small_sex_chr_flagged",
                                             karyotype))

## ---------------------------------------------------------------------------
## 7c. Batch plot + save, one PDF per species, sorted into karyotype subdirs
## ---------------------------------------------------------------------------
fig_base <- path.expand("~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/repeat_landscapes")
purrr::walk(c("heterogametic", "homogametic", "no_sex_chrs", "small_sex_chr_flagged"),
            ~ dir.create(file.path(fig_base, .x), recursive = TRUE, showWarnings = FALSE))



## Accession as it appears in the RepMask BED filenames -- hap1 preferred,
## falling back to hap2 only for the species sourced entirely from hap2
## (Narcine, Lepisosteus, Aulostomus, etc.)
species_accession <- bed_meta %>%
  dplyr::mutate(hap_rank = dplyr::if_else(Haplotype == "hap1", 1L, 2L)) %>%
  dplyr::arrange(Species, hap_rank) %>%
  dplyr::distinct(Species, .keep_all = TRUE) %>%
  dplyr::select(Species, Accession)

species_sexchr_code <- species_sexchr_code %>%
  dplyr::left_join(species_accession, by = "Species")

missing_accession <- species_sexchr_code %>% dplyr::filter(is.na(Accession))
if (nrow(missing_accession) > 0) {
  message(nrow(missing_accession), " species have no BED accession on record -- filename will omit it:")
  print(missing_accession$Species)
}

save_one_species <- function(sp, overwrite = FALSE) {
  tryCatch({
    meta <- dplyr::filter(species_sexchr_code, Species == sp)
    
    acc_part <- if (!is.na(meta$Accession) && nzchar(meta$Accession)) paste0("_", meta$Accession) else ""
    fname <- if (nzchar(meta$sexchr_code)) {
      paste0(sp, acc_part, "_", meta$sexchr_code, "_rep_landscapes_sexchrs.pdf")
    } else {
      paste0(sp, acc_part, "_rep_landscapes_sexchrs.pdf")
    }
    out_dir  <- file.path(fig_base, meta$output_dir)
    out_file <- file.path(out_dir, fname)
    
    if (!overwrite && file.exists(out_file)) {
      return(tibble::tibble(Species = sp, status = "skipped", file = out_file, error = NA_character_))
    }
    
    ggsave(fname, plot = plot_one_species(sp), device = "pdf",
           path = out_dir, width = 6.5, height = 4, units = "in")
    
    tibble::tibble(Species = sp, status = "ok", file = out_file, error = NA_character_)
  }, error = function(e) {
    tibble::tibble(Species = sp, status = "failed", file = NA_character_, error = conditionMessage(e))
  })
}

## Plot everyone, skipping existing PDFs
plot_log <- purrr::map_dfr(unique(landscape_plot_df$Species), save_one_species)
plot_log %>% dplyr::count(status)
plot_log %>% dplyr::filter(status == "failed") %>% print(n = Inf)

## Force a redo for specific species (e.g. after fixing their data)
plot_log_redo <- purrr::map_dfr(c("Aquila_chrysaetos_chrysaetos", "Hirundo_rustica", "Zootoca_vivipara"),
                                save_one_species, overwrite = TRUE)
# "Tenrec_ecaudatus"

#rep_landscape_single <- plot_one_species("Aegotheles_albertisi")
#rep_landscape_single
#ggsave("Aegotheles_albertisi_rep_landscapes_sexchrs.pdf", plot = rep_landscape_single, 
#      device = "pdf",
#      path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/repeat_landscapes",
#     width = 6.5, height = 4, units = "in")

## All species, one PDF page each:
## pdf(file.path(out_dir, "landscapes_by_compartment.pdf"), width = 8, height = 3.2)
## walk(sort(unique(landscape_plot_df$Species)), ~ print(plot_one_species(.x)))
## dev.off()

###
# Box plots with <15% divergence 

## ============================================================================
## Summary box plots: All TEs / LINEs / SINEs / LTRs / DNA
##   x  = Autosomes | X/Z | Y/W
##   3 boxes per category: All divergences, <15% K2P, <10% K2P
##   rows = Mammals, Birds, Lepidosaurs, Ray-finned Fishes
##
## Run AFTER the repeat-landscape script (needs: landscape_raw, compartment_len,
## bed_meta, small_sexchrs, out_dir). Everything else is defined or read here.
##
## All three divergence tiers come from the same BED-derived table, so they
## share one numerator source and one denominator (compartment bp).
## ============================================================================

library(tidyverse)
library(patchwork)
library(ggh4x)
library(phytools)
library(ape)


## ---------------------------------------------------------------------------
## 0. Config
## ---------------------------------------------------------------------------
plot_groups <- c("Mammals", "Birds", "Lepidosaurs", "Ray-finned Fishes")

## Upper divergence bounds (strict "<"). div_bin = floor(perc_div), so
## div_bin < 10 is exactly perc_div < 10. Inf = everything (incl. the >50 bin).
DIV_TIERS <- c("All" = Inf, "<15%" = 15, "<10%" = 10)

## What goes into "All TEs" -- Unknown deliberately left out.
## RC and Retroposon are TEs, so they're counted here even though they don't
## get their own panel. Drop them from this vector if you want strictly L+S+L+D.
ALL_TE_COMPONENTS <- c("LINEs/PLEs", "SINEs", "LTRs", "DNA", "RC", "Retroposon")

REPEAT_TYPES <- c("All TEs", "LINEs/PLEs", "SINEs", "LTRs", "DNA")

## Match the species set in your existing box-plot figure?
#MATCH_EXISTING_SPECIES <- TRUE      # uses plot_df_long_boxp_bytaxa$Species
## Drop sex-chr compartments < 4 Mb total (flagged in step 3a of landscape script)
DROP_SMALL_SEXCHR      <- TRUE

## Fixed y-axis upper limits per panel (NULL = free)
Y_MAX <- c("All TEs" = 100, "LINEs/PLEs" = 100, "LTRs" = 100, "SINEs" = 25, "DNA" = 25)


## Colours + shading helper (copied from the per-chr box-plot script so this
## file runs on its own after the landscape script)
custom_colors_VGPgroups <- c(
  "Mammals"              = "#E69F00",
  "Birds"                = "#00796B",
  "Lepidosaurs"          = "#80CBC4",
  "Ray-finned Fishes"    = "#56B4E9",
  "Cartilaginous Fishes" = "#0072B2"
)
lighten_hex <- function(hex, amount = 0.35) {
  rgb  <- grDevices::col2rgb(hex) / 255
  rgb2 <- rgb + (1 - rgb) * amount
  grDevices::rgb(rgb2[1, ], rgb2[2, ], rgb2[3, ])
}

## Local key helpers (independent of which normalize_* version is loaded last)
.sp_key   <- function(x) x %>% str_trim() %>% str_replace_all("[^A-Za-z0-9]+", "_") %>% tolower()
.acc_core <- function(x) x %>% str_replace("^(GCA|GCF)_", "") %>% str_replace("\\.\\d+$", "")

## ---------------------------------------------------------------------------
## 1. Bases per Species x compartment x TE_category x tier
## ---------------------------------------------------------------------------
lr <- tibble::as_tibble(landscape_raw) %>%
  mutate(compartment = as.character(compartment),
         TE_category = as.character(TE_category))

te_by_tier <- purrr::imap_dfr(DIV_TIERS, function(cut, tier) {
  lr %>%
    filter(TE_category %in% ALL_TE_COMPONENTS, div_bin < cut) %>%
    group_by(Species, compartment, TE_category) %>%
    summarise(Bases = sum(Bases), .groups = "drop") %>%
    mutate(Tier = tier)
})

bases_long <- bind_rows(
  ## All TEs (no Unknown)
  te_by_tier %>%
    group_by(Species, compartment, Tier) %>%
    summarise(Bases = sum(Bases), .groups = "drop") %>%
    mutate(Repeat_type = "All TEs"),
  ## individual classes
  te_by_tier %>%
    filter(TE_category %in% setdiff(REPEAT_TYPES, "All TEs")) %>%
    rename(Repeat_type = TE_category)
)

## ---------------------------------------------------------------------------
## 2. Fill in true zeros, convert to % of compartment
##    Grid = only Species x compartment pairs that actually got BED data,
##    so a missing hap2 BED doesn't masquerade as 0% repeats.
## ---------------------------------------------------------------------------
present <- lr %>% distinct(Species, compartment)

te_div_df <- compartment_len %>%
  dplyr::select(Species, compartment, compartment_bp) %>%
  semi_join(present, by = c("Species", "compartment")) %>%
  tidyr::crossing(Repeat_type = REPEAT_TYPES, Tier = names(DIV_TIERS)) %>%
  left_join(bases_long, by = c("Species", "compartment", "Repeat_type", "Tier")) %>%
  mutate(
    Bases   = coalesce(Bases, 0),
    Percent = 100 * Bases / compartment_bp
  )

if (DROP_SMALL_SEXCHR && exists("small_sexchrs")) {
  te_div_df <- te_div_df %>%
    anti_join(dplyr::select(small_sexchrs, Species, compartment),
              by = c("Species", "compartment"))
}

## Heterogametic assemblies only: must have BOTH an X/Z and a Y/W with data.
## Applied after the small-sex-chr drop, so a species whose only Y/W was
## < 4 Mb is removed entirely rather than plotted with autosomes + X/Z only.
n_before <- n_distinct(te_div_df$Species)
te_div_df <- te_div_df %>%
  group_by(Species) %>%
  filter(any(compartment == "sex_shared") & any(compartment == "sex_limited")) %>%
  ungroup()
message(n_distinct(te_div_df$Species), " heterogametic species kept (",
        n_before - n_distinct(te_div_df$Species), " dropped as homogametic / no sex chrs).")

## ---------------------------------------------------------------------------
## 3. Attach Group (species-name match first, accession-core fallback)
##    Self-contained: reads the curated metadata sheet directly and assigns
##    Group with the same rules as the per-chr repeat-density script.
## ---------------------------------------------------------------------------
vgp_meta_file <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/spreadsheets/VGP_OrdinalList_Phase1Freeze_v1.2_Sept.30.2025_sex_chrs_HalfDeep_SCINKD_v2.tsv"

vgp_meta <- readr::read_tsv(vgp_meta_file, show_col_types = FALSE) %>%
  as.data.frame() %>%
  dplyr::mutate(
    Group = dplyr::case_when(
      Lineage    %in% c("Mammals")                             ~ "Mammals",
      Lineage    %in% c("Birds")                               ~ "Birds",
      Lineage    %in% c("Invertebrates")                       ~ "Invertebrates",
      Superorder %in% c("Actinopterygii-Ray-finned fishes")     ~ "Ray-finned Fishes",
      Superorder %in% c("Chondrichthyes-Cartilaginous fishes")  ~ "Cartilaginous Fishes",
      Superorder %in% c("Squamata")                            ~ "Lepidosaurs",
      TRUE                                                     ~ "Other"
    )
  )

grp_by_sp <- vgp_meta %>%
  transmute(sp_key = .sp_key(Scientific.Name), Group_sp = as.character(Group)) %>%
  distinct(sp_key, .keep_all = TRUE)

grp_by_acc <- vgp_meta %>%
  transmute(acc_key = .acc_core(Accession_num_main_haplotype), Group_acc = as.character(Group)) %>%
  filter(!is.na(acc_key), acc_key != "") %>%
  distinct(acc_key, .keep_all = TRUE)

species_group <- bed_meta %>%
  transmute(Species, acc_key = .acc_core(Accession)) %>%
  distinct() %>%
  left_join(grp_by_acc, by = "acc_key") %>%
  group_by(Species) %>%
  summarise(Group_acc = dplyr::first(na.omit(Group_acc)), .groups = "drop") %>%
  mutate(sp_key = .sp_key(Species)) %>%
  left_join(grp_by_sp, by = "sp_key") %>%
  transmute(Species, Group = coalesce(Group_sp, Group_acc))

unmatched <- species_group %>% filter(is.na(Group))
if (nrow(unmatched)) {
  message(nrow(unmatched), " species with no Group match -- dropped:")
  print(unmatched$Species)
}

te_div_df <- te_div_df %>%
  left_join(species_group, by = "Species") %>%
  filter(Group %in% plot_groups)

## The species list comes from the per-chr script. To share it across
## scripts, run this once at the end of that script:
#readr::write_lines(unique(plot_df_long_boxp_bytaxa$Species),
#   "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/boxp_species_list.txt")
#existing_species_file <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/boxp_species_list.txt"

#if (MATCH_EXISTING_SPECIES && !file.exists(path.expand(existing_species_file))) {
#  message("MATCH_EXISTING_SPECIES = TRUE but ", existing_species_file,
#          " doesn't exist -- keeping all species. See the comment above to create it.")
#}

#if (MATCH_EXISTING_SPECIES && file.exists(path.expand(existing_species_file))) {
#  keep_keys <- .sp_key(readr::read_lines(existing_species_file))
#  dropped   <- setdiff(unique(te_div_df$Species), te_div_df$Species[.sp_key(te_div_df$Species) %in% keep_keys])
#  if (length(dropped)) message(length(dropped), " species not in existing figure -- dropped: ",
#                               paste(dropped, collapse = ", "))
#  te_div_df <- te_div_df %>% filter(.sp_key(Species) %in% keep_keys)}

te_div_df <- te_div_df %>%
  mutate(
    Group       = factor(Group, levels = plot_groups),
    compartment = factor(compartment, levels = c("autosome", "sex_shared", "sex_limited")),
    Repeat_type = factor(Repeat_type, levels = REPEAT_TYPES),
    Tier        = factor(Tier, levels = names(DIV_TIERS))
  )

## Species counts per group/compartment, sanity check
te_div_df %>%
  filter(Repeat_type == "All TEs", Tier == "All") %>%
  count(Group, compartment) %>%
  print(n = Inf)

## ---- Heterogametic birds/mammals dropped from te_div_df, and why ----
grp_lookup <- function(sp) grp_by_sp$Group_sp[match(.sp_key(sp), grp_by_sp$sp_key)]

sexchrs_by_hap <- seq_class %>%
  filter(compartment != "autosome") %>%
  group_by(Species, Haplotype) %>%
  summarise(chrs = paste(sort(unique(chr)), collapse = ","), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = Haplotype, values_from = chrs, names_prefix = "sexchrs_")

hetero_sp <- seq_class %>%
  distinct(Species, compartment) %>%
  group_by(Species) %>%
  filter(any(compartment == "sex_shared") & any(compartment == "sex_limited")) %>%
  ungroup() %>% distinct(Species) %>% pull()

small_desc <- small_sexchrs %>%
  mutate(txt = paste0(compartment, " ", chrs, " = ", round(compartment_bp / 1e6, 2), " Mb")) %>%
  group_by(Species) %>% summarise(small = paste(txt, collapse = "; "), .groups = "drop")

dropped_hetero <- tibble(Species = setdiff(hetero_sp, as.character(unique(te_div_df$Species)))) %>%
  left_join(species_group, by = "Species") %>%
  mutate(Group = coalesce(Group, grp_lookup(Species))) %>%
  filter(Group %in% c("Mammals", "Birds")) %>%
  left_join(sexchrs_by_hap, by = "Species") %>%
  left_join(small_desc, by = "Species") %>%
  left_join(compartment_source %>%
              filter(compartment != "autosome") %>%
              group_by(Species) %>%
              summarise(sexchr_source = paste0(compartment, ":", Haplotype, collapse = ","), .groups = "drop"),
            by = "Species") %>%
  mutate(
    lr_comps = purrr::map_chr(Species, ~ paste(sort(unique(lr$compartment[lr$Species == .x])), collapse = ",")),
    reason = case_when(
      lr_comps == ""                            ~ "no repeat data at all (BED not matched)",
      !str_detect(lr_comps, "sex_limited")      ~ "Y/W has no repeat data (BED seqnames / hap2 BED)",
      !str_detect(lr_comps, "sex_shared")       ~ "X/Z has no repeat data (BED seqnames / hap2 BED)",
      !is.na(small)                             ~ "sex chr compartment < 4 Mb",
      is.na(Group)                              ~ "no Group match",
      TRUE                                      ~ "species-list filter or other"
    )
  ) %>%
  dplyr::select(Group, Species, reason, small, sexchrs_hap1, any_of("sexchrs_hap2"),
                sexchr_source, lr_comps) %>%
  arrange(Group, reason, Species)

message(nrow(dropped_hetero), " heterogametic bird/mammal genome(s) not in te_div_df:")
count(dropped_hetero, Group, reason) %>% print(n = Inf)
print(dropped_hetero, n = Inf, width = Inf)

## Heterogametic birds + mammals in te_div_df, with accessions
bed_acc <- bed_meta %>%
  dplyr::select(Species, Haplotype, Accession, source) %>%
  tidyr::pivot_wider(names_from = Haplotype, values_from = c(Accession, source),
                     names_glue = "{.value}_{Haplotype}")

sexchr_hap <- compartment_source %>%
  filter(compartment != "autosome") %>%
  dplyr::select(Species, compartment, Haplotype) %>%
  tidyr::pivot_wider(names_from = compartment, values_from = Haplotype,
                     names_prefix = "hap_")

hetero_birds_mammals <- te_div_df %>%
  filter(Group %in% c("Mammals", "Birds")) %>%
  distinct(Group, Species) %>%
  mutate(Species = as.character(Species)) %>%
  left_join(bed_acc, by = "Species") %>%
  left_join(sexchr_hap, by = "Species") %>%
  left_join(dplyr::select(species_sexchr_code, Species, sexchr_code), by = "Species") %>%
  arrange(Group, Species)

count(hetero_birds_mammals, Group)
print(hetero_birds_mammals, n = Inf, width = Inf)

## Optional: save it
# readr::write_tsv(hetero_birds_mammals,
#                  file.path(out_dir, "heterogametic_birds_mammals_in_boxplots.tsv"))
#############################################

readr::write_tsv(te_div_df, file.path(out_dir, "TE_pct_by_compartment_divergence_tiers_v2.tsv"))

## ---------------------------------------------------------------------------
## 4. Plot
## ---------------------------------------------------------------------------
sexchr_labels <- list(
  "Mammals"              = c(sex_shared = "X",   sex_limited = "Y"),
  "Birds"                = c(sex_shared = "Z",   sex_limited = "W"),
  "Lepidosaurs"          = c(sex_shared = "X/Z", sex_limited = "Y/W"),
  "Ray-finned Fishes"    = c(sex_shared = "X/Z", sex_limited = "Y/W"),
  "Cartilaginous Fishes" = c(sex_shared = "X",   sex_limited = "Y")
)

y_scale_list <- purrr::imap(Y_MAX, function(ymax, rt) {
  ## oob_keep: boxplot stats are computed on ALL values, and the axis is only
  ## a view window. (Plain `limits =` would delete values above ymax first.)
  as.formula(paste0("Repeat_type == '", rt, "' ~ scale_y_continuous(limits = c(0, ", ymax,
                    "), oob = scales::oob_keep, expand = expansion(mult = c(0, 0.05)))"))
}) %>% unname()

## Box fill by chromosome category -- same shading as your original figure
CHR_SHADE <- c(autosome = 0.80, sex_shared = 0.00, sex_limited = 0.40)

## Second-row axis labels for each divergence tier (rename freely)
TIER_LABELS <- c("All" = "All TEs", "<15%" = "<15% K2P", "<10%" = "<10% K2P")

plot_group_box_div <- function(group_name, df = te_div_df) {
  df_g <- df %>% filter(Group == group_name) %>% droplevels()
  if (nrow(df_g) == 0) {
    message("No data for group: ", group_name)
    return(NULL)
  }
  
  base_col <- custom_colors_VGPgroups[[group_name]]
  chr_cols <- vapply(CHR_SHADE, function(a) lighten_hex(base_col, a), character(1))
  
  labs_sc   <- sexchr_labels[[group_name]] %||% c(sex_shared = "X/Z", sex_limited = "Y/W")
  short_lab <- c(autosome = "A", labs_sc)[c("autosome", "sex_shared", "sex_limited")]
  
  ## x = chromosome category within divergence tier: A/X/Y | A/X/Y | A/X/Y.
  ## Each box gets its own A/X/Y label; the tier label goes on a second line
  ## under the MIDDLE box of each group of three, so it sits centred below
  ## the group. Plain axis text -> no nested-guide dependency.
  lvl <- expand.grid(comp = names(short_lab), tier = names(DIV_TIERS),
                     stringsAsFactors = FALSE)        # comp varies fastest
  lvl$key   <- paste(lvl$comp, lvl$tier, sep = "__")
  mid_comp  <- names(short_lab)[ceiling(length(short_lab) / 2)]
  lvl$label <- ifelse(lvl$comp == mid_comp,
                      paste0(short_lab[lvl$comp], "\n", TIER_LABELS[lvl$tier]),
                      short_lab[lvl$comp])
  x_labels  <- setNames(lvl$label, lvl$key)
  
  df_g <- df_g %>%
    mutate(x_key = factor(paste(compartment, Tier, sep = "__"), levels = lvl$key))
  
  ## All heterogametic now, so one n per group
  n_sp <- n_distinct(df_g$Species)
  
  ## dashed separators between tier blocks
  n_comp <- length(short_lab)
  seps   <- seq_len(length(DIV_TIERS) - 1) * n_comp + 0.5
  
  ggplot(df_g, aes(x = x_key, y = Percent, fill = compartment)) +
    geom_vline(xintercept = seps, linewidth = 0.15, colour = "grey60", linetype = "dashed") +
    geom_boxplot(width = 0.7, outlier.size = 0.15, linewidth = 0.2, fatten = 1) +
    facet_wrap(~ Repeat_type, nrow = 1, scales = "free_y") +
    ggh4x::facetted_pos_scales(y = y_scale_list) +
    scale_fill_manual(values = chr_cols, guide = "none") +
    scale_x_discrete(labels = x_labels) +
    theme_bw() +
    theme(
      axis.text.x            = element_text(size = 3.75, lineheight = 0.9, vjust = 1),
      axis.text.y            = element_text(size = 5),
      axis.title             = element_text(size = 4),
      strip.text             = element_text(size = 4, margin = margin(1, 1, 1, 1)),
      plot.title             = element_text(hjust = 0.5, size = 4, face = "bold"),
      panel.grid.major.x     = element_blank(),
      aspect.ratio           = 0.8
    ) +
    labs(x = NULL, y = "% of region",
         title = paste0(group_name, " (n = ", n_sp, ")"))
}

div_plots <- purrr::map(plot_groups, plot_group_box_div) %>% purrr::compact()
div_boxp  <- patchwork::wrap_plots(div_plots, ncol = 1)
div_boxp

ggsave("Fig3defg_VertGroups_TEs_by_divergence_boxp_v5.pdf",
       path   = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
       plot   = div_boxp, width = 6, height = 6.5, units = "in")

te_div_df %>%
  filter(Group == "Mammals",
         compartment == "sex_limited",
         Repeat_type == "All TEs",
         Tier == "All",
         Percent > 75) %>%
  arrange(desc(Percent)) %>%
  dplyr::select(Species, Percent, compartment_bp) %>%
  print(n = Inf)

print(te_div_df %>%
  dplyr::filter(Group == "Mammals") %>%
  dplyr::distinct(Species) %>%
  dplyr::arrange(Species), n = 91)
print(te_div_df %>%
        dplyr::filter(Group == "Birds") %>%
        dplyr::distinct(Species) %>%
        dplyr::arrange(Species), n = 102)
print(te_div_df %>%
        dplyr::filter(Group == "Lepidosaurs") %>%
        dplyr::distinct(Species) %>%
        dplyr::arrange(Species), n = 20)

## ===========================================================================
## Within-species comparisons: autosome vs sex-shared vs sex-limited (v2)
##

## Reuses from upstream instead of redefining:
##   te_div_df            -> species set: heterogametic, sex compartments >= 4 Mb
##                           (small_sexchrs, incl. unlocalized), Group in
##                           plot_groups, same species as the box-plot figure
##   plot_groups          -> Mammals / Birds / Lepidosaurs / Ray-finned Fishes
##   ALL_TE_COMPONENTS    -> definition of "All TEs" (no Unknown)
##   REPEAT_TYPES         -> class levels; Unknown added as its own level here
##   sexchr_labels        -> X/Y, Z/W, X/Z, Y/W labels per group
##   species_sexchr_code  -> sexchr_code for species labels
##   vgp_meta, .sp_key()  -> Superorder for heatmap facets
##   landscape, DIV_BIN, MIN_SEXCHR_BP, sex-chr regexes
##
## Divergence cutoffs use strict "<" on div_bin, matching DIV_TIERS in the
## box plots (div_bin < 15 == perc_div < 15). The old block used "<=", which
## pulled in the 15-16% bin.
## ===========================================================================

stopifnot(exists("te_div_df"), exists("plot_groups"), exists("ALL_TE_COMPONENTS"),
          exists("REPEAT_TYPES"), exists("sexchr_labels"), exists("vgp_meta"))

stopifnot(exists("te_div_df"), exists("plot_groups"), exists("ALL_TE_COMPONENTS"),
          exists("REPEAT_TYPES"), exists("sexchr_labels"), exists("vgp_meta"))

wilcox_out_dir <- path.expand("~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/spreadsheets/sexchr_activity_wilcoxon")
dir.create(wilcox_out_dir, recursive = TRUE, showWarnings = FALSE)

ALPHA              <- 0.05
divergence_cutoffs <- c(5, 10, 15)                  # strict "<"
TEST_LEVELS        <- c(REPEAT_TYPES, "Unknown")    # "All TEs" excludes Unknown; Unknown tested alone

## Optional, stricter: drop a genome if ANY single sex chromosome is < 4 Mb
## (per-chromosome lengths from filtered_sub4Mb_chrs). The default upstream
## filter (small_sexchrs) is per compartment, so X1 = 3 Mb + X2 = 5 Mb passes.
USE_PER_CHR_4MB <- TRUE

COMPARTMENTS <- levels(landscape$compartment)       # "Autosomes", "Sex-shared (X/Z)", "Sex-limited (Y/W)"
compartment_pairs <- list(
  Autosome_vs_SexShared   = COMPARTMENTS[c(1, 2)],
  Autosome_vs_SexLimited  = COMPARTMENTS[c(1, 3)],
  SexShared_vs_SexLimited = COMPARTMENTS[c(2, 3)]
)
comparison_labels <- c(Autosome_vs_SexShared   = "A vs X/Z",
                       Autosome_vs_SexLimited  = "A vs Y/W",
                       SexShared_vs_SexLimited = "X/Z vs Y/W")

## ---------------------------------------------------------------------------
## 1. Species set + metadata (from te_div_df / upstream tables)
## ---------------------------------------------------------------------------
ORDER_SPLIT_SUPERORDERS <- c("Squamata", "Actinopterygii-Ray-finned fishes")

superorder_by_sp <- vgp_meta %>%
  dplyr::transmute(
    sp_key     = .sp_key(Scientific.Name),
    Superorder = as.character(Superorder),
    Order50    = stringr::str_squish(as.character(Orders_Scientific_Name_50MYA))
  ) %>%
  dplyr::distinct(sp_key, .keep_all = TRUE)

species_meta <- te_div_df %>%
  dplyr::distinct(Species, Group) %>%
  dplyr::mutate(Species = as.character(Species),
                Group   = factor(as.character(Group), levels = plot_groups),
                sp_key  = .sp_key(Species)) %>%
  dplyr::left_join(superorder_by_sp, by = "sp_key") %>%
  dplyr::left_join(dplyr::select(species_sexchr_code, Species, Accession, sexchr_code), by = "Species") %>%
  dplyr::mutate(
    Superorder = dplyr::coalesce(Superorder, "Unassigned"),
    ## Heat-map row blocks: 50 MYA order for squamates + ray-finned fishes,
    ## Superorder for everything else (or if the order cell is blank)
    Taxon = dplyr::if_else(Superorder %in% ORDER_SPLIT_SUPERORDERS &
                             !is.na(Order50) & Order50 != "",
                           Order50, Superorder)
  ) %>%
  dplyr::select(-sp_key, -Order50)

## Squamates / fishes with no 50 MYA order recorded (they fall back to Superorder)
species_meta %>%
  dplyr::filter(Superorder %in% ORDER_SPLIT_SUPERORDERS, Taxon == Superorder) %>%
  dplyr::select(Group, Species) %>%
  print(n = Inf)

if (USE_PER_CHR_4MB) {
  sexchr_regex <- paste(non_sex_limited_regex, sex_limited_regex, sep = "|")
  small_chr_species <- filtered_sub4Mb_chrs %>%
    dplyr::filter(stringr::str_detect(as.character(Chromosome.name), sexchr_regex),
                  Total_length < MIN_SEXCHR_BP) %>%
    dplyr::pull(Species) %>% normalize_species() %>% unique()
  dropped <- intersect(species_meta$Species, small_chr_species)
  message(length(dropped), " more genome(s) dropped for a single sex chromosome < ",
          MIN_SEXCHR_BP / 1e6, " Mb: ", paste(dropped, collapse = ", "))
  species_meta <- dplyr::filter(species_meta, !Species %in% small_chr_species)
}

## ---------------------------------------------------------------------------
## 1b. Phylogenetic order from the ROADIES tree, matched on genus_species
##     (subspecies ignored on BOTH sides: "Canis_lupus_baileyi" -> "canis_lupus")
## ---------------------------------------------------------------------------
phylo_tree_file <- "~/Desktop/Harris_Wilson_Lab/VGP_Projects/roadies_v1.1.16b.numbers.scientific_sexchrpaper.nwk"
VGP_roadies <- ape::read.tree(phylo_tree_file)

## First two "_" tokens, lower case, punctuation-insensitive
.binomial_key <- function(x) {
  toks <- stringr::str_split(.sp_key(x), "_")
  vapply(toks, function(t) paste(head(t[nzchar(t)], 2), collapse = "_"), character(1))
}
.genus_key <- function(x) sub("_.*$", "", .binomial_key(x))

## Ladderize so sister clades are drawn consistently, then take tips in the
## order plot.phylo() lays them out (edge order of the terminal edges).
## Flip with rev() below if you want the tree read the other way round.
tree_lad  <- ape::ladderize(VGP_roadies, right = FALSE) %>%
  ape::reorder.phylo(order = "cladewise")   # terminal-edge order == drawing order
tip_order <- tree_lad$tip.label[tree_lad$edge[tree_lad$edge[, 2] <= ape::Ntip(tree_lad), 2]]

tip_rank <- tibble::tibble(tip        = tip_order,
                           phylo_rank = seq_along(tip_order),
                           bin_key    = .binomial_key(tip_order),
                           genus_key  = .genus_key(tip_order))

## A binomial can appear on >1 tip (subspecies/duplicate assemblies) -> first position
bin_rank <- tip_rank %>%
  dplyr::group_by(bin_key) %>%
  dplyr::summarise(rank_bin = min(phylo_rank), n_tips = dplyr::n(),
                   tips = paste(tip, collapse = ", "), .groups = "drop")
genus_rank <- tip_rank %>%
  dplyr::group_by(genus_key) %>%
  dplyr::summarise(rank_genus = min(phylo_rank), .groups = "drop")

species_meta <- species_meta %>%
  ## drop leftovers from an earlier (partial) run so the joins don't create
  ## rank_bin.x / rank_bin.y -- makes this step safe to re-run
  dplyr::select(-dplyr::any_of(c("bin_key", "genus_key", "rank_bin", "rank_genus",
                                 "n_tips", "tips", "phylo_match", "phylo_rank"))) %>%
  dplyr::mutate(bin_key = .binomial_key(Species), genus_key = .genus_key(Species)) %>%
  dplyr::left_join(bin_rank,   by = "bin_key") %>%
  dplyr::left_join(genus_rank, by = "genus_key") %>%
  dplyr::mutate(
    phylo_match = dplyr::case_when(!is.na(rank_bin)   ~ "binomial",
                                   !is.na(rank_genus) ~ "genus only",
                                   TRUE               ~ "not in tree"),
    ## genus-only: slot in right after the first congener; unmatched: end of block
    phylo_rank  = dplyr::coalesce(as.numeric(rank_bin), rank_genus + 0.5, Inf)
  )

## --- matching report ---
message("Phylogeny matching: ")
print(dplyr::count(species_meta, Group, phylo_match))
species_meta %>% dplyr::filter(phylo_match != "binomial") %>%
  dplyr::select(Group, Taxon, Species, phylo_match) %>% print(n = Inf)
species_meta %>% dplyr::filter(!is.na(n_tips), n_tips > 1) %>%
  dplyr::select(Species, tips) %>%
  { if (nrow(.)) { message("Binomials on >1 tip (first position used):"); print(., n = Inf) } }

species_meta <- species_meta %>%
  dplyr::select(-bin_key, -genus_key, -rank_bin, -rank_genus, -n_tips, -tips)

message("Species entering the tests per group:")
print(dplyr::count(species_meta, Group, .drop = FALSE))

## ---------------------------------------------------------------------------
## 2. Aggregate once: Species x level x div_bin, one column per compartment,
##    zero-filled (pairing is by row = divergence bin)
## ---------------------------------------------------------------------------
analysis_long <- dplyr::bind_rows(
  landscape %>%
    dplyr::filter(TE_category %in% ALL_TE_COMPONENTS) %>%
    dplyr::mutate(level = "All TEs"),
  landscape %>%
    dplyr::filter(TE_category %in% setdiff(TEST_LEVELS, "All TEs")) %>%
    dplyr::mutate(level = as.character(TE_category))
) %>%
  dplyr::filter(Species %in% species_meta$Species, div_bin < max(divergence_cutoffs)) %>%
  dplyr::select(Species, compartment, div_bin, level, pct_of_compartment)

bins_all <- seq(0, max(divergence_cutoffs) - DIV_BIN, by = DIV_BIN)

landscape_wide <- analysis_long %>%
  dplyr::mutate(compartment = as.character(compartment)) %>%
  dplyr::group_by(Species, level, compartment, div_bin) %>%
  dplyr::summarise(pct = sum(pct_of_compartment), .groups = "drop") %>%
  tidyr::complete(tidyr::nesting(Species, level),
                  compartment = COMPARTMENTS, div_bin = bins_all,
                  fill = list(pct = 0)) %>%
  tidyr::pivot_wider(names_from = compartment, values_from = pct) %>%
  dplyr::arrange(Species, level, div_bin)

## ---------------------------------------------------------------------------
## 3. Paired Wilcoxon signed-rank on two aligned vectors of bins
## ---------------------------------------------------------------------------
wilcox_pair <- function(x, y, comp_a, comp_b) {
  d    <- x - y
  n_nz <- sum(d != 0)          # wilcox.test drops zero differences
  out  <- tibble::tibble(n_bins = length(d), n_nonzero = n_nz,
                         V = NA_real_, p_value = NA_real_,
                         median_diff = median(d),            # pct points, comp_a - comp_b
                         direction = NA_character_)
  if (n_nz == 0) {
    out$direction <- "identical in both regions (often both zero)"
    return(out)
  }
  res <- tryCatch(suppressWarnings(wilcox.test(x, y, paired = TRUE, exact = FALSE)),
                  error = function(e) NULL)
  if (is.null(res)) {
    out$direction <- "wilcox.test failed"
    return(out)
  }
  V  <- unname(res$statistic)  # sum of ranks where comp_a > comp_b
  mu <- n_nz * (n_nz + 1) / 4  # expected V under H0
  out$V         <- V
  out$p_value   <- res$p.value
  out$direction <- dplyr::case_when(V > mu ~ paste(comp_a, "higher"),
                                    V < mu ~ paste(comp_b, "higher"),
                                    TRUE   ~ "no net difference")
  out
}

test_grid <- tidyr::expand_grid(cutoff = divergence_cutoffs, pair = names(compartment_pairs))

all_results <- landscape_wide %>%
  dplyr::group_by(Species, level) %>%
  dplyr::group_modify(function(df, key) {
    purrr::pmap_dfr(test_grid, function(cutoff, pair) {
      sub <- df[df$div_bin < cutoff, ]
      pr  <- compartment_pairs[[pair]]
      wilcox_pair(sub[[pr[1]]], sub[[pr[2]]], pr[1], pr[2]) %>%
        dplyr::mutate(Cutoff = cutoff, Comparison = pair, .before = 1)
    })
  }) %>%
  dplyr::ungroup()

## ---------------------------------------------------------------------------
## 4. Attach metadata; BH within Group x level x cutoff x comparison
## ---------------------------------------------------------------------------
results_final <- all_results %>%
  dplyr::left_join(species_meta, by = "Species") %>%
  dplyr::group_by(Group, level, Cutoff, Comparison) %>%
  dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH")) %>%   # NAs excluded from n
  dplyr::ungroup() %>%
  dplyr::mutate(level      = factor(level, levels = TEST_LEVELS),
                Comparison = factor(Comparison, levels = names(compartment_pairs))) %>%
  dplyr::relocate(Group, Superorder, Taxon, phylo_rank, phylo_match, Species, Accession, sexchr_code,
                  level, Cutoff, Comparison)

readr::write_csv(results_final, file.path(wilcox_out_dir, "wilcoxon_by_region_groups_all_tests_v3.csv"))

## ---------------------------------------------------------------------------
## 5. Outcome per test + counts per group
## ---------------------------------------------------------------------------
outcome_levels <- c("Autosomes higher", "Sex-shared higher", "Sex-limited higher",
                    "sig., no net direction", "n.s.", "not tested")
## Autosomes = blue; both sex chromosomes in warm colours so they read as a
## pair: sex-shared (X/Z) = orange, sex-limited (Y/W) = red.
## "No net direction" moved off yellow (too close to orange) to teal.
outcome_colors <- c("Autosomes higher"       = "#0077BB",
                    "Sex-shared higher"      = "#EE7733",
                    "Sex-limited higher"     = "#CC3311",
                    "sig., no net direction" = "#009988",
                    "n.s."                   = "grey88",
                    "not tested"             = "white")

sig_tbl <- results_final %>%
  dplyr::mutate(
    sig = !is.na(p_adj_BH) & p_adj_BH < ALPHA,
    outcome = dplyr::case_when(
      is.na(p_adj_BH)                                ~ "not tested",
      !sig                                           ~ "n.s.",
      stringr::str_detect(direction, "^Autosomes")   ~ "Autosomes higher",
      stringr::str_detect(direction, "^Sex-shared")  ~ "Sex-shared higher",
      stringr::str_detect(direction, "^Sex-limited") ~ "Sex-limited higher",
      TRUE                                           ~ "sig., no net direction"
    ),
    outcome = factor(outcome, levels = outcome_levels)
  )

sig_counts <- sig_tbl %>%
  dplyr::group_by(Group, level, Cutoff, Comparison) %>%
  dplyr::summarise(
    n_species         = dplyr::n(),
    n_tested          = sum(outcome != "not tested"),
    n_sig             = sum(sig),
    pct_sig           = round(100 * n_sig / n_tested, 1),
    autosomes_higher  = sum(outcome == "Autosomes higher"),
    sexshared_higher  = sum(outcome == "Sex-shared higher"),
    sexlimited_higher = sum(outcome == "Sex-limited higher"),
    .groups = "drop"
  ) %>%
  dplyr::arrange(Group, level, Cutoff, Comparison)

readr::write_csv(sig_counts, file.path(wilcox_out_dir, "wilcoxon_sig_counts_by_group_v3.csv"))

sig_counts %>%
  dplyr::filter(Cutoff %in% c(10, 15),
                level %in% c("All TEs", "LINEs/PLEs", "LTRs", "SINEs", "Unknown")) %>%
  print(n = Inf)

## ---------------------------------------------------------------------------
## 6. Plot: share of species significant (+ direction), groups side by side
## ---------------------------------------------------------------------------
plot_sig_by_group <- function(cutoff, levels_to_plot = TEST_LEVELS) {
  df <- sig_tbl %>%
    dplyr::filter(Cutoff == cutoff, level %in% levels_to_plot, outcome != "not tested") %>%
    dplyr::mutate(level = factor(level, levels = levels_to_plot))
  n_lab <- dplyr::count(df, Group, level, Comparison)
  
  ggplot(df, aes(x = Group, fill = outcome)) +
    geom_bar(position = "fill", width = 0.8) +   # position = "stack" for raw counts
    geom_text(data = n_lab, aes(x = Group, y = 1.06, label = n),
              inherit.aes = FALSE, size = 2.2) +
    facet_grid(level ~ Comparison, labeller = labeller(Comparison = comparison_labels)) +
    scale_fill_manual(values = outcome_colors, drop = TRUE, name = NULL) +
    scale_y_continuous(labels = scales::percent, breaks = c(0, 0.5, 1),
                       expand = expansion(mult = c(0, 0.1))) +
    labs(x = NULL, y = "Species tested",
         title = paste0("Paired Wilcoxon, <", cutoff, "% K2P (BH p < ", ALPHA, ")")) +
    theme_bw(base_size = 7) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          strip.background = element_rect(fill = NA, colour = "black"),
          panel.grid = element_blank(),
          legend.position = "bottom")
}

for (cut in divergence_cutoffs) {
  ggsave(file.path(wilcox_out_dir, paste0("wilcoxon_sig_by_group_div", cut, ".pdf")),
         plot_sig_by_group(cut), width = 7, height = 9, units = "in")
}

## ---------------------------------------------------------------------------
## 7. Per group: which species, which direction (<10% and <15%)
##    Labels follow sexchr_labels (X/Y for mammals, Z/W for birds, ...)
## ---------------------------------------------------------------------------
REPORT_LEVELS  <- c("All TEs", "LINEs/PLEs", "LTRs", "SINEs", "DNA")
REPORT_CUTOFFS <- c(10, 15)       # heat map only
CSV_CUTOFFS    <- c(5, 10, 15)    # per-group CSV tables

group_sc_labels <- function(grp) {
  sexchr_labels[[grp]] %||% c(sex_shared = "X/Z", sex_limited = "Y/W")
}

group_report <- function(grp, levels_to_use = REPORT_LEVELS,
                         cutoffs = REPORT_CUTOFFS, csv_cutoffs = CSV_CUTOFFS) {
  df <- sig_tbl %>%
    dplyr::filter(Group == grp, level %in% levels_to_use, Cutoff %in% csv_cutoffs) %>%
    dplyr::mutate(level = factor(level, levels = levels_to_use),
                  Species_label = paste0(gsub("_", " ", Species),
                                         dplyr::if_else(nzchar(dplyr::coalesce(sexchr_code, "")),
                                                        paste0(" (", sexchr_code, ")"), "")))
  if (nrow(df) == 0) {
    message("No tests for ", grp)
    return(NULL)
  }
  
  ## Rows follow the tree (first tip at the top); Taxon blocks ordered by
  ## where their first species sits on ROADIES tree, so blocks also run in
  ## phylogenetic order.
  sp_order <- df %>%
    dplyr::distinct(Species, Species_label, Taxon, phylo_rank) %>%
    dplyr::arrange(phylo_rank, Species)
  taxon_order <- sp_order %>%
    dplyr::group_by(Taxon) %>%
    dplyr::summarise(r = min(phylo_rank), .groups = "drop") %>%
    dplyr::arrange(r, Taxon) %>%
    dplyr::pull(Taxon)
  df <- df %>%
    dplyr::mutate(Species_label = factor(Species_label, levels = rev(unique(sp_order$Species_label))),
                  Taxon         = factor(Taxon, levels = taxon_order))
  
  sl     <- group_sc_labels(grp)
  x_labs <- c(Autosome_vs_SexShared   = paste0("A–", sl[["sex_shared"]]),
              Autosome_vs_SexLimited  = paste0("A–", sl[["sex_limited"]]),
              SexShared_vs_SexLimited = paste0(sl[["sex_shared"]], "–", sl[["sex_limited"]]))
  legend_labs <- c("Autosomes higher"       = "Autosomes higher",
                   "Sex-shared higher"      = paste(sl[["sex_shared"]], "higher"),
                   "Sex-limited higher"     = paste(sl[["sex_limited"]], "higher"),
                   "sig., no net direction" = "sig., no net direction",
                   "n.s."                   = "n.s.",
                   "not tested"             = "not tested")
  tag <- gsub("[^A-Za-z]+", "_", grp)
  
  counts <- sig_counts %>%
    dplyr::filter(Group == grp, level %in% levels_to_use, Cutoff %in% csv_cutoffs)
  
  sig_species <- df %>%
    dplyr::filter(sig) %>%
    dplyr::arrange(level, Cutoff, Comparison, p_adj_BH) %>%
    ## sig_species
    dplyr::select(level, Cutoff, Comparison, Taxon, Species, sexchr_code,
                  direction, median_diff, n_nonzero, V, p_adj_BH)
  
  ## Species x test matrix: A / X,Z / Y,W = which region is higher; ns; "" = not tested
  mat <- df %>%
    dplyr::mutate(
      call = dplyr::case_when(
        outcome == "Autosomes higher"   ~ "A",
        outcome == "Sex-shared higher"  ~ sl[["sex_shared"]],
        outcome == "Sex-limited higher" ~ sl[["sex_limited"]],
        outcome == "n.s."               ~ "ns",
        outcome == "not tested"         ~ "",
        TRUE                            ~ "sig?"
      ),
      test = paste0(level, " | <", Cutoff, "% | ", x_labs[as.character(Comparison)])
    ) %>%
    dplyr::arrange(level, Cutoff, Comparison) %>%
    dplyr::select(Taxon, phylo_rank, Species, sexchr_code, test, call) %>%
    tidyr::pivot_wider(names_from = test, values_from = call) %>%
    dplyr::arrange(Taxon, phylo_rank, Species)
  
  
  hm <- ggplot(dplyr::filter(df, Cutoff %in% cutoffs),
               aes(x = Comparison, y = Species_label, fill = outcome)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    facet_grid(Taxon ~ level + Cutoff, scales = "free_y", space = "free_y",
               labeller = labeller(Cutoff = function(x) paste0("<", x, "%"),
                                   Taxon  = label_wrap_gen(12))) +
    scale_fill_manual(values = outcome_colors, labels = function(x) unname(legend_labs[x]),
                      drop = TRUE, name = NULL) +
    scale_x_discrete(labels = x_labs) +
    labs(x = NULL, y = NULL,
         title = paste0(grp, ": paired Wilcoxon by region (BH p < ", ALPHA, ")")) +
    theme_bw(base_size = 7) +
    theme(axis.text.y = element_text(face = "italic"),
          axis.text.x = element_text(angle = 45, hjust = 1),
          strip.background = element_rect(fill = NA, colour = "black"),
          strip.text.y = element_text(angle = 0),
          panel.grid = element_blank(),
          panel.spacing = unit(1, "pt"),
          legend.position = "bottom")
  
  readr::write_csv(counts,      file.path(wilcox_out_dir, paste0(tag, "_div_5_10_15_sig_counts.csv")))
  readr::write_csv(sig_species, file.path(wilcox_out_dir, paste0(tag, "_div_5_10_15_sig_species.csv")))
  readr::write_csv(mat,         file.path(wilcox_out_dir, paste0(tag, "_div_5_10_15_species_matrix.csv")))
  ggsave(file.path("~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", paste0(tag, "_div10_15_wilcoxon_heatmap.pdf")),
         hm, width = 11, height = max(4, 2.5 + 0.13 * dplyr::n_distinct(df$Species)),
         units = "in", limitsize = FALSE)
  
  list(counts = counts, sig_species = sig_species, matrix = mat, heatmap = hm)
}

group_reports <- purrr::map(plot_groups, group_report) %>% purrr::set_names(plot_groups)


## ---------------------------------------------------------------------------
## 8. All four group heat maps on one page
##    (Mammals | Birds) over (Lepidosaurs | Ray-finned Fishes)
## ---------------------------------------------------------------------------
hms  <- purrr::map(group_reports, "heatmap")[plot_groups]

## One shared legend: identical breaks + labels on every panel
generic_labs <- c("Autosomes higher"       = "Autosomes higher",
                  "Sex-shared higher"      = "X/Z higher",
                  "Sex-limited higher"     = "Y/W higher",
                  "sig., no net direction" = "sig., no net direction",
                  "n.s."                   = "n.s.")

## Shrink text for the combined page only (individual PDFs unchanged)
compact_hm <- function(p) {
  suppressMessages(            # silences "Scale for fill is already present"
    p +
      scale_fill_manual(values = outcome_colors,
                        breaks = names(generic_labs), labels = generic_labs,
                        drop = FALSE, name = NULL) +
      facet_grid(Taxon ~ level + Cutoff, scales = "free_y", space = "free_y",
                 labeller = labeller(Cutoff = function(x) paste0("<", x, "%"),
                                     Taxon  = label_value)) +
      guides(fill = guide_legend(nrow = 1)) +
      theme(axis.text.y     = element_text(size = 3.5, face = "italic"),
            axis.text.x     = element_text(size = 3.5, angle = 90, hjust = 1, vjust = 0.5),
            strip.text.x    = element_text(size = 4, margin = margin(1, 1, 1, 1)),
            strip.text.y = element_text(size = 3.5, angle = 0, hjust = 0,
                                        margin = margin(0.5, 1, 0.5, 1)),
            strip.clip   = "off",
            plot.title      = element_text(size = 6),
            legend.text     = element_text(size = 6),
            legend.key.size = unit(0.25, "cm"),
            legend.position = "bottom")
  )
}
hms <- purrr::map(hms, compact_hm)
n_sp <- purrr::map_int(hms, ~ dplyr::n_distinct(.x$data$Species))
n_sp

## Pad a heat map with blank space below so tile height matches (heights are proportional to number of species)
OVERHEAD_ROWS <- 12

pad_to <- function(p, n, n_max, k = OVERHEAD_ROWS) {
  if (n >= n_max) return(p)
  (p / patchwork::plot_spacer()) +
    patchwork::plot_layout(heights = c(n + k, n_max - n))
}

top_max <- max(n_sp[c("Mammals", "Birds")])
bot_max <- max(n_sp[c("Lepidosaurs", "Ray-finned Fishes")])

top_row <- pad_to(hms[["Mammals"]],           n_sp[["Mammals"]],           top_max) |
  pad_to(hms[["Birds"]],             n_sp[["Birds"]],             top_max)
bot_row <- pad_to(hms[["Lepidosaurs"]],       n_sp[["Lepidosaurs"]],       bot_max) |
  pad_to(hms[["Ray-finned Fishes"]], n_sp[["Ray-finned Fishes"]], bot_max)

wilcox_hm_all <- (top_row / bot_row) +
  patchwork::plot_layout(heights = c(top_max, bot_max), guides = "collect") +
  patchwork::plot_annotation(tag_levels = "a", theme = theme(legend.position = "bottom")) 
wilcox_hm_all

ROW_IN <- 0.07   # inches per species row
ggsave(file.path("~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/",
                 "ExtendedDataFig4d_AllGroups_div10_15_wilcoxon_heatmaps_v3.pdf"),
       wilcox_hm_all,
       width  = 9.5,
       height = ROW_IN * (top_max + bot_max + 2 * OVERHEAD_ROWS) + 0.4,   # + legend
       units = "in", limitsize = FALSE)
## e.g.
## print(group_reports$Mammals$counts, n = Inf)
## print(group_reports$Birds$sig_species, n = Inf)
## group_reports$Lepidosaurs$heatmap
