## VGP Sex Chrom Stats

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
library(svglite)

#VGP_sex_df_curated <- as.data.frame(read.csv("~/Desktop/Harris_Wilson_Lab/VGP_Projects/VGP.SexChromValidationAnalysis/VGP_OrdinalList_Phase1Freeze_v1.1_sex_chroms_seqCov_HalfDeep_SCINKD_Aug25update_May8.25.csv", header = TRUE))
#VGP_sex_df_curated <- as.data.frame(read.csv("~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/spreadsheets/VGP_Ordinal_List_Phase1plus_final_07.25.26_sex_chrs_HalfDeep_SCINKD.csv", header = TRUE))
VGP_sex_df_curated <- as.data.frame(read.csv("~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/spreadsheets/VGP_Ordinal_List_Phase1_final_07.28.26_sex_chrs_HalfDeep_SCINKD.csv", header = TRUE))


VGP_sex_df.plot <- VGP_sex_df_curated %>%
  #filter(Sex_chromosomes_main_haploptype != "") %>%
  #filter(Accession_for_main_haplotype.vFinal != "") %>%
  mutate(
    sex = case_when(
      sex == "" | is.na(sex)           ~ "Blank",
      TRUE                             ~ sex
    )
  )

sex_label_mapping <- c(
  "M" = "Male",
  "F" = "Female",
  "UN" = "Unknown",
  "Blank" = "Blank",
  "H" = "Hermaphrodite"
)

# Use dplyr's mutate explicitly
VGP_sex_df.plot_clean <- VGP_sex_df.plot %>%
  dplyr::mutate(sex = dplyr::recode_factor(
    sex, "M" = "Male", "F" = "Female", "UN" = "Unknown", "Blank" = "Blank", "H" = "Hermaphrodite"
  ))

no_sex_chr_ID_VGP_sex_df.plot_clean <- VGP_sex_df.plot_clean %>% filter(Sex_chromosomes_main_haploptype.vFinal == "No", 
                                 Environmental %in% c("No", "UN"), Accession_for_main_haplotype.vFinal != "", sex != "Hermaphrodite")

no_sex_chr_ID_VGP_sex_df.plot_clean
# Check if 'sex' column exists
print(colnames(VGP_sex_df.plot_clean))

# Use dplyr's count explicitly
VGP_sex_df.plot_sexCount <- VGP_sex_df.plot_clean %>%
  dplyr::count(sex) %>%
  dplyr::mutate(percentage = n / sum(n) * 100)
VGP_sex_df.plot_sexCount
sum(VGP_sex_df.plot_sexCount$n)


## % species with heterogametic sex sequenced

heterogam_label_mapping <- c(
  "Y" = "Yes",
  "N" = "No",
  "UN" = "Unknown",
  "NA" = "Not Applicable"
)
# Replace NA values with "NA" and map the labels
VGP_sex_df.plot_heterog <- VGP_sex_df.plot %>%
  dplyr::mutate(Hetergametic_Sequenced = ifelse(is.na(Hetergametic_Sequenced), "NA", Hetergametic_Sequenced)) %>%
  dplyr::mutate(Hetergametic_Sequenced = factor(Hetergametic_Sequenced, levels = names(heterogam_label_mapping), labels = heterogam_label_mapping))

heterogametic_data <- VGP_sex_df.plot_heterog %>%
  dplyr::count(Hetergametic_Sequenced) %>%
  dplyr::mutate(percentage = n / sum(n) * 100)

# % with both sex chroms identified

category_order <- c("Yes", "X only (Female)", "Z only (Male)", 
                    "Y is missing (Male)", "W is missing (Female)", "X only (Sex Unknown)",
                    "Z is missing (Female)",
                    "None found", "Unknown SD",
                    "Needs chr named", "Needs curation", "Hermaphrodite", "ESD")

unique(VGP_sex_df.plot$Sex_chromosomes_main_haploptype.vFinal)
unique(VGP_sex_df.plot$sex)
unique(VGP_sex_df.plot$Environmental)
# Categorize rows
VGP_sex_df.plot_chrs.found <- VGP_sex_df.plot %>%
  mutate(
    Category = case_when(
      # Yes categories
      `Sex_chromosomes_main_haploptype.vFinal` %in% c("Has X and Y", "Has Z and W", "Has 5X and 4Y", "Has 5X and 5Y", 
                                               "Has X and Y1, Y2", "Has X and Y, Y2", "Has X1, X2, and Y", 
                                                "Has Z1, Z2, and W",
                                               "has Z and W", "Has Z and W (remove identical ones from broiler)","Has sex chroms",
                                               "Has X1, X2, Y1, Y2", "Has Y1, Y2", "Has W (Chr9)", "Has W",
                                               "Has sex chromosomes") ~ "Yes",
      # X only categories
      `Sex_chromosomes_main_haploptype.vFinal` %in% c("Has X only") ~ "X only (Female)",
      `Sex_chromosomes_main_haploptype.vFinal` %in% c("Has X", "Has X (sex unknown)") ~ "X only (Sex Unknown)",
      # Z only categories
      `Sex_chromosomes_main_haploptype.vFinal` %in% c("Has Z only") ~ "Z only (Male)",
      # Y is missing categories
      `Sex_chromosomes_main_haploptype.vFinal` %in% c("Has X (and no Y, but a male)", "Has X (need to move Y from pat)", 
                                               "Has X (where is Y? male)", "Has X (Y not labelled?)", 
                                               "Has X only (move Y from pat)",
                                               "Has X only (create new assembly combo and move Y from pat)",
                                               "Has X (need Y labelled)", "Has X (need Y named?)", "Has X (need Y named)",
                                               "Has X (need to move Y into maternal haplotype)", "Has X (missing y?)", 
                                               "Has X only (Y missing)") ~ "Y is missing (Male)",
      # W is missing categories
      `Sex_chromosomes_main_haploptype.vFinal` %in% c("Has Z only (where is W, female)", "Has Z only (Where is W)",
                                               "Has Z only (W missing)","Has Z only (where is W, male)") ~ "W is missing (Female)",
      `Sex_chromosomes_main_haploptype.vFinal` %in% c("Has X, sex unknown") ~ "X only (sex unknown)",
      
      # Needs chr named categories
      `Sex_chromosomes_main_haploptype.vFinal` %in% c("(needs chr named)", "(needs sex chr named)", "(chromosomes need naming)","(sex chromosomes not named)",
                                               "Needs sex chr named", "Need sex chr named", "(need chr named)",
                                               "(need sex chr named)") ~ "Needs chr named",
      `Sex_chromosomes_main_haploptype.vFinal` %in% c("needs curation", "Needs curation","(needs curation)") ~ "Needs curation",
      # Split "No" into ESD, hermaphrodite, and None found
       sex == "Hermaphrodite" ~ "Hermaphrodite",
      `Sex_chromosomes_main_haploptype.vFinal` %in% c("No", "NO") & Karyotype %in% c("None", NA) & Environmental %in% c("TSD II", "ESD_other", "size", "TSD Ia", "TSD") ~ "ESD",
      `Sex_chromosomes_main_haploptype.vFinal`  %in% c("No", "NO") & Genotypic == "UN"  ~ "Unknown SD",
      `Sex_chromosomes_main_haploptype.vFinal`  %in% c("No", "NO") & Genotypic %in% c("male heterogametic", "female heterogametic", "GSD")  ~ "None found",
      # Default to NA for unhandled cases
      TRUE ~ NA_character_
    )
  ) %>%
  # Convert Category to factor with explicit levels for ordering
  mutate(Category = factor(Category, levels = category_order))

# Filter out rows with NA categories
#VGP_sex_df.plot <- VGP_sex_df.plot %>% filter(!is.na(Category))
VGP_sex_df.plot_chrs.found
homogametic_VGP_sex_df.plot_clean <- VGP_sex_df.plot_chrs.found %>% 
  filter(Category %in% c("X only (Female)", "X only (Sex Unknown)", "Y is missing (Male)", "Z only (Male)", "W is missing (Female)"))
# Count and calculate percentages
haplotype_data <- VGP_sex_df.plot_chrs.found %>%
  dplyr::count(Category) %>%
  dplyr::mutate(percentage = n / sum(n) * 100)


##### sex pie chart with heterogamety:

# Clean sex column
sex_heterogam_df <- VGP_sex_df.plot_chrs.found %>%
  mutate(
    sex_clean = case_when(
      sex == "M" ~ "Male",
      sex == "F" ~ "Female",
      sex == "H" ~ "Hermaphrodite",
      is.na(sex) | sex %in% c("", "UN") ~ "Unknown",
      TRUE ~ sex
    ),
    Genotypic = tolower(Genotypic),
    Environmental = tolower(Environmental)
  )

# Create new pie chart grouping
sex_heterogam_df_grouped <- sex_heterogam_df %>%
  mutate(SexGroup = case_when(
    # Male heterogamety
    Genotypic == "male heterogametic" & sex_clean %in% c("Male", "Female","Unknown") ~ paste0("Male heterogametic: ", sex_clean),
    # Female heterogamety
    Genotypic == "female heterogametic" & sex_clean %in% c("Male", "Female","Unknown") ~ paste0("Female heterogametic: ", sex_clean),
    # ESD
    Environmental %in% c("tsd", "tsd ia", "tsd ib", "tsd ii", "esd_other", "size", "density", "ph") ~ "ESD",
    # Hermaphrodites
    sex_clean == "Hermaphrodite" ~ "Hermaphrodite",
    # Unknown heterogamety
    sex_clean %in% c("Male", "Female", "Unknown") ~ paste0("Unknown SD: ", sex_clean),
    TRUE ~ "Unknown"
  ))

## remove tunicates so only verts remain:
vert_sex_heterogam_df_grouped <- sex_heterogam_df_grouped %>%
  dplyr::filter(!Superorder == "Tunicata")
length(vert_sex_heterogam_df_grouped$Scientific_Name.vFinal)

#view(sex_heterogam_df_grouped)
# Step 3: Count and reorder based on defined levels
custom_order <- c(
  "Male heterogametic: Male", "Male heterogametic: Female", "Male heterogametic: Unknown",
  "Female heterogametic: Male", "Female heterogametic: Female", "Female heterogametic: Unknown",
  "Unknown SD: Male", "Unknown SD: Female", "Unknown SD: Unknown",
  "ESD", "Hermaphrodite"
)

sexgroup_counts <- vert_sex_heterogam_df_grouped %>%
  count(SexGroup) %>%
  filter(SexGroup %in% custom_order) %>%
  mutate(
    SexGroup = factor(SexGroup, levels = custom_order),
    percentage = round(n / sum(n) * 100, 1)
  )
sum(sexgroup_counts$n)

gsd_counts <- vert_sex_heterogam_df_grouped %>%
  count(Environmental == "no")
gsd_counts
# Define custom colors (manually chosen to match your request)
custom_colors_sex <- c(
  "Male heterogametic: Male" = "#440154",     # light purple
  "Male heterogametic: Female" =  "#482173",   # dark purple
  "Male heterogametic: Unknown" = "#433e85", 
  "Female heterogametic: Male" = "#86d549",   # light blue
  "Female heterogametic: Female" = "#c2df23", # dark blue
  "Female heterogametic: Unknown" = "#fde725",
  "Unknown SD: Male" = "#2d708e",  # light green
  "Unknown SD: Female" = "#25858e",# dark green
  "Unknown SD: Unknown" = "#1e9b8a", # lighter green for unknown
  "ESD" = "darkgrey"#,                # 
  #"Hermaphrodite" = "lightgrey"       # 
)

sexgroup_stackbar <- ggplot(sexgroup_counts, aes(x = "", y = n, fill = SexGroup)) +
  geom_col(width = 0.6, color = "white") +
  scale_fill_manual(values = custom_colors_sex) +
  labs(title = "Sequenced Sex by Heterogamety in VGP Data Freeze (n = 571)",
       x = NULL, y = NULL, fill = "") +
  geom_text(aes(label = paste0(percentage, "% (", n, ")")),
            position = position_stack(vjust = 0.5),
            color = "white", size = 3, fontface = "bold") +
  theme_minimal() +
  theme(
    legend.position = "right",
    plot.title = element_text(size = 10, hjust = 0.5),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid   = element_blank()
  )

sexgroup_stackbar

ggsave("Fig1c_sex_grouped_SD_VGP_freeze_1.3_08.27.26_stackedbar.pdf", plot = sexgroup_stackbar, device = "pdf", 
       path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", 
       width = 6.5, height = 6.5, units = "in")

# Plot pie chart
sexgroup_pie <- ggplot(sexgroup_counts, aes(x = "", y = n, fill = SexGroup)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar("y", start = 0) +
  labs(title = "Sequenced Sex by Heterogamety in VGP Data Freeze (n = 579)", fill = "") +
  theme_void() +
  theme(legend.position = "right",
        plot.title = element_text(size = 10, hjust = 0.5)) +
  scale_fill_manual(values = custom_colors_sex) +
  geom_text(aes(label = paste0(percentage, "% (", n, ")")),
            position = position_stack(vjust = 0.5), color = "white", size = 3.5, fontface = "bold")

# Show plot
sexgroup_pie
ggsave("sex_grouped_SD_VGP_freeze_1.2_Sept30.25_v7.pdf", plot = sexgroup_pie, device = "pdf", 
       path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/SexChr.CompanionPaper/Figures/", 
       width = 6.5, height = 6.5, units = "in")
########### Bar chart

# Step 1: Recategorize for the bar chart
category_order_bar <- c(
  "Both sex chromosomes annotated", "Sex-limited chromosome not sequenced", 
  "Sex-limited chromosome missing", "Unidentified", "Unknown sex determination", 
   "Environmental sex determination (ESD)", "Needs curation"
)
# Define custom colors (manually chosen to match your request)
custom_colors_barp <- c(
  "Both sex chromosomes annotated" = "#0d0887",     # light purple
  "Sex-limited chromosome not sequenced" =  "#b12a90",   # dark purple
  "Sex-limited chromosome missing" = "#6a00a8", 
  "Unidentified" = "#fca636",   # light blue
  "Unknown sex determination" = "#e16462", # dark blue
  "Environmental sex determination (ESD)" = "#f0f921",                # 
  "Needs curation" = "darkgrey"       # 
)

VGP_sex_df.plot_chrs.found_noHerm <- VGP_sex_df.plot_chrs.found %>% 
  dplyr::filter(!Category %in% c("Hermaphrodite")) %>% dplyr::filter(!Lineage %in% c("Invertebrates"))

sex_bar_df <- VGP_sex_df.plot_chrs.found_noHerm %>%
  mutate(
    Category_bar = case_when(
      Category %in% c("Yes", "Has sex chromosomes") ~ "Both sex chromosomes annotated",
      Category %in% c("X only (Female)", "Z only (Male)", "X only (Sex Unknown)") ~ "Sex-limited chromosome not sequenced",
      Category %in% c("Y is missing (Male)", "W is missing (Female)", "Z is missing (Female)") ~ "Sex-limited chromosome missing",
      Category %in% c("Needs curation", "Needs chr named") ~ "Needs curation",
      Category %in% c("Unknown SD") ~ "Unknown sex determination",
      Category %in% c("ESD") ~ "Environmental sex determination (ESD)",
      Category %in% c("None found" ) ~ "Unidentified",
      TRUE ~ as.character(Category)
    ),
    Category_bar = factor(Category_bar, levels = category_order_bar),
    Group = case_when(
      Lineage %in% c("Mammals") ~ "Mammals",
      Lineage %in% c("Birds") ~ "Birds",
      Lineage %in% c("Amphibians") ~ "Amphibians",
      #Lineage %in% c("Invertebrates") ~ "Other\nDeuterostomes",
      Superorder %in% c("Testudines-Cryptodira", "Testudines-Pleurodira", "Crocodylia") ~ "Turtles &\nCrocodilians",
      Superorder %in% c("Actinopterygii-Ray-finned fishes", "Sarcopterygii-Lobe-finned fishes", "Agnatha-Jawless fishes") ~ "Ray-finned,\nLobe-finned Fishes\n& Cyclostomes",
      Superorder %in% c("Chondrichthyes-Cartilaginous fishes") ~ "Cartilaginous\nFishes",
      Superorder %in% c("Squamata") ~ "Lepidosaurs",
      TRUE ~ "Other"
    )
  )

group_order <- c("Mammals", "Birds", "Turtles &\nCrocodilians", "Lepidosaurs",  
                 "Amphibians", "Ray-finned,\nLobe-finned Fishes\n& Cyclostomes", "Cartilaginous\nFishes")

sex_bar_df <- sex_bar_df %>%
  mutate(Group = factor(Group, levels = group_order))
#view(sex_bar_df)
# Step 2: Summarize counts
bar_counts <- sex_bar_df %>%
  filter(!is.na(Category_bar)) %>%
  group_by(Group, Category_bar) %>%
  summarise(n = n(), .groups = "drop")


# Step 3: Plot
sexchr_barp <- ggplot(bar_counts, aes(x = Group, y = n, fill = Category_bar)) +
  geom_col(position = "stack") +
  theme_classic(base_size = 12) +
  scale_fill_manual(values = custom_colors_barp) +
  #scale_fill_viridis_d(option = "plasma", direction = -1, end = 0.95) +
  labs(
    x = "",
    y = "Number of Assemblies",
    fill = "",
    title = "Sex Chromosome Identification in VGP Assemblies\nby Taxonomic Group (n = 553)"
  ) +
  theme(axis.text.x = element_text(face = "bold", size = 8, angle = 0, vjust = 1, hjust = 0.5),
        plot.title = element_text(size = 10, hjust = 0.5),
        legend.text = element_text(size = 9))
sexchr_barp

ggsave("VGP_assemblies_sex_chr_barp_freeze_v1.2_Sept.30.25_v7.pdf", plot = sexchr_barp, device = "pdf", 
       path = "~/Desktop/Harris_Wilson_Lab/VGP_Projects/VGP.SexChromValidationAnalysis/", 
       width = 11, height = 5, units = "in")


#########################
####### Proper clade names:
sex_bar_df <- VGP_sex_df.plot_chrs.found %>%
  mutate(
    Category_bar = case_when(
      Category == "Yes" ~ "Both sex chromosomes annotated",
      Category %in% c("X only (Female)", "Z only (Male)", "X only (Sex Unknown)") ~ "Sex-limited chromosome not sequenced",
      Category %in% c("Y is missing (Male)", "W is missing (Female)", "Z is missing (Female)") ~ "Sex-limited chromosome missing",
      Category %in% c("None found", "Hermaphrodite", "PM_G_Scaffold labels are germline chromosomes") ~ "Unidentified/Unknown/Hermaphroditism",
      Category %in% c("Needs curation", "Needs chr named") ~ "Needs curation",
      TRUE ~ as.character(Category)
    ),
    Category_bar = factor(Category_bar, levels = category_order_bar),
    Group = case_when(
      Lineage %in% c("Mammals") ~ "Mammalia",
      Lineage %in% c("Birds") ~ "Aves",
      Lineage %in% c("Amphibians") ~ "Lissamphibia",
      Lineage %in% c("Invertebrates") ~ "Invertebrata",
      Superorder %in% c("Testudines (Cryptodira)", "Testudines (Pleurodira)", "Crocodylia") ~ "Testudines &\nCrocodylia",
      Superorder %in% c("Actinopterygii (Ray-finned Fishes)", "Sarcopterygii (Lobe-finned fishes)", "Agnatha (Jawless Fishes)") ~ "Sarcopterygii,\nActinopterygii\n& Agnatha",
      Superorder %in% c("Chondrichthyes (Cartilaginous Fishes)") ~ "Chondrichthyes",
      Superorder %in% c("Squamata") ~ Superorder,
      TRUE ~ "Other"
    )
  )

group_order <- c("Mammalia", "Aves", "Testudines &\nCrocodylia", "Squamata",  
                 "Lissamphibia", "Sarcopterygii,\nActinopterygii\n& Agnatha", "Chondrichthyes", 
                 "Invertebrata", "Other")

custom_colors_VGPgroups <- c(
  "Mammals" = "#E69F00",  # Okabe–Ito Orange
  "Birds" = "#00796B",    # Teal 700
  #"Crocodiles" = "#009688",# Teal 500
  "Turtles &\nCrocodilians" = "#4DB6AC",  # Teal 300
  "Lepidosaurs" = "#80CBC4", # Teal 200
  "Amphibians" = "#984EA3",   # Purple
  #"Lobe-finned fishes" = "#A6761D", # Brown
  "Ray-finned,\nLobe-finned Fishes\n& Cyclostomes" = "#56B4E9",  # Okabe–Ito Sky Blue
  "Cartilaginous\nFishes" = "#0072B2", # Okabe–Ito Blue
  #"Cyclostomes" = "#CC79A7", # Okabe–Ito Magenta
  "Other\nDeuterostomes" = "#999999",
  "Other" = "white")  # Neutral Gray

