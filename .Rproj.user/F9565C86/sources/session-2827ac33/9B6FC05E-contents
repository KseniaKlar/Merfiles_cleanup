# Ksenia Klar
# February 6th 2026
# In this script I create an exhaustive list of all merBs from Christakis et. al. and then naming them so that they are distinguishable in my alignment
# Expanded Diversity and Phylogeny of mer Genes Broadens Mercury Resistance Paradigms and Reveals an Origin for MerA Among Thermophilic Archaea

# clearing the environment
rm(list=ls())

# loading the libraries
library(tidyverse)
library(dplyr)
library(dslabs)
library(Biostrings)

# Reading the file and importing to R -------------------------------------

mer_R <- read.csv("Christakis CSV/sup_data_Christakis.csv", stringsAsFactors = FALSE)


# Removing useless columns ------------------------------------------------

names(mer_R)

# List of columns to remove
cols_to_remove <- c(
  "merA_copies",
  "merA.comment",
  "merA.IMG.gene.ID.1",
  "merA.IMG.gene.ID.2",
  "merA.IMG.gene.ID.3",
  "merA.IMG.gene.ID.4",
  "merA.IMG.gene.ID.5",
  "merA.IMG.gene.ID.6",
  "merA.IMG.gene.ID.7",
  "merA.IMG.gene.ID.8",
  "merA.IMG.gene.ID.6",
  "merA.IMG.gene.ID.7",
  "merA.IMG.gene.ID.8",
  "has_merA",
  "has_merB"
)


# Removing the columns from the dataframe
mer_R <- mer_R[ , !(names(mer_R) %in% cols_to_remove)]

# Creating dataframes wiht merB only and merAB

mer_R <- mer_R %>%
  mutate(
    has_merA = merA_copies > 0,
    has_merB = merB.copies > 0
  )


# Rows with only merB
merB_R <- mer_R %>%
  filter(has_merB == TRUE, has_merA == FALSE)

# Rows with both merA and merB
merAB_R <- mer_R %>%
  filter(has_merB == TRUE, has_merA == TRUE)


# Removing all rows that don't have a regular merB
merAB_R <- merAB_R %>%
  filter(merB.copies > 0)

merB_R <- merB_R %>%
  filter(merB.copies > 0)


# creating a function that will remove all merB like acession numbers
clean_merB_IMG <- function(df) {
  
  merB_cols <- paste0("merB.IMG.gene.ID.", 1:4)
  
  df %>%
    mutate(across(
      all_of(merB_cols),
      ~ ifelse(grepl("^[0-9]+$", .x), .x, NA)
    ))
}

merB_R <- clean_merB_IMG(merB_R)
merAB_R <- clean_merB_IMG(merAB_R)

# Extractiong columns to tsv ----------------------------------------------

# creating a function that will extract each of the img id columns in a separate file

export_merB_IDs_tsv <- function(df, cols = 1:4, prefix = "Gene_ID") {
  
  # Construct the column names based on 1:4
  merB_cols <- paste0("merB.IMG.gene.ID.", cols)
  
  # Loop over columns
  lapply(seq_along(merB_cols), function(i) {
    col_name <- merB_cols[i]
    
    # Extract column as single-column data frame
    tmp_df <- df[col_name]
    colnames(tmp_df) <- "Gene ID"
    
    # Remove NA rows
    tmp_df <- tmp_df[!is.na(tmp_df$`Gene ID`), , drop = FALSE]
    
    # Create TSV file name
    tsv_file <- paste0(prefix, "_", i, ".tsv")
    
    # Write TSV
    write.table(tmp_df, tsv_file, sep = "\t", row.names = FALSE, quote = FALSE)
  })
}

export_merB_IDs_tsv(merB_R, cols = 1:4, prefix = "Gene_ID_B")
export_merB_IDs_tsv(merAB_R, cols = 1:4, prefix = "Gene_ID_AB")


# Renaming the sequences for easy identification --------------------------


reheader_mer_fasta <- function(columns = 1:4) {
  
  lapply(columns, function(i) {
    
    ## ---------- MerB ----------
    merB_file <- paste0("IMG output/MerB_column_", i, ".faa")
    
    if (file.exists(merB_file)) {
      
      seqs <- readAAStringSet(merB_file)
      
      df <- data.frame(
        id = sub("^([^ ]+).*", "\\1", names(seqs)),
        description = sub("^[^ ]+ ?", "", names(seqs)),
        sequence = as.character(seqs),
        stringsAsFactors = FALSE
      )
      
      headers <- paste0(">(", i, ")", df$id, " ", df$description)
      
      
      out_seqs <- AAStringSet(df$sequence)
      names(out_seqs) <- headers
      
      writeXStringSet(out_seqs, paste0("MerB_col_", i, ".faa"))
    }
    
    ## ---------- MerAB ----------
    merAB_file <- paste0("IMG output/MerAB_column_", i, ".faa")
    
    if (file.exists(merAB_file)) {
      
      seqs <- readAAStringSet(merAB_file)
      
      df <- data.frame(
        id = sub("^([^ ]+).*", "\\1", names(seqs)),
        description = sub("^[^ ]+ ?", "", names(seqs)),
        sequence = as.character(seqs),
        stringsAsFactors = FALSE
      )
      
      headers <- paste0("**(", i, ")", df$id, " ", df$description)
      
      out_seqs <- AAStringSet(df$sequence)
      names(out_seqs) <- headers
      
      writeXStringSet(out_seqs, paste0("MerAB_col_", i, ".faa"))
    }
    
  })
}

reheader_mer_fasta()


# Extracting genome ids to determine if the organisms are aerobes  --------

# For orphaned merB
merBIMGid <- merB_R["IMG.Genome"]
colnames(merBIMGid) <- "taxon_oid"  # new column name


# Export as tab-delimited file
write.table(merBIMGid, 
            "Genome ID.tsv", 
            sep = "\t",       # tab delimiter
            row.names = FALSE, 
            quote = FALSE)    # optional: prevents quotes around text


# For coupled merB
merBIMGid <- merAB_R["IMG.Genome"]
colnames(merBIMGid) <- "taxon_oid"  # new column name


# Export as tab-delimited file
write.table(merBIMGid, 
            "Genome ID_merAB.tsv", 
            sep = "\t",       # tab delimiter
            row.names = FALSE, 
            quote = FALSE)    # optional: prevents quotes around text


# Combining the metabolism database with the original merB database --------

merB_metabolism <- read.csv("Christakis CSV/Metabolism/MerB_Metabolisms.csv", stringsAsFactors = FALSE)
merAB_metabolism <- read.csv("Christakis CSV/Metabolism/MerAB_Metabolisms.csv", stringsAsFactors = FALSE)

# Joining the two dataframes
merB_R <- merB_R%>%
  left_join(merB_metabolism, 
            by = c("IMG.Genome" = "IMG.Genome.ID"))

merAB_R <- merAB_R%>%
  left_join(merAB_metabolism, 
            by = c("IMG.Genome" = "IMG.Genome.ID"))
names(merB_R)

# Checking the proportions of metabolisms and visualizing
table(merB_R$Oxygen.Requirement)
table(merAB_R$Oxygen.Requirement)


# merB_R
merB_counts <- data.frame(
  Oxygen = c("Aerobe", "Anaerobe", "Facultative", "Obligate anaerobe"),
  Count = c(19, 189, 9, 14)
) %>%
  mutate(
    Percent = round(100 * Count / sum(Count), 1),
    LegendLabel = paste0(Oxygen, " (", Percent, "%)")
  )

# merAB_R
merAB_counts <- data.frame(
  Oxygen = c("Aerobe", "Anaerobe", "Facultative", "Facultative anaerobe", "Microaerophilic", "Obligate aerobe"),
  Count = c(43, 4, 38, 2, 2, 2)
) %>%
  mutate(
    Percent = round(100 * Count / sum(Count), 1),
    LegendLabel = paste0(Oxygen, " (", Percent, "%)")
  )


# MerB
ggplot(merB_counts, aes(x = "", y = Count, fill = LegendLabel)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y") +
  labs(
    title = "Metabolism type Distribution of Orphaned merB",
    fill = "Metabolism type"
  ) +
  theme_void()

# MerAB
ggplot(merAB_counts, aes(x = "", y = Count, fill = LegendLabel)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y") +
  labs(
    title = "Metabolism type Distribution of Coupled merB",
    fill = "Metabolism type"
  ) +
  theme_void()



# House keeping on the new dataframe --------------------------------------

# Replacing all the empty spaced with NA
merB_R[merB_R == ""] <- NA
merAB_R[merAB_R == ""] <- NA

# Checking if there are identical columns in the dataframe

identical(merB_R$Genome.Name...Sample.Name.x, merB_R$Genome.Name...Sample.Name.y)
identical(merAB_R$Genome.Name...Sample.Name.x, merAB_R$Genome.Name...Sample.Name.y)
# There are some different rows

# Checking which rows are different
merB_R[
  merB_R$`Genome.Name...Sample.Name.x` != 
    merB_R$`Genome.Name...Sample.Name.y`,
  c("IMG.Genome",
    "Genome.Name...Sample.Name.x",
    "Genome.Name...Sample.Name.y")
]

merAB_R[
  merAB_R$`Genome.Name...Sample.Name.x` != 
    merAB_R$`Genome.Name...Sample.Name.y`,
  c("IMG.Genome",
    "Genome.Name...Sample.Name.x",
    "Genome.Name...Sample.Name.y")
]


# Creating a new dataframe with only the known metabolisms
merB_known_metabolism <- merB_R %>%
  filter(!is.na(Oxygen.Requirement))


