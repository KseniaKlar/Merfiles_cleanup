# Ksenia Klar
# January 30th 2026
# In this script I will attempt to filter merABs from Christakis et. al.
# Expanded Diversity and Phylogeny of mer Genes Broadens Mercury Resistance Paradigms and Reveals an Origin for MerA Among Thermophilic Archaea

# clearing the environment
rm(list=ls())

# loading the libraries
library(tidyverse)
library(dplyr)
library(dslabs)
library(Biostrings)
library(ggplot2)

# The dataset
merAB_R <- read.csv("Christakis CSV/merAB_R.csv", stringsAsFactors = FALSE)

# Getting to know the dataset -------------------------------------------------

# Finding out the names of the columns
names(merAB_R)

# Finding out the contents of the columns
unique(merAB_R$Domain)
unique(merAB_R$Genome.Type)
unique(merAB_R$Content.in.mer.genes)
unique(merAB_R$merB.copies)
unique(merAB_R$merB.comment)


# Removing useless/empty columns

merAB_R$merB.IMG.gene.ID.5 <- NULL
merAB_R$merB.IMG.gene.ID.6 <- NULL
merAB_R$merB.IMG.gene.ID.7 <- NULL
merAB_R$merB.IMG.gene.ID.8 <- NULL
merAB_R$merB.IMG.gene.ID.9.12 <- NULL
merAB_R$merA.IMG.gene.ID.6 <- NULL
merAB_R$merA.IMG.gene.ID.7 <- NULL
merAB_R$merA.IMG.gene.ID.8 <- NULL
merAB_R$has_merA <- NULL
merAB_R$has_merB <- NULL


# Separating by domains -------------------------------------


# Creating levels in the content in mer genes column
merAB_R$Domain <- factor(
  merAB_R$Domain,
  levels = c(
    "Bacteria",
    "Archaea",
    "Plasmid:Bacteria"
  )
)

# Seeing how many of each level exist
table(merAB_R$Domain)


# Separating merB, merB like and both -------------------------------------
unique(merAB_R$Content.in.mer.genes)

# Creating levels in the content in mer genes column

merAB_R$Content.in.mer.genes <- factor(
  merAB_R$Content.in.mer.genes,
  levels = c(
    "merA & merB-like",
    "both mer & merB-like",
    "both mer"
  )
)

# Seeing how many of each level exist
table(merAB_R$Content.in.mer.genes)

# sorting merBs from merBlikes
merAB_R$merB_like <- (merAB_R$merB.like.copies > 0)

table(merAB_R$merB_like)

# removing merB-likes
merAB_R_filtered <- merAB_R[!merAB_R$merB_like, ]



# Visualization -----------------------------------------------------------


# creating a pie chart  with the different phylum in merB_regular

# Create the dataframe with counts
phylum_df_AB <- as.data.frame(table(merAB_R_filtered$Phylum))
colnames(phylum_df_AB) <- c("Phylum", "Count")

# Remove empty phyla
phylum_df_AB <- phylum_df_AB[phylum_df_AB$Phylum != "", ]

# Calculate percentages
phylum_df_AB %>%
  mutate(Percent = round(100 * Count / sum(Count), 1),
         label = paste0(Phylum, " (", Percent, "%)"))  # Legend label

# Reorder Phylum by count (optional, largest first)
phylum_df_AB$Phylum <- factor(phylum_df_AB$Phylum, levels = phylum_df_AB$Phylum[order(phylum_df_AB$Count, decreasing = TRUE)])

# Plot pie chart with percentages in legend
ggplot(phylum_df_AB, aes(x = "", y = Count, fill = label)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y") +
  labs(
    title = "Distribution of regular merB across phyla",
    fill = "Phylum"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )


# Extractiong columns to csv ----------------------------------------------

rm(merBIMGid_column)
# Save the merb.IMG.id column
merBIMGid_column <- merB_regular["merB.IMG.gene.ID.1"]  # or merB_regular$Phylum for a vector
colnames(merBIMGid_column) <- "Gene ID"  # new column name

# Write to CSV
write.csv(merBIMGid_column, "Gene ID.csv", row.names = FALSE)


# Export as tab-delimited file
write.table(merBIMGid_column, 
            "Gene ID.tsv", 
            sep = "\t",       # tab delimiter
            row.names = FALSE, 
            quote = FALSE)    # optional: prevents quotes around text

# Finding names of organisms from acession code ---------------------------

# To get a whole classification:
Organism <- function(x) {
  p <- merB_regular$Phylum[ merB_regular$merB.IMG.gene.ID.1 == x ]
  c <- merB_regular$Class[ merB_regular$merB.IMG.gene.ID.1 == x ]
  o <- merB_regular$Order[ merB_regular$merB.IMG.gene.ID.1 == x ]
  f <- merB_regular$Family[ merB_regular$merB.IMG.gene.ID.1 == x ]
  g <- merB_regular$Genus[ merB_regular$merB.IMG.gene.ID.1 == x ]
  s <- merB_regular$Species[ merB_regular$merB.IMG.gene.ID.1 == x ]
  gs <- merB_regular$Genome.Name...Sample.Name[ merB_regular$merB.IMG.gene.ID.1 == x ]
  print(c(Phylum = p,
          Class  = c,
          Order  = o,
          Family = f,
          Genus  = g,
          Species = s,
          Sample = gs))
}

Organism(2869835165)

# To get the genome and sample names
Genome_sample <- function(x) {
  gs <- merB_regular$Genome.Name...Sample.Name[ merB_regular$merB.IMG.gene.ID.1 == x ]
  print("The Genome name and Sample name are:")
  print(gs)
}

Genome_sample(2869835165)
