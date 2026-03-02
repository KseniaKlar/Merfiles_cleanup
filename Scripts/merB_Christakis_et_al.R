# Ksenia Klar
# January 28th 2026
# In this script I will attempt to filter merBs from Christakis et. al.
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
merB_R <- read.csv("Christakis CSV/merB_R.csv", stringsAsFactors = FALSE)


# Cleaning up the dataset -------------------------------------------------

# Finding out the names of the columns
names(merB_R)

# Finding out the contents of the columns
unique(merB_R$Domain)
unique(merB_R$Genome.Type)
unique(merB_R$Content.in.mer.genes)
unique(merB_R$merB.copies)
unique(merB_R$merB.comment)

# Removing empty/useless columns
merB_R$merB.IMG.gene.ID.5 <- NULL
merB_R$merB.IMG.gene.ID.6 <- NULL
merB_R$merB.IMG.gene.ID.7 <- NULL
merB_R$merB.IMG.gene.ID.8 <- NULL
merB_R$merB.IMG.gene.ID.9.12 <- NULL
merB_R$merA_copies <- NULL
merB_R$merA.comment <- NULL
merB_R$merA.IMG.gene.ID.1 <- NULL
merB_R$merA.IMG.gene.ID.2 <- NULL
merB_R$merA.IMG.gene.ID.3 <- NULL
merB_R$merA.IMG.gene.ID.4 <- NULL
merB_R$merA.IMG.gene.ID.5 <- NULL
merB_R$merA.IMG.gene.ID.6 <- NULL
merB_R$merA.IMG.gene.ID.7 <- NULL
merB_R$merA.IMG.gene.ID.8 <- NULL

# Separating by domains -------------------------------------


# Creating levels in the content in mer genes column
merB_R$Domain <- factor(
  merB_R$Domain,
  levels = c(
    "Bacteria",
    "Archaea",
    "Plasmid:Bacteria"
  )
)

# Seeing how many of each level exist
table(merB_R$Domain)


# Separating merB, merB like and both -------------------------------------

# Creating levels in the content in mer genes column
merB_R$Content.in.mer.genes <- factor(
  merB_R$Content.in.mer.genes,
  levels = c(
    "merB only",
    "merB & merB-like",
    "merB-like only"
  )
)

# Seeing how many of each level exist
table(merB_R$Content.in.mer.genes)


# Removing the 117alt variants --------------------------------------------

# making the types clear aka adding a word to the empty cells
merB_R$merB.comment[is.na(merB_R$merB.comment)] <- "regular"

# facilitating the names for factoring
merB_R$merB.comment[merB_R$merB.comment == "117alt variant only"] <- "117alt"
merB_R$merB.comment[merB_R$merB.comment == "regular with 117alt variant"] <- "regular + 117alt"
merB_R$merB.comment[merB_R$merB.comment == "regular with 99Ser variant"] <- "regular + 99Ser"


# Creating levels in the merB comment column
merB_R$merB.comment <- factor(
  merB_R$merB.comment,
  levels = c(
    "regular",
    "regular + 99Ser",
    "regular + 117alt",
    "117alt"
  )
)

table(merB_R$merB.comment)



# Creating a dataset with just regular merB -------------------------------

merB_regular <- merB_R %>%
  dplyr::filter(merB.comment == "regular")

# creating a pie chart  with the different phylum in merB_regular

# Create the dataframe with counts
phylum_df <- as.data.frame(table(merB_regular$Phylum))
colnames(phylum_df) <- c("Phylum", "Count")

# Remove empty phyla
phylum_df <- phylum_df[phylum_df$Phylum != "", ]

# Calculate percentages
phylum_df <- phylum_df %>%
  mutate(Percent = round(100 * Count / sum(Count), 1),
         Label = paste0(Phylum, " (", Percent, "%)"))  # Legend label

# Reorder Phylum by count (optional, largest first)
phylum_df$Phylum <- factor(phylum_df$Phylum, levels = phylum_df$Phylum[order(phylum_df$Count, decreasing = TRUE)])

# Plot pie chart with percentages in legend
ggplot(phylum_df, aes(x = "", y = Count, fill = Label)) +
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

unique(merB_regular$Class)


with(
  merB_regular[merB_regular$Phylum == "Firmicutes", ],
  print(paste(merB.IMG.gene.ID.1, Species, sep = " — "))
)

