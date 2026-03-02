# Ksenia Klar
# January 23rd 2026
# In this script i will atempt to remove all of the merB sequenes that also have a merA

# clearing the environment
rm(list=ls())

# loading the libraries
library(tidyverse)
library(dplyr)
library(dslabs)
library(Biostrings)



# Testing some stuff ------------------------------------------------------

intersect(
  merB_clostridia$Entry,
  merA_clostridia$Entry
)

# Creating a list of merB only organisms ----------------------------------


# Read CSV files
merB_clostridia <- read.csv("merB_clostridia.csv", stringsAsFactors = FALSE)
merA_clostridia <- read.csv("merA_clostridia.csv", stringsAsFactors = FALSE)

# Take a quick look
head(merB_clostridia)
head(merA_clostridia)

# Creating a new dataframe with merB only organisms
merB_clostridia_orphaned <- merB_clostridia[ !(merB_clostridia$Organism %in% merA_clostridia$Organism), ]

# Create a csv file with the new dataframe
write.csv(merB_clostridia_orphaned, "merB_clostridia_orphaned.csv", row.names = FALSE)


# Filtering the fasta file ------------------------------------------------

# 1. Read master FASTA
all_fasta_clostridia <- readAAStringSet("merB_clostridia.fasta")

# 2. Read filtered CSV
filtered_csv_clostridia <- read.csv("merB_clostridia_orphaned.csv", stringsAsFactors = FALSE)

# 3. Make list of organisms to keep
organisms_to_keep_clostridia <- tolower(trimws(filtered_csv_clostridia$Organism))

# 4. Function to check if any organism matches header
keep_clostridia <- sapply(names(all_fasta_clostridia), function(h) {
  any(sapply(organisms_to_keep_clostridia, function(org) grepl(org, tolower(h), fixed = TRUE)))
})

# 5. Filter FASTA
selected_fasta_clostridia <- all_fasta_clostridia[keep_clostridia]

# 6. Save filtered FASTA
writeXStringSet(selected_fasta_clostridia, "merB_orphaned_sequences_clostridia.fasta")

# 7. Summary
cat("Total sequences in master FASTA:", length(all_fasta_clostridia), "\n")
cat("Sequences kept:", length(selected_fasta_clostridia), "\n")


# Finding names of organisms from acession code ---------------------------

merB_orphaned$Organism[ merB_orphaned$Entry.Name == "A0AAU0UK83_9FIRM" ]
#  Metallumcola ferriviriculae, a iron reducing bacteria

merB_orphaned$Organism[ merB_orphaned$Entry.Name == "A0AAU0UK83_9FIRM" ]
#  Metallumcola ferriviriculae, a iron reducing bacteria

# Redoing it but with larger search ---------------------------------------

# Creating a list of merB only organisms ----------------------------------


# Read CSV files
merB_bacillota <- read.csv("merB_bacillota.csv", stringsAsFactors = FALSE)
merA_bacillota <- read.csv("merA_bacillota.csv", stringsAsFactors = FALSE)

# Take a quick look
head(merB_bacillota)
head(merA_bacillota)

# Creating a new dataframe with merB only organisms
merB_bacillota_orphaned <- merB_bacillota[ !(merB_bacillota$Organism %in% merA_bacillota$Organism), ]

# Create a csv file with the new dataframe
write.csv(merB_bacillota_orphaned, "merB_bacillota_orphaned.csv", row.names = FALSE)


# Filtering the fasta file ------------------------------------------------

# 1. Read master FASTA
all_fasta <- readAAStringSet("merB_bacillota.fasta")

# 2. Read filtered CSV
filtered_csv_bacillota <- read.csv("merB_bacillota_orphaned.csv", stringsAsFactors = FALSE)

# 3. Make list of organisms to keep
organisms_to_keep_bacillota <- tolower(trimws(filtered_csv_bacillota$Organism))

# 4. Function to check if any organism matches header
keep_bacillota <- sapply(names(all_fasta), function(h) {
  any(sapply(organisms_to_keep_bacillota, function(org) grepl(org, tolower(h), fixed = TRUE)))
})

# 5. Filter FASTA
selected_fasta_bacillota <- all_fasta[keep_bacillota]

# 6. Save filtered FASTA
writeXStringSet(selected_fasta, "merB_bacillota_orphaned_sequences.fasta")

# 7. Summary
cat("Total sequences in master FASTA:", length(all_fasta), "\n")
cat("Sequences kept:", length(selected_fasta), "\n")


# Finding names of organisms from acession code ---------------------------

merB_orphaned$Organism[ merB_orphaned$Entry.Name == "A0AAU0UK83_9FIRM" ]
#  Metallumcola ferriviriculae, an iron reducing bacteria

merB_orphaned$Organism[ merB_orphaned$Entry.Name == "Q9WWL2_BACSR" ]
#  Bacillus sp. (strain RC607)

merB_orphaned$Organism[ merB_orphaned$Entry.Name == "Q7DJP9_CLOBU" ]
tr|Q7DJP9|Q7DJP9_CLOBU

