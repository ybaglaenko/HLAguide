# This R script downloads the fasta from IGMT of all available sequences and creates a consensus sequences for all 4 digits alleles
# 4 digit alleles are reported in the literature and thus most likely to want to be targeted. 

# Load libraries and dependencies -- keep this to a minimal and note what each is used for with proper citations added at the very bottom of this notebook
library(tidyverse) # for ease of use
library(Biostrings) # for reading in fasta files
library(DECIPHER) # for alignment and consensus sequences if needed

library(Biostrings)
library(tidyverse)

# ---------- Constants ----------
valid_genes <- c("A", "B", "C", "E", "F", "G", 
                 "DPA1", "DPA2", "DPB1", "DPB2",
                 "DQA1", "DQA2", "DQB1", "DQB2",
                 "DRB1", "DRB3", "DRB4", "DRB5", "DRA")

# ---------- Helper Function ----------
process_hla_fasta <- function(filepath, valid_genes) {
  fasta <- tryCatch({
    readDNAStringSet(filepath)
  }, error = function(e) {
    stop("Error reading file: ", filepath, "\n", e$message)
  })
  
  info <- tibble(
    name = names(fasta),
    index = seq_along(fasta),
    hla_code = sub(".*(HLA:HLA\\d+).*", "\\1", names(fasta)),
    allele_full = sub(".*?([A-Z0-9]+\\*\\d+:\\d+(?::\\d+)*[A-Z]?).*", "\\1", names(fasta), perl = TRUE)
  ) %>%
    mutate(
      allele_4digit = sub("^([A-Z0-9]+\\*\\d+:[0-9A-Z]+).*", "\\1", allele_full),
      gene = sub("^([A-Z0-9]+)\\*.*", "\\1", allele_full)
    ) %>%
    filter(gene %in% valid_genes) %>%
    group_by(allele_4digit) %>%
    slice_min(hla_code, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(hla_code = sub("HLA:", "", hla_code))
  
  list(df = info, fasta = fasta)
}

# ---------- Downloads ----------
download_if_needed <- function(url, destfile) {
  if (!file.exists(destfile)) {
    message("Downloading: ", destfile)
    tryCatch({
      download.file(url, destfile, mode = "wb")
    }, error = function(e) {
      stop("Download failed for ", destfile, ": ", e$message)
    })
  } else {
    message("File already exists: ", destfile)
  }
}

# ---------- Main Script ----------
# Download files
download_if_needed("ftp://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla_gen.fasta", "hla_gen.fasta")
download_if_needed("ftp://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla_nuc.fasta", "hla_nuc.fasta")

# Process both FASTA files
gen_result <- process_hla_fasta("hla_gen.fasta", valid_genes)
nuc_result <- process_hla_fasta("hla_nuc.fasta", valid_genes)

# Export metadata
write_csv(gen_result$df, "HLA_8_to_4_mapping_gen.csv")
write_csv(nuc_result$df, "HLA_8_to_4_mapping_nuc.csv")

# Identify 4-digit alleles not covered by genotyping
only_in_nuc <- anti_join(nuc_result$df, gen_result$df, by = "allele_full")

# Extract sequences
fasta_gen_filtered <- gen_result$fasta[gen_result$df$name]
fasta_nuc_filtered <- nuc_result$fasta[only_in_nuc$name]

# Combine and rename
fasta_combined <- c(fasta_gen_filtered, fasta_nuc_filtered)
names(fasta_combined) <- c(gen_result$df$allele_4digit, only_in_nuc$allele_4digit)

# Write final consensus FASTA
writeXStringSet(fasta_combined, "HLAguide_4_digit_consensus.fasta")
message("Final FASTA written to HLAguide_4_digit_consensus.fasta")


