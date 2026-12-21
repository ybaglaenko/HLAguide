suppressMessages({
# Load libraries and dependencies -- keep this to a minimal and note what each is used for with proper citations added at the very bottom of this notebook
library(tidyverse) # for ease of use
library(Biostrings) # for reading in fasta files
library(DECIPHER) # for alignment and consensus sequences if needed
library(hlabud) # for pulling frequency tables
library(magrittr) ## %<>% functionality
library(ggrepel) ## labeling on plots
library(gridExtra)
library(readr)
source("..//SPLICER/helpers.R") ## pull out the helper functions you actually use

    })

#  --- HLA to target ---
valid_genes <- c("A", "B", "C", "E", "F", "G", 
                 "DPA1", "DPA2", "DPB1", "DPB2",
                 "DQA1", "DQA2", "DQB1", "DQB2",
                 "DRB1", "DRB3", "DRB4", "DRB5", "DRA")


# --- Load common tables --- 
suppressMessages({
#Load HLAfreq - can probably save this as a csv for faster loading. 
HLA_freq <- hlabud::hla_frequencies() 
selected_info <- read_csv("HLAguide_data/HLA_8_to_4_mapping_nuc.csv") # read 4 to 8 conversion --- warning! for some splice guide designs this will be impossible. 

# Load in weight data for SPLICER - can possibly entirely drop this and instead rely on FORECAST or BEHIVE
cbe_motif_weights = read_tsv("HLAguide_data/cbe_motif_weights.tsv")
abe_motif_weights = read_tsv("HLAguide_data/abe_motif_weights.tsv")
cbe_position_weights = read_tsv("HLAguide_data/cbe_position_weights.tsv")
abe_position_weights = read_tsv("HLAguide_data/abe_position_weights.tsv")
    })

#### Function for pulling allele info.
pull_json_allele <- function(ablate_yes, family, population_input, HLAallele_4) {
  suppressMessages({

    # Construct query
    HLAallele_query <- if (ablate_yes %in% c("ablate", "cas12a")) {
      paste0("^", family, "\\*", HLAallele_4)
    } else {
      HLAallele_original <- paste0(family, "*", HLAallele_4)

      # Filter population-specific data
       Population_table <- HLA_freq %>%
        filter(grepl(population_input, population), 
               n > 1000, 
               group == "hla", 
               gene == family) %>%
        group_by(allele) %>%
        add_count(name = "nn") %>%
        filter(nn > 1) %>%
        dplyr::summarise(average = mean(alleles_over_2n), .groups = "drop") %>%
        arrange(desc(average))

      if (nrow(Population_table) < 2) stop("Not enough allele data in population table.")

      # Choose top allele that differs from the input
      replacement_allele <- if (HLAallele_original == Population_table$allele[1]) {
        Population_table$allele[2]
      } else {
        Population_table$allele[1]
      }

      paste0("^", family, "\\*", gsub(paste0(family, "\\*"), "", replacement_allele))
    }

    # Match in selected_info
    matching_alleles <- grep(HLAallele_query, selected_info$allele_4digit)

    if (length(matching_alleles) == 0) stop("No matching allele found in selected_info.")

    hit <- selected_info$hla_code[matching_alleles[1]]
    url <- paste0("https://www.ebi.ac.uk/cgi-bin/ipd/api/allele/", hit)

    # Fetch JSON safely
    json_allele <- tryCatch({
      jsonlite::fromJSON(url)
    }, error = function(e) {
      warning("Failed to fetch allele data: ", conditionMessage(e))
      return(NULL)
    })

    return(json_allele)
  })
}


### --- Calculating guides for target splicing or early stop codons --- 
### Consider removing all splicer ranking. It's redundant here? Keep for now for ranking purposes. 

runHLAguide <- function (
    json_allele,
    ablate_yes,
    pam = "NGN", # desired PAM
    guide_length = 20, # desired guide length
    population_input="USA",
    min_editing_window=3,
    max_editing_window=10,
    logistic_adjust = 1, # part of SPLICER ranking
    flank_length = 20,  #desired flanking length
    downstream_gene_seq = 20,
    cbe = "BE4", 
    abe = "ABE7.10"){

    
suppressMessages({
if (ablate_yes %in% c("ablate", "preserve")) {

    # Establish PAM information
pam.char = pam
pam.DNAString = pam %>% DNAString()
pam_length = nchar(pam.char)

# Establish guide information
guide.DNAString = rep("N", guide_length) %>%
  paste0(., collapse = "") %>%
  paste0(., pam.char) %>%
  DNAString()

#Process gene coordinates
gene_coordinates <- json_allele$feature$genomic # features extracted from alignment
gene_sequence <- json_allele$sequence$genomic # genomic sequene of the consensus sequence
    
    
    
    # Starting with the JSON file. 
gene_coordinates %<>% # remove UTR regions 
    select(-partial) %>% 
    mutate(gene_coordinates, "end" = start + length) %>% #add end
    filter(type == "exon") # remove intron annotations#remove partial flag (this may be important later)

#Add relative position ### is this required or wanted?
gene_coordinates %<>% mutate(length = end - start) %>%
    mutate(sd_position = cumsum(length)/sum(length)) %>%
    mutate(sa_position = (cumsum(length)-length)/sum(length))

#Add gene coordinates to extract splicing sites for targeting
gene_coordinates %<>%
    mutate(sa_seq_coordinates = start - (flank_length + pam_length)) %>%
    mutate(sd_seq_coordinates = end - (flank_length + pam_length))

#Extract sequences for splicing calculations
gene_coordinates %<>%
  mutate(sa_seq = mapply(FUN = substr,
                         x = as.character(gene_sequence),
                         start = start - flank_length - pam_length,
                         stop = start + flank_length + pam_length
  )
  ) %>%
  mutate(sd_seq = mapply(FUN = substr,
                         x = as.character(gene_sequence),
                         start = end - flank_length - pam_length,
                         stop = end + flank_length + pam_length
  )
  ) %>%
  mutate(acceptor = mapply(FUN = substr,
                           x = sa_seq,
                           start = flank_length - 4 + pam_length,
                           stop = flank_length  + 5 + pam_length)) %>%
  mutate(donor = mapply(FUN = substr,
                        x = sd_seq,
                        start = flank_length  + pam_length - 3,
                        stop = flank_length  + 5 + pam_length))

gene_coordinates %<>% dplyr::rename(exon = number) %>% mutate(exon = as.integer(exon)) # fix naming


##### Guide selection from this table. 
cbe_splice_acceptors = gene_coordinates %>%
  .$sa_seq %>%
  DNAStringSet %>%
  reverseComplement %>%
  matchPatterns(pattern = guide.DNAString, subject = ., fixed = FALSE)

abe_splice_acceptors = gene_coordinates %>%
  .$sa_seq %>%
  DNAStringSet %>%
  matchPatterns(pattern = guide.DNAString, subject = ., fixed = FALSE)

# CBE and ABE splice donor guides look the same, they are just scored differently
splice_donors = gene_coordinates %>%
  .$sd_seq %>%
  DNAStringSet %>%
  reverseComplement %>%
  matchPatterns(pattern = guide.DNAString, subject = ., fixed = FALSE)

# all unscored guides are in antisense orientation
unscored_cbe_splice_acceptors = cbe_splice_acceptors %>%
  extractGuide(., 1:length(.)) %>%
  unlist() %>%
  as.vector()

unscored_abe_splice_acceptors = abe_splice_acceptors %>%
  extractGuide(., 1:length(.)) %>%
  unlist() %>%
  as.vector()

unscored_splice_donors = splice_donors %>%
  extractGuide(., 1:length(.)) %>%
  unlist() %>%
  as.vector()

cbe_splice_acceptors_positions = cbe_splice_acceptors %>% extractGuideStart(., exon = 1:length(.)) %>% unlist() %>% as.vector
abe_splice_acceptors_positions = abe_splice_acceptors %>% extractGuideStart(., exon = 1:length(.)) %>% unlist() %>% as.vector
splice_donors_positions = splice_donors %>% extractGuideStart(., exon = 1:length(.)) %>% unlist() %>% as.vector

exon_number = nrow(gene_coordinates)

cbe_splice_acceptor_guides = tibble(guide = unscored_cbe_splice_acceptors,
                                    guide_position = cbe_splice_acceptors_positions,
                                    splice_site = "acceptor",
                                    enzyme = "CBE",
                                    exon = sapply(cbe_splice_acceptors, length) %>% rep(c(1:exon_number), times = .))

abe_splice_acceptor_guides = tibble(guide = unscored_abe_splice_acceptors,
                                    guide_position = abe_splice_acceptors_positions,
                                    splice_site = "acceptor",
                                    enzyme = "ABE",
                                    exon = sapply(abe_splice_acceptors, length) %>% rep(c(1:exon_number), times = .))

cbe_and_abe_splice_acceptor_guides = tibble(guide = unscored_splice_donors,
                                            guide_position = splice_donors_positions,
                                            splice_site = "donor",
                                            enzyme = "CBE and ABE",
                                            exon = sapply(splice_donors, length) %>% rep(c(1:exon_number), times = .))

SPLICER_guides = bind_rows(cbe_splice_acceptor_guides,
                   abe_splice_acceptor_guides,
                   cbe_and_abe_splice_acceptor_guides
)


### RANK these guides

SPLICE_guides <- if(nrow(SPLICER_guides) > 0) { 
  
  guides = gene_coordinates %>% 
    dplyr::select(exon, acceptor, donor) %>% 
    tidyr::gather(exon) %>%
    mutate(splice_site = exon, exon = rep(1:exon_number, times = 2)) %>%
    set_names(c("exon","splice_site","motif")) %>%
    bind_cols(.,
              (gene_coordinates %>% 
                 dplyr::select(exon, sa_position, sd_position) %>% 
                 tidyr::gather(exon) %>% 
                 mutate(exon = {ifelse(exon == "sa_position", "acceptor", "donor")}) %>%
                 mutate(splice_site = exon, exon = rep(1:exon_number, times = 2)) %>%
                 set_names(c("exon","disruption_position", "splice_site")) %>%
                 dplyr::select(disruption_position)
              )
    ) %>%
    set_names(c("exon","motif","splice_site","disruption_position")) %>%
    inner_join(SPLICER_guides, .) %>%
    
    # Remove guides that target the nonsensical exon 1 splice acceptor
    filter(!(exon == 1 & splice_site == "acceptor")) %>%
    # Remove guides that target the nonsensical last exon splice donor
    filter(!(exon == exon_number & splice_site == "donor")) %>%

    #define positions (there is an error here)
    mutate(pam = stringr::str_sub(guide, -pam_length, -1)) %>%
    mutate(protospacer = stringr::str_sub(guide, 1, guide_length)) %>%
    mutate(cbe_position = {ifelse(splice_site == "acceptor",
                                  (guide_length + 3 + pam_length - guide_position),
                                  (guide_length + 1 + pam_length - guide_position)
    )}) %>%
    mutate(abe_position = guide_length + pam_length - guide_position) %>%
    mutate(abe_position = {ifelse(abe_position > 0, abe_position, abe_position-1)}, 
           cbe_position = {ifelse(abe_position > 0, cbe_position, cbe_position-1)}) %>%

    #fix error in position of ABE and CBE
    mutate(abe_position = ifelse(enzyme == "CBE and ABE", abe_position + 1, abe_position)) %>% 
    mutate(cbe_position = ifelse(enzyme == "CBE and ABE", cbe_position + 1, cbe_position)) %>%

    # extract the pentanucleotide motif for each guide
    # IF the guide is an ABE SA guide, THEN leave as is, ELSE reverse complement
    mutate(target_motif = {ifelse(enzyme == "ABE" & splice_site == "acceptor", motif, revcom(motif))}) %>%
    # Extract the pentanucleotide for each target base
    mutate(cbe_motif = {ifelse(splice_site ==  "donor",
                               substr(target_motif, 2, 8),
                               substr(target_motif, 3, 9))},
           abe_motif = substr(target_motif, 1, 7)
    ) %>%
    
    # join the sa_seq and sd_seq for 
    inner_join(., gene_coordinates %>% dplyr::select(exon, sa_seq, sd_seq)) %>%
    
    # mutate the sa and sd seq to be in the proper orientation
    mutate(sa_seq = {ifelse(enzyme == "ABE" & splice_site == "acceptor", sa_seq, revcom(sa_seq))}) %>%
    mutate(sd_seq = revcom(sd_seq)) %>%
    
  # score guides
    join(., cbe_motif_weights) %>%
    join(., abe_motif_weights) %>%
    join(., cbe_position_weights) %>%
    join(., abe_position_weights) %>%
    tibble() %>%
    # dplyr::rowwise() %>% 
    mutate(cbe_score = probability(cbe_motif_weight + cbe_position_weight - logistic_adjust)) %>%
    mutate(abe_score = probability(abe_motif_weight + abe_position_weight - logistic_adjust)) %>% 
    
    # Exon, Splice-site, Protospacer, PAM, Enzyme,
    # CBE position, CBE motif, CBE Efficiency, ABE position, ABE motif, ABE Efficiency
    # Gene ID, Transcript ID
    dplyr::select(exon, splice_site, protospacer, pam, enzyme,
                  disruption_position, cbe_position, cbe_score, abe_position, abe_score) %>%
    
    # replace nonsense values with NULL
    mutate(cbe_position = {ifelse(enzyme == "ABE", NA, cbe_position)}) %>%
    mutate(cbe_score = {ifelse(enzyme == "ABE", NA, cbe_score)}) %>%
    mutate(abe_position = {ifelse(enzyme == "CBE", NA, abe_position)}) %>%
    mutate(abe_score = {ifelse(enzyme == "CBE", NA, abe_score)}) %>%
    
    # make numbers have fewer digits
    mutate_if(is.numeric, signif, 3) %>%
    
    # add genomic coordinates to guides
    # append exon coordinate data
    inner_join(.,
               gene_coordinates %>%
                 dplyr::select(exon, start, end)
    )
  
   
} else
{
  guides = tibble(exon, splice_site, protospacer, pam, enzyme,
                  disruption_position, cbe_position, cbe_score, abe_position, abe_score
                  )
  
  
}

### iSTOPoutput code
coding_sequence <- json_allele$sequence$coding ### coding sequence for iSTOP

# Get in-frame codons (starting at position 1)
starts <- seq(1, nchar(coding_sequence) - 2, by = 3)
codons <- sapply(starts, function(pos) as.character(subseq(coding_sequence, start = pos, width = 3)))

# Find which positions are targetable to induce stop codon
cag_positions <- starts[codons %in% c("CAG","CGA","CAA","TGG")]

#repull up exon/intron table
exon_boundaries <- json_allele$feature$genomic

codon_position_table <- tibble(codon = codons[(cag_positions-1)/3 + 1], ESC_cds_position = cag_positions)

# Filter to exons only (CDS-coding)
exon_boundaries %<>% filter(type == "exon")

# Compute CDS coordinates for each exon
exon_boundaries$cds_start <- cumsum(c(1, head(exon_boundaries$length, -1)))
exon_boundaries$cds_end <- cumsum(exon_boundaries$length)

# Filter to exons only (CDS-coding)
exon_boundaries %<>% filter(type == "exon")

# Compute CDS coordinates for each exon
exon_boundaries$cds_start <- cumsum(c(1, head(exon_boundaries$length, -1)))
exon_boundaries$cds_end <- cumsum(exon_boundaries$length)

# Function to map CDS position to genomic coordinate
map_cds_to_genomic <- function(pos, exons_df) {
  for (i in 1:nrow(exons_df)) {
    if (pos >= exons_df$cds_start[i] && pos <= exons_df$cds_end[i]) {
      offset <- pos - exons_df$cds_start[i]
      return(exons_df$start[i] + offset)
    }
  }
  return(NA)
}

# Apply the function to each CDS position
genomic_coords <- sapply(cag_positions, map_cds_to_genomic, exons_df = exon_boundaries)

# Combine output
ESC_genomic <- data.frame(
  ESC_cds_position = cag_positions,
  ESC_genomic_coordinate = genomic_coords
)

#Combine Targeted Codon
ESC_genomic %<>% inner_join(codon_position_table)

#Extract sequences from genomic
ESC_genomic <- ESC_genomic %>%
  mutate(ESC_seq = mapply(FUN = substr,
                         x = as.character(gene_sequence),
                         start = ESC_genomic_coordinate - flank_length - pam_length,
                         stop = ESC_genomic_coordinate + flank_length + pam_length + 2
  ) # that puts them in positions 24-26
  ) %>%
  mutate(ESC_seq = ifelse(codon == "TGG", 
                          revcom(ESC_seq), ESC_seq) 
  ) %>% 
    mutate(strand = ifelse(codon == "TGG", "-", "+"))

### identify all guides in the region
ESC_guides  = ESC_genomic %>%
  .$ESC_seq %>%
  DNAStringSet %>%
  matchPatterns(pattern = guide.DNAString, subject = ., fixed = FALSE)

# all unscored guides are in antisense orientation
unscored_ESC_guides = ESC_guides %>%
  extractGuide(., 1:length(.)) %>%
  unlist() %>%
  as.vector()

# all unscored guides are in antisense orientation
unscored_ESC_guides = ESC_guides %>%
  extractGuide(., 1:length(.)) %>%
  unlist() %>%
  as.vector()

ESC_acceptors_positions = ESC_guides %>% extractGuideStart(., exon = 1:length(.)) %>% unlist() %>% as.vector

# calculate the number of targets
exon_number = nrow(ESC_genomic)

ESC_guides = tibble(guide = unscored_ESC_guides,
                                    guide_position = ESC_acceptors_positions,
                                    ESC_genomic_coordinate = sapply(ESC_guides, length) %>% 
                    rep(ESC_genomic$ESC_genomic_coordinate, times = .))

#Join together
ESC_guides %<>% inner_join(ESC_genomic)

# function to find distance to boundary
get_distance_to_boundary <- function(positions, structure_table) {
  # Get all boundaries (start and end of each region)
  boundaries <- unique(c(structure_table$start, structure_table$start + structure_table$length - 1))
  
  # Function to get shortest distance to any boundary
  sapply(positions, function(pos) {
    min(abs(boundaries - pos))
  })
}

# Add distance to exon/intron boundary. 50-55 rule says causes problem NMD. 
ESC_guides <- mutate(ESC_guides, distance = get_distance_to_boundary(ESC_genomic_coordinate, json_allele$feature$genomic))

#Identify targeting site. 
ESC_guides %<>% mutate(pam = stringr::str_sub(guide, -pam_length, -1)) %>%
    mutate(protospacer = stringr::str_sub(guide, 1, guide_length)) %>%
    mutate(ESC_position = guide_length + 2 + pam_length - guide_position) %>% 
    select(-guide, -ESC_seq, -guide_position)

## Combine the two outputs
SPLICE_guides %<>% dplyr::rename(
     CRISPR_target = splice_site,
    cbe_splice_position = cbe_position, 
    abe_splice_position = abe_position,
    cbe_splice_score = cbe_score,
    abe_splice_score = abe_score) %>% 
    mutate(ESC_codon = NA, ESC_distance = NA, esc_position = NA) %>% 
    select(protospacer, pam, enzyme, CRISPR_target, ESC_codon, ESC_distance, esc_position, cbe_splice_position, cbe_splice_score, abe_splice_position, abe_splice_score) 

ESC_guides %<>% dplyr::rename(
    ESC_distance = distance, 
    esc_position = ESC_position, 
    ESC_codon = codon) %>% 
    mutate(CRISPR_target = "earlystop", enzyme = "CBE", cbe_splice_position = NA, cbe_splice_score = NA, abe_splice_position = NA, abe_splice_score= NA) %>% 
    select(protospacer, pam, enzyme, CRISPR_target, ESC_codon, ESC_distance, esc_position, cbe_splice_position, cbe_splice_score, abe_splice_position, abe_splice_score)

HLAguide <- rbind(SPLICE_guides, ESC_guides) #combine

## SPLIT CBE and ABE # filter on window of editing. ## these should be inputs.  
                 
HLAguide %<>%    # to expand out the CBE or ABE option (different scoring algorithms
 separate_rows(enzyme, sep = " and ") %>% 
filter(case_when(
    enzyme == "CBE" & CRISPR_target %in% c("donor", "acceptor") & cbe_splice_position >= min_editing_window & cbe_splice_position <= max_editing_window ~ T, 
    enzyme == "ABE" & CRISPR_target %in% c("donor", "acceptor") & abe_splice_position >= min_editing_window & abe_splice_position <= max_editing_window ~ T,
    enzyme == "CBE" & CRISPR_target == "earlystop" & esc_position >= min_editing_window & esc_position <= max_editing_window ~ T

))

## Extract BE_HIVE input for later BE-HIVE intergration

# Input sequences
sequences <- unique(HLAguide$protospacer)

# Precompute revcomp once
gene_dna      <- DNAString(gene_sequence)
revcomp_gene  <- reverseComplement(gene_dna)
gene_len <- nchar(gene_sequence)

BEHIVEinput <- data.frame(
  protospacer      = character(),
  genomic_position = integer(),
  strand           = character(),
  BE_HIVE_input    = character(),
  stringsAsFactors = FALSE
)

for (seq in sequences) {
  query <- DNAString(seq)

  ## ---------- FORWARD STRAND ----------
  hits_fwd <- matchPattern(query, gene_dna)

  if (length(hits_fwd) > 0) {
    s_fwd <- start(hits_fwd)

    # Desired window: [s_fwd - 20, s_fwd + 29]
    start_fwd <- s_fwd - 20L
    end_fwd   <- s_fwd + 29L

    # Keep only windows fully inside the gene
    ok_fwd <- which(start_fwd >= 1L & end_fwd <= gene_len)

    if (length(ok_fwd) > 0) {
      start_fwd_ok <- start_fwd[ok_fwd]
      end_fwd_ok   <- end_fwd[ok_fwd]

      # Use Views for multiple windows
      views_fwd <- Views(gene_dna, start = start_fwd_ok, end = end_fwd_ok)
      windows_fwd <- as.character(views_fwd)

      BEHIVEinput <- bind_rows(
        BEHIVEinput,
        data.frame(
          protospacer      = rep(as.character(query), length(windows_fwd)),
          genomic_position = s_fwd[ok_fwd],
          strand           = "+",
          BE_HIVE_input    = windows_fwd,
          stringsAsFactors = FALSE
        )
      )
    }
  }

  ## ---------- REVERSE STRAND ----------
  hits_rev <- matchPattern(query, revcomp_gene)

  if (length(hits_rev) > 0) {
    s_rev <- start(hits_rev)

    # Desired window: [s_rev - 20, s_rev + 29]
    start_rev <- s_rev - 20L
    end_rev   <- s_rev + 29L

    # Keep only windows fully inside the gene
    ok_rev <- which(start_rev >= 1L & end_rev <= gene_len)

    if (length(ok_rev) > 0) {
      start_rev_ok <- start_rev[ok_rev]
      end_rev_ok   <- end_rev[ok_rev]

      # Again, use Views for multiple windows
      views_rev <- Views(revcomp_gene, start = start_rev_ok, end = end_rev_ok)
      windows_rev <- as.character(views_rev)

      BEHIVEinput <- bind_rows(
        BEHIVEinput,
        data.frame(
          protospacer      = rep(as.character(query), length(windows_rev)),
          genomic_position = s_rev[ok_rev],
          strand           = "-",
          BE_HIVE_input    = windows_rev,
          stringsAsFactors = FALSE
        )
      )
    }
  }
}

# Merge with guides list
HLAguide <- inner_join(BEHIVEinput, HLAguide)

## Correct negative orientation on HLAguide and positions
HLAguide %<>% mutate(genomic_position = ifelse(strand == "-", nchar(gene_sequence)- genomic_position, genomic_position))

return(HLAguide)
                 } else { 

pam = "TTTV" # desired PAM
guide_length = 20 # desired guide length

# Establish PAM information
pam.char = pam
pam.DNAString = pam %>% DNAString()
pam_length = nchar(pam.char)

# Establish guide information
guide.DNAString = paste0(pam.char, strrep("N", guide_length)) %>%
  DNAString()

gene_sequence <- DNAString(json_allele$sequence$genomic) # genomic sequene of the consensus sequence                 

##### Guide selection from this table. (TTTV)
Cas12_protospacer_plus = matchPattern(pattern =guide.DNAString, subject = gene_sequence,fixed=FALSE)
Cas12_protospacer_minus = matchPattern(pattern =guide.DNAString, subject = reverseComplement(gene_sequence),fixed=FALSE)

#Make dataframes.
Cas12_protospacer_plus <- 
data.frame(
  start = start(Cas12_protospacer_plus),
  end   = end(Cas12_protospacer_plus),
  pam   = str_sub(as.character(Cas12_protospacer_plus),1,4),
  non_mutated_protospacer   = str_sub(as.character(Cas12_protospacer_plus),5,24),  
    strand = "+")

Cas12_protospacer_minus <- 
data.frame(
  start = length(gene_sequence) - start(Cas12_protospacer_minus),
  end   = length(gene_sequence) - end(Cas12_protospacer_minus),
  pam   = str_sub(as.character(Cas12_protospacer_minus),1,4),
  non_mutated_protospacer   = str_sub(as.character(Cas12_protospacer_minus),5,24),  
    strand = "-")

Cas12_protospacers <- rbind(Cas12_protospacer_plus, Cas12_protospacer_minus) %>% arrange(start) 

## Add a degeneracy for increasing on-target and decreasing off-target effects
## Want to filter and add an additional 1 mutations in the seed region. 
## We will preferentially induce mutations that will likely not be tolerated very well. A_A, C_C, T_T, G_G pairing cRNA to DNA. 

#Mutational mapping. 
mut_map <- c(A = "T", T = "A", C = "G", G = "C")

#function for mutational mapping
generate_single_mutants <- function(sequence, map) {
  chars <- strsplit(sequence, "")[[1]]
  positions <- 1:min(5, length(chars))
  
  mutants <- sapply(positions, function(pos) {
    new_chars <- chars
    new_chars[pos] <- map[new_chars[pos]]
    paste(new_chars, collapse = "")
  })
  
  data.frame(
    position = positions,
    protospacer = mutants,
    stringsAsFactors = FALSE
  )
}

#apply across Cas12a generated protospacers
result_list <- lapply(seq_len(nrow(Cas12_protospacers)), function(i) {
  muts <- generate_single_mutants(Cas12_protospacers$non_mutated_protospacer[i], mut_map)
  
  cbind(
    Cas12_protospacers[rep(i, nrow(muts)), ],  # repeat original row
    muts
  )
})

#Bind it all together
Cas12_protospacers <- do.call(rbind, result_list)

return(Cas12_protospacers)
                 }
}) 
}   

forecast_func <- function(HLAguide, output_dir, ablate_yes) {

    if (ablate_yes %in% c("ablate", "preserve")){
### Forecast
### Create CSV OutPUT name, editor, sequence. Separate ABE and CBE. 
forecast_input <- tibble(
    editor = HLAguide$enzyme, 
    sequence = HLAguide$protospacer) 

forecast_input <- mutate(forecast_input,
    name = paste0("off_", 1:nrow((forecast_input))))

focecastinput <- file.path(output_dir, "forecast_batch_input.csv")
forecastoutput <- file.path(output_dir, "forecast_batch_output.csv")
    
forecast_input %>% write_csv(focecastinput)

## run system script

# Construct command for ABE
cmd_forecast <- paste(
  "source activate /users/srv-shiny-server/.conda/forecast-be &&",
  "python3 /data/baglaenkolab/HLAdesigntool/FORECasT-BE/batch_forecast.py",
   shQuote(focecastinput),
   shQuote(forecastoutput)
)

system(cmd_forecast)

#Read input and remerge with HLAguide
forecast_output <- read_csv(forecastoutput)
HLAguide %<>% cbind("forecast_output" = forecast_output$forecast_efficiency) 
return(HLAguide)} else { 
        return(HLAguide)}
                  }

               
###### HLA bud and population allele
population_calc <- function(
    population_input = ""){
#Load HLAfreq

#identify alleles present in population of interest. (filtering on 0.1%)
population_alleles <- HLA_freq[HLA_freq$population %>% 
             grep(pattern = population_input),] %>% # filter population of interest
             filter(n > 1000) %>% #filter on high quality data
             filter(group == "hla") %>% #hla only
             filter(alleles_over_2n > 0.001) %>% # allele frequency of 0.1%
with(allele) %>% unique

return(population_alleles)
}
               
####CassOFF with BEdeep calculations          
runCassOFF <- function(
    HLAguide,
    population_alleles,
    pam, 
    output_dir, 
    ablate_yes) {

suppressMessages({ 

## Create a limited fasta file for speedup purpose
fasta_gen_4_filtered <- readDNAStringSet("HLAguide_data/HLAguide_4_digit_consensus.fasta")
fasta_gen_4_cass_off <- fasta_gen_4_filtered[names(fasta_gen_4_filtered) %in% population_alleles]
# Save
writeXStringSet(fasta_gen_4_cass_off, file.path(output_dir, "fasta_gen_4_cass_off"))

    if (ablate_yes %in% c("ablate", "preserve")) {


## create cas-off finder input
# Define the first two fixed rows
fixed_rows <- c(
  file.path(output_dir, "fasta_gen_4_cass_off"),
  paste0("NNNNNNNNNNNNNNNNNNNN", pam))

# Create a data frame with the additional rows
df <- data.frame(
  Sequence = paste0(unique(HLAguide$protospacer), strrep("N", nchar(pam))), #altered. 
  Number = rep(3, length(unique(HLAguide$protospacer))),
  #Label = paste0("off_", 1:length(unique(HLAguide$protospacer))),
  stringsAsFactors = FALSE
)

# Create the input/output file path
input_file <- file.path(output_dir, "cassoffinput.txt")
output_file <- file.path(output_dir, "cassoffoutput.txt")

# Write the fixed rows
writeLines(fixed_rows, con = input_file)

# Append the table rows
write.table(df, file = input_file, append = TRUE, quote = FALSE, sep = " ", 
            row.names = FALSE, col.names = FALSE)

## Run cassofffinder
system2("/users/srv-shiny-server/bin/cas-offinder", args = c(input_file, "C", output_file))                 

# column names
columns = c("guide","HLA_allele","location", "genomicDNA","strand","mismatch")

#read in output
cassoff <- read_tsv(output_file, col_names = columns) %>% arrange(mismatch) #read in and sort

BEdeep_input <- cassoff%>% filter(HLA_allele %in% population_alleles)%>%
mutate(source = subseq(guide, start = 1, end = 20)) %>% 
mutate(target = subseq(genomicDNA, start = 1, end = 20)) %>% 
select(source, target) %>% unique

input_path  <- file.path(output_dir, "BEdeepinput.txt")
output_ABE  <- file.path(output_dir, "BEdeepoutput_ABE.txt")
output_CBE  <- file.path(output_dir, "BEdeepoutput_CBE.txt")
script_path <- "/users/srv-shiny-server/BEdeep/BEdeepoff.py"

# Write input
write_tsv(BEdeep_input, input_path)

# Construct command for ABE
cmd_ABE <- paste(
  "source activate /users/srv-shiny-server/.conda/bedeep &&",
  "python3", script_path,
  "-i", shQuote(input_path),
  "-o", shQuote(output_ABE),
  "-t ABE"
)

# Construct command for CBE
cmd_CBE <- paste(
  "source activate /users/srv-shiny-server/.conda/bedeep &&",
  "python3", script_path,
  "-i", shQuote(input_path),
  "-o", shQuote(output_CBE),
  "-t CBE"
)
currentwd <- getwd()
setwd("/users/srv-shiny-server/BEdeep/")
# Run system commands
system(cmd_ABE)
system(cmd_CBE)
setwd(currentwd)
    
# Read outputs
BEdeep_output_ABE <- read_tsv(output_ABE)
BEdeep_output_CBE <- read_tsv(output_CBE)

cassoffmerge <- cassoff %>% filter(HLA_allele %in% population_alleles) %>% 
    mutate(target = toupper(subseq(genomicDNA, 1, 20)))%>% 
    unique %>% left_join(BEdeep_output_ABE) %>% 
    left_join(select(BEdeep_output_CBE,target, eff_pred), by = "target") %>% 
    select(-location, -genomicDNA, -strand, -guide) %>%
    dplyr::rename(bedeep_ABE= eff_pred.x, bedeep_CBE = eff_pred.y, protospacer = source, offhit = target)

cassoffmerge %<>%  pivot_longer(cols = c(bedeep_ABE, bedeep_CBE),
               names_to = "enzyme",
               names_prefix = "bedeep_",
               values_to = "bedeep_score")%>%
  right_join( # allow for zeros - no offtargets
      select(HLAguide, enzyme, protospacer), by = c("protospacer", "enzyme"))

cassoffmerge %<>% filter(bedeep_score > 0.3) %>% unique   ## filter on likely non-binding off target # this can likely be raised to 0.5. The threshold is largely arbitrary.    

return(cassoffmerge) } else { 

pam = "TTTV"

## create cas-off finder input
# Define the first two fixed rows
fixed_rows <- c(
  file.path(output_dir, "fasta_gen_4_cass_off"),
  paste0(pam, "NNNNNNNNNNNNNNNNNNNN"))

# Create a data frame with the additional rows
df <- data.frame(
  Sequence = paste0(strrep("N", nchar(pam)), unique(HLAguide$protospacer)), #altered. 
  Number = rep(3, length(unique(HLAguide$protospacer))),
  #Label = paste0("off_", 1:length(unique(HLAguide$protospacer))),
  stringsAsFactors = FALSE
)

# Create the input/output file path
input_file <- file.path(output_dir, "cassoffinput.txt")
output_file <- file.path(output_dir, "cassoffoutput.txt")

# Write the fixed rows
writeLines(fixed_rows, con = input_file)

# Append the table rows
write.table(df, file = input_file, append = TRUE, quote = FALSE, sep = " ", 
            row.names = FALSE, col.names = FALSE)

## Run cassofffinder
system2("/users/srv-shiny-server/bin/cas-offinder", args = c(input_file, "C", output_file))                 

# column names
columns = c("guide","HLA_allele","location", "genomicDNA","strand","mismatch")

#read in output
cassoff <- read_tsv(output_file, col_names = columns) %>% arrange(mismatch) #read in and sort  
        
cassoff <-  cassoff %>% filter(HLA_allele %in% population_alleles) %>% 
                    mutate(protospacer = str_sub(guide, 5,24), enzyme = "Cas12a-DetectR")
    
return(cassoff)}
    })
    }
    
runOFFsummary <- function(
    population_alleles,
    family, 
    HLAallele_4,
    cassoffmerge, 
    ablate_yes) { 

suppressMessages({

##total alleles in fasta file 
total_population_fasta <- selected_info$allele_4digit[selected_info$allele_4digit %in% population_alleles]

### filtercassoffmerge if preserving
    if (ablate_yes == "preserve"){ 

HLAallele_vs <- paste0("^", family, "\\*", HLAallele_4) 
    
# Identify protospacers targeting HLAallele_vs
bad_protospacers <- cassoffmerge$protospacer[grep(cassoffmerge$HLA_allele, pattern = HLAallele_vs)] %>% unique
# Remove ALL rows with those protospacers
cassoffmerge <- filter(cassoffmerge, !(protospacer %in% bad_protospacers)) 

off_summary <- cassoffmerge %>% select(protospacer, enzyme, HLA_allele) %>% unique %>%
group_by(protospacer, 
            enzyme) %>% dplyr::summarise(
n_A = sum(str_starts(HLA_allele, "A")), 
n_B = sum(str_starts(HLA_allele, "B")), 
n_C = sum(str_starts(HLA_allele, "C")), 
n_DP = sum(str_starts(HLA_allele, "DP")),
n_DQ = sum(str_starts(HLA_allele, "DQ")), 
n_DR = sum(str_starts(HLA_allele, "DR"))) %>% 

mutate(total_off = (n_A + n_B + n_C + n_DP + n_DQ + n_DR), 
       pct_total_off = (total_off/length(total_population_fasta) * 100), 
       pct_A = n_A/sum(str_starts(total_population_fasta, "A")) * 100, 
       pct_B = n_B/sum(str_starts(total_population_fasta, "B")) * 100, 
       pct_C = n_C/sum(str_starts(total_population_fasta, "C")) * 100, 
       pct_DR = n_DR/sum(str_starts(total_population_fasta, "DR")) * 100, 
       pct_DP = n_DP/sum(str_starts(total_population_fasta, "DP")) * 100, 
       pct_DQ = n_DQ/sum(str_starts(total_population_fasta, "DQ")) * 100) %>% 
arrange(total_off) 
return(arrange(off_summary, -total_off)) 
    
    } else if (ablate_yes == "ablate") {
       
cassoffmerge <- cassoffmerge 
 
off_summary <- cassoffmerge %>% select(protospacer, enzyme, HLA_allele) %>% unique %>%
group_by(protospacer, 
            enzyme) %>% dplyr::summarise(
n_A = sum(str_starts(HLA_allele, "A")), 
n_B = sum(str_starts(HLA_allele, "B")), 
n_C = sum(str_starts(HLA_allele, "C")), 
n_DP = sum(str_starts(HLA_allele, "DP")),
n_DQ = sum(str_starts(HLA_allele, "DQ")), 
n_DR = sum(str_starts(HLA_allele, "DR"))) %>% 

mutate(total_off = (n_A + n_B + n_C + n_DP + n_DQ + n_DR), 
       pct_total_off = (total_off/length(total_population_fasta) * 100), 
       pct_A = n_A/sum(str_starts(total_population_fasta, "A")) * 100, 
       pct_B = n_B/sum(str_starts(total_population_fasta, "B")) * 100, 
       pct_C = n_C/sum(str_starts(total_population_fasta, "C")) * 100, 
       pct_DR = n_DR/sum(str_starts(total_population_fasta, "DR")) * 100, 
       pct_DP = n_DP/sum(str_starts(total_population_fasta, "DP")) * 100, 
       pct_DQ = n_DQ/sum(str_starts(total_population_fasta, "DQ")) * 100) %>% 
arrange(total_off) 
    
return(off_summary) } else if (ablate_yes == "cas12a") { 

### filtering on mismatches in seed + 2 mismatches elsewhere
off_summary <- cassoffmerge %>% 
filter(!(str_count(str_sub(genomicDNA, 5, 9), "[a-z]") == 1 & mismatch == 3)) %>%
filter(!(str_count(str_sub(genomicDNA, 5, 9), "[a-z]") == 2)) %>%
  group_by(protospacer, enzyme) %>%
  dplyr::summarise(
    n_mismatch_0 = sum(mismatch == 0),
    n_mismatch_1 = sum(mismatch == 1),
    n_mismatch_2 = sum(mismatch == 2),
    n_mismatch_3 = sum(mismatch == 3),
    n_A = sum(str_starts(HLA_allele, "A")),
    n_B = sum(str_starts(HLA_allele, "B")),
    n_C = sum(str_starts(HLA_allele, "C")),
    n_DP = sum(str_starts(HLA_allele, "DP")),
    n_DQ = sum(str_starts(HLA_allele, "DQ")),
    n_DR = sum(str_starts(HLA_allele, "DR")), 
  ) %>%
    mutate(total_off = (n_mismatch_0 + n_mismatch_1 + n_mismatch_3 +n_mismatch_2), 
    pct_total_off = (total_off / length(total_population_fasta)*100),
    pct_A = n_A/ sum(str_starts(total_population_fasta,  "A")) * 100,
    pct_B = n_B/ sum(str_starts(total_population_fasta,  "B")) * 100,
    pct_C = n_C/ sum(str_starts(total_population_fasta,  "C")) * 100,
    pct_DR = n_DR/ sum(str_starts(total_population_fasta,  "DR")) * 100,
    pct_DP = n_DP/ sum(str_starts(total_population_fasta,  "DP")) * 100,
    pct_DQ = n_DQ/ sum(str_starts(total_population_fasta,  "DQ")) * 100) %>% 
    select(-n_mismatch_0, -n_mismatch_1,-n_mismatch_2,-n_mismatch_3) %>% 
arrange(total_off) 

return(off_summary) 
        
    }

    })
}

final_output_func <- function(
    HLAguide, 
    off_summary, 
    ablate_yes,
    cassoffmerge) {
suppressMessages({

if (ablate_yes == "cas12a"){ 

Final_output <- left_join(HLAguide, select(off_summary, protospacer,enzyme, total_off, pct_total_off))

#select columns
Final_output <- select(Final_output, pam, protospacer, non_mutated_protospacer,
                     enzyme, 
                    total_off, 
                      pct_total_off)%>% 

## sort on off target / predicted output and esc distance
arrange(total_off)

#quantify presence/absense of double mutations in a row. 
has_double_lower <- function(x) {
  str_detect(str_sub(x, 5, 9), "[a-z]{2}")
}

counts <- cassoffmerge %>% 
  group_by(protospacer, enzyme) %>%
  mutate(double_lower = ifelse(has_double_lower(genomicDNA) > 0, TRUE, FALSE)) %>%
  group_by(protospacer) %>%
  dplyr::summarise(consecutive_mismatch = any(double_lower))

Final_output <- Final_output %>%
  left_join(counts, by = "protospacer") } else {

Final_output <- inner_join(HLAguide, (select(off_summary, protospacer,enzyme, total_off, pct_total_off)))

Final_output %<>%
  rowwise() %>%
  mutate(protospacer = 
    case_when(enzyme == "CBE" & CRISPR_target %in% c("acceptor", "donor") ~ 
             str_c(
             str_sub(protospacer, 1, cbe_splice_position - 1),
             str_to_lower(str_sub(protospacer, cbe_splice_position, cbe_splice_position)),
             str_sub(protospacer, cbe_splice_position + 1)),
             
             enzyme == "ABE" & CRISPR_target %in% c("acceptor", "donor") ~ 
             str_c(
             str_sub(protospacer, 1, abe_splice_position - 1),
             str_to_lower(str_sub(protospacer, abe_splice_position, abe_splice_position)),
             str_sub(protospacer, start = abe_splice_position + 1)), 

             enzyme == "CBE" & CRISPR_target == "earlystop" ~ 
             str_c(
             str_sub(protospacer, start =  1, end = esc_position - 1),
             str_to_lower(str_sub(protospacer, start =  esc_position,  end = esc_position+2)),
             str_sub(protospacer, start = esc_position + 3)), 
              .default = protospacer
             )
             
        ) %>%
  ungroup()

#select columns
Final_output <- select(Final_output, protospacer, 
                    pam, 
                    enzyme, 
                    CRISPR_target, 
                    ESC_distance, 
                    cbe_splice_score,
                    abe_splice_score, 
                    forecast_output,
                      total_off, 
                      pct_total_off)%>% 

## sort on off target / predicted output and esc distance
arrange(total_off,ESC_distance, forecast_output, cbe_splice_score)

##rearrange if preserving
    if (ablate_yes == "ablate") { 
        return(Final_output) } else {
        return(arrange(Final_output, -total_off)) }
    
}
})
    }

########PLOTS########## transcript plot
transcript_plot <- function(
    guide,
    json_allele, 
    HLAguide){

# Prepare transcript structure
transcript_tbl <- json_allele$feature$genomic %>%
  mutate(end = start + length)

##Plotting selected guide. 
plottingguides <- toupper(guide)

# Plot
g <- ggplot() +geom_hline(yintercept = 1, size = 2) +
  # Exons as thick blocks
  geom_rect(data = filter(transcript_tbl, type == "exon"),
            aes(xmin = start, xmax = end, ymin = 0, ymax = 2),
            fill = "#BAB86C") +

  # Guides as tiny directional arrows
  geom_segment(data = filter(HLAguide, strand == "+" & protospacer %in% plottingguides),
               aes(x = genomic_position, 
                   xend = genomic_position + ifelse(strand == "+", 5, -5),
                   y = 2, yend = 2),
               arrow = arrow(length = unit(0.08, "inches")),
               color = "red", size = 1.5) + 
  
  geom_segment(data = filter(HLAguide, strand == "-" & protospacer %in% plottingguides),
               aes(x = genomic_position, 
                   xend = genomic_position + ifelse(strand == "+", 5, -5),
                   y = 0, yend = 0),
               arrow = arrow(length = unit(0.08, "inches")),
               color = "blue", size = 1.5) +

theme(
    panel.background = element_rect(fill = NA, color = NA),
    plot.background = element_rect(fill = NA, color = NA),
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_blank(), 
    axis.ticks.x = element_blank(),
    axis.title.x = element_text(size = 15),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5)) + 
    
coord_cartesian(clip = "off") + 
ggtitle(json_allele$allele_history %>% tail(1) %>% with(name)) + xlab("")
    return(g)
    }


######Population Plots

population_plot_func <- function(
    population_input, 
    family,
    HLAallele_4,
    HLAallele_vs_4) {

HLA_freq <- hlabud::hla_frequencies() 

HLAallele_query <- paste0("^", family, "\\*", HLAallele_4)
HLAallele_vs <- paste0("^", family, "\\*", HLAallele_vs_4) 
    
#filtering alleles for plotting
df <- HLA_freq[HLA_freq$population %>% 
             grep(pattern = as.character(population_input)),] %>% # filter population of interest
             filter(n > 1000) %>% #filter on high quality data
             filter(group == "hla") %>% #hla only
            group_by(allele) %>% dplyr::mutate(mean = mean(alleles_over_2n)) %>% 
            select(gene, allele, mean) %>%unique %>% arrange(-mean) %>% ungroup %>% filter(gene == family) %>% dplyr::mutate(rank = row_number())

g <- ggplot(data = df , aes(rank, mean)) + geom_point() +theme_minimal(25) +
 geom_hline(yintercept = 0.001, size =1, color = "red") + ylab("average allele frequency") + 
 xlab("ranked by allele frequency") +
 geom_point(data = dplyr::filter(df, grepl(x = allele, pattern = paste(HLAallele_query, HLAallele_vs,    sep = "|"))), 
                                 color = "red")+

 geom_label_repel(data = dplyr::filter(df, grepl(x = allele, pattern = paste(HLAallele_query, HLAallele_vs, sep = "|"))),
                  aes(label = allele), size = 6) 
return(g)
    }


### Off target pie plot function

pieplot_off <- function(
    guidetoplot, 
    off_summary) {
    
    
pieplot <- off_summary %>% ungroup() %>% filter(protospacer == toupper(guidetoplot)) %>% 
select(pct_A, pct_B, pct_C, pct_DR, pct_DQ, pct_DP) 

values <- t(pieplot)[,1]
df <- data.frame(
  id = names(values),
  value = values,
  remainder = 100 - values
)

df_long <- df %>%
  pivot_longer(cols = c(value, remainder), names_to = "part", values_to = "amount")

options(repr.plot.width = 10, repr.plot.height = 5)

p <- ggplot(df_long, aes(x = "", y = amount, fill = part)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar(theta = "y") +
  facet_wrap(~ id, nrow = 1) +
  scale_fill_manual(values = c("value" = "steelblue", "remainder" = "grey80")) +
  theme_void() +
  theme(
    strip.text = element_text(size = 20),
    legend.position = "none"
  )
return(p)
    }

#### plot header 1-1 allele v allele

plot_1v1 <- function(
    guide, 
    family,
    HLAallele_4,
    HLAallele_vs_4,
    ablate_yes) { 

### use match pattern to find location of pam. might already have it. 
fasta_gen_4_filtered <- readDNAStringSet("HLAguide_data/HLAguide_4_digit_consensus.fasta")

HLAallele_query <- paste0("^", family, "\\*", HLAallele_4)
HLAallele_vs <- paste0("^", family, "\\*", HLAallele_vs_4)
guide <- toupper(guide) # convert to all uppercase

allele1 <- as.character(fasta_gen_4_filtered[grep(names(fasta_gen_4_filtered), pattern = HLAallele_query)])
allele2 <- as.character(fasta_gen_4_filtered[grep(names(fasta_gen_4_filtered), pattern = HLAallele_vs)])
    
AlignedHLAalleles <- DECIPHER::AlignSeqs(
    DNAStringSet(c(allele1, allele2)), 
    verbose = F
    )

## find location with ifelse statements for strandedness
alignedlocation <- matchPattern(DNAString((guide)), 
             DNAString(as.character(AlignedHLAalleles[1])), 
             max.mismatch=3, min.mismatch=0,
             with.indels=TRUE, fixed=TRUE,
             algorithm="auto" )

### check for orientation if aligned to forward strand ...     
if (length(alignedlocation) > 0) { 
alignedlocation <- alignedlocation } else {
    allele1 <- revcom(allele1)
    names(allele1) <- names(fasta_gen_4_filtered[grep(names(fasta_gen_4_filtered),pattern = HLAallele_query)])
    
    allele2 <- revcom(allele2)
    names(allele2) <- names(fasta_gen_4_filtered[grep(names(fasta_gen_4_filtered),pattern = HLAallele_vs)])
    
    AlignedHLAalleles <- DECIPHER::AlignSeqs(DNAStringSet(c(allele1, allele2)), verbose = F)

    alignedlocation <- matchPattern(DNAString((guide)), DNAString(as.character(AlignedHLAalleles[1])), 
            max.mismatch = 3, min.mismatch = 0, with.indels = TRUE, 
            fixed = TRUE, algorithm = "auto")
}
  
##Pullout sequences +/- flanking region
seq1 <- unlist(strsplit(subseq(start = start(alignedlocation[1])-30, end = end(alignedlocation[1])+30, x = as.character(AlignedHLAalleles[1])), ""))
seq2 <- unlist(strsplit(subseq(start = start(alignedlocation[1])-30, end = end(alignedlocation[1])+30, x = as.character(AlignedHLAalleles[2])), ""))

# Tidy long-format data frame
df <- tibble(
  pos = rep(1:length(seq1), 2),
  seq_name = rep(c(names(AlignedHLAalleles[1]), names(AlignedHLAalleles[2])), each = length(seq1)),
  base = c(seq1, seq2))%>%
  mutate(y = ifelse(seq_name == names(AlignedHLAalleles[1]), 2, 1)) %>%
  group_by(pos) %>%
  dplyr::mutate(mismatch = length(unique(base)) > 1) %>%
  ungroup()

# 20-nt region start and end (adjust as needed)
guide_start <- 31
guide_end <- guide_start + 19

if (ablate_yes == "cas12a") { 
# Plot
g <- ggplot(df, aes(x = pos, y = y, fill = mismatch)) +
  # Tile for each base
  geom_tile(color = "white", width = 1, height = 1, alpha = 0.3) +
  geom_text(aes(label = base), color = "black", size = 4) +

#line for protospacer and pam
geom_segment(aes(x = guide_start -5.5, xend = guide_end-0.5, y = 2.75, yend = 2.75), 
             linewidth = 5, size = 1.2, color = "red")+ 

# Bold horizontal lines (top and bottom)
 geom_segment(aes(x = 0.5, xend = length(seq1)+0.5, y = 0.5, yend = 0.5), size = 1.2) +
 geom_segment(aes(x = 0.5, xend = length(seq1)+0.5, y = 2.5, yend = 2.5), size = 0.6) +

  # Axis and theme
  scale_y_continuous(breaks = c(1, 2), labels = c(names(AlignedHLAalleles[2]),names(AlignedHLAalleles[1])), expand = c(0, 0)) +
  scale_fill_manual(values = c(`TRUE` = "orange", `FALSE` = "white")) +
    theme_void()+
    theme(
    axis.title = element_blank(),
    axis.text.x = element_text(size = 0),
    axis.text.y = element_text(face = "bold", size = 16, margin = margin(r = -30)),
    panel.grid = element_blank(),
    legend.position = "none"
  ) +

  # highlight protospacer
  annotate("rect",
           xmin = guide_start - 1.5, xmax = guide_end - 0.5,
           ymin = 0.5, ymax = 2.5,
           alpha = 0.2, fill = "lightgreen")  + 
   
  # highlight PAM
  annotate("rect",
           xmin = guide_start - 5.5, xmax = guide_start - 1.5,
           ymin = 0.5, ymax = 2.5,
           alpha = 0.2, fill = "red") 
return(g) } else { 
    g <- ggplot(df, aes(x = pos, y = y, fill = mismatch)) +
  # Tile for each base
  geom_tile(color = "white", width = 1, height = 1, alpha = 0.3) +
  geom_text(aes(label = base), color = "black", size = 4) +

#line for protospacer
geom_segment(aes(x = guide_start -0.5, xend = guide_end + 3.5, y = 2.75, yend = 2.75), 
             linewidth = 5, size = 1.2, color = "red")+ 

# Bold horizontal lines (top and bottom)
 geom_segment(aes(x = 0.5, xend = length(seq1)+0.5, y = 0.5, yend = 0.5), size = 1.2) +
 geom_segment(aes(x = 0.5, xend = length(seq1)+0.5, y = 2.5, yend = 2.5), size = 0.6) +

  # Axis and theme
  scale_y_continuous(breaks = c(1, 2), labels = c(names(AlignedHLAalleles[2]),names(AlignedHLAalleles[1])), expand = c(0, 0)) +
  scale_fill_manual(values = c(`TRUE` = "orange", `FALSE` = "white")) +
    theme_void()+
    theme(
    axis.title = element_blank(),
    axis.text.x = element_text(size = 0),
    axis.text.y = element_text(face = "bold", size = 16, margin = margin(r = -30)),
    panel.grid = element_blank(),
    legend.position = "none"
  ) +

  # highlight protospacer
  annotate("rect",
           xmin = guide_start - 0.5, xmax = guide_end + 0.5,
           ymin = 0.5, ymax = 2.5,
           alpha = 0.2, fill = "lightgreen")  + 
   
  # highlight PAM
  annotate("rect",
           xmin = guide_end + 0.5, xmax = guide_end + 3 + 0.5,
           ymin = 0.5, ymax = 2.5,
           alpha = 0.2, fill = "red") 
return(g) 
}
}

#### Cell line selector function
cell_line_plots <- function( 
    family,
    HLAallele_4) {

HLAallele_query <- paste0("^", family, "\\*", HLAallele_4)    
cell_line_expression <- read_csv("HLAguide_data/cell_line_expression.csv")

df <- cell_line_expression %>% filter(grepl(allele1, pattern = HLAallele_query) | grepl(allele2, pattern = HLAallele_query)) %>% 
#filter(info == "No Comments") %>%  (allow for ambiguity)
    mutate(across(.cols = 1:8, ~ ifelse(is.na(.), "No Annotation", .)))

df %<>%
  dplyr::mutate(
    allele1_extra = allele1,
    # If allele1 does NOT match the query but allele2 DOES match, swap them
    swap = !grepl(HLAallele_query, allele1),
    allele1 = if_else(swap, allele2, allele1),
    allele2 = if_else(swap, allele1_extra, allele2)
  ) %>%
  select(-allele1_extra, -swap)

df %<>% group_by(allele2)
mutation_column <- family

# there is a safety check for mutation here. Any known damaging mutations in that gene in a cancer cell line is marked with an x. 

g <- ggplot(df, aes(x = allele2, y=rpkm)) + 
    geom_point(aes(color = lineage_1), size = 3) + 
    geom_point(data = filter(df, .data[[mutation_column]] > 0), shape = 3, size = 3) + 
    theme_minimal(20) + 
    geom_label_repel(data = slice_max(df, order_by = rpkm, n = 3, with_ties = FALSE),aes(label = name)) + 
    theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    legend.title = element_blank(), 
    axis.title.x = element_blank(),
    legend.position = "none"
    )  + ylab("HLA rpkm")

return(g)
    }

### Data table for selected guide off targets. So you can quickly examine ALL the offtargets. 
selectedguide_offtargets <- function(
    cassoffmerge, 
    guidetoplot, 
    ablate_yes) {

    if (ablate_yes == "cas12a") { 

guide_offtargets <- filter(cassoffmerge, protospacer == toupper(guidetoplot)) 
    return(guide_offtargets)} else {
        
guide_offtargets <- filter(cassoffmerge, protospacer == toupper(guidetoplot)) %>%  
    mutate(
        offhit = pmap_chr(list(offhit, protospacer), function(s1, s2) {
          s1_chars <- str_split(s1, "")[[1]]
          s2_chars <- str_split(s2, "")[[1]]
      paste0(
        map2_chr(s1_chars, s2_chars, ~ if (.x != .y) tolower(.x) else .x),
        collapse = ""
      )
    })) %>% 
    arrange(HLA_allele)
return(guide_offtargets)
            } }

### Output data table for ablation
vsdatatable <- function(
    cassoffmerge, 
    HLAallele_vs_4, 
    family,
    final_output, 
    ablate_yes) {
if (ablate_yes == "cas12a") { 
    
HLAallele_vs <- paste0("^", family, "\\*", HLAallele_vs_4) 
cassoffmerge <- cassoffmerge %>% 
filter(!(str_count(str_sub(genomicDNA, 5, 9), "[a-z]") == 1 & mismatch == 3)) %>%
filter(!(str_count(str_sub(genomicDNA, 5, 9), "[a-z]") == 2))
    
# Identify protospacers targeting HLAallele_vs
bad_protospacers <- cassoffmerge$protospacer[grep(cassoffmerge$HLA_allele, pattern = HLAallele_vs)]
# Remove ALL rows with those protospacers
good_protospacers <- unique(cassoffmerge$protospacer[!cassoffmerge$protospacer %in% bad_protospacers])
vsdatatable <- final_output %>% filter(toupper(protospacer) %in% good_protospacers)
return(vsdatatable) } else {


    
HLAallele_vs <- paste0("^", family, "\\*", HLAallele_vs_4) 
    
# Identify protospacers targeting HLAallele_vs
bad_protospacers <- cassoffmerge$protospacer[grep(cassoffmerge$HLA_allele, pattern = HLAallele_vs)]
# Remove ALL rows with those protospacers
good_protospacers <- unique(cassoffmerge$protospacer[!cassoffmerge$protospacer %in% bad_protospacers])
vsdatatable <- final_output %>% filter(toupper(protospacer) %in% good_protospacers)
return(vsdatatable) 
}
}



######### DESIGNING primers and blasting for off-targets (ie other HLA alleles)
primer_design_func <- function(
    guidetoplot,
    json_allele,
    population_alleles,
    family, 
    output_dir) { 

location_of_pam <- matchPattern(DNAString(toupper(guidetoplot)), DNAString(json_allele$sequence$genomic ))
###error check for orientation. 

if (length(start(location_of_pam)) == 0) { 
    location_of_pam <- matchPattern(DNAString(revcom(toupper(guidetoplot))), DNAString(json_allele$sequence$genomic ))} else {
    location_of_pam <- location_of_pam}

if (length(start(location_of_pam)) > 0) {

# Define the input values
sequence_id <- file.path(output_dir, "HLAprimers")
sequence_template <- json_allele$sequence$genomic
sequence_target <- paste0(start(location_of_pam),",",2*nchar(guidetoplot))

primer_product_size_range <- "200-500" ### for short read sequencing. Can alter. 

# Combine into a vector of lines
lines <- c(
  paste0("SEQUENCE_ID=", sequence_id),
  paste0("SEQUENCE_TEMPLATE=", sequence_template),
  paste0("SEQUENCE_TARGET=", sequence_target),
  "PRIMER_TASK=generic",
  "PRIMER_PICK_LEFT_PRIMER=1",
  "PRIMER_PICK_RIGHT_PRIMER=1",
  "PRIMER_OPT_SIZE=20",
  "PRIMER_MIN_SIZE=15",
  "PRIMER_MAX_SIZE=30",
  "PRIMER_PRODUCT_SIZE_RANGE=200-500",
  "PRIMER_NUM_RETURN=10",
  "P3_FILE_FLAG=1",
  "="  # Final equals line
)

# Write to a file
input <- file.path(output_dir, "primer_input.txt")
output <- file.path(output_dir, "primer_output.txt")

writeLines(lines, input)

## Generate and run command
cmd <- paste("source activate blast_primer3 && primer3_core <",
             shQuote(input),
             ">",
             shQuote(output))

system(cmd)

primer_df <- parse_primer3_to_df(output)

#Write primers to fasta file
write_fasta <- function(sequences, ids, file) {
  lines <- unlist(lapply(seq_along(sequences), function(i) {
    c(paste0(">", ids[i]), sequences[i])
  }))
  writeLines(lines, file)
}

# Combine forward and reverse primers
all_primers <- c(primer_df$fwd_seq, primer_df$rev_seq)
primer_ids <- c(paste0("fwd_", seq_along(primer_df$fwd_seq)),
                paste0("rev_", seq_along(primer_df$rev_seq)))

primer_fasta <- file.path(output_dir, "primers.fasta")
write_fasta(all_primers, primer_ids, primer_fasta)

#Generate a BLAST reference with limited input
db_location <- file.path(output_dir, "HLA_blast")

cmd_ref <- paste(
  "source activate blast_primer3 && makeblastdb",
  "-in", file.path(output_dir, "fasta_gen_4_cass_off"),
  "-out", db_location,
  "-dbtype nucl"
)

system(cmd_ref)

# Run BLASTN from R
blast_out <- file.path(output_dir, "blast_results.tsv")
cmd <- paste(
  "source activate blast_primer3 && blastn",
  "-query", primer_fasta,
  "-db", db_location,
  "-task blastn-short",
  "-outfmt 6",
  "-max_target_seqs 1000000",
  "-out", blast_out
)

system(cmd)

# Read the BLAST results back into R
blast_results <- read.table(blast_out, header = FALSE, sep = "\t",
                           col.names = c("qseqid", "sseqid", "pident", "length",
                                        "mismatch", "gapopen", "qstart", "qend",
                                       "sstart", "send", "evalue", "bitscore"))

#filter for population (doesn't need to be done anymore)
blast_results %<>% filter(sseqid %in% population_alleles) %>% filter(evalue < 0.01)

# Keep only off targets in both fwd and rev matching. 
indices <- unique(gsub(".*_(\\d+)$", "\\1", blast_results$qseqid))

result_list <- list()

for (i in indices) {
  fwd_label <- paste0("fwd_", i)
  rev_label <- paste0("rev_", i)
  
  fwd_hits <- blast_results %>% filter(qseqid == fwd_label) %>% pull(sseqid) %>% unique()
  rev_hits <- blast_results %>% filter(qseqid == rev_label) %>% pull(sseqid) %>% unique()
  
  common_hits <- intersect(fwd_hits, rev_hits)
  
  filtered <- blast_results %>%
    filter(qseqid %in% c(fwd_label) & sseqid %in% common_hits)
  
  result_list[[i]] <- filtered
}

# Combine all filtered results into one data frame if desired
final_filtered_hits <- bind_rows(result_list)

##calculate off targets

primeroff <- final_filtered_hits %<>% 
  group_by(qseqid) %>%
  dplyr::summarise(
    n_A = sum(str_starts(sseqid, "A")),
    n_B = sum(str_starts(sseqid, "B")),
    n_C = sum(str_starts(sseqid, "C")),
    n_DP = sum(str_starts(sseqid, "DP")),
    n_DQ = sum(str_starts(sseqid, "DQ")),
    n_DR = sum(str_starts(sseqid, "DR")), 
  ) %>% dplyr::mutate(
    pct_A = n_A/ sum(str_starts(population_alleles,  "A")) * 100,
    pct_B = n_B/ sum(str_starts(population_alleles,  "B")) * 100,
    pct_C = n_C/ sum(str_starts(population_alleles,  "C")) * 100,
    pct_DR = n_DR/ sum(str_starts(population_alleles,  "DR")) * 100,
    pct_DP = n_DP/ sum(str_starts(population_alleles,  "DP")) * 100,
    pct_DQ = n_DQ/ sum(str_starts(population_alleles,  "DQ")) * 100)

primer_summary <- cbind(primer_df, select(primeroff, -qseqid))
primer_summary <- primer_summary[, colSums(primer_summary != 0) > 0] # remove zeros

    return(primer_summary) } else {return(NULL) }
}



################ HELPER FUCNTIONS ##############
parse_primer3_to_df <- function(file) {
  lines <- readLines(file)
  
  records <- list()
  current_record <- list()
  
  for (line in lines) {
    if (line == "=") {
      records <- append(records, list(current_record))
      current_record <- list()
    } else if (grepl("=", line)) {
      parts <- strsplit(line, "=", fixed = TRUE)[[1]]
      key <- parts[1]
      value <- parts[2]
      current_record[[key]] <- value
    }
  }
  
  # Extract relevant info from each record
  df_list <- lapply(records, function(rec) {
    # Find all primer pair indices for this record:
    pair_indices <- unique(gsub(".*_(\\d+)_.*", "\\1", grep("^PRIMER_LEFT_\\d+_SEQUENCE$", names(rec), value = TRUE)))
    
    # Extract data for each pair index
    data_list <- lapply(pair_indices, function(i) {
      # Forward primer
      fwd_seq <- rec[[paste0("PRIMER_LEFT_", i, "_SEQUENCE")]]
      fwd_loc <- rec[[paste0("PRIMER_LEFT_", i)]]
      fwd_tm  <- rec[[paste0("PRIMER_LEFT_", i, "_TM")]]
      
      # Reverse primer
      rev_seq <- rec[[paste0("PRIMER_RIGHT_", i, "_SEQUENCE")]]
      rev_loc <- rec[[paste0("PRIMER_RIGHT_", i)]]
      rev_tm  <- rec[[paste0("PRIMER_RIGHT_", i, "_TM")]]
      
      # Product size
      product_size <- rec[[paste0("PRIMER_PAIR_", i, "_PRODUCT_SIZE")]]
      
      # Parse locations (format: start,length)
      fwd_start <- as.integer(strsplit(fwd_loc, ",")[[1]][1])
      fwd_len <- as.integer(strsplit(fwd_loc, ",")[[1]][2])
      
      rev_start <- as.integer(strsplit(rev_loc, ",")[[1]][1])
      rev_len <- as.integer(strsplit(rev_loc, ",")[[1]][2])
      
      data.frame(
        fwd_seq = fwd_seq,
        fwd_start = fwd_start,
        fwd_length = fwd_len,
        fwd_tm = as.numeric(fwd_tm),
        rev_seq = rev_seq,
        rev_start = rev_start,
        rev_length = rev_len,
        rev_tm = as.numeric(rev_tm),
        product_size = as.integer(product_size),
        stringsAsFactors = FALSE
      )
    })
    
    do.call(rbind, data_list)
  })
  
  df <- do.call(rbind, df_list)
  rownames(df) <- NULL
  return(df)
}

####HELPER functions

round_numeric_cols <- function(df, digits = 2) {
  dplyr::mutate(df, dplyr::across(where(is.numeric), ~ round(.x, digits)))
}

