###############################################################################
## ONT-measured base edits by sorted population, wild-type subtracted
##
## Fig 10: a 3 x 2 panel grid on one shared y-axis.
##   columns   alignment reference        HLA-A*02:01 | HLA-B*07:02
##   rows      sorted population          AB+ | single knockout | AB knockout
##   lollipops one edited position, height = WT-subtracted edit frequency
##   filled    the edit can be attributed to one guide; open = ambiguous
##   bottom    guide track and the de novo exon model
##
## Inputs (place all in `data_dir`):
##   pysamstats pileups, variation output with ACGT counts:
##     JKD45V_1_A_U698M.tsv   WT,    reads aligned to HLA-A*02:01
##     JKD45V_2_A_AB_.tsv     AB+    "
##     JKD45V_3_A_A_KO.tsv    A-neg  "
##     JKD45V_4_A_AB_KO.tsv   AB-neg "
##     JKD45V_5_B_U698M.tsv   WT,    reads aligned to HLA-B*07:02
##     JKD45V_6_B_AB_.tsv     AB+    "
##     JKD45V_7_B_B_KO.tsv    B-neg  "
##     JKD45V_8_B_AB_KO.tsv   AB-neg "
##   exons_ont.csv    exon model derived de novo from each ONT reference
##   guides_ont.csv   library guides placed on each ONT reference
##   AKO_vs_WT.sgrna_summary.txt, BKO_vs_WT.sgrna_summary.txt,
##   ABKO_vs_WT.sgrna_summary.txt   (MAGeCK `test`, used only to break
##                                   attribution ties; see section 5)
##
## Writes Fig10_ont_edits.{pdf,png} and ont_edits.csv.
##
## Dependencies: ggplot2, dplyr, tidyr, patchwork
###############################################################################

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
})

## ==========================================================================
## 1. Configuration
## ==========================================================================

data_dir <- "."
out_dir  <- "."

MIN_DEPTH  <- 200      # reads required at a position, in BOTH WT and sample
HET_MAX    <- 0.10     # WT non-reference fraction above this = heterozygous
DELTA_MIN  <- 2.0      # minimum WT-subtracted edit frequency to call (%)
CBE_WINDOW <- c(4, 8)  # protospacer positions a CBE can deaminate
FDR_CUT    <- 0.05     # screen significance, used only for tie-breaking
DROP       <- c("HLA_ABC_44", "HLA_ABC_71")

N_LABEL    <- 6        # most labels per panel
SEP_FRAC   <- 0.045    # minimum label separation, as a fraction of ref length

tab_cb10 <- c(blue = "#1170AA", burnt = "#C85200", slate = "#57606C",
              gray = "#A3ACB9", palegray = "#C8D0D9")

samp_col <- c(`AB+` = tab_cb10[["gray"]],  AKO  = tab_cb10[["blue"]],
              BKO   = tab_cb10[["burnt"]], ABKO = tab_cb10[["slate"]])
gene_col <- c(A = tab_cb10[["blue"]], B = tab_cb10[["burnt"]])

PANEL_TITLE <- c(A = "HLA-A   reads aligned to A*02:01",
                 B = "HLA-B   reads aligned to B*07:02")
ROWS <- list(A = c("AB+", "AKO", "ABKO"), B = c("AB+", "BKO", "ABKO"))

LIBS <- data.frame(
  reference = c("A","A","A","A", "B","B","B","B"),
  sample    = c("WT","AB+","AKO","ABKO", "WT","AB+","BKO","ABKO"),
  file      = c("JKD45V_1_A_U698M.tsv","JKD45V_2_A_AB_.tsv",
                "JKD45V_3_A_A_KO.tsv","JKD45V_4_A_AB_KO.tsv",
                "JKD45V_5_B_U698M.tsv","JKD45V_6_B_AB_.tsv",
                "JKD45V_7_B_B_KO.tsv","JKD45V_8_B_AB_KO.tsv"),
  stringsAsFactors = FALSE
)

CONTRASTS <- data.frame(
  sample = c("AKO","BKO","ABKO"),
  file   = c("AKO_vs_WT.sgrna_summary.txt","BKO_vs_WT.sgrna_summary.txt",
             "ABKO_vs_WT.sgrna_summary.txt"),
  stringsAsFactors = FALSE
)

## ==========================================================================
## 2. Pileups -> alternate-allele frequencies
##
## A cytosine base editor deaminates C on the protospacer strand. That reads
## as C>T against the reference where the protospacer is on the + strand and
## as G>A where it is on the - strand. No other substitution is considered.
## ==========================================================================

pile <- bind_rows(lapply(seq_len(nrow(LIBS)), function(i) {
  read.delim(file.path(data_dir, LIBS$file[i]), stringsAsFactors = FALSE) %>%
    filter(reads_all > 0, ref %in% c("A","C","G","T")) %>%
    transmute(reference = LIBS$reference[i], sample = LIBS$sample[i],
              pos = as.integer(pos), ref, n = reads_all, A, C, G, T)
}))

alt_of    <- c(C = "T", G = "A")   # substitution the editor produces
strand_of <- c(C = "+", G = "-")   # protospacer strand that implies

pile <- pile %>%
  mutate(alt_base = unname(alt_of[ref])) %>%
  filter(!is.na(alt_base)) %>%
  mutate(alt_pct = ifelse(alt_base == "T", T, A) / n * 100,
         ref_n   = case_when(ref == "A" ~ A, ref == "C" ~ C,
                             ref == "G" ~ G, ref == "T" ~ T),
         nonref_frac = 1 - ref_n / n) %>%
  select(reference, sample, pos, ref, alt_base, n, alt_pct, nonref_frac)

wt <- pile %>% filter(sample == "WT") %>%
  select(reference, pos, ref, alt_base,
         wt_n = n, wt_pct = alt_pct, wt_nonref = nonref_frac)

## ==========================================================================
## 3. Call edits
##
## Positions where the wild-type library already carries a large second base
## are the cell line's other allele, not an edit: each reference is a single
## allele and the pileup is unphased, so those positions are masked, not
## subtracted.
## ==========================================================================

edits <- pile %>%
  filter(sample != "WT") %>%
  inner_join(wt, by = c("reference","pos","ref","alt_base")) %>%
  filter(n >= MIN_DEPTH, wt_n >= MIN_DEPTH, wt_nonref <= HET_MAX) %>%
  mutate(delta_pct     = alt_pct - wt_pct,
         change        = paste0(ref, ">", alt_base),
         edited_strand = unname(strand_of[ref])) %>%
  filter(delta_pct >= DELTA_MIN)

exons <- read.csv(file.path(data_dir, "exons_ont.csv"), stringsAsFactors = FALSE)

edits$exon <- mapply(function(rf, p) {
  hit <- exons$exon[exons$reference == rf & exons$start <= p & exons$end >= p]
  if (length(hit)) hit[1] else "intron/UTR"
}, edits$reference, edits$pos)

message(sprintf("%d edit calls across %d positions",
                nrow(edits), n_distinct(paste(edits$reference, edits$pos))))

## ==========================================================================
## 4. Candidate guides for each edited position
##
## The library tiles at single-base steps, so most positions sit inside
## several guides' windows. A guide is a candidate only if the position is
## inside its protospacer at position 4-8 AND its strand is consistent with
## the substitution seen. Interpolated guides have no known strand and match
## either; that is the conservative choice, since it pushes sites into the
## ambiguous tier rather than producing a confident wrong call.
## ==========================================================================

guides <- read.csv(file.path(data_dir, "guides_ont.csv"), stringsAsFactors = FALSE) %>%
  filter(!sgrna %in% DROP)

cand <- edits %>%
  select(reference, sample, pos, change, edited_strand) %>%
  inner_join(guides, by = "reference", relationship = "many-to-many") %>%
  filter(pos >= start, pos <= end,
         strand == "?" | strand == edited_strand) %>%
  mutate(eff_strand = ifelse(strand == "?", edited_strand, strand),
         pos_in_protospacer = ifelse(eff_strand == "+",
                                     pos - start + 1, end - pos + 1)) %>%
  filter(pos_in_protospacer >= CBE_WINDOW[1],
         pos_in_protospacer <= CBE_WINDOW[2])

## ==========================================================================
## 5. Confidence tier, and a single guide where one is identifiable
##
## unique            one candidate
## screen-supported  several candidates, exactly one of which was enriched
##                   anywhere in the pooled screen
## ambiguous         several candidates, none or more than one enriched
## none              no strand-consistent in-window guide
## ==========================================================================

enriched <- bind_rows(lapply(seq_len(nrow(CONTRASTS)), function(i) {
  read.delim(file.path(data_dir, CONTRASTS$file[i]), stringsAsFactors = FALSE) %>%
    transmute(sgrna, hit = FDR < FDR_CUT & LFC > 0)
})) %>%
  filter(!sgrna %in% DROP) %>%
  group_by(sgrna) %>% summarise(enriched = any(hit), .groups = "drop")

tier <- cand %>%
  left_join(enriched, by = "sgrna") %>%
  mutate(enriched = tidyr::replace_na(enriched, FALSE)) %>%
  group_by(reference, sample, pos, change) %>%
  summarise(n_candidates = n(),
            n_enriched   = sum(enriched),
            candidates   = paste(sgrna, collapse = "|"),
            sole         = first(sgrna),
            sole_enr     = ifelse(sum(enriched) == 1, sgrna[enriched][1], NA_character_),
            .groups = "drop") %>%
  mutate(confidence  = case_when(n_candidates == 1 ~ "unique",
                                 n_enriched  == 1 ~ "screen-supported",
                                 TRUE             ~ "ambiguous"),
         attribution = case_when(confidence == "unique"           ~ sole,
                                 confidence == "screen-supported" ~ sole_enr,
                                 TRUE                             ~ NA_character_))

edits <- edits %>%
  left_join(tier %>% select(reference, sample, pos, change, n_candidates,
                            candidates, confidence, attribution),
            by = c("reference","sample","pos","change")) %>%
  mutate(n_candidates = tidyr::replace_na(n_candidates, 0L),
         confidence   = tidyr::replace_na(confidence, "none"),
         attributable = confidence %in% c("unique","screen-supported"))

message(paste(capture.output(table(edits$confidence)), collapse = "\n"))

write.csv(edits %>%
            select(reference, sample, pos, exon, change, wt_pct, sample_pct = alt_pct,
                   delta_pct, depth_sample = n, n_candidates, candidates,
                   confidence, attribution, edited_strand) %>%
            arrange(reference, sample, desc(delta_pct)),
          file.path(out_dir, "ont_edits.csv"), row.names = FALSE)

## ==========================================================================
## 6. One panel
## ==========================================================================

YMAX   <- max(edits$delta_pct) * 1.28
YFLOOR <- -YMAX * 0.215

ref_len <- c(A = max(pile$pos[pile$reference == "A"]),
             B = max(pile$pos[pile$reference == "B"]))
atg     <- c(A = min(exons$start[exons$reference == "A"]),
             B = min(exons$start[exons$reference == "B"]))

## thin the labels: strongest first, nothing within SEP_FRAC of a kept label
thin <- function(d, L) {
  d <- d %>% filter(attributable) %>% arrange(desc(delta_pct))
  keep <- integer(0)
  for (i in seq_len(nrow(d))) {
    if (length(keep) >= N_LABEL) break
    if (!any(abs(d$pos[i] - d$pos[keep]) < L * SEP_FRAC)) keep <- c(keep, i)
  }
  d[keep, , drop = FALSE]
}

panel <- function(ref, samp, is_bottom, is_top) {
  L  <- ref_len[[ref]]
  ex <- exons %>% filter(reference == ref)
  gd <- guides %>% filter(reference == ref)
  d  <- edits  %>% filter(reference == ref, sample == samp)
  col <- samp_col[[samp]]

  ## track geometry, drawn on the bottom row only
  GT1 <- if (is_bottom) -YMAX * 0.045 else 0
  GT0 <- if (is_bottom) -YMAX * 0.095 else 0
  EX1 <- if (is_bottom) -YMAX * 0.115 else 0
  EX0 <- if (is_bottom) -YMAX * 0.185 else 0

  lab <- thin(d, L) %>%
    mutate(text = paste0(sub("HLA_ABC_", "g", attribution),
                         ifelse(confidence == "screen-supported", "†", ""),
                         " ", change, pos))

  p <- ggplot() +
    ## exon shading behind the data
    geom_rect(data = ex, aes(xmin = start, xmax = end, ymin = 0, ymax = YMAX),
              fill = tab_cb10[["palegray"]], alpha = 0.33) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_segment(data = d, aes(x = pos, xend = pos, y = 0, yend = delta_pct),
                 colour = col, linewidth = 0.3, alpha = 0.6) +
    ## fill set directly, not through a scale: the guide track below needs
    ## the fill scale for its own two colours
    geom_point(data = d, aes(pos, delta_pct), shape = 21, colour = col,
               size = 1.5, stroke = 0.45,
               fill = ifelse(d$attributable, col, "white")) +
    geom_text(data = lab, aes(pos, delta_pct, label = text),
              vjust = -0.9, size = 2.1, colour = "grey20") +
    annotate("text", x = L, y = YMAX, hjust = 1, vjust = 1.2, size = 2.6,
             colour = "grey55",
             label = sprintf("%d edited positions   •   %d attributable   •   max Δ %.1f%%",
                             nrow(d), sum(d$attributable), max(c(d$delta_pct, 0)))) +
    coord_cartesian(xlim = c(0, L), ylim = c(YFLOOR, YMAX), expand = FALSE) +
    labs(x = NULL, y = paste0(samp, "\nΔ edit %")) +
    theme_classic(base_size = 11) +
    theme(axis.title.y = element_text(size = 9, colour = col, face = "bold"),
          axis.text    = element_text(size = 8),
          plot.title   = element_text(size = 12, face = "bold", colour = gene_col[[ref]]),
          panel.grid.major.y = element_line(linewidth = 0.25, colour = "grey94"))

  if (is_bottom) {
    p <- p +
      ## transcript line, exon boxes, guide track
      annotate("segment", x = atg[[ref]], xend = L,
               y = (EX0 + EX1) / 2, yend = (EX0 + EX1) / 2,
               colour = "grey65", linewidth = 0.35) +
      geom_rect(data = gd, aes(xmin = start, xmax = end, ymin = GT0, ymax = GT1,
                               fill = placement),
                inherit.aes = FALSE, alpha = 0.85) +
      scale_fill_manual(values = c(exact = "#7B848F", inferred = "#CBD2D8"),
                        guide = "none") +
      geom_rect(data = ex, aes(xmin = start, xmax = end, ymin = EX0, ymax = EX1),
                fill = gene_col[[ref]]) +
      geom_text(data = ex, aes((start + end) / 2, (EX0 + EX1) / 2, label = exon),
                colour = "white", fontface = "bold", size = 2.1) +
      annotate("text", x = L * 0.004, y = (GT0 + GT1) / 2, label = "guides",
               hjust = 0, size = 2, colour = "grey55") +
      labs(x = "Position in alignment reference (bp)") +
      theme(axis.title.x = element_text(size = 9.5))
  }
  if (is_top) p <- p + ggtitle(PANEL_TITLE[[ref]])
  p
}

## ==========================================================================
## 7. Assemble
## ==========================================================================

panels <- list()
for (i in 1:3) for (ref in c("A","B")) {
  panels[[length(panels) + 1]] <- panel(ref, ROWS[[ref]][i],
                                        is_bottom = (i == 3), is_top = (i == 1))
}

cap <- paste0(
 "ATTRIBUTION. The library tiles at single-base steps, so most edited positions sit inside several guides' editing windows and bulk pileup cannot say which guide acted.\n",
 "Candidates are restricted to guides on the strand consistent with the observed change (C>T requires a + strand protospacer, G>A a - strand one) with the position at\n",
 "protospacer 4-8. Of the calls: those with exactly one candidate are filled and labelled; those that are ambiguous but contain exactly one guide enriched in the pooled\n",
 "screen are filled and labelled with a dagger; the rest are drawn open and unlabelled. Full candidate lists are in ont_edits.csv.\n",
 "Faceted by sorted population on a single shared y-axis. AB+ edits reach only ~5% against ~20% in the knockouts. Exon model derived de novo from each ONT reference;\n",
 "guide track on the bottom row only (dark = exact 20-nt match, pale = interpolated). Filters: depth >= 200, wild-type non-reference < 10%, CBE signature, delta >= 2%.")

fig <- wrap_plots(panels, ncol = 2, byrow = TRUE) +
  plot_annotation(
    title   = "ONT-measured base edits by sorted population, wild-type subtracted",
    caption = cap,
    theme = theme(plot.title   = element_text(face = "bold", size = 13.5),
                  plot.caption = element_text(size = 7, colour = "grey50",
                                              hjust = 0, lineheight = 1.45)))

ggsave(file.path(out_dir, "Fig10_ont_edits.pdf"), fig,
       width = 13.4, height = 11.0, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig10_ont_edits.png"), fig,
       width = 13.4, height = 11.0, dpi = 400)

## per-panel summary, matching the numbers printed on the figure
edits %>%
  group_by(reference, sample) %>%
  summarise(n = n(), max = max(delta_pct), median = median(delta_pct),
            attributable = sum(attributable), .groups = "drop") %>%
  as.data.frame() %>% print()

message("Wrote Fig10_ont_edits.{pdf,png} and ont_edits.csv to ", out_dir)
sessionInfo()
