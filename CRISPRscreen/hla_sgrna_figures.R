###############################################################################
## HLA class I CBE / NG sgRNA panel — figure generation
##
## Reproduces:
##   Fig 1  Venn diagram of target-family coverage across HLA-A / -B / -C
##   Fig 2  Protospacer positions mapped onto the HLA class I exon model
##
## Inputs (place in `data_dir`):
##   A_NNN.csv, B_NNN.csv, C_NNN.csv   per-allele guide tables
##   final_guides.txt                  one 20-nt protospacer per line (n = 149)
##
## Dependencies: ggplot2, dplyr  (no venn / eulerr package required)
## Palette:      Tableau Colorblind 10
###############################################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

## ==========================================================================
## 1. Configuration
## ==========================================================================

data_dir   <- "."
guide_file <- file.path(data_dir, "final_guides.txt")
out_dir    <- "."

GENES  <- c("A", "B", "C")
REF    <- c(A = "A*01:01", B = "B*07:02", C = "C*07:02")  # coordinate anchors
ENZYME <- "CBE"

## Exon 1 of HLA class I genes is 73 bp of coding sequence; everything
## upstream of it in the IMGT genomic record is 5'UTR.
EXON1_LEN <- 73L

## ---- Tableau Colorblind 10 -----------------------------------------------
tab_cb10 <- c(
  blue       = "#1170AA", orange     = "#FC7D0B", gray       = "#A3ACB9",
  slate      = "#57606C", ltblue     = "#5FA2CE", burnt      = "#C85200",
  midgray    = "#7B848F", paleblue   = "#A3CCE9", paleorange = "#FFBC79",
  palegray   = "#C8D0D9"
)

## Two independent roles, two independent ggplot scales:
##   gene identity  -> `colour` (Venn fills, exon outlines, strip text)
##   edit class     -> `fill`   (guide points)
gene_col <- c(A = tab_cb10[["blue"]],
              B = tab_cb10[["orange"]],
              C = tab_cb10[["slate"]])

class_col <- c(earlystop = tab_cb10[["burnt"]],
               donor     = tab_cb10[["ltblue"]],
               acceptor  = tab_cb10[["midgray"]])

class_lab <- c(earlystop = "Early stop",
               donor     = "Splice donor",
               acceptor  = "Splice acceptor")

EXON_FILL  <- tab_cb10[["palegray"]]
SHADE_FILL <- tab_cb10[["palegray"]]

## ==========================================================================
## 2. Load data
## ==========================================================================

final_guides <- readLines(guide_file)
final_guides <- trimws(final_guides)
final_guides <- final_guides[nzchar(final_guides)]
stopifnot(!anyDuplicated(final_guides),
          all(nchar(final_guides) == 20L))
message(sprintf("Final guide list: %d protospacers", length(final_guides)))

read_gene <- function(g) {
  df <- read.csv(file.path(data_dir, paste0(g, "_NNN.csv")),
                 stringsAsFactors = FALSE, na.strings = c("NA", ""))
  df$genomic_position    <- as.integer(df$genomic_position)
  df$cbe_splice_position <- as.integer(df$cbe_splice_position)
  df$gene <- g
  df
}

raw <- setNames(lapply(GENES, read_gene), GENES)

## Guides from the final panel, CBE rows only
panel <- lapply(GENES, function(g) {
  raw[[g]] %>%
    filter(enzyme == ENZYME, protospacer %in% final_guides)
})
names(panel) <- GENES

stopifnot(all(final_guides %in%
              unique(unlist(lapply(panel, function(d) d$protospacer)))))

## ==========================================================================
## 3. Exon structure, derived from the CBE splice-site annotations
##
## For a guide annotated as targeting a splice site, `cbe_splice_position`
## is the 1-based offset of the edited C within the protospacer. The genomic
## coordinate of the junction is therefore invariant across the sliding
## window of guides that tile it:
##     '-' strand :  site = genomic_position - cbe_splice_position
##     '+' strand :  site = genomic_position + cbe_splice_position
## Recovering these gives 7 acceptors + 7 donors per gene, which reproduce
## the canonical class I exon lengths (270/276/276/117/33/48 bp).
## ==========================================================================

splice_sites <- function(df, ref) {
  d <- df %>%
    filter(allele == ref,
           CRISPR_target %in% c("donor", "acceptor"),
           !is.na(cbe_splice_position)) %>%
    mutate(site = ifelse(strand == "-",
                         genomic_position - cbe_splice_position,
                         genomic_position + cbe_splice_position))
  list(acceptor = sort(unique(d$site[d$CRISPR_target == "acceptor"])),
       donor    = sort(unique(d$site[d$CRISPR_target == "donor"])))
}

build_exons <- function(ss, gene_end, gene) {
  acc <- ss$acceptor
  don <- ss$donor
  stopifnot(length(don) >= 1L, length(acc) >= 1L)

  ex <- data.frame(gene     = gene,
                   exon     = "1",
                   start    = don[1] - EXON1_LEN,
                   end      = don[1] - 1L,
                   inferred = FALSE,
                   stringsAsFactors = FALSE)

  for (i in seq_along(acc)) {
    s <- acc[i] + 1L
    e <- if (i + 1L <= length(don)) don[i + 1L] - 1L else gene_end
    ex <- rbind(ex, data.frame(gene = gene, exon = as.character(i + 1L),
                               start = s, end = e, inferred = FALSE,
                               stringsAsFactors = FALSE))
  }

  ## IMGT HLA-B genomic sequences do not extend past the exon 7 acceptor,
  ## so its donor site cannot be recovered. Draw exon 7 at the canonical
  ## 48 bp and flag it as inferred.
  if (gene == "B") {
    n <- nrow(ex)
    ex$end[n]      <- acc[length(acc)] + 48L
    ex$inferred[n] <- TRUE
  }
  ex
}

exon_tbl <- list(); utr_tbl <- list(); span_tbl <- list()

for (g in GENES) {
  ref      <- REF[[g]]
  ss       <- splice_sites(raw[[g]], ref)
  gene_end <- max(raw[[g]]$genomic_position[raw[[g]]$allele == ref],
                  na.rm = TRUE) + 23L

  exon_tbl[[g]] <- build_exons(ss, gene_end, g)
  utr_tbl[[g]]  <- data.frame(gene = g, start = 1L,
                              end = ss$donor[1] - EXON1_LEN - 1L,
                              stringsAsFactors = FALSE)
  span_tbl[[g]] <- data.frame(gene = g, start = 1L, end = gene_end,
                              stringsAsFactors = FALSE)

  lens <- with(exon_tbl[[g]], end - start + 1L)
  message(sprintf("%s (%s): %d exons, lengths %s",
                  g, ref, nrow(exon_tbl[[g]]), paste(lens, collapse = "/")))
}

exons     <- bind_rows(exon_tbl)
utr5      <- bind_rows(utr_tbl)
gene_span <- bind_rows(span_tbl)

## Sanity check: exons 2-6 must match canonical class I lengths.
## (HLA-C exon 5 is 120 bp, not 117 — a real C-specific difference.)
chk <- exons %>%
  filter(exon %in% as.character(2:6)) %>%
  mutate(len = end - start + 1L) %>%
  select(gene, exon, len)
print(chk)

## ==========================================================================
## 4. Figure 1 — Venn diagram of target-family coverage
## ==========================================================================

sets <- lapply(panel, function(d) unique(d$protospacer))
A <- sets$A; B <- sets$B; C <- sets$C

venn_n <- c(
  A_only = length(setdiff(A, union(B, C))),
  B_only = length(setdiff(B, union(A, C))),
  C_only = length(setdiff(C, union(A, B))),
  AB     = length(setdiff(intersect(A, B), C)),
  AC     = length(setdiff(intersect(A, C), B)),
  BC     = length(setdiff(intersect(B, C), A)),
  ABC    = length(intersect(intersect(A, B), C))
)
stopifnot(sum(venn_n) == length(final_guides))
message("Venn regions: ", paste(names(venn_n), venn_n, sep = "=", collapse = ", "))

circle_df <- function(x0, y0, r, gene, n = 361) {
  th <- seq(0, 2 * pi, length.out = n)
  data.frame(x = x0 + r * cos(th), y = y0 + r * sin(th),
             gene = gene, stringsAsFactors = FALSE)
}

R_CIRC <- 0.64
circles <- bind_rows(
  circle_df(-0.34,  0.20, R_CIRC, "A"),
  circle_df( 0.34,  0.20, R_CIRC, "B"),
  circle_df( 0.00, -0.36, R_CIRC, "C")
)

venn_lab <- data.frame(
  x     = c(-0.70,  0.70,  0.00,  0.00, -0.44,  0.44,  0.00),
  y     = c( 0.34,  0.34, -0.74,  0.56, -0.22, -0.22,  0.06),
  label = as.character(venn_n[c("A_only","B_only","C_only","AB","AC","BC","ABC")]),
  size  = c(5.4, 5.4, 5.4, 5.4, 5.4, 5.4, 7.6),
  stringsAsFactors = FALSE
)

gene_lab <- data.frame(
  x    = c(-0.88, 0.88, 0.00),
  y    = c( 1.00, 1.00, -1.22),
  gene = GENES,
  n    = sapply(GENES, function(g) length(sets[[g]])),
  stringsAsFactors = FALSE
)

p1 <- ggplot() +
  geom_polygon(data = circles, aes(x, y, group = gene, fill = gene),
               alpha = 0.42, colour = NA) +
  geom_path(data = circles, aes(x, y, group = gene, colour = gene),
            linewidth = 0.8) +
  geom_text(data = venn_lab, aes(x, y, label = label, size = size),
            fontface = "bold", colour = "grey10", show.legend = FALSE) +
  geom_text(data = gene_lab, aes(x, y, label = paste0("HLA-", gene), colour = gene),
            fontface = "bold", size = 6, show.legend = FALSE) +
  geom_text(data = gene_lab, aes(x, y - 0.155, label = paste("n =", n), colour = gene),
            size = 3.8, alpha = 0.9, show.legend = FALSE) +
  scale_fill_manual(values = gene_col) +
  scale_colour_manual(values = gene_col) +
  scale_size_identity() +
  coord_equal(xlim = c(-1.35, 1.35), ylim = c(-1.62, 1.38)) +
  labs(
    title    = "Target-family coverage of the final CBE / NG sgRNA panel",
    subtitle = sprintf("%d guides • unique protospacer", length(final_guides)),
    caption  = sprintf(
      "%d of %d guides (%.0f%%) target all three class I families; %d are HLA-B/C–restricted.",
      venn_n[["ABC"]], length(final_guides),
      100 * venn_n[["ABC"]] / length(final_guides), venn_n[["BC"]])
  ) +
  theme_void(base_size = 11) +
  theme(
    legend.position = "none",
    plot.title    = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 10.5, colour = "grey40", hjust = 0.5),
    plot.caption  = element_text(size = 9.5, colour = "grey25",
                                 face = "italic", hjust = 0.5),
    plot.margin   = margin(10, 10, 10, 10)
  )

ggsave(file.path(out_dir, "Fig1_venn_final149.pdf"), p1,
       width = 7.2, height = 6.6, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig1_venn_final149.png"), p1,
       width = 7.2, height = 6.6, dpi = 400)

## ==========================================================================
## 5. Figure 2 — protospacer positions on the exon model
## ==========================================================================

## Guides are placed in the coordinate frame of the reference allele. Guides
## absent from that allele cannot be positioned and are reported, not drawn.
place_guides <- function(d, g) {
  ref <- REF[[g]]
  d %>%
    filter(allele == ref) %>%
    group_by(protospacer) %>%
    summarise(
      pos    = min(genomic_position),
      target = if (any(CRISPR_target == "earlystop")) "earlystop"
               else sort(unique(CRISPR_target))[1],
      .groups = "drop"
    ) %>%
    mutate(gene = g)
}

guides <- bind_rows(lapply(GENES, function(g) place_guides(panel[[g]], g)))

placed <- guides %>% count(gene, name = "placed")
total  <- data.frame(gene = GENES,
                     total = sapply(GENES, function(g) length(sets[[g]])),
                     stringsAsFactors = FALSE)
cover  <- left_join(total, placed, by = "gene") %>%
  mutate(strip = sprintf("HLA-%s   •   %s   •   %d/%d guides placed",
                         gene, REF[gene], placed, total))
message("Guides placed per reference allele:")
print(cover)

## ---- geometry -------------------------------------------------------------
BIN    <- 14      # bp per stacking bin
STEP   <- 1.0     # vertical spacing between stacked points
Y0     <- 0.55    # y of the first point in a stack
GM_TOP <- -0.95   # gene model: top of exon boxes
GM_BOT <- -2.35   # gene model: bottom of exon boxes
INTRON <- -1.65   # gene model: intron line

stacks <- guides %>%
  mutate(bin = pos %/% BIN,
         ord = match(target, c("earlystop", "donor", "acceptor"))) %>%
  arrange(gene, bin, ord) %>%
  group_by(gene, bin) %>%
  mutate(k = row_number(),
         xc = bin * BIN + BIN / 2,
         y  = Y0 + (k - 1) * STEP) %>%
  ungroup()

YTOP <- Y0 + max(stacks$k) * STEP + 1.3

stems <- stacks %>%
  group_by(gene, bin, xc) %>%
  summarise(ytop = max(y), .groups = "drop")

exons_sh <- exons %>% mutate(ymin = GM_BOT, ymax = YTOP)

## Intron chevrons
chevrons <- bind_rows(lapply(GENES, function(g) {
  e <- gene_span$end[gene_span$gene == g]
  data.frame(gene = g, x = seq(60, e, by = 110), stringsAsFactors = FALSE)
}))
CH_DX <- 9; CH_DY <- 0.16

p2 <- ggplot() +
  ## exon shading across the full panel height
  geom_rect(data = exons_sh,
            aes(xmin = start, xmax = end, ymin = ymin, ymax = ymax),
            fill = SHADE_FILL, alpha = 0.33) +
  ## intron line + direction chevrons
  geom_segment(data = gene_span,
               aes(x = start, xend = end, y = INTRON, yend = INTRON),
               colour = "grey65", linewidth = 0.45) +
  geom_segment(data = chevrons,
               aes(x = x - CH_DX, xend = x, y = INTRON - CH_DY, yend = INTRON),
               colour = "grey78", linewidth = 0.3) +
  geom_segment(data = chevrons,
               aes(x = x - CH_DX, xend = x, y = INTRON + CH_DY, yend = INTRON),
               colour = "grey78", linewidth = 0.3) +
  ## 5'UTR
  geom_rect(data = utr5,
            aes(xmin = start, xmax = end,
                ymin = INTRON - 0.40, ymax = INTRON + 0.40, colour = gene),
            fill = "white", linewidth = 0.4, show.legend = FALSE) +
  ## exons (dashed outline where inferred)
  geom_rect(data = exons,
            aes(xmin = start, xmax = end, ymin = GM_BOT, ymax = GM_TOP,
                colour = gene, linetype = inferred),
            fill = EXON_FILL, linewidth = 0.45, show.legend = FALSE) +
  geom_text(data = exons,
            aes(x = (start + end) / 2, y = (GM_BOT + GM_TOP) / 2,
                label = paste0("E", exon)),
            size = 2.5, fontface = "bold", colour = "grey25") +
  ## guide stacks
  geom_segment(data = stems,
               aes(x = xc, xend = xc, y = GM_TOP, yend = ytop),
               colour = "grey85", linewidth = 0.25) +
  geom_point(data = stacks,
             aes(x = xc, y = y, fill = target),
             shape = 21, colour = "white", stroke = 0.35, size = 2.4) +
  scale_colour_manual(values = gene_col, guide = "none") +
  scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"),
                        guide = "none") +
  scale_fill_manual(values = class_col, labels = class_lab, name = NULL) +
  scale_y_continuous(breaks = Y0 + (seq_len(max(stacks$k)) - 1) * STEP,
                     labels = seq_len(max(stacks$k)),
                     limits = c(GM_BOT - 1.1, YTOP)) +
  facet_wrap(~ gene, ncol = 1, scales = "free_x",
             labeller = labeller(gene = setNames(cover$strip, cover$gene))) +
  labs(
    title = "Protospacer positions of the final CBE / NG sgRNA panel on the HLA class I gene model",
    x = "Position in reference allele (bp from start of IMGT genomic sequence)",
    y = "sgRNAs",
    caption = paste(
      "Exon boundaries derived from CBE splice-site annotations in each reference allele.",
      "HLA-B exon 7 (dashed) extrapolated at 48 bp: IMGT HLA-B genomic sequences do not resolve its donor site.")
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position   = "top",
    legend.justification = "left",
    legend.text       = element_text(size = 9.5),
    strip.background  = element_blank(),
    strip.text        = element_text(face = "bold", size = 11, hjust = 0),
    axis.line.x       = element_blank(),
    axis.ticks.x      = element_line(colour = "grey50", linewidth = 0.3),
    axis.text         = element_text(size = 9),
    plot.title        = element_text(face = "bold", size = 13),
    plot.caption      = element_text(size = 7.8, colour = "grey45", hjust = 0),
    panel.spacing     = grid::unit(1.1, "lines")
  )

ggsave(file.path(out_dir, "Fig2_exonmap_final149.pdf"), p2,
       width = 11.2, height = 9.4, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig2_exonmap_final149.png"), p2,
       width = 11.2, height = 9.4, dpi = 400)

## ==========================================================================
## 6. Supplementary table — per-guide annotation
## ==========================================================================

exon_of <- function(g, p) {
  if (is.na(p)) return(NA_character_)
  e <- exons[exons$gene == g, ]
  hit <- which(e$start <= p & p <= e$end)
  if (length(hit)) paste0("E", e$exon[hit[1]]) else "intron/UTR"
}

per_gene <- lapply(GENES, function(g) {
  ref <- REF[[g]]
  panel[[g]] %>%
    group_by(protospacer) %>%
    summarise(
      alleles = n_distinct(allele),
      targets = paste(sort(unique(CRISPR_target)), collapse = "|"),
      pams    = paste(sort(unique(pam)), collapse = "|"),
      refpos  = suppressWarnings(min(genomic_position[allele == ref])),
      .groups = "drop"
    ) %>%
    mutate(refpos = ifelse(is.finite(refpos), refpos, NA_integer_),
           gene = g)
})
names(per_gene) <- GENES

ann <- data.frame(protospacer = final_guides, stringsAsFactors = FALSE)
for (g in GENES) {
  pg <- per_gene[[g]]
  idx <- match(ann$protospacer, pg$protospacer)
  ann[[paste0(g, "_alleles")]] <- ifelse(is.na(idx), 0L, pg$alleles[idx])
  ann[[paste0(g, "_refpos")]]  <- pg$refpos[idx]
  ann[[paste0(g, "_exon")]]    <- vapply(pg$refpos[idx],
                                         function(p) exon_of(g, p), character(1))
  ann[[paste0(g, "_targets")]] <- pg$targets[idx]
  ann[[paste0(g, "_pams")]]    <- pg$pams[idx]
}

ann$families_targeted <- apply(
  ann[, paste0(GENES, "_alleles"), drop = FALSE], 1,
  function(r) paste(GENES[r > 0], collapse = ""))
ann$n_families   <- nchar(ann$families_targeted)
ann$total_alleles <- rowSums(ann[, paste0(GENES, "_alleles"), drop = FALSE])
ann <- ann[order(-ann$n_families, -ann$total_alleles), ]

write.csv(ann, file.path(out_dir, "final149_annotation.csv"), row.names = FALSE)

message("Done. Wrote Fig1, Fig2 (pdf + png) and final149_annotation.csv to ", out_dir)
sessionInfo()
