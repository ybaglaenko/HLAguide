###############################################################################
## HLA class II CBE / NG sgRNA panel — figure generation
##
## Companion to hla_sgrna_figures.R (class I). Same palette, same derivation
## of exon structure from CBE splice-site annotations, same interpolation of
## off-reference guides. Differs in three ways:
##   * six genes (DPA1/DPB1, DQA1/DQB1, DRA/DRB1) rather than three
##   * the Venn pools alpha + beta chain into a locus (DP / DQ / DR), because
##     no guide targets more than two genes and none targets all three loci
##   * the gene model uses a compressed-intron axis: exons keep true bp width,
##     introns and unresolved flanks collapse to a fixed display width
##
## Reproduces:
##   Fig 3  Venn of target-locus coverage (DP / DQ / DR)
##   Fig 4  Protospacer positions, exons to scale, introns compressed
##
## Inputs (place in `data_dir`):
##   DPA1_NNN.csv DPB1_NNN.csv DQA1_NNN.csv DQB1_NNN.csv DRA_NNN.csv DRB1_NNN.csv
##   final_guides_classII.txt     one 20-nt protospacer per line (n = 211)
##
## Dependencies: ggplot2, dplyr
###############################################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

## ==========================================================================
## 1. Configuration
## ==========================================================================

data_dir   <- "."
guide_file <- file.path(data_dir, "final_guides_classII.txt")
out_dir    <- "."

GENES  <- c("DPA1", "DPB1", "DQA1", "DQB1", "DRA", "DRB1")
LOCUS  <- c(DPA1 = "DP", DPB1 = "DP", DQA1 = "DQ",
            DQB1 = "DQ", DRA  = "DR", DRB1 = "DR")
LOCI   <- c("DP", "DQ", "DR")
ENZYME <- "CBE"

## Reference allele per gene. Unlike class I there is no established
## convention, so by default the best-covering allele is chosen per gene
## (this places all 211 guides exactly, with no interpolation needed).
## Set REF_MODE <- "fixed" and fill REF_FIXED to override.
REF_MODE  <- "best"
REF_FIXED <- c(DPA1 = "DPA1*02:02", DPB1 = "DPB1*03:01", DQA1 = "DQA1*01:01",
               DQB1 = "DQB1*03:01", DRA  = "DRA*01:01",  DRB1 = "DRB1*04:01")

## Display width for compressed segments (arbitrary units on the x-axis)
GAP_INTRON <- 95
GAP_FLANK  <- 150

## ---- Tableau Colorblind 10 -----------------------------------------------
tab_cb10 <- c(
  blue       = "#1170AA", orange     = "#FC7D0B", gray       = "#A3ACB9",
  slate      = "#57606C", ltblue     = "#5FA2CE", burnt      = "#C85200",
  midgray    = "#7B848F", paleblue   = "#A3CCE9", paleorange = "#FFBC79",
  palegray   = "#C8D0D9"
)

locus_col <- c(DP = tab_cb10[["blue"]],
               DQ = tab_cb10[["orange"]],
               DR = tab_cb10[["slate"]])

## Edit classes are separated by lightness as well as hue, so that none of
## them collides with the grey used for the DR locus.
class_col <- c(earlystop = tab_cb10[["burnt"]],
               donor     = tab_cb10[["blue"]],
               acceptor  = tab_cb10[["paleorange"]])

class_lab <- c(earlystop = "Early stop",
               donor     = "Splice donor",
               acceptor  = "Splice acceptor")

## ==========================================================================
## 2. Load data
## ==========================================================================

final_guides <- trimws(readLines(guide_file))
final_guides <- final_guides[nzchar(final_guides)]
stopifnot(!anyDuplicated(final_guides), all(nchar(final_guides) == 20L))
message(sprintf("Final class II guide list: %d protospacers", length(final_guides)))

read_gene <- function(g) {
  df <- read.csv(file.path(data_dir, paste0(g, "_NNN.csv")),
                 stringsAsFactors = FALSE, na.strings = c("NA", ""))
  df$genomic_position    <- as.integer(df$genomic_position)
  df$cbe_splice_position <- as.integer(df$cbe_splice_position)
  df$gene <- g
  df[df$enzyme == ENZYME, ]
}

raw <- setNames(lapply(GENES, read_gene), GENES)

## allele -> protospacer -> min position, over all CBE rows
allele_maps <- lapply(GENES, function(g) {
  raw[[g]] %>%
    group_by(allele, protospacer) %>%
    summarise(pos = min(genomic_position), .groups = "drop")
})
names(allele_maps) <- GENES

panel <- lapply(GENES, function(g) raw[[g]][raw[[g]]$protospacer %in% final_guides, ])
names(panel) <- GENES
sets <- lapply(panel, function(d) unique(d$protospacer))

stopifnot(all(final_guides %in% unique(unlist(sets))))

## ---- reference allele ------------------------------------------------------
REF <- if (REF_MODE == "fixed") REF_FIXED else {
  setNames(vapply(GENES, function(g) {
    am <- allele_maps[[g]]
    cov <- am %>%
      filter(protospacer %in% sets[[g]]) %>%
      count(allele, name = "n") %>%
      arrange(desc(n), allele)
    cov$allele[1]
  }, character(1)), GENES)
}
for (g in GENES) {
  ex <- sum(sets[[g]] %in% allele_maps[[g]]$protospacer[allele_maps[[g]]$allele == REF[[g]]])
  message(sprintf("%-5s ref = %-14s panel = %3d  exact = %3d",
                  g, REF[[g]], length(sets[[g]]), ex))
}

## ==========================================================================
## 3. Exon structure from CBE splice-site annotations
##
## Identical derivation to the class I script: for a splice-targeting guide,
##     '-' strand : site = genomic_position - cbe_splice_position
##     '+' strand : site = genomic_position + cbe_splice_position
## This recovers the canonical class II exon lengths: alpha chains give
## E2 = 246-249 bp and E3 = 282 bp; beta chains give E2 = 270, E3 = 282,
## E4 = 111 and E5 = 24 bp.
##
## Two boundaries are NOT recoverable and are drawn as dashed flanking boxes:
## the 5' end of exon 1, and the 3' end of the terminal exon. For the alpha
## chains one internal junction (E4/E5) is also unannotated, so the terminal
## flank there spans E4 + E5 + 3'UTR.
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

build_segments <- function(ss, gene_end, g) {
  acc <- ss$acceptor; don <- ss$donor
  stopifnot(length(acc) >= 1L, length(don) >= 1L)
  seg <- data.frame(gene = g, kind = "flank", label = "5′/E1",
                    start = 1L, end = don[1] - 1L, stringsAsFactors = FALSE)
  for (i in seq_along(acc)) {
    seg <- rbind(seg, data.frame(gene = g, kind = "intron", label = "",
                                 start = seg$end[nrow(seg)] + 1L, end = acc[i],
                                 stringsAsFactors = FALSE))
    if (i + 1L <= length(don)) {
      seg <- rbind(seg, data.frame(gene = g, kind = "exon",
                                   label = paste0("E", i + 1L),
                                   start = acc[i] + 1L, end = don[i + 1L] - 1L,
                                   stringsAsFactors = FALSE))
    } else {
      seg <- rbind(seg, data.frame(gene = g, kind = "flank",
                                   label = paste0("E", i + 1L, "/3′"),
                                   start = acc[i] + 1L, end = gene_end,
                                   stringsAsFactors = FALSE))
    }
  }
  seg$len <- seg$end - seg$start + 1L
  seg
}

segments <- bind_rows(lapply(GENES, function(g) {
  ref <- REF[[g]]
  ss  <- splice_sites(raw[[g]], ref)
  end <- max(raw[[g]]$genomic_position[raw[[g]]$allele == ref], na.rm = TRUE) + 23L
  s   <- build_segments(ss, end, g)
  message(sprintf("%-5s resolved exons: %s", g,
                  paste(sprintf("%s=%dbp", s$label[s$kind == "exon"],
                                s$len[s$kind == "exon"]), collapse = ", ")))
  s
}))

## ---- compressed-intron display axis ---------------------------------------
## Exons keep their true bp width; introns and flanks take a fixed width.
add_display <- function(s) {
  s <- s[order(s$start), ]
  w <- ifelse(s$kind == "exon", s$len,
              ifelse(s$kind == "flank", GAP_FLANK, GAP_INTRON))
  s$x1 <- cumsum(w)
  s$x0 <- s$x1 - w
  s
}
segments <- bind_rows(lapply(split(segments, segments$gene), add_display))

to_display <- function(seg_g, p) {
  hit <- which(seg_g$start <= p & p <= seg_g$end)
  if (!length(hit)) return(NA_real_)
  s <- seg_g[hit[1], ]
  f <- if (s$len > 1L) (p - s$start) / (s$len - 1L) else 0.5
  s$x0 + f * (s$x1 - s$x0)
}

## ==========================================================================
## 4. Guide placement (exact, else interpolated homologous position)
## ==========================================================================

MIN_ANCHORS <- 8L

build_anchor_map <- function(am, a, ref) {
  j <- inner_join(am %>% filter(allele == a)   %>% select(protospacer, x = pos),
                  am %>% filter(allele == ref) %>% select(protospacer, y = pos),
                  by = "protospacer")
  if (nrow(j) < MIN_ANCHORS) return(NULL)
  j <- j %>% group_by(x) %>% summarise(y = mean(y), .groups = "drop") %>% arrange(x)
  if (nrow(j) < MIN_ANCHORS) return(NULL)
  list(x = j$x, y = j$y)
}

place_guides <- function(g) {
  am  <- allele_maps[[g]]
  ref <- REF[[g]]
  maps <- Filter(Negate(is.null),
                 setNames(lapply(setdiff(unique(am$allele), ref),
                                 function(a) build_anchor_map(am, a, ref)),
                          setdiff(unique(am$allele), ref)))
  in_ref <- am %>% filter(allele == ref) %>% select(protospacer, pos)

  cls <- panel[[g]] %>%
    group_by(protospacer) %>%
    summarise(target = if (any(CRISPR_target == "earlystop")) "earlystop"
                       else sort(unique(CRISPR_target))[1], .groups = "drop")

  exact <- in_ref %>% filter(protospacer %in% sets[[g]]) %>% mutate(estimated = FALSE)
  need  <- setdiff(sets[[g]], exact$protospacer)
  extra <- bind_rows(lapply(need, function(p) {
    vals <- unlist(lapply(names(maps), function(a) {
      q <- am$pos[am$allele == a & am$protospacer == p]
      if (!length(q)) return(NULL)
      approx(maps[[a]]$x, maps[[a]]$y, xout = min(q), rule = 2)$y
    }))
    if (!length(vals)) return(NULL)
    data.frame(protospacer = p, pos = round(median(vals)), estimated = TRUE,
               stringsAsFactors = FALSE)
  }))

  seg_g <- segments[segments$gene == g, ]
  bind_rows(exact, extra) %>%
    left_join(cls, by = "protospacer") %>%
    mutate(gene = g,
           xd     = vapply(pos, function(p) to_display(seg_g, p), numeric(1)),
           in_exon = vapply(pos, function(p) {
             h <- which(seg_g$start <= p & p <= seg_g$end)
             length(h) > 0L && seg_g$kind[h[1]] == "exon"
           }, logical(1)))
}

guides <- bind_rows(lapply(GENES, place_guides))

cover <- guides %>%
  group_by(gene) %>%
  summarise(placed = n(), interp = sum(estimated), .groups = "drop") %>%
  left_join(data.frame(gene = GENES,
                       total = vapply(GENES, function(g) length(sets[[g]]), integer(1)),
                       stringsAsFactors = FALSE), by = "gene")
print(cover)
stopifnot(all(cover$placed == cover$total))

near <- vapply(which(!guides$in_exon), function(i) {
  s <- segments[segments$gene == guides$gene[i] & segments$kind == "exon", ]
  if (!nrow(s)) return(Inf)
  min(abs(guides$pos[i] - s$start), abs(guides$pos[i] - s$end))
}, numeric(1))
message(sprintf("Guides outside resolved exons: %d of %d; %d within 30 bp of an exon edge",
                sum(!guides$in_exon), nrow(guides), sum(near <= 30)))

## ==========================================================================
## 5. Figure 3 — locus Venn (DP / DQ / DR)
## ==========================================================================

loc_sets <- lapply(LOCI, function(k)
  unique(unlist(sets[names(LOCUS)[LOCUS == k]])))
names(loc_sets) <- LOCI
DP <- loc_sets$DP; DQ <- loc_sets$DQ; DR <- loc_sets$DR

venn_n <- c(
  DP_only = length(setdiff(DP, union(DQ, DR))),
  DQ_only = length(setdiff(DQ, union(DP, DR))),
  DR_only = length(setdiff(DR, union(DP, DQ))),
  DPDQ    = length(setdiff(intersect(DP, DQ), DR)),
  DPDR    = length(setdiff(intersect(DP, DR), DQ)),
  DQDR    = length(setdiff(intersect(DQ, DR), DP)),
  DPDQDR  = length(intersect(intersect(DP, DQ), DR))
)
stopifnot(sum(venn_n) == length(final_guides))
message("Locus Venn: ", paste(names(venn_n), venn_n, sep = "=", collapse = ", "))

circle_df <- function(x0, y0, r, k, n = 361) {
  th <- seq(0, 2 * pi, length.out = n)
  data.frame(x = x0 + r * cos(th), y = y0 + r * sin(th), locus = k,
             stringsAsFactors = FALSE)
}
R_CIRC  <- 0.64
circles <- bind_rows(circle_df(-0.34,  0.20, R_CIRC, "DP"),
                     circle_df( 0.34,  0.20, R_CIRC, "DQ"),
                     circle_df( 0.00, -0.36, R_CIRC, "DR"))

venn_lab <- data.frame(
  x     = c(-0.70, 0.70,  0.00, 0.00, -0.44, 0.44, 0.00),
  y     = c( 0.34, 0.34, -0.74, 0.56, -0.22, -0.22, 0.06),
  label = as.character(venn_n[c("DP_only","DQ_only","DR_only",
                                "DPDQ","DPDR","DQDR","DPDQDR")]),
  size  = c(5.4, 5.4, 5.4, 5.4, 5.4, 5.4, 7.6),
  grey  = c(rep(FALSE, 6), venn_n[["DPDQDR"]] == 0),
  stringsAsFactors = FALSE
)

loc_lab <- data.frame(
  x     = c(-0.88, 0.88, 0.00),
  y     = c( 1.05, 1.05, -1.22),
  locus = LOCI,
  genes = c("DPA1 + DPB1", "DQA1 + DQB1", "DRA + DRB1"),
  n     = vapply(LOCI, function(k) length(loc_sets[[k]]), integer(1)),
  stringsAsFactors = FALSE
)

p3 <- ggplot() +
  geom_polygon(data = circles, aes(x, y, group = locus, fill = locus),
               alpha = 0.42, colour = NA) +
  geom_path(data = circles, aes(x, y, group = locus, colour = locus),
            linewidth = 0.8) +
  geom_text(data = venn_lab,
            aes(x, y, label = label, size = size,
                colour = ifelse(grey, "zero", "lab")),
            fontface = "bold", show.legend = FALSE) +
  geom_text(data = loc_lab, aes(x, y, label = paste0("HLA-", locus), colour = locus),
            fontface = "bold", size = 6, show.legend = FALSE) +
  geom_text(data = loc_lab, aes(x, y - 0.15, label = genes, colour = locus),
            size = 3.3, alpha = 0.85, show.legend = FALSE) +
  geom_text(data = loc_lab, aes(x, y - 0.27, label = paste("n =", n), colour = locus),
            size = 3.7, alpha = 0.9, show.legend = FALSE) +
  scale_fill_manual(values = locus_col) +
  scale_colour_manual(values = c(locus_col, lab = "grey10", zero = "grey70")) +
  scale_size_identity() +
  coord_equal(xlim = c(-1.35, 1.35), ylim = c(-1.78, 1.42)) +
  labs(
    title    = "Target-locus coverage of the final class II CBE / NG sgRNA panel",
    subtitle = sprintf("%d guides • unique protospacer • pooled by locus (α + β chain)",
                       length(final_guides)),
    caption  = sprintf(paste0("No guide targets all three loci. Only %d of %d are shared between any two,\n",
                              "in contrast to class I where 47 of 149 were pan-family."),
                       venn_n[["DPDQ"]] + venn_n[["DPDR"]] + venn_n[["DQDR"]],
                       length(final_guides))
  ) +
  theme_void(base_size = 11) +
  theme(
    legend.position = "none",
    plot.title    = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 10.5, colour = "grey40", hjust = 0.5),
    plot.caption  = element_text(size = 9.5, colour = "grey25", face = "italic", hjust = 0.5),
    plot.margin   = margin(10, 10, 10, 10)
  )

ggsave(file.path(out_dir, "Fig3_venn_classII_locus.pdf"), p3,
       width = 7.2, height = 6.6, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig3_venn_classII_locus.png"), p3,
       width = 7.2, height = 6.6, dpi = 400)

## ==========================================================================
## 6. Figure 4 — exon map, introns compressed
## ==========================================================================

BIN_FRAC <- 0.012
STEP <- 1.0; Y0 <- 0.55
GM_TOP <- -0.95; GM_BOT <- -2.35; INTRON_Y <- -1.65

stacks <- bind_rows(lapply(GENES, function(g) {
  d <- guides[guides$gene == g & !is.na(guides$xd), ]
  W <- max(segments$x1[segments$gene == g])
  b <- W * BIN_FRAC
  d %>%
    mutate(bin = floor(xd / b),
           ord = match(target, c("earlystop", "donor", "acceptor"))) %>%
    arrange(bin, ord) %>%
    group_by(bin) %>%
    mutate(k = row_number(), xc = bin * b + b / 2, y = Y0 + (k - 1) * STEP) %>%
    ungroup()
}))

YTOP <- Y0 + max(stacks$k) * STEP + 0.9

exon_seg <- segments %>% filter(kind == "exon")   %>% mutate(locus = LOCUS[gene])
flank_seg<- segments %>% filter(kind == "flank")  %>% mutate(locus = LOCUS[gene])
intr_seg <- segments %>% filter(kind == "intron") %>% mutate(locus = LOCUS[gene],
              lab = ifelse(len >= 1000, paste0(round(len / 1000), "kb"), paste0(len, "bp")))
gene_line<- segments %>% group_by(gene) %>% summarise(x1 = max(x1), .groups = "drop")
stems    <- stacks %>% group_by(gene, xc) %>% summarise(ytop = max(y), .groups = "drop")

strip <- setNames(sprintf("HLA-%s", GENES), GENES)

p4 <- ggplot() +
  geom_rect(data = exon_seg,
            aes(xmin = x0, xmax = x1, ymin = GM_BOT, ymax = YTOP, fill = locus),
            alpha = 0.07, show.legend = FALSE) +
  geom_segment(data = gene_line, aes(x = 0, xend = x1, y = INTRON_Y, yend = INTRON_Y),
               colour = "grey65", linewidth = 0.45) +
  geom_rect(data = flank_seg,
            aes(xmin = x0, xmax = x1, ymin = INTRON_Y - 0.44, ymax = INTRON_Y + 0.44,
                colour = locus),
            fill = "white", linetype = "22", linewidth = 0.45, show.legend = FALSE) +
  geom_text(data = flank_seg, aes(x = (x0 + x1) / 2, y = INTRON_Y, label = label,
                                  colour = locus),
            size = 2.1, show.legend = FALSE) +
  geom_rect(data = exon_seg,
            aes(xmin = x0, xmax = x1, ymin = GM_BOT, ymax = GM_TOP,
                fill = locus, colour = locus),
            alpha = 0.85, linewidth = 0.45, show.legend = FALSE) +
  geom_text(data = exon_seg, aes(x = (x0 + x1) / 2, y = (GM_BOT + GM_TOP) / 2,
                                 label = label),
            size = 2.4, fontface = "bold", colour = "white") +
  geom_text(data = exon_seg, aes(x = (x0 + x1) / 2, y = GM_BOT - 0.30,
                                 label = paste(len, "bp")),
            size = 1.9, colour = "grey55", vjust = 1) +
  geom_text(data = intr_seg, aes(x = (x0 + x1) / 2, y = INTRON_Y - 0.52, label = lab),
            size = 1.7, colour = "grey75", vjust = 1) +
  geom_segment(data = stems, aes(x = xc, xend = xc, y = GM_TOP, yend = ytop),
               colour = "grey85", linewidth = 0.25) +
  geom_point(data = stacks,
             aes(x = xc, y = y, colour = target, shape = in_exon),
             stroke = 0.9, size = 2.0) +
  scale_fill_manual(values = locus_col) +
  scale_colour_manual(values = c(class_col, locus_col),
                      breaks = names(class_col), labels = class_lab, name = NULL) +
  scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 1),
                     breaks = c("TRUE", "FALSE"),
                     labels = c(`TRUE` = "In resolved exon",
                                `FALSE` = "In intron / unresolved region"),
                     name = NULL) +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = 19)),
         shape  = guide_legend(order = 2, override.aes = list(colour = "grey35"))) +
  facet_wrap(~ gene, ncol = 2, scales = "free_x",
             labeller = labeller(gene = strip)) +
  scale_y_continuous(breaks = Y0 + (seq_len(max(stacks$k)) - 1) * STEP,
                     labels = seq_len(max(stacks$k)),
                     limits = c(GM_BOT - 1.45, YTOP)) +
  labs(
    title = "Protospacer positions of the final class II CBE / NG sgRNA panel (exons to scale, introns compressed)",
    x = NULL, y = "sgRNAs",
    caption = paste0(
      "Exon boxes are drawn to true scale with their length labelled; introns and flanking regions are collapsed to a fixed width (true size in grey), ",
      "so the x-axis is not\nlinear in bp. Exon boundaries are derived from CBE splice-site annotations in the reference allele; the dashed 5′ and 3′ boxes are regions whose outer ",
      "boundary\nthose annotations do not resolve (exon 1 and the terminal exons). Open circles are mostly splice-donor guides straddling an exon/intron junction.")
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position      = "top",
    legend.justification = "left",
    legend.text          = element_text(size = 9),
    strip.background     = element_blank(),
    strip.text           = element_text(face = "bold", size = 11, hjust = 0),
    axis.line.x          = element_blank(),
    axis.text.x          = element_blank(),
    axis.ticks.x         = element_blank(),
    axis.text.y          = element_text(size = 7.5),
    plot.title           = element_text(face = "bold", size = 13),
    plot.caption         = element_text(size = 7.5, colour = "grey45", hjust = 0),
    panel.spacing        = grid::unit(1.2, "lines")
  )

ggsave(file.path(out_dir, "Fig4_exonmap_classII.pdf"), p4,
       width = 13.4, height = 9.6, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig4_exonmap_classII.png"), p4,
       width = 13.4, height = 9.6, dpi = 400)

## ==========================================================================
## 7. Supplementary table
## ==========================================================================

region_of <- function(g, p) {
  if (is.na(p)) return(NA_character_)
  s <- segments[segments$gene == g, ]
  h <- which(s$start <= p & p <= s$end)
  if (!length(h)) return("NA")
  if (s$kind[h[1]] == "intron") "intron" else s$label[h[1]]
}

ann <- data.frame(protospacer = final_guides, stringsAsFactors = FALSE)
for (g in GENES) {
  pg <- panel[[g]] %>%
    group_by(protospacer) %>%
    summarise(alleles = n_distinct(allele),
              pams    = paste(sort(unique(pam)), collapse = "|"),
              .groups = "drop")
  gg  <- guides[guides$gene == g, ]
  idx <- match(ann$protospacer, pg$protospacer)
  jdx <- match(ann$protospacer, gg$protospacer)
  ann[[paste0(g, "_alleles")]] <- ifelse(is.na(idx), 0L, pg$alleles[idx])
  ann[[paste0(g, "_refpos")]]  <- gg$pos[jdx]
  ann[[paste0(g, "_region")]]  <- vapply(gg$pos[jdx], function(p) region_of(g, p),
                                         character(1))
}
acols <- paste0(GENES, "_alleles")
ann$genes_targeted <- apply(ann[, acols, drop = FALSE], 1,
                            function(r) paste(GENES[r > 0], collapse = "+"))
ann$n_genes        <- vapply(strsplit(ann$genes_targeted, "\\+"), length, integer(1))
ann$loci_targeted  <- apply(ann[, acols, drop = FALSE], 1,
                            function(r) paste(sort(unique(LOCUS[GENES[r > 0]])), collapse = "+"))
ann$n_loci         <- vapply(strsplit(ann$loci_targeted, "\\+"), length, integer(1))
ann$total_alleles  <- rowSums(ann[, acols, drop = FALSE])
ann <- ann[order(-ann$n_genes, -ann$total_alleles), ]

write.csv(ann, file.path(out_dir, "classII_211_annotation.csv"), row.names = FALSE)

message("Done. Wrote Fig3, Fig4 (pdf + png) and classII_211_annotation.csv to ", out_dir)
sessionInfo()
