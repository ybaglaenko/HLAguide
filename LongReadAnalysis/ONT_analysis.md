# ONT long-read genotyping of CBE-edited HLA class I: methods

Nov 3, 2026 · @Yuriy

## What this analysis does

Editing efficiency measured by long-read sequencing does not predict loss of HLA surface protein: of 63 guide × contrast pairs edited at ≥ 8%, 42 (67%) show no enrichment in the matching sorted gate.

The experiment has two halves. A pooled cytosine base-editing (CBE) screen sorted cells into four gates by HLA-A and HLA-B surface staining — double-positive (AB⁺), HLA-A⁻, HLA-B⁻ and HLA-AB⁻ — and MAGeCK scored each sgRNA's enrichment against the unedited wild-type arm. The same four sorted populations plus wild type were then amplicon-sequenced on ONT, aligned separately to HLA-A\*02:01 (3,517 nt) and HLA-B\*07:02 (4,013 nt), and summarised as pysamstats pileups.

The analysis joins the two by position: every base that changed relative to wild type is attributed to the guide or guides whose protospacer could have produced it, and each guide's strongest attributable edit is then set against its screen log₂FC in the matching gate. This gives three claims, one per figure panel — editing efficiency is only weakly correlated with phenotype (r = +0.41, n = 228 pairs); tolerated edits concentrate outside exon 2; and the edits themselves are genuinely enriched by sorting (218/229 sites higher in the negative gate than in AB⁺), so the dissociation is not a sequencing artefact.

## Input data

Eight ONT libraries, one per sorted population per alignment reference, plus three MAGeCK sgRNA-level summaries. Depth is the median across all reference positions; the HLA-B wild-type library is the shallowest and sets the practical limit on edit calling there.

| Library | Reference | Population | Positions | Median depth |
| --- | --- | --- | --- | --- |
| JKD45V\_1\_A\_U698M | HLA-A\*02:01 | wild type | 3,517 | 3,033 |
| JKD45V\_2\_A\_AB\_ | HLA-A\*02:01 | AB⁺ | 3,517 | 2,762 |
| JKD45V\_3\_A\_A\_KO | HLA-A\*02:01 | HLA-A⁻ | 3,517 | 2,290 |
| JKD45V\_4\_A\_AB\_KO | HLA-A\*02:01 | HLA-AB⁻ | 3,517 | 2,371 |
| JKD45V\_5\_B\_U698M | HLA-B\*07:02 | wild type | 4,013 | 1,160 |
| JKD45V\_6\_B\_AB\_ | HLA-B\*07:02 | AB⁺ | 4,016 | 3,299 |
| JKD45V\_7\_B\_B\_KO | HLA-B\*07:02 | HLA-B⁻ | 4,010 | 3,180 |
| JKD45V\_8\_B\_AB\_KO | HLA-B\*07:02 | HLA-AB⁻ | 4,009 | 3,208 |

Each pileup is pysamstats variation output: one row per reference position carrying `pos`, `ref`, `reads_all` and per-base A/C/G/T counts. Only `reads_all`, `ref` and the four base counts are used; the `_pp` proper-pair columns are ignored because the amplicon libraries are single-end.

The screen contributes `AKO_vs_WT.sgrna_summary.txt`, `BKO_vs_WT.sgrna_summary.txt` and `ABKO_vs_WT.sgrna_summary.txt` (MAGeCK `test`, sgRNA level), from which only `sgrna`, `LFC` and `FDR` are read. Two guides are excluded throughout, HLA\_ABC\_44 and HLA\_ABC\_71, whose wild-type normalised counts are 0 and 1.9 and whose fold changes are therefore undefined or unstable.

Two derived reference tables, `exons_ont.csv` and `guides_ont.csv`, are built once by the procedures in the next two sections and then treated as fixed inputs.

## Deriving the exon model

The exon model is derived de novo from each ONT reference sequence, not transferred from an annotation, because the two references are genomic single-allele sequences whose coordinate frames differ from each other and from the IMGT/HLA records. Both final models have canonical GT/AG at every junction (12/12 per gene) and exon lengths matching the class I consensus exactly.

Four steps:

1. **Locate the start codon.** Translate each frame from every ATG in the first 500 nt and take the one that yields the class I leader peptide. This gives ATG at position 301 in the HLA-A reference and 285 in HLA-B, so exon 1 begins at roughly position 300 in both, as expected for these amplicons.
2. **Seed with canonical exon lengths.** Class I exons are 73, 270, 276, 276, 117, 33 and 48 bp. HLA-C exon 5 is 120 bp rather than 117, verified across 31 of 33 C alleles, but neither reference here is HLA-C. Walking these lengths from the start codon fixes every exon start once the intervening intron lengths are known.
3. **Score candidate introns against a length prior.** For each exon in turn, enumerate downstream GT…AG intron candidates and score them by distance from the canonical intron length (approximately 130, 241, 581, 99, 439 and 140 bp). A pure splice-motif search is not sufficient on its own: taking the first available acceptor yields 5 bp introns, and taking the candidate nearest the expected position without the prior places exon 5 behind a 65 bp intron when a canonical 99 bp option exists a few bases away.
4. **Refine locally against guide agreement.** Accept the intron that, in addition to scoring well on length, maximises the number of library guides whose independently known exon assignment matches the exon the model would put them in. Crucially this refinement is local, one exon at a time — a global search over all six introns maximising guide agreement runs away and returns a 981 bp intron 3.

The resulting models:

| Reference | Start codon | Introns after exons 1–6 (bp) | Junction motifs | Guide exon agreement |
| --- | --- | --- | --- | --- |
| HLA-A\*02:01 | 301 | 130, 241, 600, 99, 438, 142 | 12/12 GT…AG | 68/68 |
| HLA-B\*07:02 | 285 | 128, 245, 574, 93, 441, 83 | 12/12 GT…AG | 70/70 |

Intron 3 runs longer than the 581 bp consensus in both references (600 and 574 bp) and intron 6 is shorter in HLA-B (83 bp). These are allele-level differences in intron length, not model errors: the junction motifs and all seven exon lengths are exact in both cases, and every placed guide lands in the exon it was designed against.

The model is written to `exons_ont.csv` with one row per exon carrying `reference`, `exon`, `start`, `end`, `length`, `acceptor`, `donor` and `intron_after`.

## Placing guides on each reference

90 of the 149 library guides are placed on the HLA-A reference and 97 on HLA-B. Most are placed by exact sequence match; the rest are interpolated, and the two classes are kept distinct downstream.

**Exact placement.** Search each reference for the 20-nt protospacer and its reverse complement. A hit on the forward strand is a `+` guide, a hit on the reverse complement a `−` guide. This places 66 guides on HLA-A and 68 on HLA-B. The strand recorded here is what makes strand-consistent attribution possible later.

**Interpolated placement.** A guide designed against a different allele of the same locus has no exact match in these references but still has a known position in its own allele's coordinates. Those guides are placed by linear interpolation between the exactly-matched guides, which act as shared anchors between the two coordinate frames (`np.interp`, or `approx(rule = 2)` in R). This adds 24 guides on HLA-A and 29 on HLA-B. Leave-one-out validation on the anchor set gives a median error of 0 bp.

Interpolated guides carry `placement = "inferred"` and no strand, recorded as `?`. Because their strand is unknown they are treated as strand-permissive in attribution: they can be a candidate for either substitution. This is deliberately the conservative choice — it inflates the candidate set and pushes sites toward the ambiguous tier rather than producing a confident wrong assignment.

The placements are written to `guides_ont.csv` with `reference`, `sgrna`, `start`, `end`, `strand` and `placement`.

## Calling edits

An edit is a position whose wild-type-subtracted alternate-allele frequency reaches 2 percentage points in a sorted library, after depth and heterozygosity filtering. 253 such calls are made across the seven sorted libraries.

Four filters, in order:

1. **CBE chemistry.** Only C→T and G→A substitutions are considered. A cytosine base editor deaminates C on the protospacer strand, which reads as C>T against the reference where the protospacer is on the `+` strand and as G>A where it is on the `−` strand. Every other substitution is sequencing error or an alignment artefact and is dropped before anything else happens. Of the 253 calls, 101 are C>T and 152 are G>A.
2. **Depth.** Both the wild-type and the sorted library must carry at least 200 reads at the position. At roughly 5,000 reads per library this still admits almost every position, but it removes amplicon ends where coverage collapses.
3. **Heterozygous masking.** The cell line is heterozygous but each reference is a single allele, so positions where the second allele differs appear as a large, constant non-reference fraction in the wild-type library. Any position whose wild-type non-reference fraction exceeds 10% is discarded outright rather than subtracted, because at such sites the per-allele edit frequency cannot be recovered from a pileup that does not phase reads.
4. **Wild-type subtraction and threshold.** The edit frequency is the sorted library's alternate-allele percentage minus the wild-type's at the same position. Calls require a difference of at least 2 percentage points. Subtracting rather than thresholding on the raw frequency matters because several positions carry 1–2% apparent alternate allele in wild type from ONT basecalling error, concentrated in homopolymers.

Each surviving call is assigned to an exon by looking its position up in `exons_ont.csv`; positions outside every exon are labelled `intron/UTR`.

## Attributing edits to guides

Attribution returns a candidate set with an explicit confidence tier, not a single guide. The median edited position is covered by several guides in this library, so a single best guess is not identifiable from position alone and an earlier version that forced one produced assignments that were demonstrably wrong.

A guide is a candidate for an edited position only if all three hold:

- The position falls inside the guide's 20-nt protospacer.
- The position sits at protospacer position 4–8, the CBE deamination window. Protospacer position is counted `pos − start + 1` for a `+` guide and `end − pos + 1` for a `−` guide.
- The guide's strand is consistent with the substitution seen. A C>T call requires a `+` strand guide and a G>A call a `−` strand guide, because the editor acts on cytosine on the protospacer strand. Interpolated guides with unknown strand match either.

The strand condition is the one that matters most and the easiest to omit. Nine assignments in an earlier pass were strand-impossible: HLA\_ABC\_6, a minus-strand guide, was being offered as the explanation for a C>T at position 361, when in fact it correctly explains the G>A at 373.

Each site is then tiered by how many candidates survive and how many of those are enriched anywhere in the screen (FDR < 0.05 and log₂FC > 0):

| Tier | Condition | Sites |
| --- | --- | --- |
| unique | exactly one candidate guide | 81 |
| screen-supported | several candidates, exactly one enriched in the screen | 37 |
| ambiguous | several candidates, none or more than one enriched | 113 |
| none | no guide satisfies all three conditions | 22 |

Only the first two tiers are drawn as filled markers in the figures. Position 361 is the worked example of the third: its candidates are HLA\_ABC\_23 at protospacer position 7 and HLA\_ABC\_24 at position 5, neither enriched in the screen, and nothing in the data distinguishes them. The 22 unattributed sites are mostly bystander edits outside any placed protospacer.

The tier is used for display only. The quadrant analysis below works from the full candidate set, because restricting it to uniquely-attributed sites selects for isolated guides, which are not where the screen hits are, and empties the analysis by construction.

## Joining to the screen

The unit of analysis is the guide × contrast pair: one guide, one sorted gate. 228 pairs have at least one attributable edit.

For each pair, the ONT side contributes the maximum wild-type-subtracted edit frequency at any position for which that guide is a candidate, within the matching reference and sorted library. Taking the maximum rather than the mean is the right summary because a guide producing one strong edit and several weak bystander edits is an efficient guide, and averaging would penalise it. The screen side contributes `LFC` and `FDR` from the matching contrast: `AKO` against the HLA-A reference, `BKO` against HLA-B, `ABKO` against both. The AB⁺ library is excluded here and used only as the comparison in panel C.

A pair has a **phenotype** if FDR < 0.05 and log₂FC > 0, that is, the guide is significantly enriched in cells that lost the protein. It is **well edited** if its maximum attributable edit reaches 8%. Crossing the two gives four quadrants:

| Quadrant | Edited ≥ 8% | Phenotype | Pairs |
| --- | --- | --- | --- |
| productive | yes | yes | 21 |
| tolerated | yes | no | 42 |
| phenotype, low edit | no | yes | 12 |
| inactive | no | no | 153 |

The 8% threshold is a presentation choice, set well above the 2% calling threshold so that the "tolerated" group contains only edits large enough that the absence of a phenotype is informative rather than a power problem. The correlation reported in panel A (r = +0.41) is computed on all 228 pairs and does not depend on it.

The joined table is written to `integration_table.csv`, one row per pair, carrying the edit frequency, the screen statistics, the quadrant, and the reference, position, substitution and exon of the strongest attributable edit.

## The figure

Three panels, each answering one objection to the central claim. Colours are Tableau Colorblind 10 throughout, consistent with the other figures in the paper.

**Panel A — editing efficiency against screen effect.** One point per guide × contrast pair: x is the maximum attributable edit frequency, y is the screen log₂FC in the matching gate, point area scales with −log₁₀ FDR, colour is the quadrant. Dashed verticals mark the 8% threshold and zero log₂FC. The correlation is positive but weak (r = +0.41), and the tolerated quadrant is twice the size of the productive one. Seven pairs are labelled by hand rather than algorithmically, chosen to show both extremes: HLA\_ABC\_65, \_66, \_64 and \_12 as the strongest productive pairs, and \_70, \_45 and \_69 at comparable editing with and without a phenotype. HLA\_ABC\_70 is the sharpest single case — 22.2% editing in the HLA-B⁻ gate and a log₂FC of +0.02.

**Panel B — where the tolerated edits sit.** The 63 well-edited pairs split by the exon of the edited base, stacked productive against tolerated, annotated productive/total. Exon 2 is where editing most often produces a phenotype (13/18); exons 3 and 4 almost never do (0/8 and 7/24). This is the structural reading of panel A: much of the apparent inefficiency is edits landing where the protein tolerates them.

**Panel C — the sorting control.** Every called edit, frequency in the sorted HLA-negative gate against the frequency at the same position in the double-positive AB⁺ gate, both wild-type subtracted, with the diagonal drawn. 218 of 229 sites (95%) sit above it. Points are coloured by attribution tier. This panel exists to close off the alternative explanation that the edits are basecalling noise rather than real: noise would scatter around the diagonal, and real causal edits should be depleted from cells that kept their surface protein, which is what is observed.

The R implementation is `ont_screen_integration.R`. It reproduces the pileup parsing, filtering, attribution, join and all three panels using ggplot2, dplyr, tidyr, scales and patchwork, reading `exons_ont.csv` and `guides_ont.csv` as fixed inputs rather than re-deriving them.

## Limitations

**One replicate per sorted bin.** There is no biological replication of the sort, so the screen's variance estimate comes from MAGeCK's fitted mean–variance relationship rather than from measurement. This affects the tolerated quadrant most: a guide called tolerated has failed to reach significance in a single experiment, which is a weaker statement than having been shown not to enrich. The productive calls are more secure than the tolerated ones.

**No non-targeting controls.** The library carries none. The wild-type arm is unedited, however, so guides that cannot disrupt the sorted gene serve as an internal empirical null. At nominal FDR < 0.05 the observed false-positive rate in that null is 0 of 57 for HLA-A and 1 of 50 for HLA-B, which indicates the test is conservative here rather than anti-conservative.

**No HLA-C sorted bin.** C-targeting guides appear in the library but no gate selects on HLA-C, so their behaviour in these contrasts reflects only cross-reactivity with A or B.

**Shallow ONT coverage.** Roughly 5,000 reads per library gives a standard error near 0.5 percentage points on a 10% edit frequency, and the HLA-B wild-type library is shallower still at a median 1,160 reads. Edits below about 3% should be treated as present-or-absent rather than quantitative.

**Attribution is incomplete by design.** 113 of 253 sites remain ambiguous. The quadrant analysis therefore uses candidate-level attribution, which means a guide can be credited with an edit it did not cause if another guide covering the same position caused it. This biases toward over-crediting editing efficiency, which makes the central claim — that high editing often fails to produce a phenotype — conservative.

**Edits are read on genomic DNA, not transcripts.** A splice-site edit is scored by its presence in DNA; whether it actually causes exon skipping is not measured here and would need RNA sequencing.

## Parameters and files

Every threshold used, in one place. All are set as named constants at the top of `ont_screen_integration.R`.

| Parameter | Value | Where it applies |
| --- | --- | --- |
| `MIN_DEPTH` | 200 reads | both wild-type and sorted library at a position |
| `HET_MAX` | 0.10 | wild-type non-reference fraction above this masks the position |
| `DELTA_MIN` | 2.0 percentage points | minimum wild-type-subtracted frequency to call an edit |
| `CBE_WINDOW` | protospacer positions 4–8 | deamination window for attribution |
| `EDIT_CUT` | 8.0% | "well edited" threshold, panels A and B |
| `FDR_CUT` | 0.05 | screen significance, with log₂FC > 0 |
| `DROP` | HLA\_ABC\_44, HLA\_ABC\_71 | excluded guides (wild-type counts 0 and 1.9) |

Files produced:

| File | Contents |
| --- | --- |
| `Fig11_integration.pdf` / `.png` | the three-panel figure |
| `integration_table.csv` | 228 guide × contrast pairs with edit frequency, screen statistics and quadrant |
| `ont_edits.csv` | 253 edit calls with position, substitution, candidate guides and confidence tier |
| `exons_ont.csv` | derived exon model, 7 exons × 2 references |
| `guides_ont.csv` | 187 guide placements with strand and placement class |
| `ont_screen_integration.R` | reproducible pipeline, pileups to figure |

Software: ONT reads aligned with minimap2, pileups generated with pysamstats, screen statistics from MAGeCK `test` at the sgRNA level. The figure is drawn in R with ggplot2, dplyr, tidyr, scales and patchwork; the version in hand was generated in Python with matplotlib and is numerically identical.

Reference methods: [Komor et al., Nature 2016](https://www.nature.com/articles/nature17946) for CBE chemistry and the position 4–8 window; [Li et al., Genome Biology 2014](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-014-0554-4) for MAGeCK; [Li, Bioinformatics 2018](https://academic.oup.com/bioinformatics/article/34/18/3094/4994778) for minimap2; [Robinson et al., Nucleic Acids Research 2020](https://academic.oup.com/nar/article/48/D1/D948/5610347) for the IMGT/HLA class I exon structure used as the length prior.
