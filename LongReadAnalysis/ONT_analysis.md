# ONT long-read genotyping of CBE-edited HLA class I

## Input data

Pileup is pysamstats variation output: one row per reference position carrying `pos`, `ref`, `reads_all` and per-base A/C/G/T counts. Only `reads_all`, `ref` and the four base counts are used; the `_pp` proper-pair columns are ignored because the amplicon libraries are single-end.

## Placing guides on each reference

90 of the 149 library guides are placed on the HLA-A reference and 97 on HLA-B. Most are placed by exact sequence match; the rest are interpolated, and the two classes are kept distinct downstream.

**Interpolated placement.** A guide designed against a different allele of the same locus has no exact match in these references but still has a known position in its own allele's coordinates. Those guides are placed by  interpolation between the exactly-matched guides, which act as shared anchors between the two coordinate frames (`np.interp`, or `approx(rule = 2)` in R). T

## Calling edits

An edit is a position whose wild-type-subtracted alternate-allele frequency reaches 2 percentage points in a sorted library, after depth and heterozygosity filtering. 253 calls in total. 

Four filters:

1. **CBE chemistry.** Only C→T and G→A substitutions are considered. 
2. **Depth.** Both the wild-type and the sorted library must carry at least 200 reads at the position. 
3. **Heterozygous masking.** The cell line is heterozygous but each reference is a single allele, so positions where the second allele differs appear as a large, constant non-reference fraction in the wild-type library. Any position whose wild-type non-reference fraction exceeds 10% is discarded outright rather than subtracted, because at such sites the per-allele edit frequency cannot be recovered from a pileup that does not phase reads.
4. **Wild-type subtraction and threshold.** The edit frequency is the sorted library's alternate-allele percentage minus the wild-type's at the same position. Calls require a difference of at least 2 percentage points. 

## Attributing edits to guides
A guide is a candidate for an edited position if:

- The position falls inside the guide's 20-nt protospacer.
- The position sits at protospacer position 4–8, the CBE deamination window. 
- The guide's strand is consistent with the substitution seen. 

We then only display guides enriched anywhere in the screen (FDR < 0.05 and log₂FC > 0):

Software: ONT reads aligned with minimap2, pileups generated with pysamstats, screen statistics from MAGeCK `test` at the sgRNA level. The figure is drawn in R with ggplot2, dplyr, tidyr, scales and patchwork.
