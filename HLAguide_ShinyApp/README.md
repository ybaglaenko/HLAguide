##### Why are the off target and guide tables of different length?
Guides are repeated, ie ABE and CBE enzymes used to target donors and acceptors, and effeciencies are calcualted by enzyme. On the other hand, off-target analysis only uses the sequence as an input to identify other targeted alleles. 
##### Why can't I find sgRNA to my chosen target?
You've likely selected a 4 digit allele whose sequence cannot be pulled from IMGT. The software at the moment relies on genomic sequencing data deposited to IMGT. Future iterations may include the ability to upload your CDS sequence of choice to design only early stop codons. 
##### My cell line plot is empty?
Sorry, no cell lines with the chosen HLA allele have been reliably identified in the CCLE/TCLP merged database. 
##### Do you perform off-target predictions to the entire genome
No, we are focused on guides in the HLA. Off target prediction is only performed in the HLA region from annotated alleles deposited to IGMT. 
##### What are the colors / annotations on the plots
A: Location of selected guide: color indicates orientation of guide.
B: Comparions of selected guide to alternative allele: Red bar is the protospacer and PAM sequence. Protospacer is highlighted in green and PAM in red. Mismatched nucleotides are shaded orange. 
C: Cell line plots - the colors are different lineages. The x-axis is the other allele present in the cell (besides the one that was selected)
##### Are you going to release an accompanying R package. 
I am working on it but the functionality will be minimal with no effeciency predictions or off target calculation. That will require integration with some of the software below. A github repo is in the works. 

#### Citations
The work generates guides, ranks effeciencies, and calculates off-targets to HLA alleles. It is inspired by / adapts / and utilizes the works below. Please  cite accordingly.

0. <i> IMGT/HLA </i> : Barker, D. J. et al. The IPD-IMGT/HLA Database. Nucleic Acids Res 51, D1053-D1060 (2023). 
1. <i> SpliceR </i> : Kluesner, M.G., Lahr, W.S., Lonetree, Cl. et al. CRISPR-Cas9 cytidine and adenosine base editing of splice-sites mediates highly-efficient disruption of proteins in primary and immortalized cells. Nat Commun 12, 2437 (2021). 
2. <i> iSTOP </i> : Billon, P. et al. CRISPR-Mediated Base Editing Enables Efficient Disruption of Eukaryotic Genes through Induction of STOP Codons. Mol Cell 67, 1068-1079 e1064 (2017). 
3. <i> FORECAST-BE </i> : Pallaseni, A. et al. Predicting base editing outcomes using position-specific sequence determinants. Nucleic Acids Res 50, 3551-3564 (2022). 
4. <i> BEdeep </i> : Zhang, C. et al. Prediction of base editor off-targets by deep learning. Nat Commun 14, 5358 (2023). 
5. <i> Cas-OFFinder </i> : Bae, S., Park, J. & Kim, J. S. Cas-OFFinder: a fast and versatile algorithm that searches for potential off-target sites of Cas9 RNA-guided endonucleases. Bioinformatics 30, 1473-1475 (2014). 
6. <i> TCLP </i> : Scholtalbers, J. et al. TCLP: an online cancer cell line catalogue integrating HLA type, predicted neo-epitopes, virus and gene expression. Genome Med 7, 118 (2015). 
7. <i> CCLE </i> : Ghandi, M. et al. Next-generation characterization of the Cancer Cell Line Encyclopedia. Nature 569, 503-508 (2019). https://doi.org/10.1038/s41586-019-1186-3
8. <i> ARTEMIS </i> : Kohabir, KAV. et al. Synthetic mismatches enable specific CRISPR-Cas12a-based detection of genome-wide SNVs tracked by ARTEMIS. Cell Rep Methods 16;4(12):100912 (2024).


