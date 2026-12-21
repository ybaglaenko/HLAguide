# CRISPR-Cas targeting of HLA alleles for functional investigation in primary human cells

Analysis code and figures for paper submission and deposition to bioarvix. 

This repository contains the code and codebooks for 
1. HLAguide, the CRISPR-Cas protospacer design tool for targeting HLA allelles. Including generation of a 4_digit fasta file from IGMT.
2. Generation of promiscious protospacers used in total ablation.
3. MAGeCK analysis of CRISPR results in cell lines.
4. ONT analysis
5. Figure visualizations

## Repository layout

```
.
├── 4_digit_consensus/            # R code for generation 4 digit consensus.
├── HLAguide_Shiny/                  # R code for shiny app. This will not be runnable because of too many dependencies. 
├── TotalAblation/            # Jupyter notebook for total ablation results generation - this will not be runnable. Just a log. 
├── CRISPRscreen/          #  Simple code for analysis and figure generation of CRISPR screening data in class I and class II HLA. 
└── LongReadAnalysis/                # Simple code for analysis and figure generation for long read analysis.  
```

## License
Code in this repository is freely released under the standard MIT license. 

## HLAguide is web-accessible at https://research.cchmc.org/hlaguide/

## Lead Contact
Yuriy Baglaenko, CCHMC, yuriy.baglaenko@cchmc.org.
