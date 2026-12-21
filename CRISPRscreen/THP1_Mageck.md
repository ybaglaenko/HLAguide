# Analysis

## Step 1 Load Conda library. 

conda activate mageck-vispr_baglaenkolab

## Step 2 Perform Counting. 

mageck count \
  -l ../ABC_U698M/ABClibrary.csv \
  -n HLA_ABCscreen \
  --sample-label AB_KO,B_KO,WT_ABC,A_KO \
  --fastq /data/baglaenkolab/RawSequencing/HLA/20260902_THP1_HLA/YB_1_S1_L008_R1_001.fastq.gz \
/data/baglaenkolab/RawSequencing/HLA/20260902_THP1_HLA/YB_2_S2_L008_R1_001.fastq.gz \
/data/baglaenkolab/RawSequencing/HLA/20260902_THP1_HLA/YB_3_S3_L008_R1_001.fastq.gz \
/data/baglaenkolab/RawSequencing/HLA/20260902_THP1_HLA/YB_4_S4_L008_R1_001.fastq.gz 

## Step 3 Proceed to visualization and further analysis. 
