# Analysis

## Step 1 Load Conda library. 

conda activate mageck-vispr_baglaenkolab

## Step 2 Perform Counting. 

### Class I counting: 

mageck count \
  -l ABClibrary.csv \
  -n HLA_ABCscreen \
  --sample-label WT_ABC,A_KO,B_KO,AB_KO,plasmid \
  --fastq /data/baglaenkolab/RawSequencing/20260723_HLA_Screen/AT_1-19189_S19_L001_R1_001.fastq.gz \
/data/baglaenkolab/RawSequencing/20260723_HLA_Screen/AT_2-19189_S20_L001_R1_001.fastq.gz \
/data/baglaenkolab/RawSequencing/20260723_HLA_Screen/AT_3-19189_S21_L001_R1_001.fastq.gz \
/data/baglaenkolab/RawSequencing/20260723_HLA_Screen/AT_4-19189_S22_L001_R1_001.fastq.gz \
/data/baglaenkolab/RawSequencing/20260723_HLA_Screen/AT_5-19189_S23_L001_R1_001.fastq.gz 


### Class II counting: 
mageck count \
  -l ../DQRPlibrary.csv \
  -n HLA_DQRPscreen \
  --sample-label WT_DQRP,DR_KO,DP_KO,DQ_KO,DQR_KO,DQP_KO,DRP_KO,DQRP_KO,plasmid \
  --fastq /data/baglaenkolab/RawSequencing/HLA/20260723_HLA_Screen/AT_6-19189_S24_L001_R1_001.fastq.gz /data/baglaenkolab/RawSequencing/HLA/20260723_HLA_Screen/AT_7-19189_S25_L001_R1 /data/baglaenkolab/RawSequencing/HLA/20260723_HLA_Screen/AT_8-19189_S26_L001_R1_001.fastq.gz /data/baglaenkolab/RawSequencing/HLA/20260723_HLA_Screen/AT_9-19189_S27_L001_R1_001.fastq.gz /data/baglaenkolab/RawSequencing/HLA/20260723_HLA_Screen/AT_10-19189_S28_L001_R1_001.fastq.gz /data/baglaenkolab/RawSequencing/HLA/20260723_HLA_Screen/AT_11-19189_S29_L001_R1_001.fastq.gz /data/baglaenkolab/RawSequencing/HLA/20260723_HLA_Screen/AT_12-19189_S30_L001_R1_001.fastq.gz /data/baglaenkolab/RawSequencing/HLA/20260723_HLA_Screen/AT_13-19189_S31_L001_R1_001.fastq.gz /data/baglaenkolab/RawSequencing/HLA/20260723_HLA_Screen/AT_14-19189_S32_L001_R1_001.fastq.gz --trim-5 24,25,26,27,28,29

## Step 3: Proceed to visualization in R.
