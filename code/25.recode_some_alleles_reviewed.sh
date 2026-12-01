# Set the paths below to the corresponding locations on your system
pathHLA=/path/to/bangladesh/final_hla_calls/

cd ${pathHLA}

awk '{print $2}' hla_imputed_final.bim | grep "^DPA1" > alleles_dpa1_to_extract.txt
awk '{print $2}' hla_imputed_final.bim | grep "^DPB1" > alleles_dpb1_to_extract.txt
awk '{print $2}' hla_imputed_final.bim | grep "^DQA1" > alleles_dqa1_to_extract.txt
awk '{print $2}' hla_imputed_final.bim | grep "^DQB1" > alleles_dqb1_to_extract.txt
awk '{print $2}' hla_imputed_final.bim | grep "^DRB1" > alleles_drb1_to_extract.txt
awk '{print $2}' hla_imputed_final.bim | grep "^DRB4" > alleles_drb4_to_extract.txt
awk '{print $2}' hla_imputed_final.bim | grep "^DRA" > alleles_dra_to_extract.txt
awk '{print $2}' hla_imputed_final.bim | grep "^DRB3" > alleles_drb3_to_extract.txt
awk '{print $2}' hla_imputed_final.bim | grep "^DRB5" > alleles_drb5_to_extract.txt

plink \
  --bfile hla_imputed_final \
  --extract alleles_dpa1_to_extract.txt \
  --recode A \
  --out extracted_alleles_dpa1

plink \
  --bfile hla_imputed_final \
  --extract alleles_dpb1_to_extract.txt \
  --recode A \
  --out extracted_alleles_dpb1

plink \
  --bfile hla_imputed_final \
  --extract alleles_dqa1_to_extract.txt \
  --recode A \
  --out extracted_alleles_dqa1

plink \
  --bfile hla_imputed_final \
  --extract alleles_dqb1_to_extract.txt \
  --recode A \
  --out extracted_alleles_dqb1

plink \
  --bfile hla_imputed_final \
  --extract alleles_drb1_to_extract.txt \
  --recode A \
  --out extracted_alleles_drb1

plink \
  --bfile hla_imputed_final \
  --extract alleles_drb4_to_extract.txt \
  --recode A \
  --out extracted_alleles_drb4

plink \
  --bfile hla_imputed_final \
  --extract alleles_dra_to_extract.txt \
  --recode A \
  --out extracted_alleles_dra

plink \
  --bfile hla_imputed_final \
  --extract alleles_drb3_to_extract.txt \
  --recode A \
  --out extracted_alleles_drb3

plink \
  --bfile hla_imputed_final \
  --extract alleles_drb5_to_extract.txt \
  --recode A \
  --out extracted_alleles_drb5
