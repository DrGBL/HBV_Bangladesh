
module load BCFtools/1.9-foss-2018b


# Set the paths below to the corresponding locations on your system
pathHLA=/path/to/bangladesh/hydra_ukb_imputation/
name_impute_res=imputation_two_fields_MIS_qced_r95
pathOut=/path/to/bangladesh/ld_tag/

printf "6\t27000000\t34000000\tarbitrary" > ${pathOut}interval.txt

plink \
  --vcf ${pathHLA}${name_impute_res}.bgl.phased.vcf.gz \
  --double-id \
  --vcf-half-call missing \
  --extract range ${pathOut}interval.txt \
  --r2 gz \
  --ld-window 120000 \
  --ld-window-kb 8000000 \
  --ld-window-r2 0.8 \
  --ld-snps HLA_DQA1*02:01, HLA_DPB1*04:01, HLA_DRB4*01:03, HLA_DRB1*07:01, HLA_DQB1*06:01 \
  --threads 10 \
  --memory 15000 \
  --out ${pathOut}ld_tag

#ld in DT common alleles
plink \
  --vcf ${pathHLA}${name_impute_res}.bgl.phased.vcf.gz \
  --double-id \
  --vcf-half-call missing \
  --extract range ${pathOut}interval.txt \
  --r2 gz \
  --ld-window 120000 \
  --ld-window-kb 8000000 \
  --ld-window-r2 0.0000001 \
  --ld-snps HLA_DRB1*07:01, HLA_DRB1*10:01, HLA_DRB1*12:02, HLA_DRB1*15:01, HLA_DRB1*15:02, HLA_DRB3*02:02, HLA_DRB3*03:01, HLA_DRB4*01:03, HLA_DRB5*01:01, HLA_DRB5*01:02, HLA_DQA1*01:02, HLA_DQA1*01:03, HLA_DQA1*01:04, HLA_DQA1*01:05, HLA_DQA1*02:01, HLA_DQA1*06:01, HLA_DQB1*02:02, HLA_DQB1*03:01, HLA_DQB1*03:03, HLA_DQB1*05:01, HLA_DQB1*05:02, HLA_DQB1*05:03, HLA_DQB1*06:01 \
  --threads 10 \
  --memory 15000 \
  --out ${pathOut}ld_all

zcat ${pathOut}ld_all.ld.gz | awk '$6~/HLA_DRB1\*07:01/ || $6~/HLA_DRB1\*10:01/ || $6~/HLA_DRB1\*12:02/ || $6~/HLA_DRB1\*15:01/ || $6~/HLA_DRB1\*15:02/ || $6~/HLA_DRB3\*02:02/ || $6~/HLA_DRB3\*03:01/ || $6~/HLA_DRB4\*01:03/ || $6~/HLA_DRB5\*01:01/ || $6~/HLA_DRB5\*01:02/ || $6~/HLA_DQA1\*01:02/ || $6~/HLA_DQA1\*01:03/ || $6~/HLA_DQA1\*01:04/ || $6~/HLA_DQA1\*01:05/ || $6~/HLA_DQA1\*02:01/ || $6~/HLA_DQA1\*06:01/ || $6~/HLA_DQB1\*02:02/ || $6~/HLA_DQB1\*03:01/ || $6~/HLA_DQB1\*03:03/ || $6~/HLA_DQB1\*05:01/ || $6~/HLA_DQB1\*05:02/ || $6~/HLA_DQB1\*05:03/ || $6~/HLA_DQB1\*06:01/' > ${pathOut}ld_sig_dt_alleles.tsv
