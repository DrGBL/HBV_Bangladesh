# Set the paths below to the corresponding locations on your system
pathRegenie=/path/to/bangladesh/regenie_files/
pathOut=/path/to/bangladesh/conditional_analyses/step1/
pathHLA=/path/to/bangladesh/final_hla_calls/

#remove low maf hla alleles
plink \
  --bfile ${pathHLA}hla_imputed_final \
  --threads 10 \
  --memory 15000 \
  --make-bed \
  --maf 0.01 \
  --out ${pathHLA}hla_imputed_pre_conditional

#combine HLA and pruned snps
printf "${pathRegenie}topmed_regenie_step1\n${pathHLA}hla_imputed_pre_conditional\n" > ${pathRegenie}conditional.txt

plink \
  --merge-list ${pathRegenie}conditional.txt \
  --threads 10 \
  --memory 15000 \
  --make-bed \
  --out ${pathRegenie}hla_conditional_analyses_step1_file

#hbsag
printf "DPB1*04:01" > ${pathRegenie}DPB1_0401.txt
#dt
printf "DRB4*01:03" > ${pathRegenie}DRB4_0103.txt
printf "DRB1*07:01" > ${pathRegenie}DRB1_0701.txt
printf "DQA1*02:01" > ${pathRegenie}DQA1_0201.txt
printf "DQB1*06:01" > ${pathRegenie}DQB1_0601.txt

#hbsag
regenie \
  --step 1 \
  --bed ${pathRegenie}hla_conditional_analyses_step1_file \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --bsize 1000 \
  --condition-list ${pathRegenie}DPB1_0401.txt \
  --phenoCol qq_Anti_HBs \
  --gz \
  --catCovarList Sex,Cohort \
  --lowmem \
  --lowmem-prefix ${pathOut}tmp_files/tmp_rg_DPB1_0401 \
  --out ${pathOut}bangladesh_step1_qq_Anti_HBs_DPB1_0401

#dt
regenie \
  --step 1 \
  --bed ${pathRegenie}hla_conditional_analyses_step1_file \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --bsize 1000 \
  --condition-list ${pathRegenie}DRB4_0103.txt \
  --phenoCol qq_Dtxd \
  --gz \
  --catCovarList Sex,Cohort \
  --lowmem \
  --lowmem-prefix ${pathOut}tmp_files/tmp_rg_DRB4_0103 \
  --out ${pathOut}bangladesh_step1_qq_Dtxd_DRB4_0103

regenie \
  --step 1 \
  --bed ${pathRegenie}hla_conditional_analyses_step1_file \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --bsize 1000 \
  --condition-list ${pathRegenie}DRB1_0701.txt \
  --phenoCol qq_Dtxd \
  --gz \
  --catCovarList Sex,Cohort \
  --lowmem \
  --lowmem-prefix ${pathOut}tmp_files/tmp_rg_DRB1_0701 \
  --out ${pathOut}bangladesh_step1_qq_Dtxd_DRB1_0701

regenie \
  --step 1 \
  --bed ${pathRegenie}hla_conditional_analyses_step1_file \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --bsize 1000 \
  --condition-list ${pathRegenie}DQA1_0201.txt \
  --phenoCol qq_Dtxd \
  --gz \
  --catCovarList Sex,Cohort \
  --lowmem \
  --lowmem-prefix ${pathOut}tmp_files/tmp_rg_DQA1_0201 \
  --out ${pathOut}bangladesh_step1_qq_Dtxd_DQA1_0201

regenie \
  --step 1 \
  --bed ${pathRegenie}hla_conditional_analyses_step1_file \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --bsize 1000 \
  --condition-list ${pathRegenie}DQB1_0601.txt \
  --phenoCol qq_Dtxd \
  --gz \
  --catCovarList Sex,Cohort \
  --lowmem \
  --lowmem-prefix ${pathOut}tmp_files/tmp_rg_DQB1_0601 \
  --out ${pathOut}bangladesh_step1_qq_Dtxd_DQB1_0601
