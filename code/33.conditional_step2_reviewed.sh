# Set the paths below to the corresponding locations on your system
pathRegenie=/path/to/bangladesh/regenie_files/
pathOutReg1=/path/to/bangladesh/conditional_analyses/step1/
pathOut=/path/to/bangladesh/conditional_analyses/step2/
pathHLA=/path/to/bangladesh/final_hla_calls/

#hbsag
regenie \
  --step 2 \
  --bed ${pathHLA}hla_imputed_final \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --phenoCol qq_Anti_HBs \
  --condition-list ${pathRegenie}DPB1_0401.txt \
  --htp Bangladesh_Vaccine_qq_Anti_HBs_DPB1_0401 \
  --pred ${pathOutReg1}bangladesh_step1_qq_Anti_HBs_DPB1_0401_pred.list \
  --catCovarList Sex,Cohort \
  --bsize 400 \
  --minMAC 1 \
  --gz \
  --out ${pathOut}bangladesh_step2_qq_Anti_HBs_DPB1_0401

#dt
regenie \
  --step 2 \
  --bed ${pathHLA}hla_imputed_final \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --phenoCol qq_Dtxd \
  --condition-list ${pathRegenie}DRB4_0103.txt \
  --htp Bangladesh_Vaccine_qq_Dtxd_DRB4_0103 \
  --pred ${pathOutReg1}bangladesh_step1_qq_Dtxd_DRB4_0103_pred.list \
  --catCovarList Sex,Cohort \
  --bsize 400 \
  --minMAC 1 \
  --gz \
  --out ${pathOut}bangladesh_step2_qq_Dtxd_DRB4_0103

regenie \
  --step 2 \
  --bed ${pathHLA}hla_imputed_final \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --phenoCol qq_Dtxd \
  --condition-list ${pathRegenie}DRB1_0701.txt \
  --htp Bangladesh_Vaccine_qq_Dtxd_DRB1_0701 \
  --pred ${pathOutReg1}bangladesh_step1_qq_Dtxd_DRB1_0701_pred.list \
  --catCovarList Sex,Cohort \
  --bsize 400 \
  --minMAC 1 \
  --gz \
  --out ${pathOut}bangladesh_step2_qq_Dtxd_DRB1_0701

regenie \
  --step 2 \
  --bed ${pathHLA}hla_imputed_final \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --phenoCol qq_Dtxd \
  --condition-list ${pathRegenie}DQA1_0201.txt \
  --htp Bangladesh_Vaccine_qq_Dtxd_DQA1_0201 \
  --pred ${pathOutReg1}bangladesh_step1_qq_Dtxd_DQA1_0201_pred.list \
  --catCovarList Sex,Cohort \
  --bsize 400 \
  --minMAC 1 \
  --gz \
  --out ${pathOut}bangladesh_step2_qq_Dtxd_DQA1_0201

regenie \
  --step 2 \
  --bed ${pathHLA}hla_imputed_final \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --phenoCol qq_Dtxd \
  --condition-list ${pathRegenie}DQB1_0601.txt \
  --htp Bangladesh_Vaccine_qq_Dtxd_DQB1_0601 \
  --pred ${pathOutReg1}bangladesh_step1_qq_Dtxd_DQB1_0601_pred.list \
  --catCovarList Sex,Cohort \
  --bsize 400 \
  --minMAC 1 \
  --gz \
  --out ${pathOut}bangladesh_step2_qq_Dtxd_DQB1_0601
