# Set the paths below to the corresponding locations on your system
pathRegenie=/path/to/bangladesh/regenie_files/
pathOut=/path/to/bangladesh/regenie_output/
pathHLA=/path/to/bangladesh/final_hla_calls/
pathAA=/path/to/bangladesh/final_hla_calls/aa_calls/

regenie \
  --step 2 \
  --bed ${pathHLA}hla_imputed_final \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --htp Bangladesh_Vaccine \
  --pred ${pathOut}bangladesh_step1_pred.list \
  --catCovarList Sex,Cohort \
  --bsize 400 \
  --minMAC 1 \
  --gz \
  --out ${pathOut}bangladesh_step2_hla

regenie \
  --step 2 \
  --bed ${pathAA}full_hla_aa \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --htp Bangladesh_Vaccine \
  --pred ${pathOut}bangladesh_step1_pred.list \
  --catCovarList Sex,Cohort \
  --bsize 400 \
  --minMAC 1 \
  --gz \
  --out ${pathOut}bangladesh_step2_aa
