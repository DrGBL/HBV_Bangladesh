# Set the paths below to the corresponding locations on your system
pathRegenie=/path/to/bangladesh/regenie_files/
pathOut=/path/to/bangladesh/regenie_output/
pathTopmed=/path/to/bangladesh/topmed_results/

#provide step 1
regenie \
  --step 1 \
  --bed ${pathRegenie}topmed_regenie_step1 \
  --covarFile ${pathRegenie}covar_provide.tsv.gz \
  --phenoFile ${pathRegenie}pheno_provide.tsv.gz \
  --bsize 1000 \
  --phenoColList qq_Dtxd,qq_FHA,qq_HiB,qq_measles,qq_Prn,qq_ptx,qq_Ttx,qq_Anti_HBs \
  --gz \
  --catCovarList Sex,Cohort \
  --lowmem \
  --lowmem-prefix ${pathOut}tmp_files/tmp_rg_provide \
  --out ${pathOut}bangladesh_step1_provide

#crypto step 1
regenie \
  --step 1 \
  --bed ${pathRegenie}topmed_regenie_step1 \
  --covarFile ${pathRegenie}covar_crypto.tsv.gz \
  --phenoFile ${pathRegenie}pheno_crypto.tsv.gz \
  --bsize 1000 \
  --phenoColList qq_Dtxd,qq_FHA,qq_HiB,qq_measles,qq_Prn,qq_ptx,qq_Ttx,qq_Anti_HBs \
  --gz \
  --catCovarList Sex,Cohort \
  --lowmem \
  --lowmem-prefix ${pathOut}tmp_files/tmp_rg_crypto \
  --out ${pathOut}bangladesh_step1_crypto

#provide step 2

for chr in {1..22}
do
  regenie \
    --step 2 \
    --bed ${pathTopmed}topmed_munged_chr${chr} \
    --covarFile ${pathRegenie}covar_provide.tsv.gz \
    --phenoFile ${pathRegenie}pheno_provide.tsv.gz \
    --htp Bangladesh_Vaccine \
    --pred ${pathOut}bangladesh_step1_provide_pred.list \
    --catCovarList Sex,Cohort \
    --phenoColList qq_Dtxd,qq_FHA,qq_HiB,qq_measles,qq_Prn,qq_ptx,qq_Ttx,qq_Anti_HBs \
    --bsize 400 \
    --minMAC 1 \
    --gz \
    --out ${pathOut}bangladesh_step2_chr${chr}_provide
done

for pheno in qq_Dtxd qq_FHA qq_HiB qq_measles qq_Prn qq_ptx qq_Ttx qq_Anti_HBs
do
  zcat ${pathOut}bangladesh_step2_chr22_provide_${pheno}.regenie.gz | head -n 1  > ${pathOut}header_bangladesh_step2_provide_${pheno}.txt
  zcat ${pathOut}bangladesh_step2_chr{[0123456789],[0123456789][0123456789]}_provide_${pheno}.regenie.gz | \
    grep -v Name | \
    sort -n -k2 -k3 | \
    cat ${pathOut}header_bangladesh_step2_provide_${pheno}.txt - | \
    gzip > ${pathOut}bangladesh_step2_provide_${pheno}.txt.gz
  rm ${pathOut}header_bangladesh_step2_provide_${pheno}.txt
  rm ${pathOut}bangladesh_step2_chr{[0123456789],[0123456789][0123456789]}_provide_${pheno}*
done


#crypto step 2

for chr in {1..22}
do
  regenie \
    --step 2 \
    --bed ${pathTopmed}topmed_munged_chr${chr} \
    --covarFile ${pathRegenie}covar_crypto.tsv.gz \
    --phenoFile ${pathRegenie}pheno_crypto.tsv.gz \
    --htp Bangladesh_Vaccine \
    --pred ${pathOut}bangladesh_step1_crypto_pred.list \
    --catCovarList Sex,Cohort \
    --phenoColList qq_Dtxd,qq_FHA,qq_HiB,qq_measles,qq_Prn,qq_ptx,qq_Ttx,qq_Anti_HBs \
    --bsize 400 \
    --minMAC 1 \
    --gz \
    --out ${pathOut}bangladesh_step2_chr${chr}_crypto
done

for pheno in qq_Dtxd qq_FHA qq_HiB qq_measles qq_Prn qq_ptx qq_Ttx qq_Anti_HBs
do
  zcat ${pathOut}bangladesh_step2_chr22_crypto_${pheno}.regenie.gz | head -n 1  > ${pathOut}header_bangladesh_step2_crypto_${pheno}.txt
  zcat ${pathOut}bangladesh_step2_chr{[0123456789],[0123456789][0123456789]}_crypto_${pheno}.regenie.gz | \
    grep -v Name | \
    sort -n -k2 -k3 | \
    cat ${pathOut}header_bangladesh_step2_crypto_${pheno}.txt - | \
    gzip > ${pathOut}bangladesh_step2_crypto_${pheno}.txt.gz
  rm ${pathOut}header_bangladesh_step2_crypto_${pheno}.txt
  rm ${pathOut}bangladesh_step2_chr{[0123456789],[0123456789][0123456789]}_crypto_${pheno}*
done
