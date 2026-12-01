# Set the paths below to the corresponding locations on your system
pathRegenie=/path/to/bangladesh/regenie_files/
pathOut=/path/to/bangladesh/regenie_output/
pathTopmed=/path/to/bangladesh/topmed_results/

for chr in {1..22}
do
  regenie \
    --step 2 \
    --bed ${pathTopmed}topmed_munged_chr${chr} \
    --covarFile ${pathRegenie}covar.tsv.gz \
    --phenoFile ${pathRegenie}pheno.tsv.gz \
    --htp Bangladesh_Vaccine \
    --pred ${pathOut}bangladesh_step1_pred.list \
    --catCovarList Sex,Cohort \
    --bsize 400 \
    --minMAC 1 \
    --gz \
    --out ${pathOut}bangladesh_step2_chr${chr}
done

for pheno in Dtxd FHA HiB Measles Prn Ptx Ttx Anti_HBs log_Dtxd log_FHA log_HiB log_measles log_Prn log_ptx log_Ttx log_Anti_HBs qq_Dtxd qq_FHA qq_HiB qq_measles qq_Prn qq_ptx qq_Ttx qq_Anti_HBs
do
  zcat ${pathOut}bangladesh_step2_chr22_${pheno}.regenie.gz | head -n 1  > ${pathOut}header_bangladesh_step2_${pheno}.txt
  zcat ${pathOut}bangladesh_step2_chr{[0123456789],[0123456789][0123456789]}_${pheno}.regenie.gz | \
    grep -v Name | \
    sort -n -k2 -k3 | \
    cat ${pathOut}header_bangladesh_step2_${pheno}.txt - | \
    gzip > ${pathOut}bangladesh_step2_${pheno}.txt.gz
  rm ${pathOut}header_bangladesh_step2_${pheno}.txt
  rm ${pathOut}bangladesh_step2_chr{[0123456789],[0123456789][0123456789]}_${pheno}*
done
