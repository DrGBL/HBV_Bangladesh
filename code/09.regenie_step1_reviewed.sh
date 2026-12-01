# Set the paths below to the corresponding locations on your system
pathRegenie=/path/to/bangladesh/regenie_files/
pathOut=/path/to/bangladesh/regenie_output/

regenie \
  --step 1 \
  --bed ${pathRegenie}topmed_regenie_step1 \
  --covarFile ${pathRegenie}covar.tsv.gz \
  --phenoFile ${pathRegenie}pheno.tsv.gz \
  --bsize 1000 \
  --gz \
  --catCovarList Sex,Cohort \
  --lowmem \
  --lowmem-prefix ${pathOut}tmp_files/tmp_rg \
  --out ${pathOut}bangladesh_step1
