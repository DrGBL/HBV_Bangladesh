# Set the paths below to the corresponding locations on your system
pathOut=/path/to/bangladesh/regenie_output/
pathHLA=/path/to/bangladesh/final_hla_calls/
pathAA=/path/to/bangladesh/final_hla_calls/aa_calls/

plink \
  --bfile ${pathHLA}hla_imputed_final \
  --recode A \
  --out ${pathOut}hla_imputed_final_for_omnibus

plink \
  --bfile ${pathAA}full_hla_aa \
  --recode A \
  --out ${pathOut}full_hla_aa_for_omnibus
