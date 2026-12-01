# Set the paths below to the corresponding locations on your system
pathAA=/path/to/bangladesh/final_hla_calls/aa_calls/


plink \
  --r2 square gz \
  --bfile ${pathAA}full_hla_aa \
  --out ${pathAA}ld_full_hla_aa \
  --threads 15 \
  --make-just-bim \
  --memory 15000

plink \
  --freq gz \
  --bfile ${pathAA}full_hla_aa \
  --out ${pathAA}freq_hla_aa \
  --threads 15 \
  --memory 15000
