module load BCFtools/1.9-foss-2018b

# Set the paths below to the corresponding locations on your system
pathProvide=/path/to/provide_genotypes/
pathCrypto=/path/to/crypto_genotypes/
pathOut=/path/to/bangladesh/merged_genetics_file/

for chr in {1..22}
do
  plink \
    --recode vcf-iid bgz \
    --bfile ${pathProvide}provide_chr${chr} \
    --out ${pathOut}provide_chr${chr}

  plink \
    --recode vcf-iid bgz \
    --bfile ${pathCrypto}crypto_chr${chr} \
    --out ${pathOut}crypto_chr${chr}

  tabix -p vcf ${pathOut}provide_chr${chr}.vcf.gz
  tabix -p vcf ${pathOut}crypto_chr${chr}.vcf.gz

  bcftools merge --merge none ${pathOut}provide_chr${chr}.vcf.gz ${pathOut}crypto_chr${chr}.vcf.gz -Oz > ${pathOut}bangladesh_chr${chr}.vcf.gz
  tabix -p vcf ${pathOut}bangladesh_chr${chr}.vcf.gz

  rm ${pathOut}/crypto* ${pathOut}/provide*  
done
