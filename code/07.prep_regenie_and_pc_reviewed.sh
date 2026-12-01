#note that all crypto and provide participants were classified as SAS, so we do not exclude any participants based on ancestry (or do ancestry stratified analyses)

# Set the paths below to the corresponding locations on your system
pathRegenie=/path/to/bangladesh/regenie_files/
pathGen=/path/to/bangladesh/topmed_results/

for chr in {1..22}
do
  plink \
    --bfile ${pathGen}topmed_munged_chr${chr} \
    --maf 0.01 \
    --mac 6 \
    --geno 0.05 \
    --hwe 1e-10 \
    --indep-pairwise 200 100 0.2 \
    --make-bed \
    --out ${pathRegenie}topmed_regenie_step1_chr${chr}_tmp

  plink \
    --bfile ${pathRegenie}topmed_regenie_step1_chr${chr}_tmp \
    --extract ${pathRegenie}topmed_regenie_step1_chr${chr}_tmp.prune.in \
    --make-bed \
    --out ${pathRegenie}topmed_regenie_step1_chr${chr}

  rm *tmp*
done

ls ${pathRegenie} | grep topmed_regenie | grep bim | sed 's|.bim||g' | sed "s|^|${pathRegenie}|g" > ${pathRegenie}merge_regenie_step1_list.txt

plink \
  --merge-list ${pathRegenie}merge_regenie_step1_list.txt \
  --make-bed \
  --memory 10000 \
  --threads 5 \
  --out ${pathRegenie}topmed_regenie_step1

rm ${pathRegenie}*topmed_regenie_step1_chr*

plink \
  --bfile ${pathRegenie}topmed_regenie_step1 \
  --pca 10 \
  --out ${pathRegenie}topmed_regenie_step1_pca
