module load PLINK/2.00-alpha2-x86_64

# path to folder where computations will be done and results saved
path1000G=/path/to/1000G_GRCh37/

# path to folder with list of variants
pathVar=/path/to/1000G_GRCh37/variant_list/
mkdir -p $pathVar

# path to genotyped folder
pathBangladesh=/path/to/bangladesh/merged_genetics_file/

# path to pruned bangladesh variants folder
pathPruned=/path/to/1000G_GRCh37/pruned_1000G/
mkdir -p $pathPruned

path37=/path/to/reference/hg19.fa.gz

# path to plink2 executable
plink2Bin=/path/to/plink2


#now prune the bangladesh variants
for chr in {1..22}
do
  plink2 \
    --vcf ${pathBangladesh}bangladesh_chr${chr}.vcf.gz \
    --maf 0.1 \
    --geno 0.05 \
    --hwe 1e-10 \
    --make-bed \
    --threads 10 \
    --memory 15000 \
    --set-all-var-ids chr@:#:\$r:\$a \
    --new-id-max-allele-len 1000 \
    --out ${pathPruned}bangladesh_ancestry_pruned_chr${chr}

  awk '{print $2}' ${pathPruned}bangladesh_ancestry_pruned_chr${chr}.bim > ${pathVar}var_list_chr${chr}.txt

  mkdir -p ${path1000G}1000G_harmonized/

  plink \
    --bfile ${path1000G}ALL.chr"${chr}".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes \
    --extract ${pathVar}var_list_chr${chr}.txt \
    --make-bed \
    --threads 10 \
    --memory 15000 \
    --out ${path1000G}1000G_harmonized/1000G_harmonized.chr${chr}

  awk '{print $2}' ${path1000G}1000G_harmonized/1000G_harmonized.chr${chr}.bim > ${path1000G}1000G_harmonized/1000G_harmonized_variants_chr${chr}.txt

  plink \
    --bfile ${pathPruned}bangladesh_ancestry_pruned_chr${chr} \
    --extract ${path1000G}1000G_harmonized/1000G_harmonized_variants_chr${chr}.txt \
    --make-bed \
    --threads 10 \
    --memory 15000 \
    --out ${pathPruned}bangladesh_ancestry_pruned_harmonized_chr${chr}

  rm ${pathPruned}bangladesh_ancestry_pruned_chr${chr}*
done

#here things may start to change and I should extract loading
ls ${path1000G}/1000G_harmonized | grep bed | grep chr | sed 's|\.bed||g' | sed "s|^|${path1000G}/1000G_harmonized/|g" > ${path1000G}/1000G_harmonized/1000G_merge_list.txt

plink \
  --merge-list ${path1000G}/1000G_harmonized/1000G_merge_list.txt \
  --indep-pairwise 50 5 0.05 \
  --make-bed \
  --threads 15 \
  --memory 15000 \
  --out ${path1000G}/1000G_harmonized/1000G_harmonized

plink \
  --bfile ${path1000G}/1000G_harmonized/1000G_harmonized \
  --extract ${path1000G}/1000G_harmonized/1000G_harmonized.prune.in \
  --make-bed \
  --out ${path1000G}/1000G_harmonized/1000G_harmonized_ld \
  --threads 15 \
  --memory 15000

${plink2Bin} \
  --pca allele-wts 20 \
  --bfile ${path1000G}/1000G_harmonized/1000G_harmonized \
  --out ${path1000G}/1000G_harmonized/grch37_pca_bangladesh

plink \
  --freq \
  --bfile ${path1000G}/1000G_harmonized/1000G_harmonized \
  --out ${path1000G}/1000G_harmonized/grch37_freq_bangladesh

sed -e 's/\s\+/,/g' ${path1000G}/1000G_harmonized/grch37_freq_bangladesh.frq | sed 's/^,//g' > ${path1000G}/1000G_harmonized/grch37_freq_bangladesh.frq.csv


#lastly, merge bangladesh files
ls ${pathPruned} | grep bed | grep chr | sed 's|\.bed||g' | sed "s|^|${pathPruned}|g" > ${pathPruned}merge_list.txt

plink \
  --merge-list ${pathPruned}merge_list.txt \
  --make-bed \
  --out ${pathPruned}bangladesh_ancestry_pruned_harmonized \
  --threads 15 \
  --memory 15000

rm ${pathPruned}bangladesh_ancestry_pruned_harmonized_chr* ${pathPruned}merge_list.txt
