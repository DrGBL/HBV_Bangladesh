# Set the paths below to the corresponding locations on your system
pathProvide=/path/to/provide_genotypes/
pathCrypto=/path/to/crypto_genotypes/

pathProvideOut=/path/to/bangladesh/projections_figure_data/provide/
pathCryptoOut=/path/to/bangladesh/projections_figure_data/crypto/

#provide
ls ${pathProvide} | grep bed | grep chr | sed 's|\.bed||g' | sed "s|^|${pathProvide}|g" > ${pathProvideOut}provide_merge_list.txt

plink \
  --merge-list ${pathProvideOut}provide_merge_list.txt \
  --make-bed \
  --out ${pathProvideOut}provide_tmp \
  --threads 15 \
  --memory 15000

plink2 \
  --bfile ${pathProvideOut}provide_tmp \
  --set-all-var-ids chr@:#:\$r:\$a \
  --make-bed \
  --rm-dup exclude-all \
  --out ${pathProvideOut}provide \
  --threads 15 \
  --memory 15000

rm ${pathProvideOut}*tmp*

#crypto
ls ${pathCrypto} | grep bed | grep chr | sed 's|\.bed||g' | sed "s|^|${pathCrypto}|g" > ${pathCryptoOut}crypto_merge_list.txt

plink \
  --merge-list ${pathCryptoOut}crypto_merge_list.txt \
  --make-bed \
  --out ${pathCryptoOut}crypto_tmp \
  --threads 15 \
  --memory 15000

plink2 \
  --bfile ${pathCryptoOut}crypto_tmp \
  --set-all-var-ids chr@:#:\$r:\$a \
  --make-bed \
  --rm-dup exclude-all \
  --out ${pathCryptoOut}crypto \
  --threads 15 \
  --memory 15000

rm ${pathCryptoOut}*tmp*
