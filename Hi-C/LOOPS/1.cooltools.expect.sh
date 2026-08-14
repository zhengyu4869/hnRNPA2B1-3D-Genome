#!bash

for file in A2B1.CON.merge.ds.cispairs.mcool A2B1.KD.merge.ds.cispairs.mcool 
do
  cooltools expected-cis --nproc 8 --ignore-diags 0 $file::/resolutions/25000 --output $file.expect.cis.25kb.tsv
  cooltools expected-cis --nproc 8 --ignore-diags 0 $file::/resolutions/10000 --output $file.expect.cis.10kb.tsv
  cooltools expected-cis --nproc 8 --ignore-diags 0 $file::/resolutions/5000 --output $file.expect.cis.5kb.tsv  
done