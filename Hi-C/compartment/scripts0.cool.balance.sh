#!bash

for file in NC.Con.mcool  NC.AID.mcool 
do
  #cooler balance --nproc 8 $file::/resolutions/1000
  #cooler balance --nproc 8 $file::/resolutions/2000
  cooler balance --nproc 8 $file::/resolutions/100000 --force  # for saddle
  cooler balance --nproc 8 $file::/resolutions/5000 --force # for tss-tss
done