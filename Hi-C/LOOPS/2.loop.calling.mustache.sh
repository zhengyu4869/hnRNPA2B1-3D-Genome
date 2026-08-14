#!bash

## Tt mcool dir
mcool_dir=/home/sherry/2025.tetrahymena.3d/microc/11.t.thermophila/00.data/mcool  #MC.tt.log.combined.mcool
loop_dir=/home/sherry/2025.tetrahymena.3d/microc/11.t.thermophila/00.data/loops #mc.tt.log.mustache.loop.1kb.bedpe    mc.tt.log.loop.1kb.annotation.bedpe

## Tt atac peaks dir
peaks_dir=/home/sherry/2025.tetrahymena.3d/microc/11.t.thermophila/00.data/ATACseq  #Peaks.atac.tt.log.cis.bedpe

## Tt gene dir
tss_dir=/home/sherry/2025.tetrahymena.3d/microc/11.t.thermophila/00.data/genome.annotation # TSS.up200.cool.cis.bedpe   TES.down200.cool.cis.bedpe   TSS.up200.random.cool.cis.bedpe


########################
## cis
cd /home/sherry/2025.tetrahymena.3d/microc/11.t.thermophila/08.life/06.loops/


########################################### loops
cooltools expected-cis \
  -p 4 \
  --ignore-diags 2 \
  sample.mcool::/resolutions/5000 \
  -o expected_cis.tsv
  
 cooltools dots \
  -p 4 \
  --expected expected_cis.tsv \
  sample.mcool::/resolutions/5000 \
  -o loops_called.bedpe 
  
  


#mustache -f ../$file -r 25000 -pt 0.05 -norm weight -p 8 -o ${file}_mustache_loops_25kb.tsv


for file in A2B1.CON.merge.ds.cispairs.mcool A2B1.KD.merge.ds.cispairs.mcool
do
   mustache -f ../$file -r 25000 -pt 0.1 -norm weight -p 8 -o ${file}_mustache_loops_25kb.tsv
   mustache -f ../$file -r 10000 -pt 0.1 -norm weight -p 8 -o ${file}_mustache_loops_10kb.tsv
   mustache -f ../$file -r 5000 -pt 0.1 -norm weight -p 8 -o ${file}_mustache_loops_5kb.tsv
done



