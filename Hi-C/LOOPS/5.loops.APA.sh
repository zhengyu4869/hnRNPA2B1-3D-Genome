#!bash

## Tt mcool dir
mcool_dir=/home/sherry/2025.hnRNP/mcool/ #MC.tt.log.combined.mcool
loop_dir=/home/sherry/2025.hnRNP/mcool/loop/loop.mustache/ #mc.tt.log.mustache.loop.1kb.bedpe    mc.tt.log.loop.1kb.annotation.bedpe

## Tt atac peaks dir
#peaks_dir=/home/sherry/2025.tetrahymena.3d/microc/11.t.thermophila/00.data/ATACseq  #Peaks.atac.tt.log.cis.bedpe

## Tt gene dir
#tss_dir=/home/sherry/2025.tetrahymena.3d/microc/11.t.thermophila/00.data/genome.annotation # TSS.up200.cool.cis.bedpe   TES.down200.cool.cis.bedpe   TSS.up200.random.cool.cis.bedpe


########################
## cis
cd /home/sherry/2025.hnRNP/mcool/loop/loop.mustache/

#  pileup

for name in CON KD
do
 #coolpup.py --features_format bedpe --output oe.${name}.5kb.loop.union.flank100kb.clp $mcool_dir/A2B1.${name}.merge.ds.cispairs.mcool::/resolutions/5000 CON_vs_KD.25kb.shift.union_loops.tsv --nproc 12 --expected $mcool_dir/loop/A2B1.${name}.merge.ds.cispairs.mcool.expect.cis.5kb.tsv --ignore_diags 0 --flank 100000 

  plotpup.py --input_pups oe.${name}.5kb.loop.union.flank100kb.clp --output plot.oe.${name}.5kb.loop.union.flank100kb.svg --height 6 --norm_corners 5 --vmin 0.5 --vmax 3

 # coolpup.py --features_format bedpe --output oe.${name}.5kb.loop.CON.specific.flank100kb.clp $mcool_dir/A2B1.${name}.merge.ds.cispairs.mcool::/resolutions/5000 CON_vs_KD.25kb.shift.CON_specific_loops.tsv --nproc 12 --expected $mcool_dir/loop/A2B1.${name}.merge.ds.cispairs.mcool.expect.cis.5kb.tsv --ignore_diags 0 --flank 100000 

  plotpup.py --input_pups oe.${name}.5kb.loop.CON.specific.flank100kb.clp --output plot.oe.${name}.5kb.loop.CON.specific.flank100kb.svg --height 6 --norm_corners 5 --vmin 0.5 --vmax 3
 
 # coolpup.py --features_format bedpe --output oe.${name}.5kb.loop.KD.specific.flank100kb.clp $mcool_dir/A2B1.${name}.merge.ds.cispairs.mcool::/resolutions/5000 CON_vs_KD.25kb.shift.KD_specific_loops.tsv --nproc 12 --expected $mcool_dir/loop/A2B1.${name}.merge.ds.cispairs.mcool.expect.cis.5kb.tsv --ignore_diags 0 --flank 100000 

  plotpup.py --input_pups oe.${name}.5kb.loop.KD.specific.flank100kb.clp --output plot.oe.${name}.5kb.loop.KD.specific.flank100kb.svg --height 6 --norm_corners 5 --vmin 0.5 --vmax 3
done