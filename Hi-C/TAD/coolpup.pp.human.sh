#!bash

## mcool dir
mcool_helas3=/home/sherry/2025.tetrahymena.3d/microc/10.publish.data/00.data/mcool/GSM5057511_U54-HelaS3-NS-DSG-MNase-08072018-R1-T1_hg38.hg38.mapq_30.1000.mcool
expect_hela3=/home/sherry/2025.tetrahymena.3d/microc/10.publish.data/00.data/mcool/helas3.ns.expected.cis.1kb.tsv

## tss loop dir
tss_dir=/home/sherry/2025.tetrahymena.3d/microc/10.publish.data/00.data/gene_annotation/tss.bedpe    # hg38.tes.down1000.1kb.2mb.cis.bedpe hg38.tss.up1000.1kb.2mb.cis.bedpe hg38.tss.up1000.random.1kb.2mb.cis.bedpe  


########################
## cis
cd /home/sherry/2025.hnRNP/251122.HTF.NC.test/pairs2bam/

############################################ tss tes random
coolpup.py --features_format bedpe NC.AID.mcool::/resolutions/5000 hg38.tss.up1000.1kb.2mb.cis50w.bedpe --nproc 12 --clr_weight_name "" --expected cis.expected.nc.AID.5kb.tsv --ignore_diags 0  --flank 40000 --output oe.NC.AID.tss.tss.cis.flank40kb.clp
coolpup.py --features_format bedpe NC.Con.mcool::/resolutions/5000 hg38.tss.up1000.1kb.2mb.cis50w.bedpe --nproc 12 --clr_weight_name "" --expected cis.expected.nc.Con.5kb.tsv --ignore_diags 0  --flank 40000 --output oe.NC.Con.tss.tss.cis.flank40kb.clp

plotpup.py --input_pups oe.NC.AID.tss.tss.cis.flank40kb.clp --height 6 --norm_corners 10 --output plot.oe.NC.AID.tss.tss.cis.flank40kb.svg --vmin 0.5 --vmax 5 --center 1
plotpup.py --input_pups oe.NC.Con.tss.tss.cis.flank40kb.clp --height 6 --norm_corners 10 --output plot.oe.NC.Con.tss.tss.cis.flank40kb.svg --vmin 0.5 --vmax 5 --center 1

###
plotpup.py --input_pups oe.NC.AID.tss.tss.cis.flank40kb.clp oe.NC.Con.tss.tss.cis.flank40kb.clp --norm_corners 10 --height 6 --divide_pups --output plot.divide.AID2Con.tss.tss.flank40.svg --vmin 0.833 --vmax 1.2

