python tmp.py \
    --chrom 12 \
    --start 111500000 \
    --end 114500000 \
    --resolution 10000 \
    --cool_con A2B1.CON.merge.ds.cispairs.mcool \
    --cool_kd A2B1.KD.merge.ds.cispairs.mcool \
    --exp_con A2B1.CON.merge.ds.cispairs.mcool.expect.cis.10kb.tsv \
    --exp_kd A2B1.KD.merge.ds.cispairs.mcool.expect.cis.10kb.tsv \
    --tad_con CON_TADs.10kb.bed \
    --tad_kd KD_TADs.10kb.bed \
    --rna_con A2B1.CON.SH.rep1.RPKM.bigwig \
    --rna_kd A2B1.KD2.rep1.RPKM.bigwig \
     --max_depth 1000000 \
     --out OAS2.balance_HiC_Result.10kb.111.5-114.5mb.depth1mb.tad.svg
    
    
  ##    --vmax 0.1 \ 
    ###  --hide_tads  \