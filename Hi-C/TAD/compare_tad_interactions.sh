##

cd /home/sherry/2025.hnRNP/mcool/TAD.25kb/tmp/

python compare_tad_interactions_v2.py \
  --group1 ../A2B1.CON.merge.ds.cispairs.mcool \
  --group2 ../A2B1.KD.merge.ds.cispairs.mcool \
  --group1-name CON \
  --group2-name KD \
  --resolution 25000 \
  --tads-a ../CON.TADs.bed \
  --tads-b ../KD.TADs.bed \
  --consensus-method mean \
  --min-reciprocal-overlap 0.5 \
  --boundary-tol-bins 2 \
  --outprefix CON_vs_KD