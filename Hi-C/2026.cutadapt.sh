# bash
# conda activate genome3d

### index and genone size
hg38_index=/home/sherry/reference/ucsc.index/human/bowtie2/hg38.ucsc/hg38.ucsc
hg38_size=/home/sherry/reference/ucsc.fasta/hg38.ucsc.size

mm10_index=/home/sherry/reference/ucsc.index/mouse/bowtie2/mm10.ucsc/mm10.ucsc
mm10_size=/home/sherry/reference/ucsc.fasta/mm10.ucsc.size

### scriptes
cd /home/sherry/2025.hnRNP/A2B1.AID.NC/

for id in A2B.NC.CON.rep1 A2B.NC.CON.rep2 A2B.NC.CON.rep3 A2B.NC.IAA.rep1 A2B.NC.IAA.rep2 A2B.NC.IAA.rep3
do
   cutadapt -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT -o ${id}.trim_R1.fastq.gz -p ${id}.trim_R2.fastq.gz ${id}.R1.fastq.gz ${id}.R2.fastq.gz --minimum-length 20 --cores 12 --report=full >> log.cutadapt.bed  ## Truseq cutadapter
done