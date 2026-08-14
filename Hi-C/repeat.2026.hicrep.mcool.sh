#!/bin/bash
#PBS -l nodes=1:ppn=6
#PBS -l mem=24G
#PBS -l walltime= 200:00:00 
#PBS -N hicrep
#PBS -q batch
#PBS -o hicrep2.log
#PBS -e hicrep2.err

##########################################################
# 2021.12.13
# NicE-C HeLaS3
# By Zhengyu
##########################################################

source activate hicpro  ## for using hicrep

###############
cd /home/songxiaoyuan/lzhyu/projects/2025.HNRNP/allvalidpairs/repeats/

#!/bin/bash
# 文件名：run_hicrep_pairs_mcool.sh
# 用途：批量计算所有样本对的染色体SCC值（针对.mcool文件，指定分辨率5000）

# ---------- 配置参数 ----------
# 样本列表（无需文件后缀）
samples=(
  A2B1.CON.SH.rep1
  A2B1.CON.SH.rep2
  A2B1.KD1.rep1
  A2B1.KD1.rep2
  A2B1.KD2.rep1
  A2B1.KD2.rep2
  A2B1.NC.CON.rep1
  A2B1.NC.CON.rep2
  A2B1.NC.CON.rep3
  A2B1.NC.IAA.rep1
  A2B1.NC.IAA.rep2
  A2B1.NC.IAA.rep3
)

# 输入文件设置
input_dir="/home/songxiaoyuan/lzhyu/projects/2025.HNRNP/allvalidpairs/repeats/"   # 替换为.mcool文件的实际路径
file_suffix=".mcool"              # 修改为.mcool文件后缀

# 输出设置
output_dir="SCC.results.1.1kb"      # 输出目录（包含分辨率标识）
mkdir -p "$output_dir"            # 自动创建目录

# HiCRep参数
h=20                             # 平滑窗口半径（根据5000分辨率调整）
dBPMax=500000                    # 最大基因组距离（500kb）
exclude_chr="Y"               # 排除的染色体（逗号分隔）
resolution=1000                  # 指定.mcool文件中的分辨率

# ---------- 生成所有两两组合并计算 ----------
total=${#samples[@]}
echo "Total samples: $total"

for ((i=0; i<total; i++)); do
    for ((j=i+1; j<total; j++)); do  # 内层从i+1开始，避免重复
        # 获取样本对名称
        sample1="${samples[i]}"
        sample2="${samples[j]}"
        
        # 构建输入文件路径
        file1="${input_dir}/${sample1}${file_suffix}"
        file2="${input_dir}/${sample2}${file_suffix}"
        output_file="${output_dir}/${sample1}_vs_${sample2}_1000_scc.txt"  # 输出文件名包含分辨率
        
        # 检查输入文件是否存在
        if [[ ! -f "$file1" ]]; then
            echo "Error: Input file $file1 not found!" >&2
            continue
        fi
        if [[ ! -f "$file2" ]]; then
            echo "Error: Input file $file2 not found!" >&2
            continue
        fi
        
        # 打印当前进度
        echo "Processing pair: $sample1 vs $sample2 (res=${resolution}) ..."
        
        # 运行hicrep（关键修改点）
        hicrep "$file1" "$file2" "$output_file" \
            --h $h \
            --dBPMax $dBPMax \
            --bDownSample \
            --binSize $resolution \
            --excludeChr "$exclude_chr"
        
        # 检查命令是否成功
        if [[ $? -ne 0 ]]; then
            echo "Failed to process pair: $sample1 vs $sample2" >&2
        else
            echo "Saved results to: $output_file"
        fi
    done
done

echo "All pairwise SCC calculations completed!"