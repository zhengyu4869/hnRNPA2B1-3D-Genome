# 遍历当前目录下所有以 .bed 结尾的文件
for file in *.bed
do
    # 提示当前正在处理的文件名
    echo "正在处理: $file"
    
    # 提取去掉 .bed 后缀的文件名前缀，比如 a.bed 变成 a
    prefix="${file%.bed}"
    
    # 执行基于第 4 列的去重，并输出为新的文件
    awk -F'\t' '!seen[$4]++' "$file" > "${prefix}.unique.bed"
    
done

echo "所有 .bed 文件批量去重完成！"

awk -F'\t' '!seen[$4]++' "$file" > "${prefix}.unique.bed