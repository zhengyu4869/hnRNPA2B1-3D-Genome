import pandas as pd
import numpy as np
import sys

# 1. Read the input CSV file
# Please replace 'your_file.csv' with your actual input file path
input_file = 'KD.DEG.FPKM.final.na.csv'
output_file = 'updated_file.csv'

try:
    df = pd.read_csv(input_file)
except FileNotFoundError:
    print(f"Error: The file {input_file} was not found.")
    sys.exit(1)

# 2. Handle missing values in the 'padj' column
# Fill NaN values with 1.0 (which means not significant) to avoid calculation errors
padj_valid = df['padj'].fillna(1.0)

# 3. Define conditions for significantly up-regulated and down-regulated genes
condition_up = (padj_valid < 0.05) & (df['log2FoldChange'] > 1)
condition_down = (padj_valid < 0.05) & (df['log2FoldChange'] < -1)

# 4. Create the new column 'changs0.05' based on the conditions
conditions = [condition_up, condition_down]
choices = ['up', 'down']

# Use np.select to apply conditions, default to 'nodiff' if neither condition is met
df['changs0.05'] = np.select(conditions, choices, default='nodiff')

# 5. Save the updated data to a new CSV file
df.to_csv(output_file, index=False)

print(f"Success: File has been processed and saved to {output_file}")


######筛选提取出两列中行不相同的行
import pandas as pd
import sys

# 1. Define input and output files
# Replace 'updated_file.csv' with the file you just generated in the last step
input_file = 'updated_file.csv'
output_file = 'status_changed_genes.csv'

try:
    df = pd.read_csv(input_file)
except FileNotFoundError:
    print(f"Error: The file {input_file} was not found.")
    sys.exit(1)

# 2. Check if the required columns exist
if 'change' not in df.columns or 'changs0.05' not in df.columns:
    print("Error: Columns 'change' and 'changs0.05' must exist in the file.")
    sys.exit(1)

# 3. Find rows where the two columns do not match
# We use .str.lower() to ignore case differences like 'NoDiff' vs 'nodiff'
condition_different = df['change'].str.lower() != df['changs0.05'].str.lower()

# Extract the filtered data
diff_df = df[condition_different]

# 4. Save the filtered data to a new CSV file
diff_df.to_csv(output_file, index=False)

# 5. Print a summary
print(f"Success: Found {len(diff_df)} genes with changed status.")
print(f"The results have been saved to {output_file}")