import pandas as pd

# 读取 Excel 文件中指定的 sheet
file_path = './1_get_two_groups/stats.xlsx'

# 读取 "low_not_high" sheet
low_df = pd.read_excel(file_path, sheet_name='low_smiles')
# 去除包含 '*' 的 SMILES 行
# low_df = low_df[~low_df['smiles'].str.contains('\*', na=False)]
low_df = low_df[['compound_id', 'canonical_smiles']]
low_df['value'] = 0.1
low_df.rename(columns={'compound_id': 'id', 'canonical_smiles': 'description'}, inplace=True)

# 读取 "high_not_low" sheet
high_df = pd.read_excel(file_path, sheet_name='high_smiles')
# 去除包含 '*' 的 SMILES 行
# high_df = high_df[~high_df['smiles'].str.contains('\*', na=False)]
high_df = high_df[['compound_id', 'canonical_smiles']]
high_df['value'] = 0.9
high_df.rename(columns={'compound_id': 'id', 'canonical_smiles': 'description'}, inplace=True)

result_df = pd.concat([low_df, high_df])
result_df = result_df[['id', 'value', 'description']]

# 保存为 CSV 文件
output_path = './2_data_preparation/moss_input.csv'
result_df.to_csv(output_path, index=False, header=None)
