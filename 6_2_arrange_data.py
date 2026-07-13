import os
import pandas as pd
from rdkit import Chem


def standardize_smiles(smiles):
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol:
            std_smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
            # 替换箭头符号
            std_smiles = std_smiles.replace("->", "").replace("<--", "")
            return std_smiles
    except Exception:
        return None


# 1. 读取并标准化 first 表格
input_first = './6_classify_mols/classyfire_result.xlsx'
df_first = pd.read_excel(input_first)
df_first['canonical_smiles'] = df_first['SMILES'].apply(standardize_smiles)

# 2. 读取第二个文件的所有 sheet
input_second = './4_process_results/substruc_to_smiles.xlsx'
sheets = pd.read_excel(input_second, sheet_name=None)

# 3. 合并并写入新的 Excel
output_path = './6_classify_mols/classified_substruc_to_smiles.xlsx'
with pd.ExcelWriter(output_path, engine='openpyxl') as writer:
    for sheet_name, df_sub in sheets.items():
        # 按 canonical_smiles 合并
        df_sub['canonical_smiles'] = df_sub['canonical_smiles'].fillna('').astype(str)
        df_merged = pd.merge(
            df_sub,
            df_first,
            on='canonical_smiles',
            how='left'
        )
        # 写入对应 sheet
        df_merged.to_excel(writer, sheet_name=sheet_name, index=False)


# 2. 读取第二个文件的所有 sheet
input_second = './1_get_two_groups/stats.xlsx'
sheets = pd.read_excel(input_second, sheet_name=None)

# 3. 合并并写入新的 Excel
output_path = './6_classify_mols/classified_valid_smiles.xlsx'
with pd.ExcelWriter(output_path, engine='openpyxl') as writer:
    for sheet_name, df_sub in sheets.items():
        # 按 canonical_smiles 合并
        df_sub['canonical_smiles'] = df_sub['canonical_smiles'].fillna('').astype(str)
        df_merged = pd.merge(
            df_sub,
            df_first,
            on='canonical_smiles',
            how='left'
        )
        # 写入对应 sheet
        df_merged.to_excel(writer, sheet_name=sheet_name, index=False)
