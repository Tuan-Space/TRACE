import pandas as pd
import os
from rdkit import Chem
from rdkit.Chem import Draw
import zipfile
import shutil
from tqdm import tqdm

# 子结构分子图
def generate_molecular_structures(smiles_freq_df, output_folder): 
    # 获取前100个 SMILES
    top_100 = smiles_freq_df.head(100)
    os.makedirs(output_folder, exist_ok=True)
    for i, (_, row) in enumerate(top_100.iterrows()):
        mol = Chem.MolFromSmiles(row['description'])
        if mol:
            img = Draw.MolToImage(mol, size=(800, 800))
            img.save(f"{output_folder}/{row['id']}.png", dpi=(300,300), quality=95)

low_hcs_subsctuc = pd.read_csv("./4_process_results/low_results.csv")
generate_molecular_structures(low_hcs_subsctuc, "./5_get_mol_struc/low_hcs_substruc")

# high_hcs_subsctuc = pd.read_csv("./4_process_results/high_results.csv")
# generate_molecular_structures(high_hcs_subsctuc, "./5_get_mol_struc/high_hcs_substruc")

# 中药成分分子图
# 读取Excel文件
excel_path = './1_get_two_groups/stats.xlsx'
sheets = ['low_smiles', 'high_smiles'] # , 
output_folders = {'low_smiles': './5_get_mol_struc/low_hcs_struc.zip',
                  'high_smiles': './5_get_mol_struc/high_hcs_struc.zip'}

# 创建临时文件夹
temp_folder = './temp_folder'
os.makedirs(temp_folder, exist_ok=True)

# 遍历每个sheet
for sheet in sheets:
    df = pd.read_excel(excel_path, sheet_name=sheet)
    with zipfile.ZipFile(output_folders[sheet], 'w', zipfile.ZIP_DEFLATED) as zipf:
        for i, row in tqdm(df.iterrows(), total=len(df)):
            mol = Chem.MolFromSmiles(row['canonical_smiles'])
            if mol:
                # 绘制分子结构并保存为临时图片文件
                img = Draw.MolToImage(mol, size=(800, 600))
                temp_img_path = os.path.join(temp_folder, f"{row['compound_id']}.png")
                img.save(temp_img_path, dpi=(300, 300), quality=95)

                # 将图片添加到zip文件中
                zipf.write(temp_img_path, arcname=f"{row['compound_id']}.png")

                # 删除临时图片文件
                os.remove(temp_img_path)

# 删除临时文件夹
shutil.rmtree(temp_folder)

df = pd.read_excel(f'4_process_results/substruc_to_smiles.xlsx')

for i, row in tqdm(df.iterrows(), total=len(df)):
    mol = Chem.MolFromSmiles(row['canonical_smiles'])
    if mol:
        # 绘制分子结构并保存为临时图片文件
        img = Draw.MolToImage(mol, size=(800, 600))
        temp_img_path = os.path.join(f"./5_get_mol_struc/low_hcs_struc_screened/{row['compound_id']}.png")
        img.save(temp_img_path, dpi=(300, 300), quality=95)
