import os
import sys
import pandas as pd
from rdkit import Chem
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from rdkit.Chem import Descriptors
from rdkit.DataStructs import TanimotoSimilarity
import numpy as np
import umap
import joblib
from tqdm import tqdm
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
import matplotlib.font_manager as fm
font_path_bold = './ARIALBD.TTF'
font_prop_bold = fm.FontProperties(fname=font_path_bold)
fm.fontManager.addfont(font_path_bold)

font_path = './ARIAL.TTF'
font_prop = fm.FontProperties(fname=font_path)
fm.fontManager.addfont(font_path)
plt.rcParams['font.family'] = font_prop.get_name()
plt.rcParams['font.size'] = 16
plt.rcParams['axes.unicode_minus']=False

# def screen_mols(smiles):
#     mol = Chem.MolFromSmiles(smiles)
#     if mol:
#         mol_weight = Descriptors.MolWt(mol)
#         num_c = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == "C")
#         num_h = sum(atom.GetTotalNumHs() for atom in mol.GetAtoms())  # 包括隐式氢
#         num_n = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == "N")
#         num_x = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() in ["F", "Cl", "Br", "I"])
#         unsaturation = (2 * num_c + 2 - num_h + num_n - num_x) / 2
#         return mol_weight > 200 and unsaturation > 5
#     return False

def standardize_smiles(smiles):
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol:
            std_smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
            # 替换箭头符号
            std_smiles = std_smiles.replace("->", "").replace("<-", "")
            if compute_fingerprint(std_smiles) == None:
                return None
            return std_smiles
    except Exception:
        return None

def is_valid_smiles(smiles):
    if pd.isna(smiles) or smiles.strip() in [None, '', 'nan']:
        return False
    try:
        mol = Chem.MolFromSmiles(smiles)
        return mol is not None
    except Exception:
        return False

def remove_small_atoms(smiles):
    parts = smiles.split('.')
    return max(parts, key=len)

def extract_conflicting_smiles(df_filtered, output_path="./1_get_two_groups/same_compound.xlsx"):
    # 仅保留所需的列
    df_filt = df_filtered.copy()
    def check_conflict(group):
        return (group['t48h_aver'] <= 0.5).any() and (group['t48h_aver'] >= 1).any()
    conflicting_smiles = df_filt.groupby('canonical_smiles').filter(check_conflict)
    conflicting_smiles.to_excel(output_path, index=False)
    # 去除原始DataFrame中这些行
    df_cleaned = df_filtered[~df_filtered['canonical_smiles'].isin(conflicting_smiles['canonical_smiles'])]
    return df_cleaned

# def filter_high_similarity(df):
#     df = df.sample(frac=1).reset_index(drop=True)
#     df['fingerprint'] = df['canonical_smiles'].apply(compute_fingerprint)
#     df = df[df['fingerprint'].notnull()].reset_index(drop=True)
    
#     keep_indices = []
#     n = len(df)
#     for i in range(n):
#         fp_i = df.loc[i, 'fingerprint']
#         drop_flag = False
#         for j in range(i + 1, n):
#             fp_j = df.loc[j, 'fingerprint']
#             sim = TanimotoSimilarity(fp_i, fp_j)
#             if sim >= 0.9:
#                 drop_flag = True
#                 break
#         if not drop_flag:
#             keep_indices.append(i)
#     filtered_df = df.iloc[keep_indices].copy()
#     filtered_df.drop(columns=['fingerprint'], inplace=True)
#     return filtered_df

def compute_fingerprint(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol:
        return morgan_generator.GetFingerprint(mol)
    return None

morgan_generator = GetMorganGenerator(radius=3, fpSize=2048)

# 读取数据
a549_df = pd.read_excel("./0_basic_data/A549_HCS.xlsx")
mce_df = pd.read_excel("./0_basic_data/MCE_Library.xlsx")

# 合并数据
df_merged = a549_df.merge(mce_df, left_on="herb", right_on="ProductName", how="inner")
df_merged = df_merged.drop(columns=["herb"])
valid_before = len(df_merged)

df_merged = df_merged[df_merged["Smiles"].apply(lambda x: is_valid_smiles(str(x)))]
valid_filter = valid_before - len(df_merged)

df_merged['canonical_smiles'] = df_merged['Smiles'].astype(str).str.strip().str.replace(' ', '').str.replace('\n', '')
df_merged["canonical_smiles"] = df_merged["canonical_smiles"].apply(standardize_smiles)

df_filtered = df_merged.dropna(subset=['canonical_smiles'])
# # 过滤 SMILES
# df_filtered = df_merged[df_merged["canonical_smiles"].apply(lambda x: screen_mols(str(x)))]
# rule_filter = len(df_merged) - len(df_filtered)

df_filtered["canonical_smiles"] = df_filtered["canonical_smiles"].apply(remove_small_atoms)
conflicting_before = len(df_filtered)

df_clean = extract_conflicting_smiles(df_filtered)
valid_conflicting = conflicting_before - len(df_clean)

# 按 t48h_aver 进行分类
low_smiles = df_clean[df_clean["t48h_aver"] <= 0.5]
low_smiles = (low_smiles.groupby('canonical_smiles', as_index=False).agg({'t48h_aver': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'ProductName': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'CAS Number': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'Smiles': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'CID': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'ETCM': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'TCMID': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'TCMSP': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'HIT2.0': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'MCE来源': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        }))
low_smiles['compound_id'] = ['l' + str(i) for i in range(1, len(low_smiles) + 1)]

high_smiles = df_clean[df_clean["t48h_aver"] >= 1]
high_smiles = (high_smiles.groupby('canonical_smiles', as_index=False).agg({'t48h_aver': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'ProductName': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'CAS Number': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'Smiles': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'CID': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'ETCM': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'TCMID': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'TCMSP': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'HIT2.0': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'MCE来源': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        }))
high_smiles['compound_id'] = ['h' + str(i) for i in range(1, len(high_smiles) + 1)]

# 按 t48h_aver 进行分类
other_smiles = df_clean[(df_clean["t48h_aver"] > 0.5) & (df_clean["t48h_aver"] < 1)]
other_smiles = (other_smiles.groupby('canonical_smiles', as_index=False).agg({'t48h_aver': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'ProductName': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'CAS Number': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'Smiles': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'CID': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'ETCM': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'TCMID': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'TCMSP': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'HIT2.0': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        'MCE来源': lambda x: ';'.join(x.dropna().astype(str)), 
                                                                        }))
other_smiles['compound_id'] = ['o' + str(i) for i in range(1, len(other_smiles) + 1)]

# simi_low_before = len(low_smiles)
# simi_high_before = len(high_smiles)

# low_smiles = filter_high_similarity(low_smiles)
# high_smiles = filter_high_similarity(high_smiles)
# valid_simi_low = simi_low_before - len(low_smiles)
# valid_simi_high = simi_high_before - len(high_smiles)

# 保存到 Excel
output_path = "./1_get_two_groups/stats.xlsx"
with pd.ExcelWriter(output_path) as writer:
    df_filtered.to_excel(writer, sheet_name="validated_smiles", index=False)
    low_smiles.to_excel(writer, sheet_name="low_smiles", index=False)
    high_smiles.to_excel(writer, sheet_name="high_smiles", index=False)
    other_smiles.to_excel(writer, sheet_name="other_smiles", index=False)
exit()

output_dir = "./1_get_two_groups/"

# 从 df_filtered 中提取唯一的 canonical_smiles
valid_smiles = df_filtered["canonical_smiles"].unique()

# 为所有 SMILES 计算指纹
fingerprints = [compute_fingerprint(s) for s in tqdm(valid_smiles, total=len(valid_smiles), desc='SMILES to fingerprint...')]

# UMAP 降维
# 将指纹列表转换为数组（每个 fingerprint 必须可转换为 numpy 数组）
fingerprints_array = np.array([np.array(fp) for fp in fingerprints])
umap_model = umap.UMAP(n_components=2, n_neighbors=15, min_dist=0.3, metric="jaccard", n_jobs=-1)
umap_embeddings = umap_model.fit_transform(fingerprints_array)

# 保存 UMAP 模型、嵌入和有效 SMILES 到指定文件夹
joblib.dump(umap_model, os.path.join(output_dir, "umap_model.pkl"))
np.save(os.path.join(output_dir, "umap_embeddings.npy"), umap_embeddings)
np.save(os.path.join(output_dir, "valid_smiles.npy"), np.array(valid_smiles))

# 绘制初始 UMAP 散点图
fig_width, fig_height = 10, 9.5
fig = plt.figure(figsize=(fig_width, fig_height))
# 边距设置（单位：英寸）
left_margin = 1  # 左边距
top_margin = 0.5   # 上边距
plot_width = 8     # 绘图区域宽度
plot_height = 8    # 绘图区域高度

# 根据图形大小计算右边距和下边距
right_margin = fig_width - left_margin - plot_width  # 右边距
bottom_margin = fig_height - top_margin - plot_height  # 下边距

# 转换为相对于图形的比例
left = left_margin / fig_width
bottom = bottom_margin / fig_height
width = plot_width / fig_width
height = plot_height / fig_height

# 创建子图并设置绘图区域的位置
ax = fig.add_subplot(111)
ax.set_position([left, bottom, width, height])

ax.scatter(umap_embeddings[:, 0], umap_embeddings[:, 1], color=(59/255,108/255,197/255), s=2, alpha=1)
ax.set_xlabel("UMAP Dimension 1")
ax.set_ylabel("UMAP Dimension 2")
plt.savefig(os.path.join(output_dir, "umap_all.pdf"))
plt.close()

# -----------------------------------------------
# 基于 low_smiles 和 high_smiles 生成差异 UMAP 图
# 初始化类别计数字典
category_counts = {
    "Both": 0,
    "Low cell viability": 0,
    "High cell viability": 0,
    "Others": 0
}

low_smiles = low_smiles['canonical_smiles'].tolist()
high_smiles = high_smiles['canonical_smiles'].tolist()

labels = []
# 为每个 valid_smiles 根据在 low_smiles 和 high_smiles 中的情况打上标签
for smiles in valid_smiles:
    if smiles in low_smiles and smiles in high_smiles:
        labels.append("Both")
        category_counts["Both"] += 1
    elif smiles in low_smiles:
        labels.append("Low cell viability")
        category_counts["Low cell viability"] += 1
    elif smiles in high_smiles:
        labels.append("High cell viability")
        category_counts["High cell viability"] += 1
    else:
        labels.append("Others")
        category_counts["Others"] += 1

assert len(valid_smiles) == len(labels) == umap_embeddings.shape[0], "The lengths of valid_smiles, labels and umap_embeddings do not match!"

# 输出每一类的计数
for category, count in category_counts.items():
    print(f"{category}: {count}")

# 创建画布（设置边距和绘图区域）
fig_width, fig_height = 10, 9.5
fig = plt.figure(figsize=(fig_width, fig_height))
# 设置边距（单位：英寸）
left_margin = 1    # 左边距
top_margin = 0.5   # 上边距
plot_width = 8     # 绘图区域宽度
plot_height = 8    # 绘图区域高度

# 根据图形大小计算右边距和下边距
right_margin = fig_width - left_margin - plot_width  # 右边距
bottom_margin = fig_height - top_margin - plot_height  # 下边距

# 转换为相对于图形的比例
left = left_margin / fig_width
bottom = bottom_margin / fig_height
width = plot_width / fig_width
height = plot_height / fig_height

# 创建子图并设置绘图区域的位置
ax = fig.add_subplot(111)
ax.set_position([left, bottom, width, height])

# 绘制灰色点（Others 和 Both 显示为灰色）
gray_indices = [i for i, lbl in enumerate(labels) if lbl == "Others" or lbl == "Both"]
ax.scatter(
    umap_embeddings[gray_indices, 0],
    umap_embeddings[gray_indices, 1],
    color='gray',
    s=2,
    alpha=1,
    label=f"Others ({len(gray_indices)})"
)

# 绘制非灰色点（低/高细胞活力分别用不同颜色）
for color, label in zip([(252/255, 73/255, 106/255), (59/255, 108/255, 197/255)], 
                        ["Low cell viability", "High cell viability"]):
    indices = [i for i, lbl in enumerate(labels) if lbl == label]
    ax.scatter(
        umap_embeddings[indices, 0],
        umap_embeddings[indices, 1],
        color=color,
        s=2,
        alpha=1,
        label=f"{label} ({len(indices)})"
    )

ax.legend(markerscale=5)
ax.set_xlabel("UMAP Dimension 1")
ax.set_ylabel("UMAP Dimension 2")
plt.savefig(os.path.join(output_dir, "umap_diffrence.pdf"))
plt.close()

print(f'valid validation filter out: {valid_filter}')
# print(f'rule validation filter out: {rule_filter}')
print(f'conflicting validation filter out: {valid_conflicting}')
# print(f'similarity filter out low: {valid_simi_low}')
# print(f'similarity filter out high: {valid_simi_high}')