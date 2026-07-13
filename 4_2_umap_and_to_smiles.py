import pandas as pd
import numpy as np
from rdkit import Chem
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

# 加载保存的UMAP模型及相关数据
umap_embeddings = np.load("./1_get_two_groups/umap_embeddings.npy")
valid_smiles = np.load("./1_get_two_groups/valid_smiles.npy", allow_pickle=True)

# 读取差异性分析的Excel文件
diff_low = pd.read_excel("./1_get_two_groups/stats.xlsx", sheet_name="low_smiles")
# diff_high = pd.read_excel("./1_get_two_groups/stats.xlsx", sheet_name="high_smiles")

# 创建索引到index/SMILES的映射
low_index_to_smiles = dict(zip(diff_low['compound_id'], diff_low['canonical_smiles']))
# high_index_to_smiles = dict(zip(diff_high['compound_id'], diff_high['canonical_smiles']))

low_smiles_to_index = dict(zip(diff_low['canonical_smiles'], diff_low['compound_id']))
# high_smiles_to_index = dict(zip(diff_high['canonical_smiles'], diff_high['compound_id']))

low_index_to_names = dict(zip(diff_low['compound_id'], diff_low['MCE来源']))
# high_index_to_names = dict(zip(diff_high['compound_id'], diff_high['MCE来源']))

# 获取所有id
low_results_df = pd.read_csv('./4_process_results/low_results.csv')
id_list = low_results_df['id'].tolist()
low_id_files_df = pd.read_csv('./3_moss/id_files_low.csv', sep=':')
low_id_files_df = low_id_files_df[low_id_files_df['id'].isin(id_list)]
low_ids = set(','.join(low_id_files_df['list']).split(','))

# 获取index到id的映射
low_index_dict = {}
for _, row in low_id_files_df.iterrows():
    id_value = str(row['id'])
    index_list = row['list'].split(',')
    for index in index_list:
        if index not in low_index_dict:
            low_index_dict[index] = []
        low_index_dict[index].append(id_value)

# high_results_df = pd.read_csv('./4_process_results/high_results.csv')
# id_list = high_results_df['id'].tolist()
# high_id_files_df = pd.read_csv('./3_moss/id_files_high.csv', sep=':')
# high_id_files_df = high_id_files_df[high_id_files_df['id'].isin(id_list)]
# high_ids = set(','.join(high_id_files_df['list']).split(','))
# high_ids = {int(id) for id in high_ids}

# high_index_dict = {}
# for _, row in high_id_files_df.iterrows():
#     id_value = str(row['id'])
#     index_list = row['list'].split(',')
#     index_list = [int(index) for index in index_list]
#     for index in index_list:
#         if index not in high_index_dict:
#             high_index_dict[index] = []
#         high_index_dict[index].append(id_value)

# 找出id对应的SMILES
low_substructure_smiles = [low_index_to_smiles[idx] for idx in low_ids if idx in low_index_to_smiles]
# high_substructure_smiles = [high_index_to_smiles[int(idx)] for idx in high_ids if int(idx) in high_index_to_smiles]

# 初始化计数字典
category_counts = {
    "Both": 0,
    "Low cell viability": 0,
    "High cell viability": 0,
    "Others": 0
}

labels = []
low_umap_results = []
high_umap_results = []
others_umap_results = []

for i, smiles in enumerate(valid_smiles):
    # if smiles in low_substructure_smiles and smiles in high_substructure_smiles:
    #     labels.append("Both")
    #     category_counts["Both"] += 1
    if smiles in low_substructure_smiles:
        labels.append("Low cell viability")
        category_counts["Low cell viability"] += 1
        low_umap_results.append({
            "compound_id": low_smiles_to_index.get(smiles),
            "smiles": smiles,
            "Type": labels[i],
            "UMAP_X": umap_embeddings[i, 0],
            "UMAP_Y": umap_embeddings[i, 1],
            "substruc_ids": ','.join(low_index_dict.get(low_smiles_to_index.get(smiles))), 
            "substruc_count": len(low_index_dict.get(low_smiles_to_index.get(smiles)))
        })
    # elif smiles in high_substructure_smiles:
    #     labels.append("High cell viability")
    #     category_counts["High cell viability"] += 1
    #     high_umap_results.append({
    #         "index": high_smiles_to_index.get(smiles),
    #         "smiles": smiles,
    #         "Type": labels[i],
    #         "UMAP_X": umap_embeddings[i, 0],
    #         "UMAP_Y": umap_embeddings[i, 1],
    #         "Chinese_name": diff_high[diff_high['smiles'] == smiles]['Chinese_name'].values[0],
    #         "TCM_count": diff_high[diff_high['smiles'] == smiles]['count'].values[0],
    #         "substruc_ids": ','.join(high_index_dict.get(high_smiles_to_index.get(smiles))), 
    #         "substruc_count": len(high_index_dict.get(high_smiles_to_index.get(smiles))), 
    #         "substruc_contain_tcm": ';'.join(sorted(get_substruc_contain_tcm(smiles, high_index_dict, high_smiles_to_index, high_id_files_df, high_index_to_names))),
    #         "substruc_contain_tcm_count": len(get_substruc_contain_tcm(smiles, high_index_dict, high_smiles_to_index, high_id_files_df, high_index_to_names))
    #     })
    else:
        labels.append("Others")
        category_counts["Others"] += 1
        others_umap_results.append({
            "compound_id": None,
            "smiles": smiles,
            "Type": labels[i],
            "UMAP_X": umap_embeddings[i, 0],
            "UMAP_Y": umap_embeddings[i, 1],
            "substruc_ids": None, 
            "substruc_count": None, 
        })

assert len(valid_smiles) == len(labels) == umap_embeddings.shape[0], f"The lengths of the lists (valid_smiles, labels and umap_embeddings) do not match!"

# 输出每一类的计数
for category, count in category_counts.items():
    print(f"{category}: {count}")

low_umap_df = pd.DataFrame(low_umap_results).sort_values(by='substruc_count',ascending=False)
# high_umap_df = pd.DataFrame(high_umap_results).sort_values(by=['substruc_contain_tcm_count', 'substruc_count'],ascending=[False, False])
others_umap_df = pd.DataFrame(others_umap_results)
diff_low = pd.read_excel("./1_get_two_groups/stats.xlsx", sheet_name="low_smiles")

low_umap_df = pd.merge(low_umap_df, diff_low, on='compound_id', how='left')
low_umap_df = low_umap_df.drop(columns=['smiles'])
others_umap_df['canonical_smiles'] = others_umap_df['smiles'].apply(standardize_smiles)
# others_umap_df = pd.merge(others_umap_df, diff_low, on='compound_id', how='left')
others_umap_df = others_umap_df.drop(columns=['smiles'])

with pd.ExcelWriter('./4_process_results/substruc_to_smiles.xlsx') as writer:
    low_umap_df.to_excel(writer, sheet_name='low_hcs', index=False)
    # high_umap_df.to_excel(writer, sheet_name='high_hcs', index=False)
    others_umap_df.to_excel(writer, sheet_name='others', index=False)

# 可视化新的UMAP结果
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
# 绘制其他点
gray_indices = [i for i, lbl in enumerate(labels) if lbl in ["Both", "Others"]]
ax.scatter(
    umap_embeddings[gray_indices, 0],
    umap_embeddings[gray_indices, 1],
    color='gray',
    s=2,
    alpha=1,
    label=f"Others ({len(gray_indices)})"
)

# 绘制低生存率子结构点（红色）
low_substructure_indices = [i for i, lbl in enumerate(labels) if lbl == "Low cell viability"]
ax.scatter(
    umap_embeddings[low_substructure_indices, 0],
    umap_embeddings[low_substructure_indices, 1],
    color=(252/255,73/255,106/255),
    s=2,  # 稍大一些以便区分
    alpha=1,
    label=f"Low cell viability ({len(low_substructure_indices)})"
)

# 绘制高生存率子结构点（蓝色）
high_substructure_indices = [i for i, lbl in enumerate(labels) if lbl == "High cell viability"]
ax.scatter(
    umap_embeddings[high_substructure_indices, 0],
    umap_embeddings[high_substructure_indices, 1],
    color=(59/255,108/255,197/255),
    s=2,  # 稍大一些以便区分
    alpha=1,
    label=f"High cell viability ({len(high_substructure_indices)})"
)

ax.legend(markerscale=5)
ax.set_xlabel("UMAP Dimension 1")
ax.set_ylabel("UMAP Dimension 2")
plt.savefig("./4_process_results/umap_diffrence_substruc.pdf")
