from collections import Counter
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
import matplotlib.font_manager as fm

# 字体设置
font_path_bold = './ARIALBD.TTF'
font_prop_bold = fm.FontProperties(fname=font_path_bold)
fm.fontManager.addfont(font_path_bold)

font_path = './ARIAL.TTF'
font_prop = fm.FontProperties(fname=font_path)
fm.fontManager.addfont(font_path)
plt.rcParams['font.family'] = font_prop.get_name()
plt.rcParams['font.size'] = 16
plt.rcParams['axes.unicode_minus'] = False

# 加载数据
umap_embeddings = np.load("./1_get_two_groups/umap_embeddings.npy")
valid_smiles = np.load("./1_get_two_groups/valid_smiles.npy", allow_pickle=True)

# 读取 Excel 文件
file_path = "./6_classify_mols/classified_valid_smiles.xlsx"
sheets = ["validated_smiles"]
data_frames = {sheet: pd.read_excel(file_path, sheet_name=sheet) for sheet in sheets}

# 处理每张表
superclass_map = {}
class_map = {}

for df in data_frames.values():
    for _, row in df.iterrows():
        smiles = row["canonical_smiles"]
        superclass = row["Superclass"].replace('；', ', ') if pd.notna(row["Superclass"]) else "Others"
        class_ = row["Class"].replace('；', ', ') if pd.notna(row["Class"]) else "Others"

        superclass_map.setdefault(superclass, []).append(smiles)
        class_map.setdefault(class_, []).append(smiles)

def filter_top_classes(class_map, top_n):
    sorted_keys = sorted(class_map.keys(), key=lambda k: len(class_map[k]), reverse=True)
    top_keys = sorted_keys[:top_n]
    # 构建新字典，保留前 top_n 的键值对
    new_class_map = {key: class_map[key] for key in top_keys}
    # 将其余元素合并到 "others"
    others = []
    for key in sorted_keys[top_n:]:
        others.extend(class_map[key])
    # 添加 "others" 键
    class_map.setdefault('others', []).append(smiles)
    return new_class_map

class_map = filter_top_classes(class_map, 25)
superclass_map = dict(sorted(superclass_map.items(), key=lambda item: len(item[1]), reverse=True))

def generate_colors(num_classes):
    base_colors = np.vstack([
        plt.cm.tab20(np.linspace(0, 1, 20)),
        plt.cm.tab20b(np.linspace(0, 1, 20)),
        plt.cm.tab20c(np.linspace(0, 1, 20)),
    ])
    return base_colors[:num_classes]

# 绘制 UMAP 图
def plot_umap(group_map, embeddings, valid_smiles, output_path, fig_width, fig_height):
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
    colors = generate_colors(len(group_map))

    for (group, smiles_list), color in zip(group_map.items(), colors):
        indices = [i for i, smiles in enumerate(valid_smiles) if smiles in smiles_list]
        ax.scatter(
            embeddings[indices, 0],
            embeddings[indices, 1],
            color=color,
            s=2,
            label=f"{group} ({len(indices)})",
            alpha=1, 
            rasterized=True
        )

    ax.legend(markerscale=3, loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=3, fontsize=10, frameon=False)
    ax.set_xlabel("UMAP Dimension 1")
    ax.set_ylabel("UMAP Dimension 2")
    plt.savefig(output_path, dpi=1200)
    plt.close()

# 绘制 superclass 图
plot_umap(superclass_map, umap_embeddings, valid_smiles, "./6_classify_mols/umap_superclass.pdf", 10.2, 11.5)

# 绘制 class 图
plot_umap(class_map, umap_embeddings, valid_smiles, "./6_classify_mols/umap_class.pdf", 10, 11.5)
