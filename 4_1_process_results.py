import pandas as pd
from rdkit import Chem
import os

def standardize_smiles(smiles):
    try:
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False) if mol else None
    except Exception:
        return None

# 1. 读取 CSV 文件并预处理
csv_path = './3_moss/moss_output_low.csv'
low_sub_smiles_df = pd.read_csv(csv_path)
low_sub_smiles_df = low_sub_smiles_df.drop_duplicates(subset=['description', 'nodes', 'edges', 's_abs', 's_rel', 'c_abs', 'c_rel'], keep='first')

low_sub_smiles_df["canonical_smiles"] = low_sub_smiles_df["description"].apply(standardize_smiles)
low_sub_smiles_df = low_sub_smiles_df.drop_duplicates(subset=['canonical_smiles', 'nodes', 'edges', 's_abs', 's_rel', 'c_abs', 'c_rel'], keep='first')
low_sub_smiles_df = low_sub_smiles_df.drop(columns=['canonical_smiles'])

low_sub_smiles_df.to_csv(f'./4_process_results/low_results.csv', index=False)

all_substruc_id = low_sub_smiles_df['id'].to_list()

# 将 description 列转换为 RDKit 分子对象（关闭 sanitize），同时将 id 转为字符串
low_sub_smiles_df['mol'] = low_sub_smiles_df['description'].apply(lambda x: Chem.MolFromSmiles(x, sanitize=False))
low_sub_smiles_df["id"] = low_sub_smiles_df["id"].astype(str)

# 2. 按 nodes 列分组，并按照 nodes 的值升序排列
nodes_sorted = sorted(low_sub_smiles_df['nodes'].unique())
group_list = [low_sub_smiles_df[low_sub_smiles_df['nodes'] == node] for node in nodes_sorted]

# 3. 遍历组：对当前组的每个分子，检查后续所有组中的分子是否包含它
pairs = []  # 保存 (from, to) 对
for i, group_current in enumerate(group_list):
    for j in range(i+1, len(group_list)):
        group_later = group_list[j]
        for _, row_current in group_current.iterrows():
            current_mol = row_current['mol']
            if current_mol is None:
                continue
            for _, row_later in group_later.iterrows():
                later_mol = row_later['mol']
                if later_mol is None:
                    continue
                try:
                    # 如果 later 分子包含 current 分子，则记录 pair
                    if later_mol.HasSubstructMatch(current_mol):
                        pairs.append((row_current['id'], row_later['id']))
                except Exception:
                    continue

# 去重（可选）
pairs = list(set(pairs))

# 保存包含关系对到 CSV 文件，格式如：3,5 表示当前组分子 3 被后续组分子 5 包含
output_pairs_path = './4_process_results/output_pairs.csv'
os.makedirs(os.path.dirname(output_pairs_path), exist_ok=True)
pairs_df = pd.DataFrame(pairs, columns=['from', 'to'])
pairs_df.to_csv(output_pairs_path, index=False)
print("包含关系对已保存到", output_pairs_path)



import networkx as nx
import pandas as pd

# 读取 CSV 文件
def load_graph_from_csv(file_path):
    df = pd.read_csv(file_path)
    G = nx.DiGraph()
    for id in all_substruc_id:
        G.add_node(id)
    for _, row in df.iterrows():
        G.add_edge(row['from'], row['to'])
    return G

# 进行传递约简
def transitive_reduction(G):
    return nx.transitive_reduction(G)

# 绘制并保存图
def draw_graph(G, output_path):
    A = nx.nx_agraph.to_agraph(G)
    A.graph_attr.update(rankdir='TB')  # 自上而下排列
    A.layout(prog='dot')  # 层级结构
    A.draw(output_path)

input_path = "./4_process_results/output_pairs.csv"
output_path = "./4_process_results/substruc_graph.png"

# 构建图
G = load_graph_from_csv(input_path)
G_reduced = transitive_reduction(G)
draw_graph(G_reduced, output_path)