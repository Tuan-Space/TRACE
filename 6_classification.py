import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFMCS
from rdkit.Chem import Draw

# 1. 读取 Excel
df = pd.read_excel('4_process_results/substruc_to_smiles.xlsx', usecols=['canonical_smiles'])

# 2. 将 SMILES 转为 RDKit Mol 对象
mols = []
for smi in df['canonical_smiles']:
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        print(f"Warning: 无法解析 SMILES: {smi}")
    else:
        mols.append(mol)

# 3. 计算最大公共子结构
#    maxMatches=1 表示只需要一个 MCS； 
#    atomCompare='R' 考虑原子类型相同；bondCompare='R' 考虑键类型相同
mcs_result = rdFMCS.FindMCS(
    mols,
    maximizeBonds=True,
    threshold=1.0,         # 只要每个分子都必须包含该子结构
    atomCompare=rdFMCS.AtomCompare.CompareElements,
    bondCompare=rdFMCS.BondCompare.CompareOrder
)
mcs_smarts = mcs_result.smartsString
mcs_mol = Chem.MolFromSmarts(mcs_smarts)
mcs_smiles = Chem.MolToSmiles(mcs_mol)

print(">> 最大公共子结构 SMARTS：", mcs_smarts)
print(">> 最大公共子结构 SMILES：", mcs_smiles)

# 4. 绘制 MCS 结构
#    Draw.MolToImage 返回 PIL 图像，你也可以直接 Draw.MolsToGridImage 显示多个分子
img = Draw.MolToImage(mcs_mol, size=(300, 300))
img.show()
