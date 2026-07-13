import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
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
plt.rcParams['font.size'] = 12
plt.rcParams['axes.unicode_minus']=False

# 读取 Excel 文件的 low_hcs sheet
file_path = './6_classify_mols/classified_substruc_to_smiles.xlsx'
df = pd.read_excel(file_path, sheet_name='low_hcs')

# 统计 Direct Parent 的分布
parent_counts = df['Direct Parent'].value_counts()

# 绘制饼图
plt.figure(figsize=(8, 8))
parent_counts.plot.pie(
    autopct='%1.1f%%',
    startangle=90,
    counterclock=False,
    pctdistance=0.85,
    wedgeprops={'edgecolor': 'white'}
)

# 中心空白让图变成环形可视化（可选）
centre_circle = plt.Circle((0, 0), 0.70, fc='white')
fig = plt.gcf()
fig.gca().add_artist(centre_circle)

plt.title('Distribution of Direct Parent (low_hcs)')
plt.ylabel('')  # 移除 y 轴标签
plt.tight_layout()
plt.savefig(f'./7_class_stats/low_hcs_pie.pdf')
plt.close()


# Ensure output directory exists
output_dir = './7_class_stats'
os.makedirs(output_dir, exist_ok=True)

# Input file and sheets
input_file = './6_classify_mols/classified_valid_smiles.xlsx'
sheets = ['low_smiles', 'high_smiles', 'other_smiles']
categories = [
    'Triterpene saponins',
    'Steroidal saponins',
    'Cardenolide glycosides and derivatives',
    'Triterpenoids',
    'Steroid esters'
]

# Read data and calculate percentages
data = {}
for sheet in sheets:
    df = pd.read_excel(input_file, sheet_name=sheet)
    total = len(df)
    percentages = []
    for cat in categories:
        count = (df['Direct Parent'] == cat).sum()
        pct = (count / total) * 100 if total > 0 else 0
        percentages.append(pct)
    data[sheet] = percentages

# Create DataFrame for plotting
percent_df = pd.DataFrame(data, index=categories).T

# Plot stacked bar chart
ax = percent_df.plot(kind='bar', stacked=True, figsize=(8, 6))
ax.set_ylabel('Percentage (%)')
ax.set_xticklabels(['<0.5', '0.5-1', '>1'], rotation=0)
ax.legend(title='Category', bbox_to_anchor=(1.05, 1), loc='upper left')
plt.tight_layout()

# Save the figure
output_path = os.path.join(output_dir, 'class_distribution_stacked_bar.pdf')
plt.savefig(output_path)