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

def count_frequencies(df, column, split_column=False):
    df_filtered = df.dropna(subset=[column])
    if split_column:
        all_elements = df_filtered[column].str.split('；').explode()
    else:
        all_elements = df_filtered[column]
    freq = all_elements.value_counts()
    freq_relative = freq / len(df_filtered) * 100
    return freq_relative, len(df_filtered)

def plot_top_frequencies(low_hcs, others, column, split_column=False):
    low_freq, all_count_low = count_frequencies(low_hcs, column, split_column)
    others_freq, all_count_others = count_frequencies(others, column, split_column)
    
    all_elements = list(low_freq.index)[:20]

    # Prepare data for plotting
    low_data = [low_freq.get(elem, 0) for elem in all_elements]
    others_data = [others_freq.get(elem, 0) for elem in all_elements]

    # Plotting
    plt.figure(figsize=(15, 6))
    x = np.arange(len(all_elements))
    width = 0.25
    
    bars_low = plt.bar(x - width, low_data, width, label=f'Low HCS ({all_count_low})', color=(240/255,129/255,169/255))
    bars_others = plt.bar(x + width, others_data, width, label=f'Others ({all_count_others})', color=(188/255,190/255,193/255))

    # 显示数值
    for bars, data, stat_name in zip([bars_low, bars_others], [low_data, others_data], ['low_hcs', 'others']):
        for i, bar in enumerate(bars):
            plt.text(bar.get_x() + bar.get_width() / 2, bar.get_height(), f'{data[i]:.1f}', 
                    ha='center', va='bottom', fontsize=8)

    plt.ylabel('Frequency (%)')
    plt.xticks(x, list(all_elements), rotation=45, ha='right')
    plt.legend()
    plt.tight_layout()
    
    plt.savefig(f'./7_class_stats/top_{column}.pdf')
    plt.close()

# Read Excel file
excel_path = './6_classify_mols/classified_substruc_to_smiles.xlsx'
low_hcs = pd.read_excel(excel_path, sheet_name='low_hcs')
others = pd.read_excel(excel_path, sheet_name='others')

# Columns to analyze
single_columns = ['Superclass', 'Class', 'Subclass', 'Direct Parent']

# Plot single columns
for col in single_columns:
    plot_top_frequencies(low_hcs, others, col)
