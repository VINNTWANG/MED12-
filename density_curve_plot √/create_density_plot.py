import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import seaborn as sns
import numpy as np
import os
from matplotlib import colors

def create_exquisite_density_plot():
    """
    Generates an "exquisite" v2 of the density plot, featuring a gradient
    fill under the curve and a D100 marker.
    """
    # ============ 1. 准备工作 =================
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 12,
        "axes.linewidth": 1.5,
        "axes.titlesize": 18,
        "axes.labelsize": 14,
        "xtick.labelsize": 10,
        "ytick.labelsize": 12,
        "legend.fontsize": 10,
        "figure.dpi": 300,
    })
    sns.set_style("white")

    output_dir = "density_curve_plot"
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    # ============ 2. 加载和修改数据 =================
    try:
        df_mutations = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")
        df_domains = pd.read_csv("MED12_domains_Klatt2020_complete (1).csv")
    except FileNotFoundError as e:
        print(f"Error loading data file: {e}")
        return

    # 清理结构域数据
    df_domains = df_domains[~df_domains['Domain / Region'].str.contains("Activation helix")].copy().reset_index(drop=True)
    df_domains['Domain / Region'] = df_domains['Domain / Region'].str.replace(r'\s*\(.*\)', '', regex=True).str.strip()
    df_domains.loc[df_domains['Domain / Region'].str.contains('N-terminal', na=False), 'Domain / Region'] = 'Structured N terminal Segment'

    # ============ 3. 数据预处理 =================
    plot_data = df_mutations[df_mutations['pathogenicity score'] > 0.34].copy()

    # ============ 4. 创建画布 =================
    fig, axs = plt.subplots(2, 1, figsize=(20, 8), sharex=True, gridspec_kw={'height_ratios': [15, 1]})
    plt.subplots_adjust(right=0.8, hspace=0.05)
    ax_main = axs[0]
    ax_domain = axs[1]

    # ============ 5. 绘制密度曲线和单色填充 (v3: 安全版) =================
    kde_color = '#2c3e50' # 深蓝灰色
    sns.kdeplot(
        data=plot_data,
        x='position',
        weights='pathogenicity score',
        ax=ax_main,
        color=kde_color,
        fill=True, # **v3 关键修改: 使用单一颜色填充**
        alpha=0.2, # 设置填充的透明度
        linewidth=1.5,
        bw_adjust=0.1
    )

    # ============ 6. 绘制结构域 =================
    domain_colors = sns.color_palette("Pastel2", len(df_domains))
    domain_legend_handles = []
    for i, row in df_domains.iterrows():
        rect = patches.Rectangle((row['Start_AA'], 0), row['Length'], 1, 
                                 facecolor=domain_colors[i], edgecolor='grey', alpha=0.7)
        ax_domain.add_patch(rect)
        domain_legend_handles.append(patches.Patch(facecolor=domain_colors[i], alpha=0.7, label=f"{row['Domain / Region']} ({row['Start_AA']}-{row['End_AA']})"))
    
    ax_domain.yaxis.set_visible(False)
    for spine in ax_domain.spines.values():
        spine.set_visible(False)
    ax_domain.spines['bottom'].set_visible(True)
    ax_domain.tick_params(axis='x', labelsize=10, length=5)
    ax_domain.set_xlabel("Amino Acid Position", labelpad=15)

    # ============ 7. 整体美化 =================
    ax_main.set_ylabel("Density of Pathogenicity")
    ax_main.set_title("Density of Predicted Pathogenicity across MED12 Protein", pad=20)
    
    protein_length = df_mutations['position'].max()
    ax_main.set_xlim(0, protein_length + 10)
    ax_main.set_ylim(bottom=0)
    
    ax_main.spines[['top', 'right', 'bottom']].set_visible(False)
    ax_main.tick_params(axis='x', which='both', bottom=False, top=False, labelbottom=False)
    ax_main.grid(axis='y', linestyle='--', color='grey', alpha=0.4)

    # **v2 关键修改: 添加D100标记**
    ax_main.axvline(x=100, color='#D73027', linestyle='--', linewidth=1.5, alpha=0.7, zorder=3)
    ax_main.text(100, ax_main.get_ylim()[1] * 0.8, 'D100', color='#D73027', ha='center', va='bottom', fontsize=9, fontweight='bold', zorder=3)

    # ============ 8. 创建图例 =================
    ax_main.legend(handles=domain_legend_handles, title='Protein Domains', loc='upper left', bbox_to_anchor=(1.02, 1), frameon=True, facecolor='#f5f5f5', edgecolor='#B0B0B0')

    # ============ 9. 保存图表 =================
    output_filename_pdf = os.path.join(output_dir, "med12_density_curve_v3_safe_fill.pdf")
    output_filename_png = os.path.join(output_dir, "med12_density_curve_v3_safe_fill.png")
    plt.savefig(output_filename_pdf, format="pdf", bbox_inches="tight")
    plt.savefig(output_filename_png, format="png", dpi=300, bbox_inches="tight")
    
    print(f"Successfully generated exquisite density curve plots to '{output_dir}' directory.")

if __name__ == '__main__':
    create_exquisite_density_plot()