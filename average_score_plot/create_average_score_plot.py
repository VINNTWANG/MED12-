import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import seaborn as sns
import numpy as np
import os

def create_average_score_plot():
    """
    Generates a dual-layer trend plot showing the raw and smoothed average
    pathogenicity score for each amino acid position.
    """
    # ============ 1. 准备工作 (风格保持一致) =================
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 12,
        "axes.linewidth": 1.5,
        "axes.titlesize": 16,
        "axes.labelsize": 14,
        "xtick.labelsize": 10,
        "ytick.labelsize": 12,
        "legend.fontsize": 10,
        "figure.dpi": 300,
    })
    sns.set_style("white")

    output_dir = "average_score_plot"
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    # ============ 2. 加载和修改数据 =================
    try:
        df_mutations = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")
        df_domains = pd.read_csv("MED12_domains_Klatt2020_complete (1).csv")
    except FileNotFoundError as e:
        print(f"Error loading data file: {e}")
        return

    # **与之前一样，清理结构域数据**
    df_domains = df_domains[~df_domains['Domain / Region'].str.contains("Activation helix")].copy().reset_index(drop=True)
    df_domains['Domain / Region'] = df_domains['Domain / Region'].str.replace(r'\s*\(.*?\)', '', regex=True).str.strip()
    df_domains.loc[df_domains['Domain / Region'].str.contains('N-terminal', na=False), 'Domain / Region'] = 'Structured N terminal Segment'

    # ============ 3. 数据计算 (核心步骤) =================
    # 计算每个位点的平均致病性得分
    avg_scores = df_mutations.groupby('position')['pathogenicity score'].mean().reset_index()
    
    # **计算滑动平均值以平滑曲线**
    avg_scores['smoothed_score'] = avg_scores['pathogenicity score'].rolling(window=50, center=True, min_periods=1).mean()

    # ============ 4. 创建画布 (与之前一致的结构) =================
    fig, axs = plt.subplots(2, 1, figsize=(20, 8), sharex=True, gridspec_kw={'height_ratios': [15, 1]})
    plt.subplots_adjust(right=0.8, hspace=0.05)
    ax_main = axs[0]
    ax_domain = axs[1]

    # ============ 5. 绘制结构域 =================
    domain_colors = sns.color_palette("Pastel2", len(df_domains))
    domain_legend_handles = []

    for i, row in df_domains.iterrows():
        color = domain_colors[i]
        rect = patches.Rectangle(
            (row['Start_AA'], 0), row['Length'], 1, 
            facecolor=color, edgecolor='grey', alpha=0.7, linewidth=1
        )
        ax_domain.add_patch(rect)
        domain_legend_handles.append(patches.Patch(facecolor=color, alpha=0.7, label=row['Domain / Region']))
    
    ax_domain.yaxis.set_visible(False)
    for spine in ax_domain.spines.values():
        spine.set_visible(False)
    ax_domain.spines['bottom'].set_visible(True)
    ax_domain.spines['bottom'].set_linewidth(1.5)
    ax_domain.tick_params(axis='x', which='major', labelsize=10, length=5)
    ax_domain.set_xlabel("Amino Acid Position", labelpad=15)

    # ============ 6. 绘制双层趋势线图 =================
    # 底层：原始平均分，用细线、高透明度
    ax_main.plot(avg_scores['position'], avg_scores['pathogenicity score'], color='#B0B0B0', linewidth=0.8, alpha=0.6, label='Raw Average Score', zorder=1)
    # 上层：平滑后的平均分，用更深邃的蓝色
    ax_main.plot(avg_scores['position'], avg_scores['smoothed_score'], color='#0033A0', linewidth=2.5, label='Smoothed Average (50 AA window)', zorder=2)

    # ============ 7. 美化主图表 (v2: 精修版) =================
    ax_main.set_ylabel("Average Pathogenicity Score")
    ax_main.set_title("Average Pathogenicity Score across MED12 Protein", pad=20)
    
    protein_length = df_mutations['position'].max()
    ax_main.set_xlim(0, protein_length + 10)
    ax_main.set_ylim(0, 1.0)

    # **v2 关键修改: 添加风险区域背景着色**
    ax_main.axhspan(0.7, 1.0, facecolor='#D73027', alpha=0.1, zorder=0)
    ax_main.axhspan(0.34, 0.7, facecolor='#7570B3', alpha=0.1, zorder=0)
    ax_main.text(protein_length + 15, 0.85, 'High-Risk Zone', va='center', ha='left', color='#D73027', fontsize=9)
    ax_main.text(protein_length + 15, 0.52, 'Ambiguous Zone', va='center', ha='left', color='#7570B3', fontsize=9)
    
    ax_main.spines['top'].set_visible(False)
    ax_main.spines['right'].set_visible(False)
    ax_main.spines['left'].set_linewidth(1.5)
    ax_main.spines['bottom'].set_visible(False)
    ax_main.tick_params(axis='x', which='both', bottom=False, top=False, labelbottom=False)
    ax_main.grid(axis='y', linestyle='--', color='grey', alpha=0.4)

    # **v1.1 关键修改: 添加D100位点标记**
    ax_main.axvline(x=100, color='#D73027', linestyle='--', linewidth=1.5, alpha=0.7, zorder=3)
    ax_main.text(100, ax_main.get_ylim()[1] * 0.9, 'D100', color='#D73027', ha='center', va='bottom', fontsize=9, fontweight='bold', zorder=3)

    # ============ 8. 创建图例 =================
    # 合并主图的图例和结构域的图例
    handles, labels = ax_main.get_legend_handles_labels()
    combined_handles = handles + domain_legend_handles
    ax_main.legend(handles=combined_handles, loc='upper left', bbox_to_anchor=(1.02, 1), frameon=False)

    # ============ 9. 保存图表 =================
    output_filename_pdf = os.path.join(output_dir, "med12_avg_score_trend_v2_stunning.pdf")
    output_filename_png = os.path.join(output_dir, "med12_avg_score_trend_v2_stunning.png")
    plt.savefig(output_filename_pdf, format="pdf", bbox_inches="tight")
    plt.savefig(output_filename_png, format="png", dpi=300, bbox_inches="tight")
    
    print(f"Successfully generated and saved average score trend plots to '{output_dir}' directory.")

if __name__ == '__main__':
    create_average_score_plot()