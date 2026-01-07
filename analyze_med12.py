import pandas as pd
print("pandas installed successfully!")
import pandas as pd

df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")
print(df.head())
import matplotlib.pyplot as plt


#plan5 

import pandas as pd
import numpy as np
import sys

# 尝试导入 Plotly
try:
    import plotly.express as px
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
except ImportError:
    print("Error: Plotly not installed or not found in the current environment.")
    print("Please run: python -m pip install plotly")
    print("Current Python path:", sys.executable)
    exit()

# ============ 1 加载数据 ============ 
try:
    df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")
except FileNotFoundError:
    print("Error: File 'AlphaMissense-Search-Q93074.tsv' not found.")
    exit()

# ============ 2 数据准备 ============ 
# 创建颜色列
def assign_color(row):
    if row["position"] == 100:
        return "#D73027"  # D100强制红色
    score = row["pathogenicity score"]
    if score >= 0.7:
        return "#D73027"  # Pathogenic
    elif score <= 0.3:
        return "#1B9E77"  # Benign
    else:
        return "#7570B3"  # Ambiguous

df["color"] = df.apply(assign_color, axis=1)

# 创建点大小列
def assign_size(class_type):
    sizes = {
        "likely_pathogenic": 12,  # 减小点大小
        "ambiguous": 8,
        "likely_benign": 4
    }
    return sizes[class_type]

df["size"] = df["pathogenicity class"].apply(assign_size)

# 添加抖动以减少重叠
df["position_jitter"] = df["position"] + np.random.uniform(-0.8, 0.8, size=len(df))

# 定义结构域数据
domain_data = pd.DataFrame({
    "Domain": ["CDK8 binding", "LCEWAV", "PQL", "OPA"],
    "Start": [30, 286, 1820, 2051],
    "End": [141, 757, 2019, 2177],
    "Color": ["#1B9E77", "#FF7F00", "#7570B3", "#E7298A"]
})

# ============ 3 创建交互式散点图 ============ 
fig = make_subplots(
    rows=2, cols=1,
    row_heights=[0.9, 0.1],  # 减小结构域条高度
    vertical_spacing=0.05,
    shared_xaxes=True,
    subplot_titles=["", ""]
)

# 散点图
scatter = px.scatter(
    df,
    x="position_jitter",
    y="pathogenicity score",
    color="color",
    size="size",
    hover_data=["position", "a.a.1", "a.a.2", "pathogenicity score", "pathogenicity class"],
    color_discrete_map={
        "#D73027": "#D73027",
        "#7570B3": "#7570B3",
        "#1B9E77": "#1B9E77"
    },
    opacity=0.3  # 降低透明度
)

for trace in scatter.data:
    fig.add_trace(trace, row=1, col=1)

# 添加阈值线
fig.add_hline(y=0.7, line_dash="dash", line_color="#D73027", line_width=1.5, annotation_text="Pathogenic (≥0.7)", annotation_position="top left", row=1, col=1)
fig.add_hline(y=0.3, line_dash="dash", line_color="#1B9E77", line_width=1.5, annotation_text="Benign (≤0.3)", annotation_position="bottom left", row=1, col=1)

# 添加D100垂直线
fig.add_vline(x=100, line_dash="dot", line_color="red", line_width=1.5, annotation_text="D100", annotation_position="top", row=1, col=1)

# 添加结构域条
for _, row in domain_data.iterrows():
    fig.add_shape(
        type="rect",
        x0=row["Start"], x1=row["End"],
        y0=0, y1=1,
        fillcolor=row["Color"],
        opacity=0.8,
        line=dict(width=0.5, color="white"),
        row=2, col=1
    )
    fig.add_annotation(
        x=(row["Start"] + row["End"]) / 2,
        y=0.5,
        text=row["Domain"],
        showarrow=False,
        font=dict(size=6, color="white", family="Arial"),  # 减小字体
        row=2, col=1
    )

# 添加坐标轴线（四边框）
max_pos = df["position"].max() + 50
fig.add_shape(type="rect", x0=0, y0=0, x1=max_pos, y1=1.1, line=dict(color="black", width=1.2), fillcolor="rgba(0,0,0,0)", row=1, col=1)

# 设置布局
fig.update_layout(
    title=dict(
        text="Pathogenicity Score vs. Amino Acid Position for MED12 Variants",
        x=0.5,
        y=0.95,
        font=dict(size=12, family="Arial")
    ),
    showlegend=False,
    height=600,
    width=1000,
    plot_bgcolor="white",
    font=dict(family="Arial"),
    xaxis=dict(
        title="Amino Acid Position",
        range=[0, max_pos],
        tickfont=dict(size=8),
        showgrid=False,
        zeroline=False
    ),
    yaxis=dict(
        title="Pathogenicity Score",
        range=[0, 1.1],
        tickfont=dict(size=8),
        showgrid=False,
        zeroline=False
    ),
    xaxis2=dict(
        showgrid=False,
        showticklabels=False
    ),
    yaxis2=dict(
        showgrid=False,
        showticklabels=False,
        range=[0, 1]
    )
)

# 添加图例
fig.add_annotation(
    xref="paper", yref="paper",
    x=1.02, y=0.5,
    text="<b>Legend</b><br>Pathogenic (≥0.7, incl. D100): <span style='color:#D73027'>⬤</span><br>Ambiguous (0.3–0.7): <span style='color:#7570B3'>⬤</span><br>Benign (≤0.3): <span style='color:#1B9E77'>⬤</span>",
    showarrow=False,
    align="left",
    font=dict(size=8, family="Arial")
)

# 保存输出
try:
    fig.write_html("Pathogenicity_vs_Position_Scatter_Interactive.html")
    fig.write_image("Pathogenicity_vs_Position_Scatter_Nature.png", width=1000, height=600, scale=2)
    try:
        fig.write_image("Pathogenicity_vs_Position_Scatter_Nature.pdf", width=1000, height=600, scale=2)
    except Exception as e:
        print(f"PDF export failed: {e}. Install kaleido with 'python -m pip install kaleido'.")
    print("Outputs saved successfully.")
except Exception as e:
    print(f"Error saving outputs: {e}.")

# 显示图表
fig.show()



# 统计致病性分类
class_counts = df["pathogenicity class"].value_counts()

# 绘制饼图
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# ============ 1 基础设置（期刊风格） =================
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 1.2,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 600,
})

sns.set_style("white")

# 加载数据
df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")

# ============ 2 筛选≥0.7的变体并分类 ============ 
pathogenic_df = df[df["pathogenicity score"] >= 0.7].copy()

def assign_subclass(score):
    if score > 0.95:
        return "Highly Pathogenic (>0.95)"
    else:
        return "Pathogenic (0.7-0.95)"

pathogenic_df["subclass"] = pathogenic_df["pathogenicity score"].apply(assign_subclass)
subclass_counts = pathogenic_df["subclass"].value_counts(normalize=True) * 100

# ============ 3 创建画布 ============ 
fig, ax = plt.subplots(figsize=(4, 4))

# ============ 4 绘制条形图 ============ 
colors = {
    "Highly Pathogenic (>0.95)": "#FF7F00",
    "Pathogenic (0.7-0.95)": "#D73027"
}

sns.barplot(
    x=subclass_counts.index,
    y=subclass_counts.values,
    palette=colors,
    ax=ax
)

# 添加比例标签
for i, v in enumerate(subclass_counts.values):
    ax.text(i, v + 1, f"{v:.1f}%", ha="center", fontsize=8)

# 设置坐标轴和标题
ax.set_xlabel("Pathogenicity Class", fontsize=10)
ax.set_ylabel("Proportion in Pathogenic (≥0.7) (%)", fontsize=10)
ax.set_title("Proportion of Highly Pathogenic Variants\nin Pathogenic Class (≥0.7)", fontsize=12, pad=10)
ax.tick_params(axis="both", which="major", labelsize=8, direction="out", length=4)
ax.set_ylim(0, 100)

# 设置完整框坐标系
ax.spines["top"].set_visible(True)
ax.spines["right"].set_visible(True)

# ============ 5 保存高分辨率图表 ============ 
plt.tight_layout()
plt.savefig(
    "Highly_Pathogenic_Bar_Nature.pdf",
    dpi=600,
    bbox_inches="tight",
    format="pdf"
)
plt.savefig(
    "Highly_Pathogenic_Bar_Nature.png",
    dpi=600,
    bbox_inches="tight"
)
plt.show()

# 绘制直方图
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

# ============ 1 基础设置（期刊风格） =================
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 1.2,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 600,
})

sns.set_style("white")

# 加载数据
df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")

# ============ 2 创建致病性等级列 ============ 
def assign_class(score):
    if score >= 0.7:
        return "Pathogenic"
    elif score <= 0.3:
        return "Benign"
    else:
        return "Ambiguous"

df["class"] = df["pathogenicity score"].apply(assign_class)

# ============ 3 创建画布 ============ 
fig, ax = plt.subplots(figsize=(6, 4))

# ============ 4 绘制直方图 ============ 
sns_hist = sns.histplot(
    data=df,
    x="pathogenicity score",
    bins=60,  # 平滑颜色过渡
    hue="class",
    palette={"Pathogenic": "#D73027", "Ambiguous": "#7570B3", "Benign": "#1B9E77"},
    kde=True,
    kde_kws={"bw_adjust": 0.8},
    alpha=0.7,
    ax=ax
)

# 调整KDE曲线样式
for line in ax.get_lines():
    if line.get_label().startswith("_kde"):
        line.set_color("#4A4A4A")
        line.set_linewidth(2)
        line.set_label("KDE")

# ============ 5 添加阈值线和统计信息 ============ 
ax.axvline(0.7, ls="--", lw=1.5, color="#D73027", alpha=0.8, label="Pathogenic (≥0.7)")
ax.axvline(0.3, ls="--", lw=1.5, color="#1B9E77", alpha=0.8, label="Benign (≤0.3)")

mean_score = df["pathogenicity score"].mean()
median_score = df["pathogenicity score"].median()
if abs(mean_score - median_score) < 0.01:
    ax.axvline(mean_score, ls=":", lw=1.5, color="black", alpha=0.8, label=f"Mean/Median ({mean_score:.2f})")
else:
    ax.axvline(mean_score, ls=":", lw=1.5, color="black", alpha=0.8, label=f"Mean ({mean_score:.2f})")
    ax.axvline(median_score, ls=":", lw=1.5, color="gray", alpha=0.8, label=f"Median ({median_score:.2f})")

# ============ 6 设置坐标轴和标题 ============ 
ax.set_xlabel("Pathogenicity Score", fontsize=10)
ax.set_ylabel("Number of Variants", fontsize=10)
ax.set_title("Distribution of Pathogenicity Scores in MED12", fontsize=12, pad=10)
ax.tick_params(axis="both", which="major", labelsize=8, direction="out", length=4)
ax.set_xlim(0, 1)
ax.set_ylim(0, None)
ax.set_xticks(np.arange(0, 1.1, 0.2))

# 设置完整框坐标系
ax.spines["top"].set_visible(True)
ax.spines["right"].set_visible(True)

# ============ 7 添加图例 ============ 
ax.legend(
    frameon=False,
    loc="center left",
    bbox_to_anchor=(1.02, 0.5),
    fontsize=8,
    labelspacing=0.5
)

# ============ 8 保存高分辨率图表 ============ 
plt.tight_layout()
plt.savefig(
    "Pathogenicity_Histogram_Enhanced_Nature.pdf",
    dpi=600,
    bbox_inches="tight",
    format="pdf"
)
plt.savefig(
    "Pathogenicity_Histogram_Enhanced_Nature.png",
    dpi=600,
    bbox_inches="tight"
)
plt.show()

#---
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# ============ 1 基础设置（期刊风格） =================
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 600,
})

sns.set_style("white")

# 加载数据
df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")

# ============ 2 筛选≥0.7的变体并分类 ============ 
# 筛选pathogenicity score ≥0.7的变体
pathogenic_df = df[df["pathogenicity score"] >= 0.7].copy()

# 创建>0.95和0.7–0.95分类
def assign_subclass(score):
    if score > 0.95:
        return "Highly Pathogenic (>0.95)"
    else:
        return "Pathogenic (0.7–0.95)"

pathogenic_df["subclass"] = pathogenic_df["pathogenicity score"].apply(assign_subclass)

# 计算比例
subclass_counts = pathogenic_df["subclass"].value_counts()

# ============ 3 创建画布 ============ 
fig, ax = plt.subplots(figsize=(5, 5))  # 正方形画布，适合饼图

# ============ 4 绘制饼图 ============ 
colors = {
    "Highly Pathogenic (>0.95)": "#FF7F00",  # 橙色，突出>0.95
    "Pathogenic (0.7–0.95)": "#D73027"       # 红色，与直方图一致
}

ax.pie(
    subclass_counts,
    labels=[f"{cls}\n{subclass_counts[cls]/sum(subclass_counts)*100:.1f}%" for cls in subclass_counts.index],
    colors=[colors.get(cls) for cls in subclass_counts.index],
    startangle=90,
    textprops={"fontsize": 8},
    wedgeprops={"edgecolor": "white", "linewidth": 1},
    explode=[0.1 if cls == "Highly Pathogenic (>0.95)" else 0 for cls in subclass_counts.index]  # 突出>0.95
)

# 设置标题
ax.set_title("Proportion of Highly Pathogenic Variants\nin Pathogenic Class (≥0.7)", fontsize=12, pad=10)

# 添加图例
ax.legend(
    subclass_counts.index,
    frameon=False,
    loc="center left",
    bbox_to_anchor=(1.02, 0.5),
    fontsize=8
)

# 确保饼图为正圆
ax.set_aspect("equal")

# ============ 5 保存高分辨率图表 ============ 
plt.tight_layout()
plt.savefig(
    "Highly_Pathogenic_Pie_Nature.pdf",
    dpi=600,
    bbox_inches="tight",
    format="pdf"
)
plt.savefig(
    "Highly_Pathogenic_Pie_Nature.png",
    dpi=600,
    bbox_inches="tight"
)
plt.show()
# 绘制散点图

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# ============ 1 基础设置（期刊风格） =================
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 1.2,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 600,
})

sns.set_style("white")

# 加载数据
df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")

# ============ 2 数据准备 ============ 
# 创建颜色列
def assign_color(row):
    if row["position"] == 100:
        return "#D73027"  # D100强制红色
    score = row["pathogenicity score"]
    if score >= 0.7:
        return "#D73027"  # Pathogenic
    elif score <= 0.3:
        return "#1B9E77"  # Benign
    else:
        return "#7570B3"  # Ambiguous

df["color"] = df.apply(assign_color, axis=1)

# 创建点大小列
def assign_size(class_type):
    sizes = {
        "likely_pathogenic": 30,  # 减小点大小（原50）
        "ambiguous": 20,          # 减小点大小（原30）
        "likely_benign": 10       # 减小点大小（原20）
    }
    return sizes[class_type]

df["size"] = df["pathogenicity class"].apply(assign_size)

# ============ 3 绘制散点图 ============ 
fig, ax = plt.subplots(figsize=(10, 4))  # 宽幅适应多点

sns.scatterplot(
    x="position",
    y="pathogenicity score",
    hue="color",  # 使用自定义颜色列
    size="size",  # 使用自定义点大小列
    sizes=(10, 30),  # 范围映射
    palette={
        "#D73027": "#D73027",
        "#7570B3": "#7570B3",
        "#1B9E77": "#1B9E77"
    },
    data=df,
    ax=ax,
    legend=False  # 自定义图例
)

# 添加阈值线
ax.axhline(0.7, ls="--", lw=1.5, color="#D73027", alpha=0.8, label="Pathogenic (≥0.7)")
ax.axhline(0.3, ls="--", lw=1.5, color="#1B9E77", alpha=0.8, label="Benign (≤0.3)")

# 添加D100垂直线
ax.axvline(100, ls=":", lw=1.5, color="red", alpha=0.8, label="D100")

# 设置坐标轴和标题
ax.set_xlabel("Amino Acid Position", fontsize=10)
ax.set_ylabel("Pathogenicity Score", fontsize=10)
ax.set_title("Pathogenicity Score vs. Amino Acid Position for MED12 Variants", fontsize=12, pad=10)
ax.tick_params(axis="both", which="major", labelsize=8, direction="out", length=4)
ax.set_xlim(0, df["position"].max() + 50)
ax.set_ylim(0, 1.1)

# 添加图例
from matplotlib.lines import Line2D
legend_elements = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#D73027", markersize=6, label="Pathogenic (≥0.7, incl. D100)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#7570B3", markersize=5, label="Ambiguous (0.3–0.7)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#1B9E77", markersize=4, label="Benign (≤0.3)")
]
ax.legend(handles=legend_elements, frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.5), fontsize=8)

# 添加完整四边框
ax.spines["top"].set_visible(True)
ax.spines["right"].set_visible(True)
ax.spines["bottom"].set_visible(True)
ax.spines["left"].set_visible(True)
ax.spines["top"].set_linewidth(1.2)
ax.spines["right"].set_linewidth(1.2)
ax.spines["bottom"].set_linewidth(1.2)
ax.spines["left"].set_linewidth(1.2)

# ============ 4 保存高分辨率图表 ============ 
plt.tight_layout()
plt.savefig(
    "Pathogenicity_vs_Position_Scatter_Nature.pdf",
    dpi=600,
    bbox_inches="tight",
    format="pdf"
)
plt.savefig(
    "Pathogenicity_vs_Position_Scatter_Nature.png",
    dpi=600,
    bbox_inches="tight"
)
plt.show()

# 创建透视表，统计氨基酸变化频率
pivot_table = df.pivot_table(index="a.a.1", columns="a.a.2", aggfunc="size", fill_value=0)

# 绘制热图
plt.figure(figsize=(12, 10))
sns.heatmap(pivot_table, cmap="Blues", annot=True, fmt="d")
plt.title("Frequency of Amino Acid Changes in MED12 Variants")
plt.xlabel("Mutated Amino Acid (a.a.2)")
plt.ylabel("Original Amino Acid (a.a.1)")
plt.savefig("amino_acid_heatmap.png")
plt.show()
plt.pie(class_counts, labels=class_counts.index, autopct="%1.1f%%", colors=["red", "blue", "green"])


import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# 设置Nature风格图表
sns.set(context='talk', style='white', palette='deep', font_scale=1.2, rc={"figure.dpi":300})

# 数据加载
df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")


# 提取D100位点数据

import pandas as pd

# 加载数据
df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")

# 提取D100位点数据
d100_df = df[df["position"] == 100].copy()

# 选择关键列
d100_table = d100_df[["a.a.1", "a.a.2", "pathogenicity score", "pathogenicity class"]]

# 重命名列，便于阅读
d100_table.columns = ["Original AA", "Mutated AA", "Pathogenicity Score", "Pathogenicity Class"]

# 保存表格为CSV
d100_table.to_csv("D100_Mutations.csv", index=False)

# 打印表格
print("\nD100 Mutations Table:")
print(d100_table)


#---

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# ============ 1 基础设置（期刊风格） =================
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 1.2,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 600,
})

sns.set_style("white")

# 加载数据
df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")

# 提取D100位点数据
d100_df = df[df["position"] == 100].copy()

# ============ 2 绘制条形图 ============ 
fig, ax = plt.subplots(figsize=(8, 4))

# 定义颜色映射
def assign_color(score):
    if score >= 0.7:
        return "#D73027"  # Pathogenic
    elif score <= 0.3:
        return "#1B9E77"  # Benign
    else:
        return "#7570B3"  # Ambiguous

d100_df["color"] = d100_df["pathogenicity score"].apply(assign_color)

# 绘制条形图
sns.barplot(
    data=d100_df,
    x="a.a.2",
    y="pathogenicity score",
    palette=d100_df["color"].values,
    ax=ax
)

# 添加阈值线
ax.axhline(0.7, ls="--", lw=1.5, color="#D73027", alpha=0.8, label="Pathogenic (≥0.7)")
ax.axhline(0.3, ls="--", lw=1.5, color="#1B9E77", alpha=0.8, label="Benign (≤0.3)")

# 设置坐标轴和标题
ax.set_xlabel("Mutated Amino Acid", fontsize=10)
ax.set_ylabel("Pathogenicity Score", fontsize=10)
ax.set_title("Pathogenicity Scores of D100 Mutations in MED12", fontsize=12, pad=10)
ax.tick_params(axis="both", which="major", labelsize=8, direction="out", length=4)
ax.set_ylim(0, 1.1)

# 添加图例
ax.legend(frameon=False, loc="upper left", fontsize=8)

# 设置完整框坐标系
ax.spines["top"].set_visible(True)
ax.spines["right"].set_visible(True)

# ============ 3 保存高分辨率图表 ============ 
plt.tight_layout()
plt.savefig(
    "D100_Barplot_Nature.pdf",
    dpi=600,
    bbox_inches="tight",
    format="pdf"
)
plt.savefig(
    "D100_Barplot_Nature.png",
    dpi=600,
    bbox_inches="tight"
)
plt.show()

#plan2
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# ============ 1 基础设置（期刊风格） =================
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 600,
})

sns.set_style("white")

# 加载数据
df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")

# 提取D100位点数据
d100_df = df[df["position"] == 100].copy()

# ============ 2 创建分类列（包含>0.95） ============ 
def assign_class(score):
    if score > 0.95:
        return "Highly Pathogenic (>0.95)"
    elif score >= 0.7:
        return "Pathogenic (≥0.7)"
    elif score <= 0.3:
        return "Benign (≤0.3)"
    else:
        return "Ambiguous (0.3–0.7)"

d100_df["class"] = d100_df["pathogenicity score"].apply(assign_class)

# 计算比例
class_counts = d100_df["class"].value_counts()

# ============ 3 创建画布 ============ 
fig, ax = plt.subplots(figsize=(5, 5))

# ============ 4 绘制饼图 ============ 
colors = {
    "Highly Pathogenic (>0.95)": "#FF7F00",
    "Pathogenic (≥0.7)": "#D73027",
    "Ambiguous (0.3–0.7)": "#7570B3",
    "Benign (≤0.3)": "#1B9E77"
}

ax.pie(
    class_counts,
    labels=[f"{cls}\n{class_counts[cls]/sum(class_counts)*100:.1f}%" for cls in class_counts.index],
    colors=[colors.get(cls) for cls in class_counts.index],
    startangle=90,
    textprops={"fontsize": 8},
    wedgeprops={"edgecolor": "white", "linewidth": 1},
    explode=[0.1 if cls == "Highly Pathogenic (>0.95)" else 0 for cls in class_counts.index]
)

# 设置标题
ax.set_title("Pathogenicity Class Distribution of D100 Mutations", fontsize=12, pad=10)

# 添加图例
ax.legend(class_counts.index, frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.5), fontsize=8)

# 确保饼图为正圆
ax.set_aspect("equal")

# ============ 5 保存高分辨率图表 ============ 
plt.tight_layout()
plt.savefig(
    "D100_Piechart_Nature.pdf",
    dpi=600,
    bbox_inches="tight",
    format="pdf"
)
plt.savefig(
    "D100_Piechart_Nature.png",
    dpi=600,
    bbox_inches="tight"
)
plt.show()

#plan3 

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# ============ 1 基础设置（期刊风格） =================
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 1.2,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 600,
})

sns.set_style("white")

# 加载数据
df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")

# 提取D100位点数据
d100_df = df[df["position"] == 100].copy()

# ============ 2 创建热图数据 ============ 
# 假设D100是Aspartic Acid (D)，创建单行矩阵
heatmap_data = d100_df.pivot(index="a.a.1", columns="a.a.2", values="pathogenicity score")

# ============ 3 绘制热图 ============ 
fig, ax = plt.subplots(figsize=(8, 2))

sns.heatmap(
    heatmap_data,
    cmap="viridis",  # CVD友好配色
    annot=True, fmt=".2f",  # 显示得分
    cbar_kws={"label": "Pathogenicity Score"},
    ax=ax
)

# 突出>0.95变体
for i, col in enumerate(heatmap_data.columns):
    score = heatmap_data[col].iloc[0]
    if score > 0.95:
        ax.text(i + 0.5, 0.5, f"{score:.2f}", ha="center", va="center", fontsize=8, fontweight="bold", color="white")

# 设置坐标轴和标题
ax.set_xlabel("Mutated Amino Acid", fontsize=10)
ax.set_ylabel("Original Amino Acid (D100)", fontsize=10)
ax.set_title("Pathogenicity Scores of D100 Mutations in MED12", fontsize=12, pad=10)

# ============ 4 保存高分辨率图表 ============ 
plt.tight_layout()
plt.savefig(
    "D100_Heatmap_Nature.pdf",
    dpi=600,
    bbox_inches="tight",
    format="pdf"
)
plt.savefig(
    "D100_Heatmap_Nature.png",
    dpi=600,
    bbox_inches="tight"
)
plt.show()

#plan4
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# ============ 1 基础设置（期刊风格） =================
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 1.2,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 600,
})

sns.set_style("white")

# 加载数据
df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")

# ============ 2 提取指定位点数据 ============ 
# 筛选position=97, 98, 99, 100, 101, 102的数据
positions = [97, 98, 99, 100, 101, 102]
selected_df = df[df["position"].isin(positions)].copy()

# 添加位点标签列
position_to_aa = {97: "N97", 98: "N98", 99: "K99", 100: "D100", 101: "F101", 102: "F102"}
selected_df["position_label"] = selected_df["position"].map(position_to_aa)

# 生成表格
table = selected_df[["position_label", "a.a.1", "a.a.2", "pathogenicity score", "pathogenicity class"]]
table.columns = ["Position", "Original AA", "Mutated AA", "Pathogenicity Score", "Pathogenicity Class"]
table.to_csv("Selected_Positions_Mutations.csv", index=False)
print("\nSelected Positions Mutations Table:")
print(table)

# ============ 3 创建热图数据 ============ 
# 按位点标签和突变氨基酸生成致病性得分矩阵
heatmap_data = selected_df.pivot(index="position_label", columns="a.a.2", values="pathogenicity score")

# 按指定顺序重新排列行（N97, N98, K99, D100, F101, F102）
row_order = ["N97", "N98", "K99", "D100", "F101", "F102"]
heatmap_data = heatmap_data.reindex(row_order)

# 定义三字母氨基酸代码映射
aa_to_three = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr"
}

# 按理化性质排序列，并转换为三字母代码
aa_order = ["A", "V", "L", "I", "M", "F", "W", "Y", "G", "P", "S", "T", "C", "N", "Q", "D", "E", "K", "R", "H"]
columns_three = [aa_to_three[aa] for aa in aa_order if aa in heatmap_data.columns]
heatmap_data = heatmap_data.reindex(columns=[aa for aa in aa_order if aa in heatmap_data.columns])

# ============ 4 绘制热图 ============ 
fig, ax = plt.subplots(figsize=(14, 5))  # 增加高度以适应更多行

sns.heatmap(
    heatmap_data,
    cmap="RdBu_r",  # 红蓝渐变，高得分红色，低得分蓝色
    annot=True, fmt=".4f",  # 显示四位小数
    cbar_kws={"label": "Pathogenicity Score", "ticks": [0, 0.25, 0.5, 0.75, 1.0]},
    vmin=0, vmax=1,  # 固定范围0–1
    linewidths=0.5,  # 格子间白线
    linecolor="white",
    ax=ax
)

# 设置坐标轴和标题
ax.set_xlabel("Mutated Amino Acid", fontsize=10)
ax.set_ylabel("Position", fontsize=10)
ax.set_title("Pathogenicity Scores of Mutations at N97, N98, K99, D100, F101, F102 in MED12", fontsize=12, pad=10)

# 调整Y轴标签
ax.set_yticklabels(row_order, fontsize=8, rotation=0)

# 调整X轴标签为三字母代码，水平显示
ax.set_xticklabels(columns_three, fontsize=8, rotation=0)

# 添加完整四边框
ax.spines["top"].set_visible(True)
ax.spines["right"].set_visible(True)
ax.spines["bottom"].set_visible(True)
ax.spines["left"].set_visible(True)
ax.spines["top"].set_linewidth(1.2)
ax.spines["right"].set_linewidth(1.2)
ax.spines["bottom"].set_linewidth(1.2)
ax.spines["left"].set_linewidth(1.2)

# ============ 5 保存高分辨率图表 ============ 
plt.tight_layout()
plt.savefig(
    "D100_N97_N98_K99_F101_F102_Heatmap_Nature.pdf",
    dpi=600,
    bbox_inches="tight",
    format="pdf"
)
plt.savefig(
    "D100_N97_N98_K99_F101_F102_Heatmap_Nature.png",
    dpi=600,
    bbox_inches="tight"
)
plt.show()

#plan5 
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
from matplotlib.patches import Patch

# ============ 1 基础设置（期刊风格） =================
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 600,
})

sns.set_style("white")

# 加载数据
df = pd.read_csv("AlphaMissense-Search-Q93074.tsv", sep="\t")

# ============ 2 提取指定位点数据 ============ 
# 筛选position=97, 98, 99, 100, 101, 102的数据
positions = [97, 98, 99, 100, 101, 102]
selected_df = df[df["position"].isin(positions)].copy()

# 添加位点标签列
position_to_aa = {97: "N97", 98: "N98", 99: "K99", 100: "D100", 101: "F101", 102: "F102"}
selected_df["position_label"] = selected_df["position"].map(position_to_aa)

# 生成表格
table = selected_df[["position_label", "a.a.1", "a.a.2", "pathogenicity score", "pathogenicity class"]]
table.columns = ["Position", "Original AA", "Mutated AA", "Pathogenicity Score", "Pathogenicity Class"]
table.to_csv("Selected_Positions_Mutations.csv", index=False)
print("\nSelected Positions Mutations Table:")
print(table)

# ============ 3 准备极坐标数据 ============ 
# 按位点和突变氨基酸组织数据
selected_df["label"] = selected_df["position_label"] + " to " + selected_df["a.a.2"]
selected_df = selected_df.sort_values(["position", "pathogenicity score"], ascending=[True, False])

# 定义三字母氨基酸代码映射
aa_to_three = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr"
}

# 转换为三字母标签
selected_df["label_three"] = selected_df["position_label"] + " to " + selected_df["a.a.2"].map(aa_to_three)

# 定义颜色映射
def assign_color(row):
    score = row["pathogenicity score"]
    if row["position"] == 100 and row["a.a.2"] == "I":
        return "#D73027"  # D100I强制红色
    elif score > 0.95:
        return "#FF7F00"  # Highly Pathogenic
    elif score >= 0.7:
        return "#D73027"  # Pathogenic
    elif score <= 0.3:
        return "#1B9E77"  # Benign
    else:
        return "#7570B3"  # Ambiguous

selected_df["color"] = selected_df.apply(assign_color, axis=1)

# 计算极坐标角度
theta = np.linspace(0, 2 * np.pi, len(selected_df), endpoint=False)
width = 2 * np.pi / len(selected_df)

# ============ 4 绘制极坐标图 ============ 
fig, ax = plt.subplots(figsize=(8, 8), subplot_kw={"polar": True})

bars = ax.bar(
    theta,
    selected_df["pathogenicity score"],
    width=width,
    color=selected_df["color"],
    alpha=0.7,
    edgecolor=["red" if label == "D100 to Ile" else "black" for label in selected_df["label_three"]],
    linewidth=[2 if label == "D100 to Ile" else 1 for label in selected_df["label_three"]]
)

# 添加标签
for i, (t, label, score) in enumerate(zip(theta, selected_df["label_three"], selected_df["pathogenicity score"])):
    ax.text(t, score + 0.05, label, ha="center", va="bottom", fontsize=7, rotation=t * 180 / np.pi - 90, rotation_mode="anchor")

# 设置标题
ax.set_title("Pathogenicity Scores of Mutations at N97, N98, K99, D100, F101, F102 in MED12", fontsize=12, pad=20)

# 添加图例
legend_elements = [
    Patch(facecolor="#FF7F00", label="Highly Pathogenic (>0.95)"),
    Patch(facecolor="#D73027", label="Pathogenic (≥0.7, incl. D100I)"),
    Patch(facecolor="#7570B3", label="Ambiguous (0.3–0.7)"),
    Patch(facecolor="#1B9E77", label="Benign (≤0.3)")
]
ax.legend(handles=legend_elements, frameon=False, loc="center left", bbox_to_anchor=(1.1, 0.5), fontsize=8)

# 调整极坐标轴
ax.set_ylim(0, 1.3)
ax.set_yticks([0, 0.3, 0.7, 1.0])
ax.set_yticklabels(["0", "0.3", "0.7", "1.0"], fontsize=8)

# ============ 5 保存高分辨率图表 ============ 
plt.tight_layout()
plt.savefig(
    "D100_N97_N98_K99_F101_F102_Polarplot_Nature.pdf",
    dpi=600,
    bbox_inches="tight",
    format="pdf"
)
plt.savefig(
    "D100_N97_N98_K99_F101_F102_Polarplot_Nature.png",
    dpi=600,
    bbox_inches="tight"
)
plt.show()