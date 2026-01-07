import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import re
import sys

# 确保 openpyxl 已安装
try:
    import openpyxl
except ImportError:
    print("Error: openpyxl not installed. Installing now...")
    try:
        import subprocess
        subprocess.check_call([sys.executable, "-m", "pip", "install", "openpyxl"])
        import openpyxl
        print("openpyxl installed successfully.")
    except Exception as e:
        print(f"Failed to install openpyxl: {e}")
        print("Please install manually: python -m pip install openpyxl")
        exit()

# 加载表格数据
try:
    df = pd.read_excel('E:/Med12 cursor数据/Med12 GeneRev.xlsx')
except FileNotFoundError:
    print("Error: File 'Med12 GeneRev.xlsx' not found in E:/Med12 cursor数据.")
    exit()
except Exception as e:
    print(f"Error reading Excel file: {e}")
    exit()

# 检查列名
required_columns = ['DNA Nucleotide Change', 'Predicted Protein Change', 'Comment [Reference]']
actual_columns = df.columns.tolist()
print("Actual columns in the table:", actual_columns)

# 验证列名是否存在
for col in required_columns:
    if col not in actual_columns:
        matching_cols = [c for c in actual_columns if c.strip() == col]
        if matching_cols:
            df.rename(columns={matching_cols[0]: col}, inplace=True)
        else:
            print(f"Error: Required column '{col}' not found in the table.")
            print("Please check the column names and update the code accordingly.")
            exit()

# 重命名 Comment [Reference] 为 Reference
df.rename(columns={'Comment [Reference]': 'Reference'}, inplace=True)

# 数据清洗：从 Predicted Protein Change 提取氨基酸位点
def extract_position(protein_change):
    if pd.isna(protein_change):
        return None
    match = re.search(r'p\.[A-Za-z]+(\d+)', protein_change)
    return int(match.group(1)) if match else None

df['Position'] = df['Predicted Protein Change'].apply(extract_position)

# 过滤掉无法提取位置的行
df = df.dropna(subset=['Position'])

# 数据清洗：提取表型（从 Reference 列）
def extract_phenotype(reference):
    phenotypes = ['HS', 'NSID', 'XLOS', 'FGS1', 'LS']
    for phenotype in phenotypes:
        if phenotype in reference:
            return phenotype
    return 'Other'

df['Phenotype'] = df['Reference'].apply(extract_phenotype)

# 数据清洗：确定突变类型
def classify_mutation(protein_change):
    if 'Ter' in protein_change or 'fs' in protein_change:
        return 'Truncating'
    elif 'del' in protein_change or 'ins' in protein_change:
        return 'Indel'
    else:
        return 'Missense'

df['Mutation Type'] = df['Predicted Protein Change'].apply(classify_mutation)

# 添加抖动以减少点密集
df['Position Jitter'] = df['Position'].apply(lambda x: x + (hash(str(x)) % 1000 / 50000.0 - 0.01) * 10)

# 图表 1：突变位置分布（散点图）
fig1 = px.scatter(
    df,
    x='Position Jitter',
    y='Phenotype',
    color='Phenotype',
    symbol='Mutation Type',
    size_max=50,
    hover_data=['Position', 'DNA Nucleotide Change', 'Predicted Protein Change', 'Reference'],
    color_discrete_map={
        'HS': '#D73027',  # Red
        'NSID': '#1F77B4',  # Deep Blue
        'XLOS': '#FF7F00',  # Orange
        'FGS1': '#4DAF4A',  # Green
        'LS': '#984EA3',  # Purple
        'Other': '#999999'  # Grey
    },
    labels={
        'Position Jitter': 'Amino Acid Position',
        'Phenotype': 'Associated Phenotype'
    }
)

# 图表 2：表型与突变类型关联（水平堆叠柱状图）
# 按突变数量排序表型
phenotype_counts = df['Phenotype'].value_counts().index.tolist()
phenotype_mutation_counts = df.groupby(['Phenotype', 'Mutation Type']).size().reset_index(name='Count')
phenotype_mutation_counts['Phenotype'] = pd.Categorical(
    phenotype_mutation_counts['Phenotype'], 
    categories=phenotype_counts, 
    ordered=True
)

fig2 = px.bar(
    phenotype_mutation_counts,
    x='Count',
    y='Phenotype',
    orientation='h',
    color='Mutation Type',
    color_discrete_map={
        'Truncating': '#D73027',  # Red
        'Indel': '#1F77B4',  # Deep Blue
        'Missense': '#AEC7E8'  # Light Blue
    },
    labels={
        'Phenotype': 'Associated Phenotype',
        'Count': 'Number of Mutations'
    },
    text='Count'
)

# 调整柱状图文字大小
for trace in fig2.data:
    trace.update(
        textfont=dict(size=14),
        textposition='outside'
    )

# 创建子图布局
fig = make_subplots(
    rows=2, cols=1,
    subplot_titles=[
        'Distribution of MED12 Mutations by Amino Acid Position and Phenotype',
        'Phenotype Association with Mutation Types'
    ],
    row_heights=[0.55, 0.45],
    vertical_spacing=0.15
)

# 添加散点图
for trace in fig1.data:
    fig.add_trace(trace, row=1, col=1)

# 添加水平堆叠柱状图
for trace in fig2.data:
    fig.add_trace(trace, row=2, col=1)

# 设置柱状图的柱宽和堆叠模式
fig.update_traces(
    width=0.6,
    row=2, col=1
)

# 设置散点图的悬停信息模板（优化格式）
fig.update_traces(
    hovertemplate="<b>Amino Acid Position</b>: %{customdata[0]}<br>" +
                  "<b>DNA Nucleotide Change</b>: %{customdata[1]}<br>" +
                  "<b>Protein Change</b>: %{customdata[2]}<br>" +
                  "<b>Reference</b>: %{customdata[3]}<extra></extra>",
    row=1, col=1
)

# 设置柱状图为堆叠模式
fig.update_layout(
    barmode='stack',
    title=dict(
        text='Comprehensive Analysis of MED12 Gene Mutations',
        x=0.5,
        y=0.95,
        font=dict(size=20, family="Arial")
    ),
    showlegend=True,
    height=800,
    width=1200,
    plot_bgcolor="#F5F5F5",
    font=dict(family="Arial", size=16),
    xaxis=dict(
        title=dict(
            text="Amino Acid Position",
            font=dict(size=18)
        ),
        tickfont=dict(size=16),
        showgrid=True,
        gridcolor="#D3D3D3",
        gridwidth=1,
        zeroline=False,
        range=[0, df['Position'].max() + 50]
    ),
    yaxis=dict(
        title=dict(
            text="Associated Phenotype",
            font=dict(size=18)
        ),
        tickfont=dict(size=16),
        showgrid=True,
        gridcolor="#D3D3D3",
        gridwidth=1,
        range=[-0.5, len(df['Phenotype'].unique())-0.5]
    ),
    xaxis2=dict(
        title=dict(
            text="Number of Mutations",
            font=dict(size=18)
        ),
        tickfont=dict(size=16),
        showgrid=True,
        gridcolor="#D3D3D3",
        gridwidth=1,
        range=[0, phenotype_mutation_counts['Count'].sum() + 5]
    ),
    yaxis2=dict(
        title=dict(
            text="Associated Phenotype",
            font=dict(size=18)
        ),
        tickfont=dict(size=16),
        showgrid=True,
        gridcolor="#D3D3D3",
        gridwidth=1,
        range=[-0.5, len(df['Phenotype'].unique())-0.5]
    ),
    legend=dict(
        font=dict(size=16)
    ),
    margin=dict(l=80, r=80, t=100, b=80),
    bargap=0.2
)

# 添加四边框，确保与轴范围对齐
max_pos = df['Position'].max() + 50
fig.add_shape(
    type="rect",
    x0=0, y0=-0.5, x1=max_pos, y1=len(df['Phenotype'].unique())-0.5,
    line=dict(color="black", width=1.2),
    fillcolor="rgba(0,0,0,0)",
    row=1, col=1
)
fig.add_shape(
    type="rect",
    x0=0, y0=-0.5, x1=phenotype_mutation_counts['Count'].sum() + 5, y1=len(df['Phenotype'].unique())-0.5,
    line=dict(color="black", width=1.2),
    fillcolor="rgba(0,0,0,0)",
    row=2, col=1
)

# 保存输出
try:
    fig.write_html("E:/Med12 cursor数据/MED12_Mutation_Analysis_Interactive.html")
    fig.write_image("E:/Med12 cursor数据/MED12_Mutation_Analysis.png", width=1200, height=800, scale=2)
    try:
        fig.write_image("E:/Med12 cursor数据/MED12_Mutation_Analysis.pdf", width=1200, height=800, scale=2)
    except Exception as e:
        print(f"PDF export failed: {e}. Install kaleido with 'python -m pip install kaleido'.")
    print("Outputs saved successfully to E:/Med12 cursor数据.")
except Exception as e:
    print(f"Error saving outputs: {e}.")

# 显示图表
fig.show()