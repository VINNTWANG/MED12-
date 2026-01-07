import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# 加载 AlphaMissense 数据（请替换为实际文件路径）
df = pd.read_csv('E:/Med12 cursor数据/AlphaMissense-Search-Q93074.tsv', sep="\t")

# 筛选高致病性突变（例如，致病性得分 > 0.7）
high_pathogenic = df[df['pathogenicity score'] > 0.95]

# 定义滑动窗口参数
window_size = 50
step_size = 10

# 使用滑动窗口计算高致病性突变密度
density = []
positions = []
for start in range(1, df['position'].max() - window_size + 1, step_size):
    end = start + window_size - 1
    count = high_pathogenic[(high_pathogenic['position'] >= start) & 
                            (high_pathogenic['position'] <= end)].shape[0]
    density.append(count / window_size)
    positions.append(start + window_size // 2)

# 配置 Seaborn 增强美观性
sns.set(style='whitegrid', palette='deep', context='paper')
plt.figure(figsize=(14, 7))

# 绘制密度曲线
plt.plot(positions, density, color='#1f77b4', linewidth=2.5, label='Mutation Density')

# 突出显示第 100 位
if 100 in positions:
    idx = positions.index(100)
    plt.scatter(100, density[idx], color='red', s=150, zorder=5, edgecolor='black')
    plt.text(100, density[idx] + 0.02, 'Position 100', ha='center', va='bottom', 
             color='red', fontsize=12, fontweight='bold')


# 添加垂直线标示第 100 位
plt.axvline(x=100, color='red', linestyle='--', linewidth=1.5, label='Position 100')

# 自定义图表
plt.xlabel('Protein Position', fontsize=14)
plt.ylabel('Density of High-Pathogenicity Mutations(>0.95)', fontsize=14)

plt.grid(True, linestyle='--', alpha=0.8)
plt.legend(loc='upper right', fontsize=12)

# 调整 x 轴刻度以包含 100 位
plt.xticks(np.arange(0, df['position'].max() + 50, 50))
plt.gca().set_xticks([100], minor=True)
plt.gca().tick_params(axis='x', which='minor', length=10, color='red')

# 保存高质量图像
plt.tight_layout()
plt.savefig('functional_hotspots_with_position_100.png', dpi=600)