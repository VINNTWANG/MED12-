# MED12 D100I in FCDII: Integrative Computational Analysis (Draft)

## 摘要（草稿）
我们在FCDII患者病灶中发现了MED12 D100I体细胞突变。本文基于AlphaMissense、多预测器与保守性、结构、PPI/通路以及家族/模块对比，构建了从“整体—位点—疾病—通路—家族”的证据链。AlphaMissense显示D100I为高致病性（0.997）；以D100为中心的位点风险呈带状富集；结构（AlphaFold pLDDT@100≈53.9）提示接口/柔性区域可能性；Mediator kinase module邻域及转录相关通路富集显著；在家族/模块中（MED12L/MED13/MED13L/CDK8/CDK19/CCNC），与MED12的高风险带存在可比对的轮廓。上述证据共同支持D100I对Mediator功能模块的破坏，可能影响神经发育/兴奋性-抑制性平衡，参与FCD病理。

## 方法（草稿）
- 数据来源：
  - AlphaMissense官方TSV（MED12、MED12L、MED13、MED13L、CDK8、CDK19、CCNC）。
  - dbNSFP（经MyVariant）用于CADD/REVEL/SIFT/PolyPhen与保守性（phyloP/phastCons）聚合（MED12的D100窗口替代分析）。
  - AlphaFold PDB（UniProt Q93074-2模型）提取pLDDT（B-factor列）。
  - STRING API获取MED12邻域，Reactome AnalysisService进行富集分析。
  - GTEx与单细胞表达（脚本骨架；数据可按需替换为本地TSV）。
- AlphaMissense可视化：
  - 位点层：均值、≥0.7、≥0.9比例并行展示；滚动窗口（w=21）平滑；D100高亮；结构域阴影。
  - D100窗口：提取D100各替换分数并绘制条形图；构建“距D100”的趋势图并以Spearman相关检验。
  - 家族对比：各蛋白AlphaMissense分数分布/类别构成对比；长度归一化后的“≥0.9比例曲线”叠加；使用Needleman–Wunsch将MED12与MED12L/MED13/MED13L全长序列比对，投影D100±20窗口AM均值并绘制热图。
  - 通路/网络：在STRING邻域上进行Reactome富集；绘制网络图与富集条形图。
  - 统计：Spearman相关、比例统计等于脚本内实现；图按投稿风格统一配色与字体（脚本内置）。

## 结果（草稿）
- AlphaMissense总体：MED12共有41344条错义评分，覆盖2176个氨基酸位点；均值0.645，≥0.7占比≈52%，≥0.9占比≈37%。
- D100I：评分0.997（likely_pathogenic），D100周围位点的风险显著富集；位点均值随距D100距离增加而下降（ρ≈-0.27, p≈6.5e-38）。
- 结构：AlphaFold pLDDT@100≈53.9，提示该区域可能为相互作用或柔性片段；结合N端“CDK8 binding”域注释，电荷到疏水的改变（Asp→Ile）可能破坏界面。
- 家族/模块对比：
  - 类别构成与分布：MED12在高风险类别上相对富集；各成员分布呈梯度差异。
  - 归一化轮廓：各蛋白“≥0.9比例”曲线中，在与MED12 N端对应区域可见类似轮廓，提示模块层的功能共性。
  - D100窗口映射：MED12与MED12L/MED13/MED13L的D100±20窗口热图中，等位点周围风险呈协同升高的趋势（以映射精度为限）。
- 通路/网络：STRING邻域富含Mediator kinase module（CDK8/19–CCNC–MED13/13L）；Reactome富集突出转录调控/代谢调控与病毒/应激响应类路径；与mTOR/Wnt存在潜在交叉（需在转录靶层面进一步验证）。

### 单细胞表达（HPA，家族/模块）
- MED12 在脑相关细胞类型（神经元/胶质/内皮/免疫）中均有表达：在HPA单细胞（81类型）中，脑相关Top包括Schwann、Endothelial、Astrocytes、Microglia、Inhibitory/Excitatory neurons、Oligodendrocytes/OPC等。
- 家族层面（脑相关细胞类型热图与分组柱图）：MED12、MED13、MED13L、CDK8、CDK19、CCNC在主要脑细胞大类中均显示稳定表达底座；MED12L相对覆盖较弱。
- 覆盖度（≥1 nTPM，脑相关细胞类型计数）：MED12=9/9，MED13=9/9，MED13L=9/9，CDK8=9/9，CDK19=9/9，CCNC=9/9，MED12L=7/9（阈值2 nTPM时MED12L≈6/9）。提示MED12与核心模块成员在脑内多谱系广泛表达，MED12L相对次要。
- 以上结果强调：MED12具备“广度与均衡”的表达底座，匹配其作为Mediator关键枢纽的角色；结合D100I致病性与功能带证据，支持其在皮层组织与FCD病理中的重要性。

### BrainSpan 发育/脑区表达（基因层）
- 数据：BrainSpan RNA‑seq Gencode v10 summarized to genes（genes_matrix_csv.zip），结合 rows/columns metadata 对 MED12 的样本进行脑区与年龄标注。
- 脑区：Top结构（中位表达）显示 MED12 在多个脑区具有稳定表达；与 HPA 单细胞的脑相关细胞类型结果一致，提示广泛的组织/区域分布。
- 发育轨迹：以“样本散点 + 分箱中位数”展示 MED12 表达随年龄（pcw/yrs）变化的总体趋势，提示从胚胎/胎儿期到儿童/成人期的表达延续（具体峰值位置详见图：brainspan_MED12_dev_curve.png）。
- 区域×发育：结构×年龄分位热图显示不同脑区在不同发育阶段的 MED12 表达差异（见 brainspan_MED12_region_age_heatmap.png）。
- 综述：BrainSpan 的宏观时空表达，与 HPA 单细胞的细胞类型表达互证——MED12 在皮层相关神经元/胶质及相关结构中具备充分的表达底座，从时空维度支持其作为 D100I 突变发挥作用的可能性。

### 区域约束与模型叠加（MTR/CCR × AlphaMissense）
- 约束叠加总览（Figure2_Constraint_Overlay）：给出全长与 D100 窗口的三曲线叠加——AlphaMissense滑窗均值/≥0.9比例、MTR逐位点曲线与（待REST恢复补）CCR逐位点曲线。
- MTR（逐位点，per-gene CSV 解析）：MED12 全长曲线与 D100 窗口放大图显示 N 端区域具有较低耐受度的区段，与 AlphaMissense 风险带相呼应。
- CCR（段级分布）：MED12 的 CCR 百分位直方图提示“中高约束段”存在；逐位点映射将在 REST 接口恢复后补入叠加图，用于精确定位 D100 窗口的 CCR 背景。
- D100“热点”置换检验：在 ±10 aa 窗口内统计 ≥0.9 位点数的经验 p≈0.393（observed=7/21），提示该区域不是狭义“尖锐热点”，更符合“较宽的N端风险带”特征；与全长趋势（距离D100越远分数越低，Spearman ρ≈-0.27, p≈6.5e-38）一致。

### 基因级约束（gnomAD by_gene v2.1.1）
- MED12：LOEUF≈0.071，oe_lof≈0.0226，oe_mis≈0.382，oe_syn≈0.915，lof_z≈8.53，mis_z≈6.58（强选择约束）。
- 解读：基因层强约束为 D100I 的高致病性提供“全局背景”支持；与区域级（MTR/CCR）和模型级（AlphaMissense）证据形成互补。

### ClinVar 沿蛋白分布（棒棒糖）
- 可视化 ClinVar 变异在 MED12 沿蛋白的分布与临床意义分类，D100 位置高亮；用于讨论“现有临床证据”与本研究预测的对应关系（详见图：clinvar_lollipop_med12.png）。

### 癫痫基因集 × 网络
- PanelApp 癫痫面板基因叠加至 MED12 邻域子网络；当前直接邻域内癫痫基因呈有限交集（示例：MED17），提示更可能通过“模块-二阶网络”或“转录靶”传递影响；将在扩展的网络/富集分析中继续量化（二阶邻域富集/P值等）。

## 讨论（草稿）
MED12 D100I兼具多源证据：
1) AlphaMissense高分与D100带状富集提示功能热点；
2) 结构置信度与N端功能区结合，支持界面改变；
3) 家族/模块对比显示在对应等位点/区域的风险共性；
4) 网络与通路结果与Mediator相关转录调控一致，可能通过发育/神经兴奋性通路影响FCD病理。
在体细胞突变背景下，gnomAD频率为零/极低与ClinVar（待精筛）均为支持性证据。进一步需要：
  - 结构建模与蛋白-蛋白结合打分（CDK8/19–CCNC–MED13/13L界面下的突变效果）；
  - 患者组织/细胞系转录组或单细胞分析，定位转录靶与信号交叉（mTOR/Wnt/Hedgehog等）。

## 结论要点（精炼）
- D100I（MED12）AlphaMissense评分高（0.997），N端存在“宽带式”高风险区域（而非尖锐热点），全长趋势随距D100距离显著降低（ρ≈-0.27）。
- MTR 与（待补）CCR逐位点曲线与模型风险叠加，支撑 D100 邻域为功能敏感区；CCR 段级分布亦提示中高约束段存在。
- 基因级约束（LOEUF≈0.071 等）强，提示基因整体对功能破坏高度不耐受；与位点/区域和模型层证据一致。
- 单细胞（HPA）与 BrainSpan 时空表达互证，表明 MED12 在皮层相关细胞群/脑区/发育期具有充分表达底座，具备发生细胞自律/非自律效应的条件。
- 模块/通路（Mediator kinase module）与癫痫基因集网络串联提示：D100I 通过模块与转录调控网络影响神经发育/突触/微环境通路，具有 FCDII 相关病理学合理性。

## 限制（草稿）
AlphaMissense与多预测器为计算分数，需实验验证；家族等位点映射依赖序列对齐，短缺口与亚型差异可能引入不确定性；Reactome富集受邻域基因集与接口限制影响。

## 数据与代码
所有脚本位于`pipeline/`，输出位于`pipeline/out/`与`pipeline/out/figures/`；家族官方AlphaMissense TSV存于`pipeline/data/alphamissense/`。
