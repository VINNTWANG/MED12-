from __future__ import annotations
from pathlib import Path
from datetime import datetime
import zipfile
import html


ROOT = Path(__file__).resolve().parent.parent
DOCS_DIR = ROOT / 'pipeline' / 'out' / 'docs'


def ensure_dir(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def _xml_escape(s: str) -> str:
    return (s.replace('&', '&amp;')
             .replace('<', '&lt;')
             .replace('>', '&gt;')
             .replace('"', '&quot;'))


def build_document_xml(paragraphs: list[tuple[str, str]]) -> str:
    # paragraphs: list of (style, text) where style in {'Title','Heading1','Heading2','Heading3','Normal'}
    def p(style: str, text: str) -> str:
        text = _xml_escape(text)
        if style == 'Normal':
            return f"""
            <w:p><w:r><w:t xml:space="preserve">{text}</w:t></w:r></w:p>
            """
        else:
            return f"""
            <w:p><w:pPr><w:pStyle w:val="{style}"/></w:pPr><w:r><w:t xml:space="preserve">{text}</w:t></w:r></w:p>
            """

    body = []
    for style, text in paragraphs:
        # split on newlines to separate paragraphs
        parts = text.split('\n') if '\n' in text else [text]
        if not parts:
            continue
        # first line keeps style, subsequent lines as Normal
        body.append(p(style, parts[0]))
        for extra in parts[1:]:
            if extra.strip() == '':
                body.append('<w:p/>')
            else:
                body.append(p('Normal', extra))

    body_xml = '\n'.join(body)
    return f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:document xmlns:wpc="http://schemas.microsoft.com/office/word/2010/wordprocessingCanvas"
 xmlns:mc="http://schemas.openxmlformats.org/markup-compatibility/2006"
 xmlns:o="urn:schemas-microsoft-com:office:office"
 xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"
 xmlns:m="http://schemas.openxmlformats.org/officeDocument/2006/math"
 xmlns:v="urn:schemas-microsoft-com:vml"
 xmlns:wp14="http://schemas.microsoft.com/office/word/2010/wordprocessingDrawing"
 xmlns:wp="http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing"
 xmlns:w10="urn:schemas-microsoft-com:office:word"
 xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"
 xmlns:w14="http://schemas.microsoft.com/office/word/2010/wordml"
 xmlns:wpg="http://schemas.microsoft.com/office/word/2010/wordprocessingGroup"
 xmlns:wpi="http://schemas.microsoft.com/office/word/2010/wordprocessingInk"
 xmlns:wne="http://schemas.microsoft.com/office/word/2006/wordml"
 xmlns:wps="http://schemas.microsoft.com/office/word/2010/wordprocessingShape" mc:Ignorable="w14 wp14">
  <w:body>
    {body_xml}
    <w:sectPr>
      <w:pgSz w:w="12240" w:h="15840"/>
      <w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" w:header="708" w:footer="708" w:gutter="0"/>
      <w:cols w:space="708"/>
      <w:docGrid w:linePitch="360"/>
    </w:sectPr>
  </w:body>
</w:document>
"""


def build_styles_xml() -> str:
    # Basic Normal, Title, Heading1/2/3 styles with Latin/EastAsia fonts preferring Arial
    return """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:styles xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">
  <w:docDefaults>
    <w:rPrDefault>
      <w:rPr>
        <w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:eastAsia="Arial" w:cs="Arial"/>
        <w:sz w:val="22"/>
      </w:rPr>
    </w:rPrDefault>
    <w:pPrDefault/>
  </w:docDefaults>
  <w:style w:type="paragraph" w:default="1" w:styleId="Normal">
    <w:name w:val="Normal"/>
    <w:rPr><w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:eastAsia="Arial"/></w:rPr>
  </w:style>
  <w:style w:type="paragraph" w:styleId="Title">
    <w:name w:val="Title"/>
    <w:basedOn w:val="Normal"/>
    <w:pPr><w:spacing w:after="200"/></w:pPr>
    <w:rPr><w:b/><w:sz w:val="32"/></w:rPr>
  </w:style>
  <w:style w:type="paragraph" w:styleId="Heading1">
    <w:name w:val="heading 1"/>
    <w:basedOn w:val="Normal"/>
    <w:next w:val="Normal"/>
    <w:uiPriority w:val="9"/>
    <w:qFormat/>
    <w:pPr><w:spacing w:before="200" w:after="100"/></w:pPr>
    <w:rPr><w:b/><w:sz w:val="28"/></w:rPr>
  </w:style>
  <w:style w:type="paragraph" w:styleId="Heading2">
    <w:name w:val="heading 2"/>
    <w:basedOn w:val="Normal"/>
    <w:next w:val="Normal"/>
    <w:uiPriority w:val="9"/>
    <w:qFormat/>
    <w:pPr><w:spacing w:before="160" w:after="80"/></w:pPr>
    <w:rPr><w:b/><w:sz w:val="26"/></w:rPr>
  </w:style>
  <w:style w:type="paragraph" w:styleId="Heading3">
    <w:name w:val="heading 3"/>
    <w:basedOn w:val="Normal"/>
    <w:next w:val="Normal"/>
    <w:uiPriority w:val="9"/>
    <w:qFormat/>
    <w:pPr><w:spacing w:before="120" w:after="60"/></w:pPr>
    <w:rPr><w:b/><w:sz w:val="24"/></w:rPr>
  </w:style>
</w:styles>
"""


def build_content_types_xml() -> str:
    return """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
  <Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>
  <Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>
  <Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>
</Types>
"""


def build_rels_xml() -> str:
    return """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>
</Relationships>
"""


def build_doc_rels_xml() -> str:
    return """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>
"""


def build_core_xml(title: str) -> str:
    now = datetime.utcnow().isoformat(timespec='seconds') + 'Z'
    return f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:dcmitype="http://purl.org/dc/dcmitype/" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
  <dc:title>{_xml_escape(title)}</dc:title>
  <dc:creator>Pipeline Export</dc:creator>
  <cp:lastModifiedBy>Pipeline Export</cp:lastModifiedBy>
  <dcterms:created xsi:type="dcterms:W3CDTF">{now}</dcterms:created>
  <dcterms:modified xsi:type="dcterms:W3CDTF">{now}</dcterms:modified>
</cp:coreProperties>
"""


def build_app_xml() -> str:
    return """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties" xmlns:vt="http://schemas.openxmlformats.org/officeDocument/2006/docPropsVTypes">
  <Application>Python</Application>
  <DocSecurity>0</DocSecurity>
  <ScaleCrop>false</ScaleCrop>
  <HeadingPairs>
    <vt:vector size="2" baseType="variant">
      <vt:variant><vt:lpstr>Title</vt:lpstr></vt:variant>
      <vt:variant><vt:i4>1</vt:i4></vt:variant>
    </vt:vector>
  </HeadingPairs>
  <TitlesOfParts>
    <vt:vector size="1" baseType="lpstr">
      <vt:lpstr>Figure Documentation</vt:lpstr>
    </vt:vector>
  </TitlesOfParts>
  <SharedDoc>false</SharedDoc>
  <HyperlinksChanged>false</HyperlinksChanged>
  <AppVersion>16.0000</AppVersion>
 </Properties>
"""


def write_docx(path: Path, title: str, paragraphs: list[tuple[str,str]]):
    ensure_dir(path.parent)
    with zipfile.ZipFile(path, 'w', compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr('[Content_Types].xml', build_content_types_xml())
        z.writestr('_rels/.rels', build_rels_xml())
        z.writestr('docProps/core.xml', build_core_xml(title))
        z.writestr('docProps/app.xml', build_app_xml())
        z.writestr('word/document.xml', build_document_xml(paragraphs))
        z.writestr('word/styles.xml', build_styles_xml())
        z.writestr('word/_rels/document.xml.rels', build_doc_rels_xml())


def read_text(p: Path) -> str:
    return p.read_text(encoding='utf-8')


def md_as_paragraphs(md_text: str) -> list[tuple[str,str]]:
    lines = md_text.strip().splitlines()
    paras: list[tuple[str,str]] = []
    for ln in lines:
        s = ln.strip('\n')
        if s.startswith('# '):
            paras.append(('Heading1', s[2:].strip()))
        elif s.startswith('## '):
            paras.append(('Heading2', s[3:].strip()))
        elif s.startswith('### '):
            paras.append(('Heading3', s[4:].strip()))
        elif s.startswith('- '):
            paras.append(('Normal', '• ' + s[2:].strip()))
        else:
            paras.append(('Normal', s))
    return paras


def bilingual_doc(title_en: str, title_zh: str, md_path: Path, zh_blocks: list[tuple[str,str]]) -> list[tuple[str,str]]:
    parts: list[tuple[str,str]] = []
    parts.append(('Title', f"{title_en} / {title_zh}"))
    parts.append(('Heading1', '中文说明'))
    for hdr, txt in zh_blocks:
        parts.append(('Heading2', hdr))
        parts.append(('Normal', txt))
    parts.append(('Heading1', 'English Details'))
    parts.extend(md_as_paragraphs(read_text(md_path)))
    return parts


def main():
    ensure_dir(DOCS_DIR)
    docs_root = ROOT / 'pipeline' / 'figures_docs'

    # Figure 1
    zh1 = [
        ('装配 (Assembly)', '由 pipeline/16_build_figures.py 组装，输出至 pipeline/out/figures/Figure1_MED12_overview.*'),
        ('面板A 滑动窗口曲线', '横轴：氨基酸位点(1基)；纵轴：AlphaMissense均值与≥0.9比例（均为w=21居中滑窗）。D100以红线标注，功能域以灰带区分。数据来自根目录 AlphaMissense-Search-Q93074.tsv；结构域来源 MED12_domains_Klatt2020_complete (1).csv，经 04_domains_map.py 解析。'),
        ('面板B pLDDT曲线', '横轴：位点；纵轴：pLDDT(0-100)。从AlphaFold PDB(B因子)逐位点均值得到；D100标注。脚本：pipeline/03_structure_plddt.py；PDB：AF-Q93074-2-F1-model_v6.pdb。'),
        ('面板C 距D100趋势', '横轴：距D100距离(|pos-100|)；纵轴：位点均值分数；标题显示Spearman rho与p值；红线为按距离分箱的移动平均。脚本：pipeline/09_distance_to_d100.py。'),
        ('面板D D100替换谱', '横轴：D100的各替换标签(如D100I)；纵轴：AlphaMissense分数；D100I以红色高亮。并导出 d100_focus_summary.json。脚本：pipeline/02_d100_focus.py。'),
        ('结论', 'N端呈“带状高风险”轮廓，D100I位于高分替换之列；pLDDT背景提示非随机无序尾端。')
    ]
    write_docx(DOCS_DIR/'Figure1_MED12_overview_bilingual.docx',
               'Figure 1 – MED12 AlphaMissense Overview',
               bilingual_doc('Figure 1 – MED12 AlphaMissense Overview', '图1 – MED12 AlphaMissense 概览',
                             docs_root/'Figure1_MED12_overview.md', zh1))

    # Figure 2
    zh2 = [
        ('装配 (Assembly)', '由 pipeline/16_build_figures.py 组装；底图由 pipeline/26_overlay_am_ccr_mtr.py 生成（全长与D100窗口）。'),
        ('面板A 全长三轨叠加', '上轨：AM均值(左轴)与≥0.9比例(右轴)，均为w=21滑窗；中轨：CCR逐位点；下轨：MTR逐位点；D100竖虚线。'),
        ('面板B D100窗口', '同A的三轨，范围限制为60–140，强调“带状”而非尖峰。'),
        ('参数与计算', 'AM滑窗输入 pipeline/out/sliding_window_profiles_w21.csv；CCR离线映射 pipeline/22c_ccr_offline_map.py（依赖 GTF 与 CCR BED）；MTR来自 per-gene CSV (pipeline/24b_mtr_from_gene_csv.py)。'),
        ('数据来源', 'AlphaMissense TSV(根目录)；CCR：pipeline/data/constraint/ccr.bed(.gz)、Gencode v19 GTF；MTR：pipeline/data/constraint/mtr_MED12.csv。'),
        ('结论', 'AM/MTR/CCR在N端一致指向敏感区域；D100落在宽带敏感区内。各曲线相关性高，作为“背景一致性”而非独立证据。')
    ]
    write_docx(DOCS_DIR/'Figure2_Constraint_Overlay_bilingual.docx',
               'Figure 2 – Constraint Overlay',
               bilingual_doc('Figure 2 – Constraint Overlay (AM + MTR + CCR)', '图2 – 约束叠加 (AM + MTR + CCR)',
                             docs_root/'Figure2_Constraint_Overlay.md', zh2))

    # Figure 3
    zh3 = [
        ('装配 (Assembly)', '由 pipeline/16_build_figures.py 组装。'),
        ('面板A 类别组成(100%)', '横轴：基因；纵轴：AlphaMissense类别比例(likely_benign/ambiguous/likely_pathogenic)。脚本：pipeline/15_family_deep_compare.py。'),
        ('面板B 分布(小提琴)', '横轴：基因；纵轴：AlphaMissense分数；seaborn.violinplot(inner=quartile, cut=0)。脚本：pipeline/10_family_compare.py。'),
        ('面板C 归一化高风险轮廓', '横轴：归一化位置(0..1)；纵轴：≥0.9比例的滑窗曲线(w=21)；D100在各蛋白的等位点映射线(Needleman–Wunsch)。脚本：pipeline/15_family_deep_compare.py。'),
        ('面板D D100±20热图', '横轴：MED12参考位点(80..120)；纵轴：蛋白(MED12/L/13/13L)；颜色：映射位置的AM均值。脚本：pipeline/12_family_align_map.py。'),
        ('结论', '模块成员在与MED12 N端对应区域呈相似轮廓，支持模块层共性；并不意味着功能等价。')
    ]
    write_docx(DOCS_DIR/'Figure3_Family_Compare_bilingual.docx',
               'Figure 3 – Family/Module Comparisons',
               bilingual_doc('Figure 3 – Family/Module Comparisons', '图3 – 家族/模块对比',
                             docs_root/'Figure3_Family_Compare.md', zh3))

    # Figure 4
    zh4 = [
        ('装配 (Assembly)', '由 pipeline/16_build_figures.py 组装。'),
        ('面板A STRING邻域', '基于 pipeline/out/string_med12_network.tsv 构图；布局：spring_layout(seed=1)；MED12红色，模块成员橙色，其他蓝色。脚本：pipeline/13_pathway_network_plots.py。'),
        ('面板B Reactome富集', '横轴：-log10(FDR) 或实体数；纵轴：通路名称；Top15。数据：pipeline/out/reactome_from_string.tsv。'),
        ('面板C 癫痫面板富集', '柱：观测值 vs 期望值；超几何检验参数 M/K/N/k 详见脚本 pipeline/34_network_enrichment.py；输入：PanelApp TSV。'),
        ('结论', '网络语境与转录调控一致；癫痫面板在一阶邻域显示一定信号，但需度数偏倚控制与更广近邻分析。')
    ]
    write_docx(DOCS_DIR/'Figure4_Network_Pathway_bilingual.docx',
               'Figure 4 – Network and Pathways',
               bilingual_doc('Figure 4 – Network and Pathways', '图4 – 网络与通路',
                             docs_root/'Figure4_Network_Pathway.md', zh4))

    # Figure 5
    zh5 = [
        ('装配 (Assembly)', '由 pipeline/16_build_figures.py 组装。'),
        ('面板A 脑相关细胞类型', '横轴：细胞类型(脑相关筛选)；纵轴：nTPM；数据从 HPA zip 解析得到 MED12 的长表。脚本：pipeline/17_parse_hpa_single_cell.py, 18_hpa_brain_focus.py。'),
        ('面板B 主要细胞大类(中位数)', '按启发式映射为神经元/胶质/内皮等大类，统计中位 nTPM。脚本：pipeline/18_hpa_brain_focus.py。'),
        ('面板C 家族热图', '细胞类型×基因的中位表达热图（取Top 20脑相关类型）。脚本：pipeline/19_hpa_family_expression.py。'),
        ('结论', 'MED12在脑相关细胞类型中广泛表达；家族层面显示模块在神经与胶质谱系均具可及性。')
    ]
    write_docx(DOCS_DIR/'Figure5_SingleCell_bilingual.docx',
               'Figure 5 – Single-cell Expression (HPA)',
               bilingual_doc('Figure 5 – Single-cell Expression (HPA)', '图5 – 单细胞表达（HPA）',
                             docs_root/'Figure5_SingleCell.md', zh5))

    # Figure 6
    zh6 = [
        ('装配 (Assembly)', '由 pipeline/16_build_figures.py 组装；底图由 pipeline/23b_brainspan_aggregate.py 生成。'),
        ('面板A 顶部脑区', '纵轴：脑结构；横轴：表达(中位)；Top20。'),
        ('面板B 发育轨迹', '横轴：年龄(周，pcw/yrs/mo转周)；纵轴：表达；点图+20分箱中位曲线。'),
        ('面板C 结构×年龄热图', '横轴：年龄分位；纵轴：Top脑区；颜色：中位表达。'),
        ('数据与位置', '矩阵ZIP：pipeline/data/brainspan/genes_matrix_csv.zip；rows/columns metadata 来自外部文件或ZIP内部。'),
        ('结论', 'MED12在多脑结构与发育阶段保持表达，与HPA单细胞结论相符。')
    ]
    write_docx(DOCS_DIR/'Figure6_BrainSpan_bilingual.docx',
               'Figure 6 – BrainSpan (Developmental/Region)',
               bilingual_doc('Figure 6 – BrainSpan (Developmental/Region)', '图6 – BrainSpan（发育/脑区）',
                             docs_root/'Figure6_BrainSpan.md', zh6))

    # Figure 7
    zh7 = [
        ('装配 (Assembly)', '由 pipeline/16_build_figures.py 组装。'),
        ('面板A 结构域均值', '横轴：结构域名称；纵轴：结构域内位点AM均值；数据来自 per-position 汇总与结构域区间。脚本：pipeline/32_domain_stats.py。'),
        ('面板B 结构域高风险比例', '横轴：结构域；纵轴：比例；分层：≥0.9 与 0.7–0.9。'),
        ('面板C D100局部富集', '横轴：窗口内(21 aa)≥0.9计数；纵轴：置换频数；经验p值为P(随机窗口≥观测)。脚本：pipeline/28_hotspot_significance.py。'),
        ('面板D 全长窗口扫描', '横轴：窗口中心位点；纵轴：-log10(经验p)；参数：W=21，trials=2000。脚本：pipeline/31_window_enrichment_scan.py。'),
        ('结论', '结果支持N端“带状敏感”而非尖锐热点；D100嵌于宽带之中。')
    ]
    write_docx(DOCS_DIR/'Figure7_Domains_Hotspots_bilingual.docx',
               'Figure 7 – Domain-level Profiles and Local Enrichment',
               bilingual_doc('Figure 7 – Domain-level Profiles and Local Enrichment', '图7 – 结构域与局部富集',
                             docs_root/'Figure7_Domains_Hotspots.md', zh7))

    # Figure 8
    zh8 = [
        ('装配 (Assembly)', '由 pipeline/16_build_figures.py 组装；底图由 pipeline/33_structure_annotate.py 生成；增强版图像由 pipeline/33b_structure_annotate_enhanced.py 生成。'),
        ('面板A Cα+pLDDT总览', '三维坐标来自AlphaFold；着色为pLDDT；CDK8-binding区(30–41)橙色，D100以红色标注，并标注N/C端。'),
        ('面板B 对准D100的正视图', '通过Rodrigues旋转使质心→D100向+Z；提升D100可见性。'),
        ('面板C D100邻域(≤10Å)', '以Cα距离定义邻域，邻居用距离渐变上色，D100红色高亮；补充材料提供8Å/10Å/12Å三个版本，并标注最近邻残基编号。'),
        ('结论', '结构视图为D100定位与空间语境提供直观支持；邻域图暗示替换可能影响局部几何/接触，但不构成结合能或复合体层面的因果证明。')
    ]
    write_docx(DOCS_DIR/'Figure8_Structure_bilingual.docx',
               'Figure 8 – Structure (3D)',
               bilingual_doc('Figure 8 – Structure (3D)', '图8 – 结构（3D）',
                             docs_root/'Figure8_Structure.md', zh8))

    # Integrated bilingual document
    def fig_specs():
        return [
            ('Figure 1 – MED12 AlphaMissense Overview', '图1 – MED12 AlphaMissense 概览', docs_root/'Figure1_MED12_overview.md', zh1),
            ('Figure 2 – Constraint Overlay (AM + MTR + CCR)', '图2 – 约束叠加 (AM + MTR + CCR)', docs_root/'Figure2_Constraint_Overlay.md', zh2),
            ('Figure 3 – Family/Module Comparisons', '图3 – 家族/模块对比', docs_root/'Figure3_Family_Compare.md', zh3), 
            ('Figure 4 – Network and Pathways', '图4 – 网络与通路', docs_root/'Figure4_Network_Pathway.md', zh4),
            ('Figure 5 – Single-cell Expression (HPA)', '图5 – 单细胞表达（HPA）', docs_root/'Figure5_SingleCell.md', zh5),
            ('Figure 6 – BrainSpan (Developmental/Region)', '图6 – BrainSpan（发育/脑区）', docs_root/'Figure6_BrainSpan.md', zh6),
            ('Figure 7 – Domain-level Profiles and Local Enrichment', '图7 – 结构域与局部富集', docs_root/'Figure7_Domains_Hotspots.md', zh7),
            ('Figure 8 – Structure (3D)', '图8 – 结构（3D）', docs_root/'Figure8_Structure.md', zh8),
        ]

    # Bilingual
    paras = [('Title', 'MED12 Figures Documentation / MED12 图件说明')]
    for en_title, zh_title, md, zh_blocks in fig_specs():
        paras.append(('Heading1', f"{en_title} / {zh_title}"))
        paras.append(('Heading2', '中文说明'))
        for hdr, txt in zh_blocks:
            paras.append(('Heading3', hdr))
            paras.append(('Normal', txt))
        paras.append(('Heading2', 'English Details'))
        paras.extend(md_as_paragraphs(read_text(md)))
    write_docx(DOCS_DIR/'Figures_ALL_bilingual.docx', 'MED12 Figures Documentation (Bilingual)', paras)

    # English-only
    paras_en = [('Title', 'MED12 Figures Documentation (English)')]
    for en_title, _, md, _ in fig_specs():
        paras_en.append(('Heading1', en_title))
        paras_en.extend(md_as_paragraphs(read_text(md)))
    write_docx(DOCS_DIR/'Figures_ALL_EN.docx', 'MED12 Figures Documentation (English)', paras_en)

    # Chinese-only
    paras_zh = [('Title', 'MED12 图件说明（中文）')]
    for _, zh_title, _, zh_blocks in fig_specs():
        paras_zh.append(('Heading1', zh_title))
        for hdr, txt in zh_blocks:
            paras_zh.append(('Heading2', hdr))
            paras_zh.append(('Normal', txt))
    write_docx(DOCS_DIR/'Figures_ALL_CN.docx', 'MED12 图件说明（中文）', paras_zh)

    print('DOCX files written to', DOCS_DIR)


if __name__ == '__main__':
    main()
