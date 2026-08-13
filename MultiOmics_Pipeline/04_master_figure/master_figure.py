# -*- coding: utf-8 -*-
"""Multi-panel master figure (A-G) + SCI tier-2 PDF with Chinese/English legends"""
import os, sys, textwrap
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.image as mpimg
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

BASE = os.path.dirname(os.path.abspath(__file__))
DESK = os.path.dirname(BASE)
OUT = os.path.join(BASE, 'master_figure')
os.makedirs(OUT, exist_ok=True)

FP = r'C:\Windows\Fonts\msyh.ttc'
F7  = FontProperties(fname=FP, size=7)
F8  = FontProperties(fname=FP, size=8)
F9  = FontProperties(fname=FP, size=9)
F10 = FontProperties(fname=FP, size=10)
F11 = FontProperties(fname=FP, size=11)
F12 = FontProperties(fname=FP, size=12)
F14 = FontProperties(fname=FP, size=14, weight='bold')
F18 = FontProperties(fname=FP, size=18, weight='bold')

# ─── File paths ─────────────────────────────────
panels = {
    'A': os.path.join(BASE, '代谢物靶点','reports','03_sankey.png'),
    'B': os.path.join(BASE, '转录','advanced_figures_output','Fig5_Ridge.png'),
    'C': os.path.join(BASE, '转录','advanced_figures_output','Fig7_Circular.png'),
    'D': os.path.join(BASE, '三层','RadialTree_All5.png'),
    'E': os.path.join(BASE, '三层','RadialTree.png'),
}
for lbl, p in panels.items():
    if not os.path.exists(p):
        print(f'MISSING: {p}')
        sys.exit(1)
    print(f'[{lbl}] {os.path.basename(p)} ({os.path.getsize(p)//1024} KB)')

# ─── MASTER FIGURE ───────────────────────────────
# Layout: 3 rows × variable columns
# Row 1: A (sankey, span 2 cols) | B (bar chart, 1 col)     → 3 cols total, A full-width
# Row 2: C (UpSet) | D (Ridge) | E (Circular)               → 3 cols
# Row 3: F (RadialTree 2-met) | G (RadialTree All5)          → 2 cols

# Actually, let's do a cleaner layout:
# Row 1: A (sankey, full width)
# Row 2: B (bar) | C (UpSet) | D (Ridge)                     → 3 cols
# Row 3: E (Circular) | F (RadialTree 2) | G (RadialTree 5)  → 3 cols

print('Building master figure...')
fig = plt.figure(figsize=(30, 18), dpi=200)   # landscape A4

# Row 1: A (sankey, left 65%) | B (ridge, right 33%)
axA = fig.add_axes([0.03, 0.50, 0.62, 0.48])
axA.imshow(mpimg.imread(panels['A'])); axA.axis('off')
axA.text(-0.01, 1.01, 'A', transform=axA.transAxes, fontsize=22, fontweight='bold', va='bottom')

axB = fig.add_axes([0.67, 0.50, 0.31, 0.48])
axB.imshow(mpimg.imread(panels['B'])); axB.axis('off')
axB.text(-0.01, 1.03, 'B', transform=axB.transAxes, fontsize=22, fontweight='bold', va='bottom')

# Row 2: C + D + E (3 equal columns)
axC = fig.add_axes([0.03, 0.03, 0.30, 0.45])
axC.imshow(mpimg.imread(panels['C'])); axC.axis('off')
axC.text(-0.01, 1.03, 'C', transform=axC.transAxes, fontsize=22, fontweight='bold', va='bottom')

axD = fig.add_axes([0.35, 0.03, 0.30, 0.45])
axD.imshow(mpimg.imread(panels['D'])); axD.axis('off')
axD.text(-0.01, 1.03, 'D', transform=axD.transAxes, fontsize=22, fontweight='bold', va='bottom')

axE = fig.add_axes([0.67, 0.03, 0.30, 0.45])
axE.imshow(mpimg.imread(panels['E'])); axE.axis('off')
axE.text(-0.01, 1.03, 'E', transform=axE.transAxes, fontsize=22, fontweight='bold', va='bottom')

master_png = os.path.join(OUT, 'Master_Figure_A_E.png')
fig.savefig(master_png, dpi=600, bbox_inches='tight', facecolor='white')
plt.close(fig)
print(f'  Master figure saved: {os.path.getsize(master_png)//1024} KB')

# ─── CHINESE PDF REPORT ──────────────────────────
print('Building PDF...')
pdf_path = os.path.join(OUT, 'Master_Figure_Legends.pdf')
pp = PdfPages(pdf_path)

# Cover
fc, ac = plt.subplots(figsize=(10, 13)); ac.set_facecolor('white')
ac.set_xlim(0,10); ac.set_ylim(0,13); ac.axis('off')
ac.text(5, 11, 'Multi-Panel Master Figure (A-E)\n多组学整合主板图', ha='center', fontproperties=F18)
ac.text(5, 9, 'Metabolite-Target Discovery + TF Enrichment + Regulatory Networks\n代谢物靶点发现 + TF富集 + 调控网络', ha='center', fontproperties=F12)
ac.text(5, 7.5, '22 Rat Uterine Metabolites | 4 Databases | 66 ChIP-seq TFs | 408 UniProt IDs\n大鼠子宫代谢物 | 4个公共数据库 | 66个ChIP-seq验证TF | 408个UniProt蛋白', ha='center', fontproperties=F10)
ac.text(5, 6, 'SCI Tier-2 Level Figure Legends / SCI 2区标准图注', ha='center', fontproperties=F10)
pp.savefig(fc); plt.close(fc)

# ─── LEGENDS ───
legends = [
    ('A',
     'Sankey Diagram: Metabolite-Database-UniProt Target Flow\n桑基图：代谢物-数据库-靶点流向图',
     'This Sankey diagram illustrates the multi-database target discovery workflow. Left stream nodes represent 22 metabolites; middle nodes represent four public databases (ChEMBL, PubChem BioAssay, KEGG, BindingDB); right nodes represent 30 most frequently linked UniProt target proteins. The width of each flow line is proportional to the number of unique metabolite-target pairs passing through that database. A total of 618 unique metabolite-database-target links were resolved, with ChEMBL contributing the largest share. This visualization demonstrates the multi-database cross-validation strategy: targets identified by multiple databases (shown as wide, converging flow lines) carry the highest confidence for downstream functional validation.',
     '本桑基图展示多数据库靶点发现的工作流程。左列流节点为22个代谢物；中间节点为四个公共数据库(ChEMBL、PubChem BioAssay、KEGG、BindingDB)；右列节点为出现频次最高的30个UniProt靶点蛋白。每条流线的宽度与该路径的唯一代谢物-靶点对数成正比。共计解析618条唯一代谢物-数据库-靶点链接,其中ChEMBL贡献最大份额。该可视化展示了多数据库交叉验证策略：被多个数据库同时鉴定的靶点(表现为宽的汇聚流线)具有最高的下游功能验证可信度。'),

    ('B',
     'Ridge Plot: P-value Distribution across TF Enrichment Databases\n山脊图：TF富集数据库的P值分布',
     'Ridge (density histogram) plots showing the distribution of -log10(P) values for transcription factor enrichment across four databases. X-axis: -log10(P value), where larger values indicate stronger enrichment significance. Each sub-panel represents one database with a normalized density histogram. Dashed vertical lines mark the median -log10(P). ChEA_2022 exhibits the highest median -log10(P), indicating the strongest overall enrichment signal among the four databases. TRRUST (literature-curated) shows intermediate signal strength. ARCHS4 (co-expression) and ENCODE display narrower distributions with fewer total entries.',
     '山脊图(密度直方图)展示四个数据库中转录因子富集的-log10(P)值分布。横轴：-log10(P值),数值越大富集显著性越强。每个子图代表一个数据库,使用归一化密度直方图。竖虚线标记中位数。ChEA_2022具有最高的-log10(P)中位数,表明在四个数据库中整体富集信号最强。TRRUST(文献curated)显示中等信号强度。ARCHS4(共表达)和ENCODE分布较窄,总条目数较少。'),

    ('C',
     'Polar Bar Chart: Top 30 TF Circular Ranking\n极坐标柱状图：Top 30转录因子环形排名',
     'Circular bar plot in polar coordinates ranking the top 30 transcription factors by enrichment significance (-log10(P)). Each bar represents one TF, arranged clockwise. Radial length is proportional to -log10(P). Colors denote the primary enrichment database (red = ChEA, teal = TRRUST, green = ARCHS4, navy = ENCODE). TF gene symbols are annotated at each bar tip. ChEA-derived TFs (red bars) dominate the top ranks, consistent with its largest database size and most comprehensive ChIP-seq evidence base.',
     '极坐标系下的环形柱状图,按富集显著性(-log10(P))排名前30个转录因子。每根柱代表一个TF,顺时针排列。径向长度与-log10(P)成正比。颜色表示主要富集来源数据库(红=ChEA,青=TRRUST,绿=ARCHS4,深蓝=ENCODE)。柱顶标注TF基因符号。ChEA来源的TF(红色柱)占据排名前列,与其最大的数据库规模和最全面的ChIP-seq证据基础一致。'),

    ('D',
     'Radial Tree: All 5 Metabolites Global Regulatory Network\n径向三环树：全部5个代谢物全局调控网络',
     'Comprehensive radial tree integrating all five metabolites with complete enzyme-TF regulatory chains: Leukotriene A4 (red), Leukotriene B4 (blue), Epinephrine (green-1), beta-Alanine (green-2), and Pimelic acid (purple). Inner ring: 5 metabolites. Middle ring: 18 enzyme genes. Outer ring: 47 transcription factors. Node shapes: circle = metabolite, square = enzyme, triangle = TF. This global view reveals four relatively independent regulatory modules: the leukotriene cluster (LTA4+LTB4, partially overlapping), the catecholamine module (Epinephrine), the GABA/oxidative stress module (beta-Alanine), and the microbiome-host module (Pimelic acid). All five metabolites are interconnected through the uterine bleeding (AUB) pathological framework.',
     '综合径向树整合全部5个具有完整酶-TF调控链的代谢物：白三烯A4(红)、白三烯B4(蓝)、肾上腺素(绿1)、beta-丙氨酸(绿2)和庚二酸(紫)。内环：5个代谢物。中环：18个酶基因。外环：47个转录因子。节点形状：圆形=代谢物,方形=酶,三角=转录因子。此全局视图揭示四个相对独立的调控模块：白三烯簇(LTA4+LTB4,部分重叠)、儿茶酚胺模块(Epinephrine)、GABA/氧化应激模块(beta-Alanine)和菌群-宿主模块(Pimelic acid)。所有五个代谢物通过异常子宫出血(AUB)病理框架相互关联。'),

    ('E',
     'Radial Tree: Leukotriene A4 and Epinephrine Regulatory Networks\n径向三环树：白三烯A4和肾上腺素调控网络',
     'Hierarchical radial tree showing the metabolite-enzyme-TF regulatory relationship for Leukotriene A4 (LTA4, red sector) and Epinephrine (EPI, blue sector). Inner ring: 2 metabolites. Middle ring: enzyme genes (squares). Outer ring: ChIP-seq validated transcription factors (triangles). Links from metabolite to enzymes indicate biosynthetic or degradative enzymes annotated by KEGG. Links from enzymes to TFs indicate ChIP-seq evidence of TF binding at enzyme gene promoters (ENCODE/ChEA/TRRUST databases). LTA4 connects to 13 TFs through 3 enzymes (ALOX5/LTA4H/LTC4S). EPI connects to 8 TFs through 4 enzymes (MAOA/COMT/DBH/PNMT).',
     '层级径向树展示白三烯A4(LTA4,红色扇区)和肾上腺素(EPI,蓝色扇区)的代谢物-酶-转录因子调控关系。内环：2个代谢物。中环：酶基因(方框)。外环：ChIP-seq验证的转录因子(三角)。从代谢物到酶的连线表示KEGG注释的生物合成或降解酶。从酶到TF的连线表示在酶基因启动子区域有ChIP-seq结合证据(ENCODE/ChEA/TRRUST数据库)。LTA4通过3个酶(ALOX5/LTA4H/LTC4S)连接至13个TF。EPI通过4个酶(MAOA/COMT/DBH/PNMT)连接至8个TF。'),
]

for lbl, title, en_body, cn_body in legends:
    # English legend page
    ft, at = plt.subplots(figsize=(10, 14)); at.set_facecolor('white')
    at.set_xlim(0,10); at.set_ylim(0,14); at.axis('off')
    at.text(0.5, 13.5, f'Panel {lbl}  |  {title}', ha='left', va='top', fontproperties=F12)
    y = 12.2
    for line in en_body.split('\n'):
        for wrapped in textwrap.wrap(line, width=110):
            if wrapped.strip():
                at.text(0.5, y, wrapped, ha='left', va='top', fontproperties=F8)
                y -= 0.26
    pp.savefig(ft); plt.close(ft)

    # Chinese legend page
    ft2, at2 = plt.subplots(figsize=(10, 14)); at2.set_facecolor('white')
    at2.set_xlim(0,10); at2.set_ylim(0,14); at2.axis('off')
    at2.text(0.5, 13.5, f'{lbl}  |  {title}', ha='left', va='top', fontproperties=F12)
    y2 = 12.2
    for line in cn_body.split('\n'):
        for wrapped in textwrap.wrap(line, width=90):
            if wrapped.strip():
                at2.text(0.5, y2, wrapped, ha='left', va='top', fontproperties=F8)
                y2 -= 0.26
    pp.savefig(ft2); plt.close(ft2)

pp.close()
print(f'  PDF saved: {os.path.getsize(pdf_path)//1024} KB')

print(f'\nDone! Output: {OUT}/')
for f in sorted(os.listdir(OUT)):
    print(f'  {f} ({os.path.getsize(os.path.join(OUT,f))//1024} KB)')
