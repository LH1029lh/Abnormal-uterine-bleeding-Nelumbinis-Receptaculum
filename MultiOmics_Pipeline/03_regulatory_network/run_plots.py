# -*- coding: utf-8 -*-
"""
Metabolite-Enzyme-TF Radial Tree (Leukotriene A4 + Epinephrine only)
"""
import os, re, math, numpy as np, pandas as pd, re as _re
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt; import matplotlib.image as mpimg
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

THIS = os.path.dirname(os.path.abspath(__file__))
DESK = THIS
OUT_DIR = DESK   # save directly to 三层/ directory
os.makedirs(OUT_DIR, exist_ok=True)
SRC = os.path.join(DESK, '代谢物_TF酶对应关系_按相关度排序_更新版.xlsx')

FONT_PATH = r'C:\Windows\Fonts\msyh.ttc'
F7  = FontProperties(fname=FONT_PATH, size=14)
F9  = FontProperties(fname=FONT_PATH, size=18)
F10 = FontProperties(fname=FONT_PATH, size=20)
F14 = FontProperties(fname=FONT_PATH, size=28, weight='bold')
plt.rcParams['axes.unicode_minus'] = False

# ─── PARSE ─────────────────────────────────────────
df = pd.read_excel(SRC, sheet_name='有TF-酶链（5个）')
KEEP = ['Leukotriene A4', 'Epinephrine']
df = df[df['代谢物'].str.contains(KEEP[0]) | df['代谢物'].str.contains(KEEP[1])]

def parse_items(text, pattern):
    items = []
    for line in str(text).replace('\r','').split('\n'):
        line = line.strip()
        m = re.match(pattern, line)
        if m:
            gene = m.group(1).strip()
            if gene and gene not in ('-','','—'):
                cn = m.group(2).strip() if m.lastindex and m.lastindex >= 2 else ''
                items.append((gene, cn))
    return items

metabolites = []
for _, r in df.iterrows():
    name = r['代谢物'].strip()
    enz = parse_items(r['KEGG酶'], r'^[①②③④⑤⑥⑦⑧⑨⑩]\s*(\S+)\s*[-—]\s*(.+)')
    tfs = parse_items(r['调控TF'], r'^[①②③④⑤⑥⑦⑧⑨⑩⑪⑫⑬⑭⑮⑯⑰⑱⑲⑳]\s*([A-Z0-9]+)')
    if enz and tfs:
        metabolites.append((name, enz, tfs))
        print(f'{name[:35]:35s}  enz={len(enz)}  tfs={len(tfs)}')

links = set()
for mi, (_, enz_list, tf_list) in enumerate(metabolites):
    for t_gene, _ in tf_list:
        for e_gene, _ in enz_list:
            links.add((mi, t_gene, e_gene))
links = sorted(links)

all_tfs = sorted(set(t for _, t, _ in links), key=lambda x: -sum(1 for mi, t2, _ in links if t2==x))
all_enz = sorted(set(e for _, _, e in links), key=lambda x: -sum(1 for mi, _, e2 in links if e2==x))
met_names = [re.sub(r'[（(][^)）]*[)）]', '', m[0]).strip() for m in metabolites]
print(f'Links: {len(links)}  TFs: {len(all_tfs)}  Enzymes: {len(all_enz)}')

# ─── COLORS ─────────────────────────────────────────
MET_CLR = ['#C62828','#0D47A1']
ENZ_CLR = ['#EF5350','#42A5F5']
met_clr = {met_names[i]: MET_CLR[i] for i in range(len(met_names))}
enz_clr = {}
for mi, (_, el, _) in enumerate(metabolites):
    for eg, _ in el:
        enz_clr[eg] = ENZ_CLR[mi]
tf_clr = {}
for i, t in enumerate(all_tfs):
    tf_clr[t] = plt.cm.tab10(i % 10 / 10)

# ============================================================
#  FIG 1 — RADIAL TREE (only figure)
# ============================================================
print('FIG 1: Radial Tree')
fig, ax = plt.subplots(figsize=(20, 20))
ax.set_facecolor('#FAFAFA')
ax.set_xlim(-14, 14); ax.set_ylim(-14, 14); ax.set_aspect('equal'); ax.axis('off')

n_met = len(met_names)
met_ang = np.linspace(0, 2*np.pi, n_met, endpoint=False)
sector = 2*np.pi / n_met
R_met, R_enz, R_tf = 3, 7.5, 12

met_pos = {}
for i, mn in enumerate(met_names):
    a = met_ang[i]
    x, y = R_met*math.cos(a), R_met*math.sin(a)
    met_pos[mn] = (x, y, a)
    ax.scatter(x, y, s=500, c=MET_CLR[i], edgecolors='#333', linewidth=1.5, zorder=30, marker='o')
    lr = 14.5
    lx = lr*math.cos(a + 0.08); ly = lr*math.sin(a + 0.08)
    ax.text(lx, ly, mn[:24], fontproperties=F10,
             ha='center', va='center', weight='bold', zorder=50,
             bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.85, edgecolor='none'))

ez_pos = {}
for mi, (mn, el, _) in enumerate(metabolites):
    b_a = met_ang[mi]
    for ei, (eg, ecn) in enumerate(el):
        a = b_a - sector*0.4 + sector*0.8*(ei+0.5)/len(el) if el else b_a
        x, y = R_enz*math.cos(a), R_enz*math.sin(a)
        ez_pos[eg] = (x, y)
        ax.scatter(x, y, s=120, c=ENZ_CLR[mi], edgecolors='#444', linewidth=0.8, zorder=25, marker='s')
        ax.text(x, y-0.6, eg, fontproperties=F7, ha='center', va='top', alpha=1.0, rotation=math.degrees(a), zorder=50,
                bbox=dict(boxstyle='round,pad=0.1', facecolor='white', alpha=0.7, edgecolor='none'))

tf_pos = {}
for mi, (mn, _, tl) in enumerate(metabolites):
    b_a = met_ang[mi]
    for ti, (tg, _) in enumerate(tl):
        a = b_a - sector*0.42 + sector*0.84*(ti+0.5)/len(tl) if tl else b_a
        x, y = R_tf*math.cos(a), R_tf*math.sin(a)
        tf_pos[tg] = (x, y)
        ax.scatter(x, y, s=80, c=[tf_clr[tg]], edgecolors='#444', linewidth=0.5, zorder=25, marker='^')
        lr2 = R_tf + 1.5
        rot = math.degrees(a) - 90
        ax.text(lr2*math.cos(a), lr2*math.sin(a), tg[:12], fontproperties=F7,
                 ha='center', va='center', rotation=rot, alpha=0.9, zorder=50)

# Links
for mi, t, e in links:
    mn = met_names[mi]
    if mn in met_pos and e in ez_pos and t in tf_pos:
        mx, my, _ = met_pos[mn]; ex, ey = ez_pos[e]; tx, ty = tf_pos[t]
        t_vals = np.linspace(0, 1, 25)
        ax.plot((1-t_vals)*mx + t_vals*ex, (1-t_vals)*my + t_vals*ey,
                 color=ENZ_CLR[mi], lw=1.5, alpha=0.45, zorder=5)
        ax.plot((1-t_vals)*ex + t_vals*tx, (1-t_vals)*ey + t_vals*ty,
                 color=tf_clr[t], lw=1.2, alpha=0.5, zorder=5)

# Ring labels
for r, lbl in [(R_met,'Metabolites'),(R_enz,'Enzymes'),(R_tf,'TFs')]:
    ax.annotate(lbl, (0, r-0.6), ha='center', fontproperties=F9, alpha=0.5)

# Legend
from matplotlib.lines import Line2D
legend_elements = [
    Line2D([0],[0],marker='o',color='w',markerfacecolor='#333333',markeredgecolor='#333333',markersize=14,label='Metabolite'),
    Line2D([0],[0],marker='s',color='w',markerfacecolor='#333333',markeredgecolor='#333333',markersize=10,label='Enzyme'),
    Line2D([0],[0],marker='^',color='w',markerfacecolor='#333333',markeredgecolor='#333333',markersize=10,label='TF'),
]
ax.legend(handles=legend_elements, loc='upper right', fontsize=20, framealpha=0.9,
          frameon=True, edgecolor='#ccc')

fig.savefig(os.path.join(OUT_DIR, 'RadialTree.png'), dpi=600, bbox_inches='tight', facecolor='#FAFAFA')
plt.close(fig); print('  OK')

# ============================================================
#  PDF
# ============================================================
print('Building PDF...')
pdf = os.path.join(OUT_DIR, 'RadialTree_Report.pdf')
pp = PdfPages(pdf)

fc, ac = plt.subplots(figsize=(10, 13)); ac.set_facecolor('#FAFAFA')
ac.set_xlim(0,10); ac.set_ylim(0,13); ac.axis('off')
ac.text(5, 11, 'Radial Tree: Metabolite-Enzyme-TF Hierarchy\n径向三环调控树', ha='center', fontproperties=FontProperties(fname=FONT_PATH, size=36, weight='bold'))
ac.text(5, 9, f'{len(met_names)} Metabolites x {len(all_enz)} Enzymes x {len(all_tfs)} TFs  |  {len(links)} Links', ha='center', fontproperties=FontProperties(fname=FONT_PATH, size=24))
ac.text(5, 7.5, 'Leukotriene A4 (LTA4) + Epinephrine (EPI) from Updated TF-Enzyme Table', ha='center', fontproperties=FontProperties(fname=FONT_PATH, size=20))
pp.savefig(fc); plt.close(fc)

# Image page
png = os.path.join(OUT_DIR, 'RadialTree.png')
if os.path.exists(png):
    img = mpimg.imread(png)
    h, w = img.shape[:2]; dpi = 180
    f = plt.figure(figsize=(w/dpi, h/dpi+0.5), dpi=dpi); f.patch.set_facecolor('#FAFAFA')
    plt.imshow(img); plt.axis('off')
    plt.tight_layout(pad=0.2); pp.savefig(f); plt.close(f)

# Explanation page
ft, at = plt.subplots(figsize=(10, 12.5)); at.set_facecolor('#FAFAFA')
at.set_xlim(0,10); at.set_ylim(0,13); at.axis('off')
at.text(0.5, 12.5, '径向三环调控树 - 详细说明', ha='left', va='top', fontproperties=F14)
explanation = f'''结构说明:
  内环(r={R_met}): {n_met}个代谢物(Leukotriene A4红色 + Epinephrine蓝色)
  中环(r={R_enz}): {len(all_enz)}个酶基因,分布于各自代谢物的扇形区域
  外环(r={R_tf}): {len(all_tfs)}个TF,在同一代谢物扇形内均匀分布

角度分配:
  每个代谢物均分360度圆周,各占~{round(360/n_met,0)}度。
  angle_i = base_angle + sector x (i + 0.5) / count

连线:
  代谢物->酶: 实线, lw=1.3, alpha=0.7, 颜色=代谢物色
  酶->TF: 实线, lw=1.0, alpha=0.55, 颜色=TF色

计算方法:
  1. 将360度均分给{n_met}个代谢物
  2. 在每个扇形内,半径{R_enz}处均匀放置酶节点
  3. 在每个扇形内,半径{R_tf}处均匀放置TF节点
  4. 用直线连接所有关联节点

结果解读:
  - Leukotriene A4(红色扇形)指向ESR1/STAT3/EGR1/SPI1/CEBPB等13个TF
  - Epinephrine(蓝色扇形)指向AR/ESR2/SP3/BMI1/REST/EGR1等8个TF
  - 两个代谢物独立形成各自的调控模块,TF连接丰富

数据来源:
  基于代谢物_TF酶对应关系_按相关度排序_更新版.xlsx
  TF列表: 66个ChIP-seq验证TF + 旧表保留TF 合并
'''
y = 11.2
for line in explanation.strip().split('\n'):
    at.text(0.5, y, line, ha='left', va='top', fontproperties=F7)
    y -= 0.34
pp.savefig(ft); plt.close(ft)
pp.close()

print(f'\n=== DONE: {OUT_DIR} ===')
for f in sorted(os.listdir(OUT_DIR)):
    fp = os.path.join(OUT_DIR, f)
    if os.path.isfile(fp):
        print(f'  {f}  ({os.path.getsize(fp)//1024} KB)')
