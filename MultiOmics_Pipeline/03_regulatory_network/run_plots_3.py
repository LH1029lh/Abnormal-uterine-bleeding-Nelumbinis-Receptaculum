# -*- coding: utf-8 -*-
"""Radial Tree: 5 metabolites in one figure"""
import os, re, math, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D

THIS = os.path.dirname(os.path.abspath(__file__))
DESK = os.path.dirname(os.path.dirname(THIS))   # go up 2 levels: 三层 -> 李：标准流程 -> Desktop
OUT_DIR = DESK   # save directly to 三层/
SRC = os.path.join(DESK, '李老师', '代谢物_TF酶对应关系_按相关度排序.xlsx')

FONT_PATH = r'C:\Windows\Fonts\msyh.ttc'
F5 = FontProperties(fname=FONT_PATH, size=10)
F6 = FontProperties(fname=FONT_PATH, size=12)
F7 = FontProperties(fname=FONT_PATH, size=14)
F8 = FontProperties(fname=FONT_PATH, size=16)
F9 = FontProperties(fname=FONT_PATH, size=18)
F10 = FontProperties(fname=FONT_PATH, size=20)
plt.rcParams['axes.unicode_minus'] = False

df = pd.read_excel(SRC, sheet_name='有TF-酶链（5个）')

PREFIXES = ['Leukotriene A4','Leukotriene B4','Epinephrine','beta-Alanine','Pimelic acid']
MET_CLR = ['#C62828','#0D47A1','#2E7D32','#F9A825','#6A1B9A']  # LTA4(red),LTB4(blue),EPI(green),beta-Ala(green),Pimelic(purple)
ENZ_CLR = ['#C62828','#0D47A1','#2E7D32','#F9A825','#6A1B9A']  # enzyme color = metabolite color (unified)

# Parse all 5 metabolites
metabolites = []
for prefix in PREFIXES:
    for _, r in df.iterrows():
        name = r['代谢物'].strip()
        if name.startswith(prefix):
            def parse_genes(text, pattern):
                genes = []
                for line in str(text).replace('\r','').split('\n'):
                    m = re.match(pattern, line.strip())
                    if m:
                        g = m.group(1).strip()
                        if g and g not in ('-','','—'): genes.append(g)
                # Also catch extra TF names from [新增] or [保留] lines
                if 'regulation' not in str(text):
                    extras = re.findall(r'[A-Z][A-Z0-9]{1,11}', str(text))
                    for ex in extras:
                        if ex not in genes and ex not in ('ChIP','seq','TF','基于','旧表保留','新增','NO','YES','Leukotriene','Epinephrine'):
                            if re.match(r'^[A-Z][A-Z0-9]+$', ex) and 2<=len(ex)<=12:
                                genes.append(ex)
                return list(dict.fromkeys(genes))
            enz_genes = parse_genes(r['KEGG酶'], r'^[①②③④⑤⑥⑦⑧⑨⑩]\s*(\S+)\s*[-—]')
            tf_genes = parse_genes(r['调控TF'], r'^[①②③④⑤⑥⑦⑧⑨⑩⑪⑫⑬⑭⑮⑯⑰⑱⑲⑳]\s*([A-Z0-9]+)')
            name_clean = re.sub(r'[（(][^)）]*[)）]', '', name).strip()
            if enz_genes and tf_genes:
                metabolites.append((name_clean, enz_genes, tf_genes, prefix))
                print(f'{name[:30]:30s} enz={len(enz_genes)} tfs={len(tf_genes)}')
            break

n_met = len(metabolites)
print(f'\nTotal: {n_met} metabolites')

# --- PLOT ---
fig, ax = plt.subplots(figsize=(24, 24))
ax.set_facecolor('#FAFAFA')
ax.set_xlim(-18, 18); ax.set_ylim(-18, 18); ax.set_aspect('equal'); ax.axis('off')

met_ang = np.linspace(0, 2*np.pi, n_met, endpoint=False)
sector = 2*np.pi / n_met
R_met, R_enz, R_tf = 2.5, 7, 11.5

tf_colors_list = [plt.cm.tab10(i/10) for i in range(50)]

# Draw metabolite nodes + names
for i, (name, _, _, prefix) in enumerate(metabolites):
    a = met_ang[i]
    x, y = R_met*math.cos(a), R_met*math.sin(a)
    ax.scatter(x, y, s=400, c=MET_CLR[i], edgecolors='#333', linewidth=1.5, zorder=30, marker='o')
    # Label outside outermost ring
    lr = 15.5
    lx, ly = lr*math.cos(a+0.05), lr*math.sin(a+0.05)
    ax.text(lx, ly, name[:18], fontproperties=F9, ha='center', va='center', weight='bold', zorder=50,
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.9, edgecolor='none'))

# Enzyme nodes on mid ring
ez_pos_all = {}
ez_name_to_color = {}
for i, (name, enz_genes, _, prefix) in enumerate(metabolites):
    b_a = met_ang[i]
    for ei, eg in enumerate(enz_genes):
        a = b_a - sector*0.4 + sector*0.8*(ei+0.5)/max(len(enz_genes),1)
        x, y = R_enz*math.cos(a), R_enz*math.sin(a)
        ez_pos_all[(prefix, eg)] = (x, y)
        ez_name_to_color[eg] = MET_CLR[i]
        ax.scatter(x, y, s=80, c=MET_CLR[i], edgecolors='#444', linewidth=0.6, zorder=25, marker='s')
        ax.text(x, y-0.5, eg, fontproperties=F5, ha='center', va='top', alpha=0.9, rotation=math.degrees(a), zorder=50,
                bbox=dict(boxstyle='round,pad=0.05', facecolor='white', alpha=0.6, edgecolor='none'))

# TF nodes on outer ring
tf_pos_all = {}
tf_name_to_clr = {}
tf_counter = 0
for i, (name, _, tf_genes, prefix) in enumerate(metabolites):
    b_a = met_ang[i]
    for ti, tg in enumerate(tf_genes):
        a = b_a - sector*0.42 + sector*0.84*(ti+0.5)/max(len(tf_genes),1)
        x, y = R_tf*math.cos(a), R_tf*math.sin(a)
        tf_pos_all[(prefix, tg)] = (x, y)
        tf_name_to_clr[tg] = tf_colors_list[tf_counter]; tf_counter += 1
        ax.scatter(x, y, s=50, c=[tf_name_to_clr[tg]], edgecolors='#444', linewidth=0.3, zorder=25, marker='^')
        lr2 = R_tf + 0.6
        rot = math.degrees(a) - 90
        ax.text(lr2*math.cos(a), lr2*math.sin(a), tg[:10], fontproperties=F6,
                ha='center', va='center', rotation=rot, alpha=0.9, zorder=50,
                bbox=dict(boxstyle='round,pad=0.05', facecolor='white', alpha=0.6, edgecolor='none'))

# Draw links: metabolite -> enzyme, enzyme -> TF
for i, (name, enz_genes, tf_genes, prefix) in enumerate(metabolites):
    mx, my = R_met*math.cos(met_ang[i]), R_met*math.sin(met_ang[i])
    for eg in enz_genes:
        if (prefix, eg) in ez_pos_all:
            ex, ey = ez_pos_all[(prefix, eg)]
            ax.plot([mx, ex], [my, ey], color=MET_CLR[i], lw=1.3, alpha=0.45, zorder=5)
    for tg in tf_genes:
        if (prefix, tg) in tf_pos_all:
            tx, ty = tf_pos_all[(prefix, tg)]
            for eg in enz_genes:
                if (prefix, eg) in ez_pos_all:
                    ex, ey = ez_pos_all[(prefix, eg)]
                    ax.plot([ex, tx], [ey, ty], color=MET_CLR[i], lw=0.7, alpha=0.3, zorder=5)

# Ring labels
for r, lbl in [(R_met,'Metabolites'),(R_enz,'Enzymes'),(R_tf,'TFs')]:
    ax.annotate(lbl, (0, r-0.5), ha='center', fontproperties=F8, alpha=0.4)

# Legend
legend_el = [
    Line2D([0],[0],marker='o',color='w',markerfacecolor='#333333',markeredgecolor='#333333',markersize=14,label='Metabolite'),
    Line2D([0],[0],marker='s',color='w',markerfacecolor='#333333',markeredgecolor='#333333',markersize=10,label='Enzyme'),
    Line2D([0],[0],marker='^',color='w',markerfacecolor='#333333',markeredgecolor='#333333',markersize=10,label='TF'),
]
ax.legend(handles=legend_el, loc='upper right', fontsize=11, framealpha=0.9, frameon=True, edgecolor='#ccc')

out_png = os.path.join(OUT_DIR, 'RadialTree_All5.png')
fig.savefig(out_png, dpi=600, bbox_inches='tight', facecolor='#FAFAFA')
plt.close(fig)
print(f'\nSaved: {out_png}')
