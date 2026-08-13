# -*- coding: utf-8 -*-
"""Radial Tree: Leukotriene B4 / beta-Alanine / Pimelic acid  每个代谢物单独一张图"""
import os, re, math, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D

THIS = os.path.dirname(os.path.abspath(__file__))
DESK = THIS
OUT_DIR = os.path.join(DESK, '高级图_output')
os.makedirs(OUT_DIR, exist_ok=True)
SRC = os.path.join(DESK, '代谢物_TF酶对应关系_按相关度排序_更新版.xlsx')

FONT_PATH = r'C:\Windows\Fonts\msyh.ttc'
F6 = FontProperties(fname=FONT_PATH, size=12)
F7 = FontProperties(fname=FONT_PATH, size=14)
F9 = FontProperties(fname=FONT_PATH, size=18)
F10 = FontProperties(fname=FONT_PATH, size=20)
plt.rcParams['axes.unicode_minus'] = False

df = pd.read_excel(SRC, sheet_name='有TF-酶链（5个）')
TARGETS = ['Leukotriene B4','beta-Alanine','Pimelic acid']
MCLR = {'Leukotriene B4':'#0D47A1','beta-Alanine':'#E65100','Pimelic acid':'#6A1B9A'}
ECLR = {'Leukotriene B4':'#42A5F5','beta-Alanine':'#FF9800','Pimelic acid':'#AB47BC'}

for prefix in TARGETS:
    row = None
    for _,r in df.iterrows():
        if r['代谢物'].strip().startswith(prefix):
            row = r; break
    if row is None:
        print(f'{prefix}: not found')
        continue

    def parse_genes(text, pat):
        genes = []
        for line in str(text).replace('\r','').split('\n'):
            m = re.match(pat, line.strip())
            if m:
                g = m.group(1).strip()
                if g and g not in ('-','','—'): genes.append(g)
        # also catch extra TF names
        extras = re.findall(r'[A-Z][A-Z0-9]{1,11}', str(text))
        for ex in extras:
            if ex not in genes and ex not in ('ChIP','seq','TF','基于','旧表保留','新增','NO','YES','Leukotriene','Epinephrine','beta','Pimelic'):
                if re.match(r'^[A-Z][A-Z0-9]+$', ex) and 2<=len(ex)<=12:
                    genes.append(ex)
        return list(dict.fromkeys(genes))

    enz_genes = parse_genes(row['KEGG酶'], r'^[①②③④⑤⑥⑦⑧⑨⑩]\s*(\S+)\s*[-—]')
    tf_genes = parse_genes(row['调控TF'], r'^[①②③④⑤⑥⑦⑧⑨⑩⑪⑫⑬⑭⑮⑯⑰⑱⑲⑳]\s*([A-Z0-9]+)')
    if not enz_genes or not tf_genes:
        print(f'{prefix}: enz={len(enz_genes)} tfs={len(tf_genes)} — SKIP')
        continue

    print(f'{prefix}: enz={len(enz_genes)} tfs={len(tf_genes)}')

    met_clr = MCLR[prefix]; enz_clr = ECLR[prefix]
    name = re.sub(r'[（(][^)）]*[)）]', '', row['代谢物']).strip()

    fig, ax = plt.subplots(figsize=(16,16))
    ax.set_facecolor('#FAFAFA')
    ax.set_xlim(-13,13); ax.set_ylim(-13,13); ax.set_aspect('equal'); ax.axis('off')

    R_met, R_enz, R_tf = 1, 7, 11.5
    n_enz, n_tf = len(enz_genes), len(tf_genes)

    # Metabolite at center
    ax.scatter(0, 0, s=500, c=met_clr, edgecolors='#333', linewidth=1.5, zorder=30, marker='o')
    ax.text(0, 1.2, name[:24], fontproperties=F10, ha='center', va='bottom', weight='bold', zorder=50)

    # Enzymes on mid ring
    ez_ang = np.linspace(0, 2*np.pi, n_enz, endpoint=False)
    ez_pos = {}
    for ei, eg in enumerate(enz_genes):
        a = ez_ang[ei]; x, y = R_enz*math.cos(a), R_enz*math.sin(a)
        ez_pos[eg] = (x, y)
        ax.scatter(x, y, s=120, c=enz_clr, edgecolors='#444', linewidth=0.8, zorder=25, marker='s')
        ax.text(x, y-0.7, eg, fontproperties=F7, ha='center', va='top', alpha=0.9, rotation=math.degrees(a), zorder=50)

    # TFs on outer ring
    tf_cmap = plt.cm.tab10
    tf_ang = np.linspace(0, 2*np.pi, n_tf, endpoint=False)
    tf_pos = {}
    for ti, tg in enumerate(tf_genes):
        a = tf_ang[ti]; x, y = R_tf*math.cos(a), R_tf*math.sin(a)
        tf_pos[tg] = (x, y)
        clr = tf_cmap(ti % 10 / 10)
        ax.scatter(x, y, s=80, c=[clr], edgecolors='#444', linewidth=0.5, zorder=25, marker='^')
        lr2 = R_tf + 1.5; rot = math.degrees(a) - 90
        ax.text(lr2*math.cos(a), lr2*math.sin(a), tg[:12], fontproperties=F7, ha='center', va='center', rotation=rot, alpha=0.9, zorder=50)

    # Links
    for eg in enz_genes:
        if eg in ez_pos:
            ex, ey = ez_pos[eg]
            ax.plot([0, ex], [0, ey], color=enz_clr, lw=1.5, alpha=0.4, zorder=5)
    for tg in tf_genes:
        if tg in tf_pos:
            tx, ty = tf_pos[tg]
            for eg in enz_genes:
                if eg in ez_pos:
                    ex, ey = ez_pos[eg]
                    ax.plot([ex, tx], [ey, ty], color=tf_cmap(tf_genes.index(tg) % 10 / 10), lw=0.8, alpha=0.25, zorder=5)

    # Ring labels
    for r, lbl in [(R_enz,'Enzymes'),(R_tf,'TFs')]:
        ax.annotate(lbl, (0, r-0.6), ha='center', fontproperties=F9, alpha=0.5)

    # Legend
    legend_el = [
        Line2D([0],[0],marker='o',color='w',markerfacecolor='#333333',markeredgecolor='#333333',markersize=14,label='Metabolite'),
        Line2D([0],[0],marker='s',color='w',markerfacecolor='#333333',markeredgecolor='#333333',markersize=10,label='Enzyme'),
        Line2D([0],[0],marker='^',color='w',markerfacecolor='#333333',markeredgecolor='#333333',markersize=10,label='TF'),
    ]
    ax.legend(handles=legend_el, loc='upper right', fontsize=10, framealpha=0.9, frameon=True, edgecolor='#ccc')

    safe = prefix.replace(' ','_').replace('-','_')
    out_png = os.path.join(OUT_DIR, f'RadialTree_{safe}.png')
    fig.savefig(out_png, dpi=600, bbox_inches='tight', facecolor='#FAFAFA')
    plt.close(fig)
    print(f'  Saved: {out_png}')

print(f'\nDone. Output in: {OUT_DIR}')
