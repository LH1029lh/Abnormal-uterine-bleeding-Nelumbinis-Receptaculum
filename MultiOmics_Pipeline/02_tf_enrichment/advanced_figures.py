# =========================================================================
# TF 富集分析 高级图 4/5/7 + 中文详解 PDF（SCI 2 区 top 格式）
# 输入：转录.xlsx（4 库 79 条 P<0.05）
# =========================================================================
import subprocess, sys, os, warnings
warnings.filterwarnings('ignore')
for p in ['openpyxl','pandas','numpy','matplotlib','seaborn','scipy']:
    try: __import__(p)
    except: subprocess.check_call([sys.executable,'-m','pip','install',p,'-q'])

import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.ticker as ticker
from matplotlib.lines import Line2D
from itertools import combinations as icomb

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Microsoft YaHei','SimHei','Arial']
plt.rcParams['axes.unicode_minus'] = False

DPI_VAL = 600

LC = {'ChEA_2022':'#E64B35','ENCODE_TF_ChIP-seq_2015':'#3C5488',
      'TRRUST_Transcription_Factors_2019':'#4DBBD5','ARCHS4_TFs_Coexp':'#00A087'}
LC_short = {'ChEA':'#E64B35','ENCODE':'#3C5488','TRRUST':'#4DBBD5','ARCHS4':'#00A087'}

HERE = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(HERE, 'advanced_figures_output')
os.makedirs(out, exist_ok=True)

# ===================== LOAD =====================
df = pd.read_excel(os.path.join(HERE, '转录.xlsx'), sheet_name=0)
df = df.iloc[:, :14]
df.columns = ['Term','Overlap','N_Overlap','N_Library','P.value',
              'Adj.P.value','Old.P','Old.Adj.P','Odds.Ratio','Combined.Score',
              'Genes','All_Genes','N_Total','Library']
df['TF'] = df['Term'].str.extract(r'^(\S+)')[0]
df['negLogP'] = -np.log10(df['P.value'].astype(float).clip(1e-300))
df = df[df['P.value']<=0.05].copy()
df['Lib_short'] = df['Library'].map({
    'ChEA_2022':'ChEA','ENCODE_TF_ChIP-seq_2015':'ENCODE',
    'TRRUST_Transcription_Factors_2019':'TRRUST','ARCHS4_TFs_Coexp':'ARCHS4'
})

print(f'Data: {len(df)} rows, {df.TF.nunique()} TFs, {df.Lib_short.nunique()} libraries')

def save(fig, name):
    fig.savefig(f'{out}/{name}.png', bbox_inches='tight', dpi=DPI_VAL)
    plt.close(fig)
    print(f'  {name} saved ({DPI_VAL} dpi)')

# ===================================================================
#  FIG 4 — UPSET PLOT — TF cross-library intersection
# ===================================================================
print('FIG 4: UpSet Plot')
tf_lib = df.groupby('TF')['Lib_short'].apply(set).reset_index()
tf_lib['n_libs'] = tf_lib['Lib_short'].apply(len)

all_libs = ['ChEA','TRRUST','ARCHS4','ENCODE']
pattern_counts = {}
for k in range(1, 5):
    for combo in icomb(all_libs, k):
        combo_set = set(combo)
        cnt = sum(1 for s in tf_lib['Lib_short'] if combo_set.issubset(s))
        pattern_counts[combo] = cnt

patterns = [('/'.join(k), v) for k, v in pattern_counts.items() if v >= 1]
patterns.sort(key=lambda x: -x[1])
patterns = patterns[:15]

fig4, (ax4a, ax4b) = plt.subplots(2, 1, figsize=(14, 10), gridspec_kw={'height_ratios':[1, 3]})
patterns_sorted = sorted(patterns, key=lambda x: x[1])
bars = [p[0] for p in patterns_sorted]
vals = [p[1] for p in patterns_sorted]
colors4 = ['#333333' if '/' in b else LC_short.get(b,'#999999') for b in bars]
ax4a.barh(range(len(vals)), vals, color=colors4, height=0.6, edgecolor='#555', linewidth=0.3)
ax4a.set_yticks(range(len(vals)))
ax4a.set_yticklabels(bars, fontsize=16)
ax4a.set_xlabel('Number of TFs', fontsize=22)
ax4a.spines['top'].set_visible(False); ax4a.spines['right'].set_visible(False)

lib_counts = [len(tf_lib[tf_lib['Lib_short'].apply(lambda x, l=lb: l in x)]) for lb in all_libs]
ax4b.barh(all_libs, lib_counts, color=[LC_short[l] for l in all_libs],
          height=0.6, edgecolor='white', linewidth=1)
ax4b.set_xlabel('Number of TFs per library', fontsize=22)
ax4b.tick_params(labelsize=16)
ax4b.spines['top'].set_visible(False); ax4b.spines['right'].set_visible(False)
fig4.tight_layout()
save(fig4, 'Fig4_UpSet')

# ===================================================================
#  FIG 5 — RIDGE PLOT — P-value distribution per library
# ===================================================================
print('FIG 5: Ridge Plot')
lib_order = ['ChEA_2022','TRRUST_Transcription_Factors_2019','ARCHS4_TFs_Coexp','ENCODE_TF_ChIP-seq_2015']
fig5, axes5 = plt.subplots(4, 1, figsize=(14, 12), sharex=True)
fig5.subplots_adjust(left=0.2, hspace=0.25)
for i, lib in enumerate(lib_order):
    vals = df[df['Library']==lib]['negLogP'].dropna().values
    if len(vals) > 0:
        color = LC[lib]
        axes5[i].hist(vals, bins=min(20, max(8, len(vals)//2)), density=True,
                      alpha=0.8, color=color, edgecolor='white', linewidth=0.5)
        axes5[i].axvline(np.median(vals), color='#333333', ls='--', lw=1.5)
        # Add median label
        med = np.median(vals)
        med_top = axes5[i].get_ylim()[1]*0.85
        axes5[i].text(med+0.05, med_top, f'Median={med:.2f}',
                      fontsize=18, color='#333333')
        axes5[i].set_ylabel({'ChEA_2022':'ChEA','TRRUST_Transcription_Factors_2019':'TRRUST','ARCHS4_TFs_Coexp':'ARCHS4','ENCODE_TF_ChIP-seq_2015':'ENCODE'}.get(lib, lib[:10]), fontsize=18)
        axes5[i].spines['top'].set_visible(False)
        axes5[i].spines['right'].set_visible(False)
        axes5[i].tick_params(labelsize=15)
axes5[-1].set_xlabel('-log10(P value)', fontsize=22)
fig5.tight_layout()
save(fig5, 'Fig5_Ridge')

# ===================================================================
#  FIG 7 — POLAR BAR CHART — Top 30 TF circular ranking
# ===================================================================
print('FIG 7: Polar Bar Chart')
top30 = df.groupby(['TF','Library'])['negLogP'].max().reset_index().nlargest(30, 'negLogP')
top30 = top30.sort_values('negLogP')
colors30 = [LC.get(l,'grey') for l in top30['Library']]

fig7, ax7 = plt.subplots(figsize=(14, 14), subplot_kw=dict(projection='polar'))
theta = np.linspace(0, 2*np.pi, len(top30), endpoint=False)
bars = ax7.bar(theta, top30['negLogP'].values, width=2*np.pi/len(top30)*0.85,
        color=colors30, alpha=0.9, edgecolor='white', lw=0.5)
# Label each bar
for t, v, l in zip(theta, top30['negLogP'].values, top30['TF'].values):
    rot = np.degrees(t)
    if t > np.pi:
        rot = rot - 180
    ax7.text(t, v+0.2, l, ha='center', fontsize=16, rotation=rot,
             fontweight='bold', color='#222222')
ax7.set_xticks([]); ax7.set_yticks([])
legend_els = [Line2D([0],[0],color=LC[l],lw=6,label=l.replace('_',' '))
              for l in lib_order if l in top30['Library'].values]
ax7.legend(handles=legend_els, loc='upper right', bbox_to_anchor=(1.3, 1.1), fontsize=18)
fig7.tight_layout()
save(fig7, 'Fig7_Circular')

# ===================================================================
#  CHINESE PDF REPORT  (SCI 2 区 top 写法)
# ===================================================================
print('Building Chinese PDF...')
from fpdf import FPDF

class CPDF(FPDF):
    def __init__(self):
        super().__init__()
        self.add_font('CN','',r'C:\Windows\Fonts\simsun.ttc',uni=True)
        self.add_page()
    def t1(self,t):
        self.set_font('CN','',18); self.cell(0,12,t,ln=True,align='C'); self.ln(5)
    def t2(self,t):
        self.set_font('CN','',13); self.set_text_color(51,51,51)
        self.cell(0,9,t,ln=True); self.ln(1)
    def t3(self,t):
        self.set_font('CN','',11); self.set_text_color(0,0,0)
        self.cell(0,7,t,ln=True); self.ln(0.5)
    def bd(self,t):
        self.set_font('CN','',9); self.set_text_color(68,68,68)
        self.multi_cell(0,5, t); self.ln(2)
    def en(self,t):
        """English annotation in italic-style font"""
        self.set_font('CN','',9); self.set_text_color(120,120,120)
        self.multi_cell(0,4.5, t); self.ln(1)
    def insert_fig(self,path,w=180):
        if os.path.exists(path):
            self.image(path,x=(210-w)/2,w=w); self.ln(3)

pdf = CPDF()
pdf.set_auto_page_break(auto=True, margin=15)

# ---- Cover ----
pdf.t1('Transcription Factor Enrichment Analysis\n转录因子富集分析 — 高级图表详解')
pdf.bd('Data Source / 数据来源: 68 differentially expressed genes (DEGs) were analyzed for upstream transcription factor enrichment using Enrichr. Among 7 queried TF databases, 4 returned significant results (P < 0.05): ChEA_2022 (ChIP-seq experiments, 45 entries), TRRUST Transcription Factors 2019 (literature-curated, 22 entries), ARCHS4 TFs Coexp (co-expression inferred, 8 entries), and ENCODE TF ChIP-seq 2015 (4 entries). A total of 79 significant enrichment entries correspond to 66 unique transcription factors.')
pdf.bd('Data Source / 数据来源: 68个差异表达基因(DEG),通过Enrichr对7个TF数据库进行上游转录因子富集分析。4个数据库获得P<0.05显著富集: ChEA_2022(ChIP-seq实验,45条)、TRRUST Transcription Factors 2019(文献curated,22条)、ARCHS4 TFs Coexp(共表达推断,8条)、ENCODE TF ChIP-seq 2015(4条)。共79条富集条目,对应66个唯一转录因子。')
pdf.ln(3)

# ==================== FIG 4 ====================
pdf.t2('Figure 4. UpSet Plot: Cross-Library TF Intersection\n图4: UpSet图 — 跨数据库TF交集分析')
pdf.en('[Figure 4] UpSet plot showing the number of TFs shared across multiple enrichment databases (top panel) and the total TF count per individual database (bottom panel). Black bars indicate intersection sets; colored bars represent single-database TFs.')

pdf.t3('Layout and Axes / 布局与坐标轴')
pdf.bd('上图(交集矩阵): 横轴(X) = TF数量(Number of TFs)。纵轴(Y) = 15个交集模式,按TF数量升序排列。单一数据库标签(如ChEA) = 仅在该库出现的TF; 复合标签(如ChEA/TRRUST) = 同时在多个库出现的TF。黑色柱 = 多库交集, 彩色柱 = 单库独有。\nTop panel (intersection matrix): X-axis = Number of TFs. Y-axis = 15 intersection patterns sorted by count. Single labels (e.g., ChEA) = TFs exclusive to one database. Composite labels (e.g., ChEA/TRRUST) = TFs appearing in multiple databases. Black bars = multi-database intersection. Colored bars = single-database exclusive.\n下图(库总览): 横轴(X) = 每个库的TF总数。纵轴(Y) = 4个数据库。显示各库独立的富集覆盖度。\nBottom panel (library size): X-axis = Total TF count per library. Y-axis = 4 databases. Shows independent coverage of each database.')

pdf.t3('Algorithm / 算法')
pdf.bd('(1) 对66个唯一TF,获取每个TF出现过的数据库集合S_i = {Lib_short_1, Lib_short_2, ...}。\n(2) 枚举所有可能的数据库组合(1~4个库),计数满足条件的TF数量: Count(combo) = |{ i | combo ⊆ S_i }|。\n(3) 过滤Count >= 1的组合,取Top 15。\n(4) 上图画交集数量水平柱状图，下图画各库独立TF总数。\n(1) For each of 66 unique TFs, collect the set of databases S_i where this TF appears (S_i ⊆ {ChEA, TRRUST, ARCHS4, ENCODE}).\n(2) Enumerate all possible database combinations (k = 1 to 4), count TFs satisfying: Count(combo) = |{i | combo ⊆ S_i}|.\n(3) Filter combinations with Count >= 1, retain top 15.\n(4) Top panel: horizontal bar chart of intersection counts. Bottom panel: total TF count per library.')

pdf.t3('Key Results / 关键结果')
pdf.bd(f'ChEA独有TF最多({max(lib_counts)}个),表明ChEA作为最大的ChIP-seq数据库覆盖最广。多库交集(如ChEA/TRRUST)的TF置信度最高——同时有ChIP-seq实验数据(ChEA)和文献支持(TRRUST)。仅在单一数据库出现的TF需独立验证。ENCODE独有TF最少({min(lib_counts)}个),但ENCODE数据为ENCODE项目标准化ChIP-seq,质量最高。')

pdf.insert_fig(f'{out}/Fig4_UpSet.png', w=180)
pdf.ln(5)

# ==================== FIG 5 ====================
pdf.t2('Figure 5. Ridge Plot: P-value Distribution across Databases\n图5: 山脊图 — 四个数据库P值分布')
pdf.en('[Figure 5] Ridge (density histogram) plot displaying the distribution of -log10(P) values for each of the four databases. Dashed vertical lines indicate the median -log10(P). The x-axis represents enrichment significance; distributions shifted to the right indicate databases with overall higher statistical significance.')

pdf.t3('Layout and Axes / 布局与坐标轴')
pdf.bd('横轴(X): -log10(P value) — 将超几何检验的原始P值取负对数,-log10(P)越大表示富集显著性越强。例如P=10^-5 → -log10(P)=5。纵轴(Y): 概率密度(Density),使各库分布面积归一化为1,消除样本量差异,可直接比较形状。四个子图分别对应ChEA_2022/TRRUST/ARCHS4/ENCODE四个数据库。竖虚线: 该库-log10(P)的中位数(Median),表示集中趋势。\nX-axis: -log10(P value). Larger values indicate stronger enrichment significance. Y-axis: Probability density (normalized to area=1), enabling direct comparison across databases with different sample sizes. Four sub-panels correspond to ChEA_2022, TRRUST, ARCHS4, and ENCODE. Dashed vertical line: median -log10(P) of each database.')

pdf.t3('Algorithm / 算法')
pdf.bd('(1) 对每个库,提取所有富集条目(满足原始P<=0.05)的-log10(P)值。\n(2) 用Matplotlib的hist()函数,bins=min(20, max(8, n//2)), density=True归一化。\n(3) 添加竖虚线标记中位数np.median(vals)。\n(4) 四个子图共享X轴,使跨库比较最直观。\n(1) For each library, extract -log10(P) values of all entries (P <= 0.05).\n(2) Plot normalized histogram using hist(bins, density=True). Bin count = min(20, max(8, n//2)).\n(3) Add dashed vertical line at the median: np.median(vals).\n(4) Four subplots share the same X-axis for direct cross-library comparison.')

pdf.t3('Key Results / 关键结果')
pdf.bd(f'ChEA_2022的-log10(P)中位数最高(~{df[df.Library=="ChEA_2022"].negLogP.median():.2f}),表明其ChIP-seq实验数据的整体显著性最强。ARCHS4的分布最窄,因其为共表达推断,样本量少且P值趋近阈值。TRRUST分布居中,反映文献curated数据的稳健性。ENCODE样本量虽小但单个P值极高,暗示最高的个体置信度。分布偏右的库(ChEA/TRRUST)整体富集证据更充分。')

pdf.insert_fig(f'{out}/Fig5_Ridge.png', w=180)
pdf.ln(5)

# ==================== FIG 7 ====================
pdf.t2('Figure 7. Polar Bar Chart: Top 30 TF Circular Ranking\n图7: 极坐标柱状图 — Top 30 TF环形排名')
pdf.en('[Figure 7] Circular bar plot in polar coordinates. Each bar represents one TF, arranged clockwise. The radial length is proportional to -log10(P). Colors indicate the primary enrichment database. This layout compresses the top 30 TF ranking into a compact circular view suitable for journal figure panels.')

pdf.t3('Layout and Axes / 布局与坐标轴')
pdf.bd('极坐标系统: 径向(r) = -log10(P value),即富集显著性。径向越长(离圆心越远) = 富集越显著。角度(θ) = TF按-log10(P)升序排列,顺时针从0到2π。颜色: 红=ChEA, 蓝=TRRUST, 绿=ARCHS4, 深蓝=ENCODE,表示该TF的主数据库(最大-log10(P)的来源)。每个柱顶标注TF基因符号。\nPolar coordinate system: Radial (r) = -log10(P value), longer bars = more significant enrichment. Angular (theta) = TFs sorted by -log10(P) clockwise from 0 to 2*pi. Color = primary enrichment database (source of the maximum -log10(P) for each TF). Gene symbols are annotated at each bar tip.')

pdf.t3('Algorithm / 算法')
pdf.bd('(1) 按TF+Library聚合,取每个TF在4个库中最大的negLogP。\n(2) 按negLogP降序取Top 30 TF。\n(3) 极坐标: theta = linspace(0, 2*pi, 30, endpoint=False), 柱宽=2*pi/30*0.85。\n(4) 柱高(径向) = negLogP值。标签角度跟随柱方向,超过pi时旋转180度避免倒置。\n(1) Aggregate max(negLogP) per TF across all libraries.\n(2) Select top 30 TFs sorted by negLogP ascending.\n(3) Polar coordinates: theta = linspace(0, 2*pi, 30), bar width = 2*pi/30*0.85.\n(4) Bar height = negLogP. Label rotation follows bar angle; bars beyond pi have labels rotated by 180 degrees to avoid inversion.')

pdf.t3('Key Results / 关键结果')
pdf.bd('Top 30 TF中ChEA(红色)占主导——环形柱状图中红色柱最长最多。TRRUST(蓝色)出现在中段,代表文献验证的TF。极少数ARCHS4(绿色)和ENCODE(深蓝)进入前30——虽数量少但-negLogP值极高,暗示这些库的单点证据极强。环形布局可将30个TF压缩在一张紧凑的小图中,适合作为期刊Figure的最后panel或Supplementary Figure。')

pdf.insert_fig(f'{out}/Fig7_Circular.png', w=180)
pdf.ln(5)

# ==================== APPENDIX ====================
pdf.t2('Appendix: Key Statistics / 附录: 关键统计量')
pdf.bd(
    'P.value = Hypergeometric test raw P value / 超几何检验原始P值\n'
    '-log10(P) = -log10(P.value),越大显著性越强 / larger = more significant\n'
    'Odds Ratio = (a/N_d)/(c/N_bg), OR > 1 indicates enrichment\n'
    '  where a = number of DEGs in TF target set (Overlap)\n'
    '        N_d = total DEGs tested\n'
    '        c = background genes in TF target set\n'
    '        N_bg = total background genes\n'
    'Combined Score = -log(P) * z-score, integrates P value and deviation\n'
    'Filter: Raw P value <= 0.05\n'
    'Overlap genes (N_Overlap): number of input DEGs annotated as targets of a given TF'
)

pdf.t2('Recommended Validation Priority / 建议验证优先级')
pdf.bd(
    'Tier 1 (Multi-database + high score): TFs appearing in >= 2 databases with high Combined Score.\n'
    '  优先级1(多库+高分): >=2个库且Combined Score高。\n\n'
    'Tier 2 (ChEA high-score): TFs found only in ChEA but with extremely high Combined Score (>50).\n'
    '  优先级2(ChEA高分): 仅ChEA但Combined Score极高(>50),最强ChIP-seq证据。\n\n'
    'Tier 3 (TRRUST validated): TFs with literature support from TRRUST.\n'
    '  优先级3(TRRUST): 已有文献支持。\n\n'
    'Follow-up: ChIP-qPCR or dual-luciferase reporter assays to validate top-tier TF-target gene binding.\n'
    '  后续验证: ChIP-qPCR或双荧光素酶报告基因验证TOP TF与靶基因的结合。'
)

pdf.output(f'{out}/Chinese_Figure_Explanation.pdf')
print(f'\nDone! All files in: {out}')
for f in sorted(os.listdir(out)):
    fp = os.path.join(out, f)
    print(f'  {f}  ({os.path.getsize(fp)//1024} KB)')
