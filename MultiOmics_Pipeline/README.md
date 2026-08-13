# MultiOmics Pipeline: Metabolite-Target-Enzyme-TF Integration

多组学整合分析流程：大鼠子宫代谢组 + 转录组 → 代谢物靶点发现 → TF富集 → 调控网络 → 主板图

## Project Structure / 项目结构

```
MultiOmics_Pipeline/
├── 01_target_discovery/          # 代谢物 → 靶点蛋白 (4 数据库)
│   ├── pubchem_query.py          # PubChem BioAssay 查询
│   ├── chembl_query.py           # ChEMBL 靶点查询
│   ├── kegg_query.py             # KEGG 酶/通路查询
│   ├── bindingdb_query.py        # BindingDB 结合亲和力查询
│   └── plot_report.py            # 桑基图 + 柱状图 + PDF 报告
│
├── 02_tf_enrichment/             # 差异基因 → 上游转录因子富集
│   └── advanced_figures.py       # UpSet / 山脊图 / 极坐标图 + PDF
│
├── 03_regulatory_network/        # 代谢物-酶-TF 调控网络
│   ├── build_enzyme_tf_report.py # 从酶→TF 调控链构建报告
│   ├── run_plots.py              # 径向树 (2代谢物: LTA4 + Epinephrine)
│   ├── run_plots_3.py            # 径向树 (5代谢物 合并)
│   └── run_single_metabolites.py # 径向树 (3代谢物 单独)
│
├── 04_master_figure/             # 主板图拼接 + SCI 2 区图注 PDF
│   └── master_figure.py          # 5 面板 (A-E) 拼接
│
├── data/                         # 输入数据 (自行放置)
├── requirements.txt
└── README.md
```

## Data Sources / 数据来源

| Database | Type | URL |
|----------|------|-----|
| ChEMBL | Experimental target binding | https://www.ebi.ac.uk/chembl/ |
| PubChem | BioAssay high-throughput | https://pubchem.ncbi.nlm.nih.gov/ |
| KEGG | Enzyme/pathway gold standard | https://www.kegg.jp/ |
| BindingDB | Binding affinity (Ki/Kd/IC50) | https://www.bindingdb.org/ |
| Enrichr | TF enrichment (ChEA/ENCODE/TRRUST/ARCHS4) | https://maayanlab.cloud/Enrichr/ |

## Key Dependencies / 主要依赖

```
pip install -r requirements.txt
```

## Input Files / 输入文件

Place the following in the `data/` folder (or adjust paths in scripts):

| File | Source | Sheets Required |
|------|--------|----------------|
| SMILES.xlsx | PubChem PUG REST API | 代谢物SMILES, ChEMBL靶点, PubChem靶点, KEGG酶, BindingDB靶点 |
| 代谢物_TF酶对应关系_按相关度排序_更新版.xlsx | build_enzyme_tf_report.py | 有TF-酶链 |
| 转录.xlsx | Enrichr download | All_Results, etc. |
| TF.xlsx | ENCODE/ChEA manual curation | Sheet1 (TF gene list) |

## Author / 作者

Generated for multi-omics manuscript preparation (SCI Tier-2 target).
