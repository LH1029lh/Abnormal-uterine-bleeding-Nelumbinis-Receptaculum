"""KEGG: 代谢物通路+酶+UniProt查询"""
import os, time, pandas as pd, requests

DESK = os.environ['USERPROFILE'] + r'\Desktop'
SRC = DESK + r'\SMILES.xlsx'
df = pd.read_excel(SRC, sheet_name='代谢物SMILES')
print(f'Loaded {len(df)} metabolites')

pw_rows, ez_rows = [], []

for i, row in df.iterrows():
    name = row['Name']
    print(f'[{i+1}/{len(df)}] {name}')
    try:
        q = requests.utils.quote(name)
        r = requests.get(f'https://rest.kegg.jp/find/compound/{q}', timeout=15)
        lines = r.text.strip().split('\n')
        if not lines or lines[0] == '':
            print('  No KEGG match'); continue
        kegg_id = lines[0].split('\t')[0]
        print(f'  KEGG: {kegg_id}')

        # Pathways
        r2 = requests.get(f'https://rest.kegg.jp/link/pathway/{kegg_id}', timeout=15)
        for line in r2.text.strip().split('\n'):
            if '\t' in line:
                pid = line.split('\t')[1]
                r3 = requests.get(f'https://rest.kegg.jp/get/{pid}', timeout=15).text
                pname = r3.split('\n')[0].split(';')[0].replace('NAME', '').strip()
                pw_rows.append({'Metabolite': name, 'KEGG_Compound': kegg_id, 'Pathway_ID': pid, 'Pathway_Name': pname})
        print(f'  Pathways: {len(pw_rows)}')

        # Enzymes
        r4 = requests.get(f'https://rest.kegg.jp/link/enzyme/{kegg_id}', timeout=15)
        ecs = []
        for line in r4.text.strip().split('\n'):
            if '\t' in line:
                ec = line.split('\t')[1]
                ec_clean = ec.replace('ec:', '')
                ecs.append(ec_clean)

                # UniProt for EC
                up = ''
                try:
                    r5 = requests.get(f'https://rest.uniprot.org/uniprotkb/search?query=(ec:{ec_clean})&size=10', timeout=15).json()
                    up = ';'.join([x['primaryAccession'] for x in r5.get('results', []) if 'primaryAccession' in x])
                except: pass

                r6 = requests.get(f'https://rest.kegg.jp/get/{ec}', timeout=15).text
                ename = ''
                for ln in r6.split('\n'):
                    if ln.startswith('NAME'):
                        ename = ln.replace('NAME', '').strip()[:80]
                        break
                ez_rows.append({'Metabolite': name, 'KEGG_Compound': kegg_id, 'EC_Number': ec, 'Enzyme_Name': ename, 'UniProt': up})
        print(f'  Enzymes: {len(ecs)}')

    except Exception as e:
        print(f'  FAIL: {e}')
    time.sleep(0.3)

if pw_rows:
    pd.DataFrame(pw_rows).to_excel(DESK + r'\KEGG_Pathways.xlsx', index=False)
if ez_rows:
    ez = pd.DataFrame(ez_rows)
    ez.to_excel(DESK + r'\KEGG_Enzymes.xlsx', index=False)
    ez_up = ez[ez['UniProt'] != '']
    ez_up.to_excel(DESK + r'\KEGG_UniProt.xlsx', index=False)
    print(f'\nKEGG Enzymes: {len(ez)} total | {len(ez_up)} with UniProt')
print('DONE')
