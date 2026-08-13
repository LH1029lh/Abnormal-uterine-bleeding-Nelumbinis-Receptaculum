"""PubChem: 代谢物SMILES查询"""
import os, time, pandas as pd, requests

DESK = os.environ['USERPROFILE'] + r'\Desktop'
SRC = DESK + r'\SMILES.xlsx'
df = pd.read_excel(SRC, sheet_name='代谢物SMILES')
print(f'Loaded {len(df)} metabolites')

results = []
for i, row in df.iterrows():
    name = row['Name']
    print(f'[{i+1}/{len(df)}] {name}...', end=' ')
    try:
        q = requests.utils.quote(name)
        r = requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/cids/TXT', timeout=15)
        cid = r.text.strip()
        if not cid:
            print('NOT FOUND')
            continue
        r2 = requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IsomericSMILES,MolecularFormula,MolecularWeight/CSV', timeout=15)
        csv = r2.text.strip().split('\n')
        if len(csv) >= 2:
            _, smiles, formula, mw = csv[1].replace('"','').split(',')
        else:
            smiles, formula, mw = '', '', ''
        results.append({'Name': name, 'CID': cid, 'SMILES': smiles, 'MolecularFormula': formula, 'MolecularWeight': mw})
        print(f'CID={cid} {smiles}')
    except Exception as e:
        print(f'FAIL: {e}')
    time.sleep(0.3)

pd.DataFrame(results).to_excel(DESK + r'\PubChem_SMILES.xlsx', index=False)
print(f'\nSaved {len(results)} rows')
