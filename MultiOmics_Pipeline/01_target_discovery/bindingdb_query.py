"""BindingDB: 代谢物靶点+UniProt查询"""
import os, time, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor, as_completed

DESK = os.environ['USERPROFILE'] + r'\Desktop'
SRC = DESK + r'\SMILES.xlsx'
df = pd.read_excel(SRC, sheet_name='代谢物SMILES')

all_bd = []
for i, row in df.iterrows():
    name = row['Name']; smiles = row['SMILES']
    if pd.isna(smiles) or smiles == 'NOT FOUND': continue
    print(f'[{i+1}/{len(df)}] {name}')
    try:
        es = requests.utils.quote(smiles)
        r = requests.get(f'https://bindingdb.org/rest/getTargetByCompound?smiles={es}&cutoff=0.85&response=application/json&max_items=100', timeout=60).json()
        aff = r.get('getLindsByUniprotResponse', {}).get('bdb', {}).get('affinities', [])
        if not aff:
            print(f'  No data'); continue
        seen = set()
        for a in aff:
            tn = a.get('bdb.target', ''); sp = a.get('bdb.species', '')
            at = a.get('bdb.affinity_type', ''); av = str(a.get('bdb.affinity', '')).strip()
            if not tn: continue
            dk = (tn, sp, at)
            if dk in seen: continue
            seen.add(dk)
            all_bd.append({'Metabolite': name, 'Target': tn, 'Species': sp, 'Affinity_Type': at, 'Affinity_Value': av})
        print(f'  {len(seen)} entries')
    except Exception as e:
        print(f'  FAIL: {e}')
    time.sleep(0.5)

bd = pd.DataFrame(all_bd)
print(f'\nBindingDB: {len(bd)} entries -> looking up UniProt...')

targets = list(set(bd['Target'].dropna()))
def lookup_chembl(t):
    try:
        q = requests.utils.quote(t)
        r = requests.get(f'https://www.ebi.ac.uk/chembl/api/data/target/search.json?q={q}&limit=1&target_components=1', timeout=12).json()
        if r.get('targets'):
            return t, ';'.join(c['accession'] for c in r['targets'][0].get('target_components', []) if c.get('component_type') == 'PROTEIN')
    except: pass
    return t, ''

cache = {}
done = 0
with ThreadPoolExecutor(max_workers=12) as ex:
    futures = {ex.submit(lookup_chembl, t): t for t in targets}
    for f in as_completed(futures):
        t, up = f.result()
        cache[t] = up
        done += 1
        if done % 30 == 0: print(f'  {done}/{len(targets)}')

bd['UniProt'] = bd['Target'].map(cache).fillna('')
bd.to_excel(DESK + r'\BindingDB_Targets.xlsx', index=False)
bd_up = bd[bd['UniProt'] != '']
bd_up.to_excel(DESK + r'\BindingDB_UniProt.xlsx', index=False)
print(f'Saved: {len(bd)} total | {len(bd_up)} with UniProt')
print('DONE')
