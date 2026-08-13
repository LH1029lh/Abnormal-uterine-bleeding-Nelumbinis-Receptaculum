"""ChEMBL: 代谢物靶点+UniProt并行查询"""
import os, time, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor, as_completed

DESK = os.environ['USERPROFILE'] + r'\Desktop'
SRC = DESK + r'\SMILES.xlsx'
df = pd.read_excel(SRC, sheet_name='代谢物SMILES')

# Step 1: 查ChEMBL分子ID和活性数据
def get_activities(name):
    try:
        q = requests.utils.quote(name)
        r = requests.get(f'https://www.ebi.ac.uk/chembl/api/data/molecule/search?q={q}&limit=1&format=json', timeout=30).json()
        if not r.get('molecules'): return name, []
        cid = r['molecules'][0]['molecule_chembl_id']
        acts = []
        for offset in range(0, 200, 50):
            ar = requests.get(f'https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={cid}&limit=50&offset={offset}', timeout=30).json()
            batch = ar.get('activities', [])
            acts.extend(batch)
            if len(batch) < 50: break
        return name, acts
    except: return name, []

print('Step 1: Getting activities...')
act_map = {}
with ThreadPoolExecutor(max_workers=10) as ex:
    futures = {ex.submit(get_activities, r['Name']): r['Name'] for _, r in df.iterrows() if pd.notna(r['SMILES']) and r['SMILES'] != 'NOT FOUND'}
    for f in as_completed(futures):
        n, acts = f.result()
        act_map[n] = acts
        print(f'  {n}: {len(acts)} acts')

# Step 2: 收集所有target_chembl_id -> 并行查UniProt
all_tids = set()
for acts in act_map.values():
    for a in acts:
        tid = a.get('target_chembl_id')
        tn = a.get('target_pref_name')
        if tid and tn and tn not in ('ADMET', 'No relevant target'):
            all_tids.add(tid)
print(f'\nStep 2: {len(all_tids)} unique target IDs -> lookup UniProt...')

def lookup_uniprot(tid):
    try:
        r = requests.get(f'https://www.ebi.ac.uk/chembl/api/data/target/{tid}?format=json', timeout=12).json()
        comps = r.get('target_components', [])
        return tid, ';'.join(c['accession'] for c in comps if c.get('component_type') == 'PROTEIN')
    except: return tid, ''

tid_cache = {}
done = 0
with ThreadPoolExecutor(max_workers=15) as ex:
    futures = {ex.submit(lookup_uniprot, tid): tid for tid in all_tids}
    for f in as_completed(futures):
        tid, up = f.result()
        tid_cache[tid] = up
        done += 1
        if done % 50 == 0: print(f'  {done}/{len(all_tids)}')

# Step 3: 组装结果
rows = []
for name, acts in act_map.items():
    seen = set()
    for a in acts:
        tn = a.get('target_pref_name'); tid = a.get('target_chembl_id')
        og = a.get('target_organism'); ty = a.get('standard_type')
        vl = a.get('standard_value'); un = a.get('standard_units')
        if not tn or tn in ('ADMET', 'No relevant target'): continue
        dk = (tn, og, ty)
        if dk in seen: continue
        seen.add(dk)
        rows.append({'Metabolite': name, 'Target': tn, 'Organism': og,
                     'ActivityType': ty, 'Value': vl, 'Units': un,
                     'UniProt': tid_cache.get(tid, '')})

out = pd.DataFrame(rows)
out.to_excel(DESK + r'\ChEMBL_Targets.xlsx', index=False)
up_out = out[out['UniProt'] != '']
up_out.to_excel(DESK + r'\ChEMBL_UniProt.xlsx', index=False)
print(f'\nSaved: {len(out)} total | {len(up_out)} with UniProt')
