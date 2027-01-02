#!/usr/bin/env python3
"""Verify the exact summary assertions of the BD-33 check outputs."""
import json, sys, os

def load_json_prefix(path):
    s=open(path).read()
    # try every line start that begins a JSON value; return the first parse that reaches the end
    cands=[i for i,ch in enumerate(s) if ch in '[{' and (i==0 or s[i-1]=='\n')]
    for st in cands:
        try:
            return json.loads(s[st:])
        except Exception:
            continue
    # fallback: last successful prefix
    for st in reversed(cands):
        try:
            obj,end=json.JSONDecoder().raw_decode(s[st:])
            return obj
        except Exception:
            continue
    raise ValueError('no JSON found in '+path)

ok=True
base=os.path.dirname(os.path.abspath(__file__))
out=os.path.join(base,'out')

# 1. matrix models
s=open(os.path.join(out,'check_matrix_models.json')).read()
D=json.loads(s[:s.rfind(']')+1])
for r in D:
    good = r['dimension']==4 and r['LLD']
    if r['name'].startswith('alt_kind'):
        good = good and r['all_singular'] and r['Mx_x_zero']
    if not good:
        ok=False; print('MATRIX MODEL FAIL',r['name'])
print('matrix models checked:',len(D),'all LLD/dim4:',ok)

# 2. n=2 finite
D2=load_json_prefix(os.path.join(out,'check_n2_finite.json'))
if not all(r['counterexamples']==0 for r in D2): ok=False; print('N2 FAIL')
print('n=2 finite tests:',[(r['p'],r['m'],r['n'],r['LLD_pairs'],r['counterexamples']) for r in D2])

# 3. F2 triples
s=open(os.path.join(out,'check_f2_triples.json')).read()
D3,_=json.JSONDecoder().raw_decode(s[s.find('['):])
for r in D3:
    if not (r['dim']==3 and r['LLD'] and r['reduced'] and r['minimal']):
        ok=False; print('F2 TRIPLE FAIL',r['name'])
print('F2 triple models checked:',len(D3),'all dim3/LLD/reduced/minimal:',ok)

# 4. F2 case1 enumeration
D4=load_json_prefix(os.path.join(out,'enumerate_case1_f2.json'))
expected={3:(3136,3),4:(7168,7),5:(2184,4),6:(119,2),7:(1,1)}
for r in D4:
    d=r['dim']
    if d in expected:
        q,sig=expected[d]
        if r['qualified']!=q or len(r['rank_signatures'])!=sig:
            ok=False; print('CASE1 F2 FAIL dim',d,r['qualified'],len(r['rank_signatures']))
    else:
        if r['qualified']!=0: ok=False; print('CASE1 F2 nonzero unexpected dim',d)
print('F2 case1 counts:',[(r['dim'],r['qualified'],len(r['rank_signatures'])) for r in D4])

# 5. F5 case1 two inequivalent classes
D5=load_json_prefix(os.path.join(out,'check_case1_f5_classes.json'))
for r in D5:
    if not (r['rank7']==5 and r['rank_pqr']==3 and r['T_independent'] and r['common_kernel_dim']==0 and r['semiprimitive']):
        ok=False; print('CASE1 F5 FAIL',r['name'])
if D5[0]['rank_dist_S']==D5[1]['rank_dist_S']: ok=False; print('CASE1 F5 SAME RANKDIST')
print('F5 case1 classes:',[(r['name'],r['rank_dist_S']) for r in D5])

# 6. finite-field invariants distinct
D6=json.load(open(os.path.join(out,'check_invariants.json')))
for p,res in D6.items():
    groups={}
    for name,info in res.items():
        groups.setdefault(info['rows'],[]).append((name,tuple(tuple(x) for x in info['rank_dist'])))
    for rows,lst in groups.items():
        vals=[v for n,v in lst]
        if len(set(vals))!=len(vals):
            ok=False; print('RANKDIST COLLISION',p,rows,[n for n,v in lst])
    # pfsq check for the three case3 4x4 models
    sc={name:info.get('pf_plane_det_squareclass') for name,info in res.items() if name.startswith('case3_')}
    # D1 ->0, R_sq ->1, R_nonsq ->-1 (over F_p p=5,7,11)
    want={'case3_D1':0,'case3_R_delta_char_not2_sq':1,'case3_R_delta_char_not2_nonsq':-1}
    for k,v in want.items():
        if sc.get(k)!=v:
            ok=False; print('PFSQ FAIL',p,k,sc.get(k),'want',v)
print('finite-field invariants distinct within each row count and pfaffian square classes OK:',ok)

# 7. char2 models
D7=json.load(open(os.path.join(out,'check_char2_models.json')))
for f,res in D7.items():
    for name,info in res.items():
        if info['dim']!=4: ok=False; print('CHAR2 DIM FAIL',f,name)
    rd1=tuple(tuple(x) for x in res['case3_D2_t_char2']['rank_dist'])
    rd2=tuple(tuple(x) for x in res['case3_R_delta_char2']['rank_dist'])
    if rd1==rd2: ok=False; print('CHAR2 RANKDIST COLLISION',f)
print('char2 GF(2),GF(4) model dims and D2/R_delta distinction OK')

# 8. non-minimal family
D8=load_json_prefix(os.path.join(out,'check_nonminimal_family.json'))
if len(D8)!=27 or not all(r['reduced'] and r['LLD'] and r['nonminimal'] and r['dimS']==r['n'] for r in D8):
    ok=False; print('NONMINIMAL FAMILY FAIL')
print('nonminimal family cases checked (p=2,3,5; n=3,4,5; d=1,2,3):',len(D8))

print('ALL BD33 CHECKS PASSED' if ok else 'BD33 CHECK FAILURE')
sys.exit(0 if ok else 1)
