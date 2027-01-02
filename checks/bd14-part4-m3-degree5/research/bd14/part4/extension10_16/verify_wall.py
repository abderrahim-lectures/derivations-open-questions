#!/usr/bin/env python3
"""Independent verification of the exact augmentation-search wall in wall.json."""
import json,hashlib,collections,time
from pathlib import Path
import verify_residual_extensions as v
ROOT=Path(__file__).resolve().parent
W=json.loads((ROOT/'wall.json').read_text())
C=json.loads((ROOT/'certificate.json').read_text())
def cuts_json(cuts):return [[list(c[0]),list(c[1])] for c in cuts]
t0=time.time();totseed=totorb=totwall=0
for cl in W['classes']:
    sz=cl['size'];certcl=next(c for c in C['classes'] if c['size']==sz)
    certified=v.closure({v.mask(x['support']) for x in certcl['generated']})
    old=v.old_class(sz);seeds=set()
    for item in cl['seeds']:
        S=item['support'];assert len(S)==sz and S==sorted(S) and v.residual(S)
        assert len(v.nullspace(v.K_rows(S),sz))==item['K_nullity']==0
        eligible=[];covered=set()
        for cut in v.CUTS:
            if v.singleton_witness(S,cut) is not None:continue
            M=v.rows_for(S,cut);assert v.unit_snf(M);ns=v.nullspace(M,sz)
            fz=[i for i in range(sz) if all(x[i]==0 for x in ns)] if ns else []
            if ns and not fz:eligible.append(cut)
        assert cuts_json(eligible)==item['eligible_cuts']
        for r in item['augmentation_records']:
            base=v.BASE[r['rep']];case=base['cut_cases'][r['case']]
            blocks=r['blocks'];rebuilt=set(base['support'])|{w for b in blocks for w in b}
            assert rebuilt==set(S) and all(len(b)>=2 for b in blocks)
            covered.add(v.case_cut(case))
        assert covered<=set(eligible)
        missing=[c for c in eligible if c not in covered]
        assert cuts_json(missing)==item['missing_cuts'] and missing
        m=v.mask(S);assert m not in certified and m not in old;seeds.add(m)
    assert len(seeds)==cl['seed_count_after_symmetry_settled_removal']
    wall=v.closure(seeds);assert not(wall&certified) and not(wall&old)
    assert len(wall)==cl['wall_closure_count']
    pin=v.support_pin(wall) if wall else hashlib.sha256(b'\n').hexdigest()
    assert pin==cl['wall_sha256']
    orbits={v.canon(m) for m in seeds};assert len(orbits)==cl['wall_orbit_count']
    print('size',sz,'wall seeds',len(seeds),'orbits',len(orbits),'closure',len(wall),'sha256',pin,flush=True)
    totseed+=len(seeds);totorb+=len(orbits);totwall+=len(wall)
assert (totseed,totorb,totwall)==(W['total_seed_count'],W['total_wall_orbit_count'],W['total_wall_closure_count'])
print('TOTAL wall seeds',totseed,'orbits',totorb,'closure supports',totwall)
print('ALL M9 AUGMENTATION-WALL CHECKS PASSED (search frontier only, not a full residual census)')
print('verification seconds',round(time.time()-t0,3))
