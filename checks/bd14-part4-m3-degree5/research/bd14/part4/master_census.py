#!/usr/bin/env python3
"""Master census of residual size-9 supports: split c classes, orbits, orbit sizes."""
import sys, os, json, time, itertools
from collections import Counter, defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as c
import analyze_residuals as a

def load_with_tags():
    files = [
        ('c1', 'data/residual_c1_m4.out', None),
        ('c4', 'data/residual_c4_m4.out', None),
        ('c23', 'data/raw_c23.out', (652, 930)),
    ]
    base = os.path.dirname(os.path.abspath(__file__))
    tagged = []
    for name, rel, split in files:
        Ss = a.load_supports(os.path.join(base, rel))
        if split is None:
            for S in Ss:
                tagged.append((S, name))
        else:
            assert len(Ss) == sum(split), (len(Ss), split)
            idx = 0
            for tag, cnt in zip(('c2', 'c3'), split):
                for S in Ss[idx:idx+cnt]:
                    tagged.append((S, tag))
                idx += cnt
    return tagged

def orbit_images(S):
    imgs = set()
    for perm in itertools.permutations(range(5)):
        T = c.relabel_words(S, perm)
        imgs.add(T)
        imgs.add(tuple(sorted(w[::-1] for w in T)))
    return imgs

if __name__ == '__main__':
    t0 = time.time()
    tagged = load_with_tags()
    print('tagged raw supports:', len(tagged), Counter(t for _, t in tagged))
    allS = sorted(set(S for S, _ in tagged))
    print('distinct raw supports:', len(allS))
    canon = {}
    for S in allS:
        canon[S] = c.canonical_orbit(S, use_reversal=True)
    reps = sorted(set(canon.values()))
    print('orbits:', len(reps))
    rep_index = {r: i for i, r in enumerate(reps)}
    tags = defaultdict(Counter)
    for S, t in tagged:
        tags[canon[S]][t] += 1
    recs = []
    for i, r in enumerate(reps):
        imgs = orbit_images(r)
        rec = {'index': i, 'support': list(r),
               'orbit_size': len(imgs),
               'raw_tag_counts': dict(tags[r]),
               'raw_translated_count': sum(tags[r].values())}
        recs.append(rec)
    out = {'num_orbits': len(reps), 'num_distinct_raw': len(allS),
           'raw_tag_counts': dict(Counter(t for _, t in tagged)),
           'reps': recs}
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'master_census.json')
    json.dump(out, open(path, 'w'), indent=1)
    print('total supports in residual orbits:', sum(r['orbit_size'] for r in recs))
    print('orbit size distribution:', Counter(r['orbit_size'] for r in recs))
    print('tag overlap:', Counter(tuple(sorted(r['raw_tag_counts'])) for r in recs))
    print('time', round(time.time()-t0, 1))
