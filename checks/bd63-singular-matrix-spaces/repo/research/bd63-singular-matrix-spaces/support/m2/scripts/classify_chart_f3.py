#!/usr/bin/env python3
import pickle, itertools
from collections import Counter, defaultdict

q=3
with open('data/m3_q3_chart_max.pkl','rb') as f:
    data=pickle.load(f)
maxes=data['maxes']

def basis_mats(pivots,rows):
    A=(1,0,0,0,1,0,0,0,0)
    mats=[A]
    for row in rows:
        c11,c12,c13,c21,c23,c31,c32=row
        mats.append((c11%q,c12%q,c13%q,c21%q,0,c23%q,c31%q,c32%q,0))
    return mats

def mat_rank_mod(m,q=3):
    # m list 9
    A=[list(m[0:3]),list(m[3:6]),list(m[6:9])]
    r=0
    for c in range(3):
        p=None
        for i in range(r,3):
            if A[i][c]%q: p=i;break
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        inv=pow(A[r][c]%q,q-2,q)
        A[r]=[(x*inv)%q for x in A[r]]
        for i in range(3):
            if i!=r and A[i][c]%q:
                f=A[i][c]%q
                A[i]=[(A[i][j]-f*A[r][j])%q for j in range(3)]
        r+=1
    return r

def mat_vec_mod(m,v,q=3):
    return tuple(sum(m[3*i+j]*v[j] for j in range(3))%q for i in range(3))

def nullity_stack(mats,q=3):
    # stack rows of all matrices (k*3 x3), compute rank
    rows=[]
    for m in mats:
        rows.append(list(m[0:3])); rows.append(list(m[3:6])); rows.append(list(m[6:9]))
    # rank rows
    A=[r[:] for r in rows]; nr=len(A); r=0
    for c in range(3):
        p=None
        for i in range(r,nr):
            if A[i][c]%q: p=i;break
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        inv=pow(A[r][c]%q,q-2,q)
        A[r]=[(x*inv)%q for x in A[r]]
        for i in range(nr):
            if i!=r and A[i][c]%q:
                f=A[i][c]%q
                A[i]=[(A[i][j]-f*A[r][j])%q for j in range(3)]
        r+=1
    return 3-r

def sum_image_dim(mats,q=3):
    # columns of all basis matrices form vectors in F^3; rank of 3 x (3k) matrix
    cols=[]
    for m in mats:
        for j in range(3):
            cols.append([m[3*i+j] for i in range(3)])
    A=[[cols[j][i] for j in range(len(cols))] for i in range(3)]
    r=0
    mrows=3; ncols=len(cols)
    for c in range(ncols):
        p=None
        for i in range(r,mrows):
            if A[i][c]%q: p=i;break
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        inv=pow(A[r][c]%q,q-2,q)
        A[r]=[(x*inv)%q for x in A[r]]
        for i in range(mrows):
            if i!=r and A[i][c]%q:
                f=A[i][c]%q
                A[i]=[(A[i][j]-f*A[r][j])%q for j in range(ncols)]
        r+=1
        if r==mrows: break
    return r

# all 2-dim subspaces S of F_3^3 and lines L
def all_lines():
    # projective points normalize
    pts=set()
    for v in itertools.product(range(3),repeat=3):
        if v==(0,0,0): continue
        # normalize first nonzero to 1
        for x in v:
            if x:
                inv=pow(x,1,3) # pow(x,1,3)=x; need inverse
                inv=pow(x,1,3)
                # compute inverse mod3: 1->1,2->2
                inv=x
                break
        nv=tuple((y*inv)%3 for y in v)
        pts.add(nv)
    return sorted(pts)
lines=all_lines()
# 2-dim subspaces = orthogonal complements of lines under dot product? enumerate spans of pairs of lines
planes=set()
for i in range(len(lines)):
    for j in range(i+1,len(lines)):
        v,w=lines[i],lines[j]
        cross=(v[1]*w[2]-v[2]*w[1], v[2]*w[0]-v[0]*w[2], v[0]*w[1]-v[1]*w[0])
        cross=tuple(x%3 for x in cross)
        if cross!=(0,0,0):
            # normalize
            for x in cross:
                if x:
                    inv=x # mod3 inverse=x
                    break
            planes.add(tuple((y*inv)%3 for y in cross))
planes=sorted(planes)
print("num lines",len(lines),"num planes",len(planes))

def compression_flag_count(mats):
    # count pairs (S 2-dim plane, L line) with A(S) subset L for all basis mats
    cnt=0; flags=[]
    for nvec in planes:
        S=[v for v in itertools.product(range(3),repeat=3) if sum(nvec[i]*v[i] for i in range(3))%3==0]
        # images span of S under mats: collect A v for basis mats and v in basis of S (any two)
        Sbasis=[]
        # pick two independent nonzero in S
        for v in S:
            if v==(0,0,0): continue
            if not Sbasis: Sbasis.append(v)
            else:
                # check independence
                cross=(Sbasis[0][1]*v[2]-Sbasis[0][2]*v[1], Sbasis[0][2]*v[0]-Sbasis[0][0]*v[2], Sbasis[0][0]*v[1]-Sbasis[0][1]*v[0])
                if any(c%3 for c in cross): Sbasis.append(v); break
        assert len(Sbasis)==2
        images=[]
        for m in mats:
            for v in Sbasis:
                images.append(mat_vec_mod(m,v))
        # span of images dimension <=1?
        # compute rank of list images
        img=[v for v in images if v!=(0,0,0)]
        if not img: continue
        # rank
        A=[list(v) for v in img]
        r=0
        for c in range(3):
            p=None
            for i in range(r,len(A)):
                if A[i][c]%3: p=i;break
            if p is None: continue
            A[r],A[p]=A[p],A[r]
            inv=A[r][c]%3
            A[r]=[(x*inv)%3 for x in A[r]]
            for i in range(len(A)):
                if i!=r and A[i][c]%3:
                    f=A[i][c]%3
                    A[i]=[(A[i][j]-f*A[r][j])%3 for j in range(3)]
            r+=1
            if r==3: break
        if r<=1:
            # find line of images
            # if images zero? count all lines? shouldn't happen since V rank2 and S? maybe
            if img:
                L=img[0]
                cnt+=1; flags.append((nvec,L))
            else:
                print("zero image on S?",nvec); cnt+=len(lines)
    return cnt,flags

stats=[]
for idx,(pivots,rows,d) in enumerate(maxes):
    mats=basis_mats(pivots,rows)
    # list all elements
    elems=[]
    for coefs in itertools.product(range(3),repeat=len(mats)):
        m=[0]*9
        for c,b in zip(coefs,mats):
            if c:
                for i in range(9): m[i]=(m[i]+c*b[i])%3
        elems.append(tuple(m))
    ranks=Counter(mat_rank_mod(m) for m in elems)
    ker=nullity_stack(mats)
    im=sum_image_dim(mats)
    cf,flags=compression_flag_count(mats)
    stats.append({'idx':idx,'dim':d,'ranks':ranks,'ker':ker,'im':im,'flags':cf})
    print(idx,"dim",d,"ranks",dict(ranks),"ker",ker,"im",im,"flag_count",cf)

# group by signature
sig=defaultdict(list)
for s in stats:
    key=(s['dim'],tuple(sorted(s['ranks'].items())),s['ker'],s['im'],s['flags'])
    sig[key].append(s['idx'])
print("signature groups:")
for k,v in sig.items():
    print(k, "indices",v)
