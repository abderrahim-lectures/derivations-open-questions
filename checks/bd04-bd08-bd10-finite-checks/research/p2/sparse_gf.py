def sparse_rank(rows_dicts, ncols, p):
    """Rank over F_p of sparse rows given as list of dict {col:val}."""
    rows=[]
    for d in rows_dicts:
        r={c:v%p for c,v in d.items() if v%p}
        if r: rows.append(r)
    # maintain pivot per col? Use row-echelon: iterate columns, find any row with col
    pivots={}  # col -> row dict normalized
    for r in rows:
        cur=r
        while cur:
            c=min(cur)
            if c in pivots:
                pr=pivots[c]
                f=cur[c]  # pr[c]=1
                # cur <- cur - f*pr
                for cc,vv in pr.items():
                    nv=(cur.get(cc,0)-f*vv)%p
                    if nv: cur[cc]=nv
                    elif cc in cur: del cur[cc]
            else:
                inv=pow(cur[c],p-2,p)
                cur={cc:(vv*inv)%p for cc,vv in cur.items()}
                pivots[c]=cur
                break
    return len(pivots)

def sparse_nullspace_basis(rows_dicts, ncols, p):
    # Gaussian on columns to find nullspace; use dense? We'll use RREF on sparse rows
    pivots={}
    for d in rows_dicts:
        cur={c:v%p for c,v in d.items() if v%p}
        while cur:
            c=min(cur)
            if c in pivots:
                pr=pivots[c]; f=cur[c]
                for cc,vv in pr.items():
                    nv=(cur.get(cc,0)-f*vv)%p
                    if nv: cur[cc]=nv
                    elif cc in cur: del cur[cc]
            else:
                inv=pow(cur[c],p-2,p)
                cur={cc:(vv*inv)%p for cc,vv in cur.items()}
                pivots[c]=cur
                break
    pivcols=sorted(pivots)
    free=[c for c in range(ncols) if c not in pivots]
    basis=[]
    for f in free:
        vec={f:1}
        for c in reversed(pivcols):
            # pivot row has pivot c and only columns > c (since min pivot chosen) plus maybe later free/pivot
            row=pivots[c]
            val=0
            for cc,vv in row.items():
                if cc>c and cc in vec:
                    val=(val-vv*vec[cc])%p
            if val: vec[c]=val
        basis.append(vec)
    return basis
