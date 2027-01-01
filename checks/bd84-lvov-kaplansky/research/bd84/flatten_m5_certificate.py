#!/usr/bin/env python3
"""Flatten results/bd84-m5-m3f3-certificate.json for the independent C++ verifier."""
import json, sys
cert=json.load(open(sys.argv[1]))
orb=cert['orbits']
out=open(sys.argv[2],'w')
out.write(f"{len(orb)}\n")
for o in orb:
    out.write(' '.join(map(str,o['form']))+f" {1 if o['trace_zero'] else 0} {len(o['pairs'])}\n")
    for a,b in o['pairs']:
        out.write(f"{a} {b}\n")
out.close()
print(f"flattened {len(orb)} orbits, {sum(len(o['pairs']) for o in orb)} pairs")
