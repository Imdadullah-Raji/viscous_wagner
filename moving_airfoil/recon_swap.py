#!/usr/bin/env python3
"""recon_swap.py  (2026-12-26)  byte-exact swap of the coded farfield freestreamValue block in OpenFOAM U files.
  strip   <bakdir> <file...>  : move each file to <bakdir>/<file> (kept bitwise), write a copy with the coded block
                                 replaced by 'freestreamValue uniform (1 0 0);'   (reconstructPar v14 segfaults on it)
  insert  <src> <file...>      : put the coded block taken from <src> back into reconstructed files
Works on binary-format fields: the block is ASCII inside the boundaryField header text."""
import sys, os, re, shutil
def block(b):
    i = b.index(b'farfield'); j = b.index(b'freestreamValue', i); k = b.index(b'{', j)
    if b[j:k].strip() != b'freestreamValue': raise ValueError('freestreamValue is not a dictionary')
    d = 0
    for m in range(k, len(b)):
        d += (b[m:m+1] == b'{') - (b[m:m+1] == b'}')
        if d == 0: return j, m + 1
    raise ValueError('unbalanced')
mode = sys.argv[1]
if mode == 'strip':
    bak = sys.argv[2]
    for f in sys.argv[3:]:
        b = open(f, 'rb').read(); j, m = block(b)
        dst = os.path.join(bak, f); os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.move(f, dst)
        open(f, 'wb').write(b[:j] + b'freestreamValue uniform (1 0 0);' + b[m:])
elif mode == 'insert':
    s = open(sys.argv[2], 'rb').read(); j, m = block(s); code = s[j:m]
    pat = re.compile(rb'freestreamValue\s+uniform\s+\(1 0 0\);')
    for f in sys.argv[3:]:
        b = open(f, 'rb').read(); i = b.index(b'farfield')
        mm = pat.search(b, i)
        if not mm: raise ValueError(f'no plain freestreamValue in {f}')
        open(f, 'wb').write(b[:mm.start()] + code + b[mm.end():])
