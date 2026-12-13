"""Independent census by direct canonicalization and symmetry constraints.

Requires numpy, nauty labelg, and the unmodified file of Ali Uyar.
Neither side-preserving group computations nor the tables of the main verifier
are used. Run as python crosscheck.py /path/to/designs_r2.txt /path/to/labelg.
"""
from collections import Counter
from pathlib import Path
import hashlib
import subprocess
import sys
import numpy as np

def canon(graphs, partition):
    """graph6, short headers; labelg with a prescribed vertex partition."""
    n = len(partition)
    assert 0 < n < 63
    data = np.asarray(graphs, dtype=np.uint8)
    assert data.shape[1:] == (n, n)
    assert not np.diagonal(data, axis1=1, axis2=2).any()
    assert np.array_equal(data, data.transpose(0, 2, 1))
    r,c = np.tril_indices(n, -1)
    bits = data[:,r,c]
    bits = np.pad(bits, ((0,0),(0,(-len(r))%6)))
    arr = bits.reshape(len(bits),-1,6) @ np.array([32,16,8,4,2,1],dtype=np.uint8)
    wire = b''.join(bytes([63+n])+row.tobytes()+b'\n' for row in arr+63)
    proc = subprocess.run([sys.argv[2],'-qg','-f'+partition],input=wire,
                          stdout=subprocess.PIPE, check=True)
    out = proc.stdout.splitlines()
    assert len(out) == len(data) and all(x[0] == 63+n for x in out)
    return out

def classify(matrices):
    n = len(matrices[0])
    batch = np.zeros((2*len(matrices),2*n,2*n),dtype=np.uint8)
    batch[::2,:n,n:] = batch[1::2,n:,:n] = matrices
    batch[::2,n:,:n] = batch[1::2,:n,n:] = np.transpose(matrices,(0,2,1))
    keys = canon(batch,'a'*n+'b'*n)
    by_key = {}
    self_dual = {}
    for M, a, b in zip(matrices,keys[::2],keys[1::2]):
        by_key.setdefault(a,M)
        if a == b:
            self_dual.setdefault(a,M)
    assert set(keys) == set(by_key)
    return list(by_key.values()), list(self_dual.values())

def maps(A):
    """After choosing i->j each other row k must use a column l with A[i,l]=A[k,j]."""
    n=len(A)
    allbits=(1<<n)-1
    rows=[sum(1<<j for j in range(n) if row[j]) for row in A]
    deg=A.sum(axis=0)
    dom=[sum(1<<j for j in range(n) if deg[j]==v) for v in A.sum(axis=1)]
    p=[-1]*n
    def visit(allowed):
        if not allowed:
            assert np.array_equal(A[:,p],A[:,p].T)
            yield tuple(p)
            return
        i=min(allowed,key=lambda k: allowed[k].bit_count())
        available=allowed[i]
        while available:
            bit=available & -available
            available-=bit
            j=bit.bit_length()-1
            rest={}
            for k,cols in allowed.items():
                if k==i: continue
                condition=rows[i] if rows[k]&bit else allbits^rows[i]
                rest[k]=cols & ~bit & condition
                if not rest[k]:break
            else:
                p[i]=j
                yield from visit(rest)
                p[i]=-1
    yield from visit(dict(enumerate(dom)))

def count(matrices):
    n=len(matrices[0])
    types=Counter()
    total=[]
    for M in matrices:
        syms=[]
        for p in maps(M):
            B=M[:,p]
            F=np.zeros((n+1,n+1),dtype=np.uint8)
            F[:n,:n]=B
            F[n,:n]=F[:n,n]=np.diag(B)
            np.fill_diagonal(F,0)
            syms.append(F)
        reps=set(canon(syms,'a'*n+'b')) if syms else set()
        total.extend(reps)
        types[len(syms),len(reps)]+=1
    assert len(total)==len(set(total))
    print(n,'P,T -> frequency', sorted(types.items()), 'total T',len(total))
    return types

def main():
    raw=Path(sys.argv[1]).read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='2dfa4724ecf2aaa9b90141de3a2c02668a7e07ec19b36393302bd37ef43ad289'
    matrices=np.array([[int(c=='-') for c in line] for line in raw.decode().splitlines()
                       if len(line)==23 and set(line)<=set('+-')],dtype=np.uint8).reshape(14,23,23)
    roots=[]
    normalized=[]
    for M in matrices:
        normalized.append((M ^ np.bitwise_xor.reduce(M,axis=0)[None,:]
                           ^ np.bitwise_xor.reduce(M,axis=1)[:,None] ^ np.bitwise_xor.reduce(M.ravel())))
        for i in range(23):
            for j in range(23):
                B=M^M[:,j,None]^M[None,i,:]^M[i,j]
                roots.append(np.delete(np.delete(B,i,axis=0),j,axis=1))
    for data, expected in [(normalized,(14,6)),(roots,(1258,90))]:
        classes,trans=classify(data)
        print('input, classes, transposable',len(data),len(classes),len(trans),flush=True)
        assert (len(classes),len(trans))==expected
        stat=count(trans)
        if len(trans)==6:
            assert all(t==2 for _,t in stat)
        else:
            assert stat=={(0,0):4,(1,1):20,(3,1):4,(2,2):24,(4,4):4,(2,1):16,(4,2):18}
    print('CROSSCHECK PASS')

if __name__=='__main__':
    if not __debug__: raise SystemExit('Keep Python assertions enabled.')
    main()
