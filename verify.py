"""Independent interval-coloring certificate verifier, no constructor imports.
Usage: python verify.py N FILE.csv[.gz]
"""
import csv,gzip,sys
from array import array


def verify(n,path):
    if not __debug__: raise SystemExit('verify.py relies on assert statements; run it without python -O')
    assert n>=2 and n%2==0
    q=(n-1).bit_length()
    W=2*n-2-q-int(3*(1<<q)<4*n<4*(1<<q))
    adj=[array('I',[0])*n for _ in range(n)]
    open_file=gzip.open if path.endswith('.gz') else open
    with open_file(path,'rt',newline='') as f:
        rows=csv.reader(f);assert next(rows)==['u','v','color'];m=0
        for row in rows:
            u,v,c=map(int,row);assert 0<=u<v<n and 1<=c<=W and adj[u][v]==0
            adj[u][v]=adj[v][u]=c;m+=1
    assert m==n*(n-1)//2
    seen=bytearray(W+1)
    for i,row in enumerate(adj):
        vals=sorted(row[0:i]+row[i+1:]);assert vals[0]>0 and vals[-1]-vals[0]==n-2
        for a,b in zip(vals,vals[1:]):assert b==a+1
        for a in vals:seen[a]=1
    assert all(seen[1:]);return m,W
if __name__=='__main__':
    n=int(sys.argv[1]);m,W=verify(n,sys.argv[2]);print(f'PASS independent file verification: n={n}, {m} distinct edges, maximum color={W}')
