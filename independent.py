"""Full, unsymmetrized 3-hole sectors on 11 sites. No factorization of the evolution."""
import os
for k in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
from itertools import combinations
from pathlib import Path
from time import perf_counter
import numpy as np
from scipy.sparse import coo_matrix,diags,kronsum
from scipy.sparse.linalg import expm_multiply
L=11
def model():
    states=list(combinations(range(L),3))
    n=len(states)
    edges=[]
    for i,S in enumerate(states):
        for j,s in enumerate(S):
            if s==L-1 or s+1 in S:continue
            T=S[:j]+(s+1,)+S[j+1:]
            dest=states.index(T)
            edges.extend([(i,dest),(dest,i)])
    hopping=coo_matrix((-np.ones(len(edges)),tuple(zip(*edges))),shape=(n,n)).tocsr()
    K=kronsum(hopping,hopping,format='csr')
    holes=np.array([[int(s in S) for s in range(L)] for S in states],dtype=float)
    pair_count=(holes@holes.T).ravel()
    source=states.index((2,5,8))
    unit=np.zeros(n*n,dtype=complex)
    unit[source*n+source]=1
    return K,holes,pair_count,source,unit
def simulate(U,halfwidth=1):
    H,bits,on,ix,wave=model()
    # Particle-hole conjugation on a bipartite chain drops a constant U(11-6).
    # Center the spectrum to reduce exponential polynomial work.
    H=-1j*(H+diags(U*(on-1.5),format='csr'))
    trace=H.diagonal().sum()
    n=len(bits)
    out=[]
    nm=halfwidth*10
    for j in range(50//halfwidth):
        states=expm_multiply(H,wave,start=0,stop=halfwidth,num=nm+1,traceA=trace)
        wave=states[-1].copy()
        prob=abs(states)**2
        assert np.max(abs(prob.sum(axis=1)-1))<2e-10
        up=prob.reshape((-1,n,n)).sum(axis=2)@bits
        down=prob.reshape((-1,n,n)).sum(axis=1)@bits
        assert np.max(abs(up-down))<2e-10
        d=up+down
        # Electron pair covariance equals hole covariance.
        connected=prob@on-(up*down).sum(axis=-1)
        imbalance=d@bits[ix]/3-d@(1-bits[ix])/8
        out.extend(zip(imbalance[int(j!=0):],connected[int(j!=0):]))
    return np.array(out)
if __name__=='__main__':
    for u in [15,5,10]:
        t=perf_counter()
        a=simulate(u)
        print(u,a.shape,round(perf_counter()-t,1),a[-1],flush=True)
        np.savetxt(f'full_{u}.csv',a,delimiter=',',header='I,C')
