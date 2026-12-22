import numpy as np
from scipy import ndimage as nd
r=.1
src=open('gripmap.py').read();pre=src[:src.index("out={k:grip(H)")].replace("models={","m0={")
TOP=3.24;f=(TOP-1.35)/(4.0-1.35)
def full(sz,t):
    Hb=np.load(f'Hs_{sz}.npy');ins=Hb>=0;S=np.where(Hb<=2.3,Hb*.5,Hb-1.15);S=np.where(S>1.35,1.35+(S-1.35)*f,S);X=np.load(f'X2_{t}.npy')
    return np.where(ins,S+X,-1),X
if __name__=='__main__':
    c=[('s170',x) for x in ('s170_2.88_3.2','s170_3.36_3.7','s170_3.36_4.2')]+[('s240',x) for x in ('s240_3.52_3.9','s240_3.52_4.6')]
    M={'v9':np.load('Hv9_print.npy'),'v10':np.load('Hv10_print.npy'),'smereka':np.load('cmp/H_smereka.npy')}
    for s,t in c:M[t]=full(s,t)[0]
    for load in ('0.1','0.2'):
        g={};exec(pre.replace("import sys\n","import sys\nsys.argv=['x','5','%s']\n"%load),g);ref=None
        for k,H in M.items():
            o,w,C=g['grip'](H);q=C>.02
            if ref is None:ref=np.percentile(o[C>0],99)
            e=''
            if k[0]=='s' and k[1]!='m':
                X=np.load(f'X2_{k}.npy');L=np.load(f'L2_{k}.npy');ix=np.arange(1,L.max()+1);pk=nd.maximum(X,L,ix);fa=nd.sum((L>0)&(X>=np.r_[0,pk][L]-1e-6),L,ix)*.01;e=f'n {L.max()} atcap {(pk>pk.max()-.01).sum()} tip {np.sqrt(np.median(fa)):.2f}'
            print(load,k,'avg',round(100*o[q].mean()/ref),'weak',round(100*w[q].mean()/ref),'max',H.max().round(2),e,flush=True)
