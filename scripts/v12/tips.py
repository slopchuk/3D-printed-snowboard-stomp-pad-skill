import numpy as np
from scipy import ndimage as nd
from sc import pre
r=.1
def tipw(X,L):
    w=[];
    for i,s in enumerate(nd.find_objects(L)):
        x=np.where(L[s]==i+1,X[s],0);w.append(2*nd.distance_transform_edt(np.pad(x>=x.max()-1e-6,1)).max()*r-.1)
    return np.array(w)
def blunt(X,L,W):
    Y=X.copy()
    for i,s in enumerate(nd.find_objects(L)):
        m=L[s]==i+1;x=np.where(m,X[s],0);h=round(x.max()/.16)*.16
        while h>.8:
            if 2*nd.distance_transform_edt(np.pad(x>=h-1e-6,1)).max()*r-.1>=W:break
            h-=.16
        Y[s]=np.where(m,np.minimum(Y[s],h),Y[s])
    return Y
if __name__=='__main__':
    H=np.load('P170.npy');X=np.load('X2_s170_f.npy');L=np.load('L2_s170_f.npy');ins=H>=0;B=H-np.where(ins,X,0);ix=np.arange(1,L.max()+1)
    V={'v11':X}
    for W in (.8,1.0,1.2):V[f'blunt{W}']=blunt(X,L,W);np.save(f'Xb_{W}.npy',V[f'blunt{W}'])
    for k,x in V.items():
        w=tipw(x,L);p=nd.maximum(x,L,ix);print(k,'tip width min/p10/p50',np.percentile(w,[0,10,50]).round(2),'<0.6mm',(w<.6).sum(),'<0.85',(w<.75).sum(),'height min/p10/p50',np.percentile(p,[0,10,50]).round(2),'at top',(p>3.35).sum())
    for load in ('0.1','0.2','0.3'):
        g={};exec(pre.replace("import sys\n","import sys\nsys.argv=['x','5','%s']\n"%load),g)
        o,w,C=g['grip'](np.load('Hv9_print.npy'));ref=np.percentile(o[C>0],99)
        for k,x in list(V.items())+[('smereka',None)]:
            A=np.load('cmp/H_smereka.npy') if x is None else np.where(ins,B+x,-1);o,w,C=g['grip'](A);q=C>.02;print(load,k,round(100*o[q].mean()/ref),round(100*w[q].mean()/ref),end=' | ')
        print()
