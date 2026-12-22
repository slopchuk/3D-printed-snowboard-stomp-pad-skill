"""Grip v2: inset boundary, edge row of elements along the outline, Lloyd-equalised cells,
true planar pyramids with layer-aligned flat tops.  usage: grip2.py M|all"""
import numpy as np, json, sys
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from sklearn.cluster import KMeans
from skimage.segmentation import watershed
from skimage.morphology import disk, binary_opening
from skimage.measure import find_contours
WHICH=sys.argv[1] if len(sys.argv)>1 else 'M'
import os
r=0.1; CELL=float(os.environ.get('CELL',9.0)); MARGIN=0.4; WMIN=1.2; AMIN=4.5; KMAX=np.tan(np.radians(float(sys.argv[2]) if len(sys.argv)>2 else 60))
HGEO=float(os.environ.get('HGEO',2.0)); LAYER=0.16; FIRST=0.20; TIPCUT=0.24; HMIN_EL=4*LAYER
SPACING=np.sqrt(2*CELL/np.sqrt(3))          # hex spacing for the target cell area (~3.2 mm)
EDGE=SPACING/2                              # edge row sits half an element in from the boundary
Hb=np.load(os.environ['HF']); ny,nx=Hb.shape; ins=Hb>=0
top=ins&(Hb>=5.145)
if WHICH=='M':
    lab,n=nd.label(top); ov=np.bincount(lab[np.load('zones.npy')==3],minlength=n+1); ov[0]=0; SEL=lab==np.argmax(ov)
else:
    SEL=top
ts=nd.binary_closing(top,structure=disk(3))&ins
ts=nd.gaussian_filter(ts.astype(float),2.5)>0.5
A=(nd.distance_transform_edt(ts)*r>MARGIN)&SEL
A=nd.binary_fill_holes(A)&ins&(Hb>=5.0)
A2=binary_opening(A,disk(int(round(WMIN/2/r))))
comp,nc=nd.label(A2)
SEEDS=[]; L=np.zeros((ny,nx),np.int32); log=dict(edge=0,inner=0,merged=0,dropped_px=0)

def bisector_D(P,S,li):
    d2=((P[:,None,:]-S[None])**2).sum(-1); own=d2[np.arange(len(P)),li]
    sep=np.sqrt(((S[None]-S[li][:,None])**2).sum(-1)); sep[np.arange(len(P)),li]=1
    q=(d2-own[:,None])/(2*sep); q[np.arange(len(P)),li]=np.inf
    return q.min(1)*r, np.argmin(d2,1)==li

for c in range(1,nc+1):
    sl=nd.find_objects((comp==c).astype(np.int8))[0]
    sl=(slice(max(sl[0].start-3,0),min(sl[0].stop+3,ny)),slice(max(sl[1].start-3,0),min(sl[1].stop+3,nx)))
    m=comp[sl]==c; area=m.sum()*r*r
    if area<AMIN: log['dropped_px']+=m.sum(); continue
    DA=nd.distance_transform_edt(m)*r
    yy,xx=np.nonzero(m); P=np.c_[xx,yy].astype(float)
    n_tot=max(1,int(round(area/CELL)))
    # --- edge row: points along the contour EDGE mm inside the boundary
    curves=[]; E=[]
    for cv in find_contours(DA,EDGE):
        pts=cv[:,::-1]; seg=np.r_[0,np.cumsum(np.hypot(*np.diff(pts,axis=0).T))]; Lc=seg[-1]*r
        if Lc<1e-6: continue
        k=max(1,int(round(Lc/SPACING))); t=(np.arange(k)+0.5)/k*seg[-1]
        E+=[np.c_[np.interp(t,seg,pts[:,0]),np.interp(t,seg,pts[:,1])]]; curves.append(pts)
    E=np.vstack(E) if E else np.zeros((0,2))
    CV=np.vstack(curves) if curves else None
    n_edge=len(E)
    inner_px=DA[yy,xx]>EDGE+SPACING*0.5
    n_in=max(0,n_tot-n_edge) if inner_px.sum()>0 else 0
    if n_edge==0:   # narrow piece: plain clustering
        n_in=n_tot; inner_px=np.ones(len(P),bool)
    I=KMeans(n_clusters=n_in,n_init=3,random_state=0).fit(P[inner_px]).cluster_centers_ if n_in>0 else np.zeros((0,2))
    fixed=np.r_[np.ones(n_edge,bool),np.zeros(len(I),bool)]
    S=np.vstack([E,I]); cvt=cKDTree(CV) if CV is not None else None
    CUR=[]   # per curve: points, cumulative length, closed?
    for pts in curves:
        seg=np.r_[0,np.cumsum(np.hypot(*np.diff(pts,axis=0).T))]; CUR.append((pts,seg))
    def onc(ci,t):
        pts,seg=CUR[ci]; t=t%seg[-1]; return np.array([np.interp(t,seg,pts[:,0]),np.interp(t,seg,pts[:,1])])
    def proj(ci,q):
        pts,seg=CUR[ci]; j=np.argmin(((pts-q)**2).sum(1)); return seg[j]
    # edge seed bookkeeping: curve id and arc position
    EC=[]; ET=[]
    for ci,(pts,seg) in enumerate(CUR):
        k=max(1,int(round(seg[-1]*r/SPACING))); t=(np.arange(k)+0.5)/k*seg[-1]
        EC+=[ci]*k; ET+=list(t)
    EC=np.array(EC,int); ET=np.array(ET,float)
    def place(ET,I): return np.vstack([np.array([onc(c,t) for c,t in zip(EC,ET)]).reshape(-1,2),I])
    def areas(S):
        _,li=cKDTree(S).query(P); return np.bincount(li,minlength=len(S)),li
    def lloyd(S,fixed,it):
        global_ = None
        return S,fixed
    ne=len(EC); I=S[ne:].copy()
    def balance(ET,I,its):
        for it in range(its):
            S=place(ET,I); cnt,li=areas(S)
            cx=np.bincount(li,P[:,0],len(S))/np.maximum(cnt,1); cy=np.bincount(li,P[:,1],len(S))/np.maximum(cnt,1)
            I=np.where(cnt[ne:,None]>0,np.c_[cx,cy][ne:],I)                    # inner seeds: Lloyd
            for ci in range(len(CUR)):                                           # edge seeds: Lloyd along the curve + area balance
                idx=np.nonzero(EC==ci)[0]
                if len(idx)==0: continue
                seg=CUR[ci][1]; Lc=seg[-1]
                tl=np.array([proj(ci,np.array([cx[i],cy[i]])) if cnt[i]>0 else ET[i] for i in idx])
                d=(tl-ET[idx]+Lc/2)%Lc-Lc/2
                if len(idx)>1:
                    o=np.argsort(ET[idx]); A_=cnt[idx][o].astype(float); nb=np.roll(A_,-1)-np.roll(A_,1)
                    bal=np.zeros(len(idx)); bal[o]=nb/np.maximum(A_.mean(),1)*0.25*Lc/len(idx)
                else: bal=0
                ET[idx]=(ET[idx]+0.5*d+bal)%Lc
        return ET,I
    ET,I=balance(ET,I,int(sys.argv[3]) if len(sys.argv)>3 else 60)
    for _ in range(40):                       # split cells that came out too big, then rebalance
        S=place(ET,I); cnt,li=areas(S); big=np.nonzero(cnt*r*r>1.5*CELL)[0]
        if len(big)==0: break
        dS=np.hypot(*(P-S[li]).T)
        for k in big:
            mk=li==k; q=P[mk][np.argmax(dS[mk])]; I=np.vstack([I,(S[k]+q)/2])
        log['split']=log.get('split',0)+len(big)
        ET,I=balance(ET,I,40)
    S=place(ET,I); fixed=np.r_[np.ones(ne,bool),np.zeros(len(I),bool)]
    cvt=cKDTree(CV) if CV is not None else None
    def lloyd(S,fixed,it):
        for _ in range(it):
            _,li=cKDTree(S).query(P)
            cnt=np.bincount(li,minlength=len(S)); keep=cnt>0
            cx=np.bincount(li,P[:,0],len(S)); cy=np.bincount(li,P[:,1],len(S))
            C=np.c_[cx,cy]/np.maximum(cnt,1)[:,None]; C[~keep]=S[~keep]
            if cvt is not None and fixed.any():
                _,j=cvt.query(C[fixed]); C[fixed]=CV[j]
            S=np.where(keep[:,None],C,S); S,fixed=S[keep],fixed[keep]
        return S,fixed
    ELONG=float(os.environ.get('ELONG',99))
    for _ in range(4):                        # split stretched cells across their long axis
        _,li=cKDTree(S).query(P); new=[]; rm=[]
        for k in range(len(S)):
            q=P[li==k]
            if len(q)*r*r<2.4*float(os.environ.get('HALF',5)): continue
            ev,vec=np.linalg.eigh(np.cov(q.T))
            if np.sqrt(ev[1]/max(ev[0],1e-6))>ELONG:
                o=vec[:,1]*np.sqrt(ev[1])*0.87; rm.append(k); new+=[q.mean(0)-o,q.mean(0)+o]
        if not rm: break
        S=np.vstack([np.delete(S,rm,0),new]); fixed=np.r_[np.delete(fixed,rm),np.zeros(len(new),bool)]
        log['unstretch']=log.get('unstretch',0)+len(rm); S,fixed=lloyd(S,fixed,8)
    while True:
        _,li=cKDTree(S).query(P)
        lab=np.zeros(m.shape,np.int32); lab[yy,xx]=li+1
        keepl=np.zeros_like(lab)
        for k in range(1,len(S)+1):
            cc,ncc=nd.label(lab==k)
            if ncc: sz=np.bincount(cc.ravel())[1:]; keepl[cc==np.argmax(sz)+1]=k
        lab=watershed(np.zeros(m.shape),keepl,mask=m)
        li=lab[yy,xx]-1
        Dv,good=bisector_D(P,S,li) if len(S)>1 else (np.full(len(P),np.inf),np.ones(len(P),bool))
        D=np.minimum(Dv,DA[yy,xx])
        rin=np.zeros(len(S)); np.maximum.at(rin,li,D); ar=np.bincount(li,minlength=len(S))*r*r
        hgeo=np.minimum(HGEO,KMAX*rin)
        bad=(rin<WMIN/2)|(ar<AMIN)|(hgeo-TIPCUT<HMIN_EL)
        dm=np.zeros(len(S)); np.maximum.at(dm,li,DA[yy,xx])
        asp=np.ones(len(S))
        for k in range(len(S)):
            q=P[li==k]
            if len(q)>20: e_=np.linalg.eigvalsh(np.cov(q.T)); asp[k]=np.sqrt(e_[1]/max(e_[0],1e-6))
        sliver=(asp>2.0)&(rin<0.55*dm)             # long and much narrower than the stroke allows
        hard=bad.copy(); bad=bad|(sliver&(len(S)>2)); 
        if not bad.any() or len(S)==1: break
        log['sliver']=log.get('sliver',0)+int((bad&~hard).any())
        w=np.argmin(np.where(bad,ar,np.inf)); S=np.delete(S,w,0); fixed=np.delete(fixed,w); log['merged']+=1
        S,fixed=lloyd(S,fixed,10)
    if bad.any(): log['dropped_px']+=m.sum(); continue
    base=len(SEEDS)
    L[sl]=np.where(m,lab+base,L[sl])
    for k in range(len(S)): SEEDS.append((S[k,0]+sl[1].start,S[k,1]+sl[0].start,bool(fixed[k])))
    log['edge']+=int(fixed.sum()); log['inner']+=int((~fixed).sum())

# ---- extend over the thin strips of A (no new pieces); islands of A that pass the rules get one element
L=watershed(np.zeros(L.shape),L,mask=A)
isl,ni=nd.label(A&(L==0)); DA=nd.gaussian_filter(nd.distance_transform_edt(np.pad(A,1))[1:-1,1:-1],0.7)*r
for i in range(1,ni+1):
    mm=isl==i
    if mm.sum()*r*r>=AMIN and DA[mm].max()>=WMIN/2:
        yy,xx=np.nonzero(mm); k=np.argmax(DA[mm]); L[mm]=len(SEEDS)+1; SEEDS.append((xx[k],yy[k],False))
SE=np.array([(a,b) for a,b,_ in SEEDS],float)
# ---- true pyramids: apex at the seed, flat faces to every cell side
X=np.zeros((ny,nx)); n=len(SEEDS)
rin=np.zeros(n); area=np.zeros(n); hg=np.zeros(n); hc=np.zeros(n)
ca,nca=nd.label(A)
b=np.zeros_like(L,bool); b[:,:-1]|=L[:,:-1]!=L[:,1:]; b[:-1,:]|=L[:-1,:]!=L[1:,:]
Dedt=nd.distance_transform_edt((L>0)&~b)*r
for c in range(1,nca+1):
    mm=(ca==c)&(L>0)
    if not mm.any(): continue
    yy,xx=np.nonzero(mm); li=L[yy,xx]-1; labs=np.unique(li); Sl=SE[labs]; loc=np.searchsorted(labs,li); P=np.c_[xx,yy].astype(float)
    Db=DA[yy,xx]; k=len(labs); ar_=np.arange(len(P))
    def Dline(Q,own):          # signed distance (mm) from points Q (in cell own) to every bisector of own
        d2=((Q[:,None,:]-Sl[None])**2).sum(-1); o=d2[np.arange(len(Q)),own]
        sep=np.sqrt(((Sl[None]-Sl[own][:,None])**2).sum(-1)); sep[np.arange(len(Q)),own]=1
        q=(d2-o[:,None])/(2*sep)*r; q[np.arange(len(Q)),own]=np.inf; return q,np.argmin(d2,1)==own
    if k>1: Q,good=Dline(P,loc); Dv=Q.min(1)
    else: Q=np.full((len(P),1),np.inf); good=np.ones(len(P),bool); Dv=np.full(len(P),np.inf)
    D=np.where(good,np.minimum(Dv,Db),Dedt[yy,xx])
    # apex = point of the cell furthest from all its sides
    order=np.lexsort((-D,loc)); first=order[np.r_[0,np.nonzero(np.diff(loc[order]))[0]+1]]
    apex=P[first]; rinl=D[first]
    if k>1: QA,_=Dline(apex,np.arange(k))
    else: QA=np.full((1,1),np.inf)
    DbA=np.maximum(Db[first],1e-6)
    with np.errstate(divide='ignore',invalid='ignore'):
        if k>1:
            RQ=Q/QA[loc]; RQ[ar_,loc]=np.inf; RQ=RQ.min(1)
        else: RQ=np.inf
        R=np.minimum(RQ, Db/DbA[loc])
    Rfb=Dedt[yy,xx]/np.maximum(rinl[loc],1e-6)
    R=np.where(good,R,np.minimum(Rfb,1.0))
    hgeo=np.minimum(HGEO,KMAX*rinl)
    cut=np.floor((hgeo-TIPCUT)/LAYER+1e-6)*LAYER
    cut=np.minimum(cut,float(os.environ.get('CAP',99)))
    X[yy,xx]=np.maximum(np.minimum(hgeo[loc]*np.clip(R,0,1),cut[loc]),0)
    rin[labs]=rinl; area[labs]=np.bincount(loc,minlength=k)*r*r; hg[labs]=hgeo; hc[labs]=cut
TAG=os.environ.get('TAG',WHICH)
np.save(f'X2_{TAG}.npy',X); np.save(f'L2_{TAG}.npy',L); np.save(f'A2_{TAG}.npy',A)
json.dump(dict(log=log,seeds=SEEDS,rin=rin.tolist(),area=area.tolist(),hgeo=hg.tolist(),hcut=hc.tolist()),open(f'grip2_{TAG}.json','w'),default=float)
print(log,'elements',n,'| width min',round(2*rin.min(),2),'| area min/p5/p50/p95',np.round(np.percentile(area,[0,5,50,95]),2),
      '| cut heights',dict(zip(*np.unique(np.round(hc,2),return_counts=True))))
print('A mm2',A.sum()*r*r,'covered',(L>0).sum()*r*r)
