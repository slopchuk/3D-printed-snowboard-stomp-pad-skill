"""Grip elements as a centroidal Voronoi tessellation of the pyramid area.
Each cell -> one faceted pyramid (height ~ distance to cell edge, peak normalised).
Cells failing the size rules are removed by re-tessellating with fewer seeds."""
import numpy as np, json, sys
from scipy import ndimage as nd
from sklearn.cluster import KMeans
from skimage.segmentation import watershed
from skimage.morphology import disk, binary_opening
from PIL import Image, ImageDraw
CELL=float(sys.argv[1]) if len(sys.argv)>1 else 9.0     # target cell area mm2 (3x3 like original)
HMAX=float(sys.argv[2]) if len(sys.argv)>2 else 2.0     # element height cap mm
WMIN=1.2        # min element width mm (3 nozzle lines)
AMIN=0.5*CELL   # min element footprint mm2
KMAX=np.tan(np.radians(55))  # steepest face slope
r=0.1
Hb=np.load('Hlevel_orig.npy'); ny,nx=Hb.shape; ins=Hb>=0
lines=json.load(open('viewer/lines.json'))
lines[0]=json.loads(open('edit_l0.json').read())
A=np.zeros((ny,nx),bool)
for l in lines:
    im=Image.new('1',(nx,ny),0); ImageDraw.Draw(im).polygon([tuple(p) for p in l],fill=1)
    A^=np.array(im)[::-1]
A&=ins&(Hb>=5.1)
A2=binary_opening(A,disk(int(round(WMIN/2/r))))         # drop strips narrower than WMIN
comp,nc=nd.label(A2)
L=np.zeros((ny,nx),np.int32); nxt=1; cells=[]; omitted_px=0; SEEDS=[]
def tess(m,n,yy,xx):
    P=np.c_[xx,yy].astype(float)
    if n==1: return np.ones(m.sum(),int),P.mean(0,keepdims=True)
    km=KMeans(n_clusters=n,n_init=3,random_state=0).fit(P)
    return km.labels_+1,km.cluster_centers_
def cell_stats(lab,m,S):
    # distance to cell edge: exact Voronoi bisector distance + distance to region border
    b=np.zeros_like(lab,bool)
    b[:,:-1]|=lab[:,:-1]!=lab[:,1:]; b[:-1,:]|=lab[:-1,:]!=lab[1:,:]
    Dedt=nd.distance_transform_edt((lab>0)&~b)*r
    Dbor=nd.gaussian_filter(nd.distance_transform_edt(np.pad(m,1))[1:-1,1:-1],0.7)*r
    yy,xx=np.nonzero(lab>0); P=np.c_[xx,yy].astype(float); li=lab[yy,xx]-1
    D=np.zeros(lab.shape)
    if len(S)>1:
        d2=((P[:,None,:]-S[None,:,:])**2).sum(-1); own=d2[np.arange(len(P)),li]
        sep=np.sqrt(((S[None,:,:]-S[li][:,None,:])**2).sum(-1)); sep[np.arange(len(P)),li]=np.inf
        q=(d2-own[:,None])/(2*sep); q[np.arange(len(P)),li]=np.inf; Dv=q.min(1)*r
        good=np.argmin(d2,1)==li
        Dv=np.where(good,Dv,Dedt[yy,xx])
    else: Dv=np.full(len(P),np.inf)
    D[yy,xx]=np.maximum(np.minimum(Dv,Dbor[yy,xx]),0)
    idx=np.arange(1,lab.max()+1)
    rin=np.asarray(nd.maximum(D,lab,idx)); area=np.asarray(nd.sum(lab>0,lab,idx))*r*r
    return D,rin,area
for c in range(1,nc+1):
    sl=nd.find_objects((comp==c).astype(np.int8))[0]
    sl=(slice(max(sl[0].start-2,0),sl[0].stop+2),slice(max(sl[1].start-2,0),sl[1].stop+2))
    m=comp[sl]==c; area=m.sum()*r*r
    if area<AMIN: omitted_px+=m.sum(); continue
    yy,xx=np.nonzero(m)
    n=max(1,int(round(area/CELL)))
    while True:
        lab=np.zeros(m.shape,np.int32); lab[yy,xx],S=tess(m,n,yy,xx)
        # keep each cell's largest connected piece, refill fragments geodesically
        keep=np.zeros_like(lab)
        for k in range(1,n+1):
            cc,ncc=nd.label(lab==k)
            if ncc==0: continue
            sz=np.bincount(cc.ravel())[1:]; keep[cc==np.argmax(sz)+1]=k
        lab=watershed(np.zeros(m.shape),keep,mask=m)
        D,rin,ar=cell_stats(lab,m,S)
        ok=(rin>=WMIN/2)&(ar>=AMIN)
        if ok.all() or n==1: break
        n-=1
    if not ok.all():   # single cell still too small -> leave flat
        omitted_px+=m.sum(); continue
    h=np.minimum(HMAX,KMAX*rin)
    Hc=np.where(lab>0,h[lab-1]*D/np.maximum(rin[lab-1],1e-6),0)
    Lg=np.where(lab>0,lab+nxt-1,0)
    SEEDS+=[(p[0]+sl[1].start,p[1]+sl[0].start) for p in S]
    L[sl]=np.where(m,Lg,L[sl])
    for k in range(n): cells.append(dict(comp=c,rin=float(rin[k]),area=float(ar[k]),h=float(h[k])))
    if c==1 or True:
        X_sl=Hc
    nxt+=n
    np.save('_tmp.npy',0) if False else None
    if 'X' not in dir(): X=np.zeros((ny,nx))
    X[sl]=np.where(m,Hc,X[sl])
# ---- pass 2: extend cells over thin border strips of A (no new pieces), recompute heights globally
L=watershed(np.zeros(L.shape),L,mask=A)
# islands of A with no element yet: one element each if they pass the same size rule
isl,ni=nd.label(A&(L==0)); DA=nd.gaussian_filter(nd.distance_transform_edt(np.pad(A,1))[1:-1,1:-1],0.7)*r
for i in range(1,ni+1):
    mm=isl==i
    if mm.sum()*r*r>=AMIN and DA[mm].max()>=WMIN/2:
        yy,xx=np.nonzero(mm); L[mm]=len(SEEDS)+1; SEEDS.append((xx.mean(),yy.mean()))
SE=np.array(SEEDS,float)
Dbor=nd.gaussian_filter(nd.distance_transform_edt(np.pad(A,1))[1:-1,1:-1],0.7)*r
b=np.zeros_like(L,bool); b[:,:-1]|=L[:,:-1]!=L[:,1:]; b[:-1,:]|=L[:-1,:]!=L[1:,:]
Dedt=nd.distance_transform_edt((L>0)&~b)*r
D=np.zeros(L.shape); ca,nca=nd.label(A)
for c in range(1,nca+1):
    mm=(ca==c)&(L>0)
    if not mm.any(): continue
    yy,xx=np.nonzero(mm); li=L[yy,xx]-1; labs=np.unique(li); Sl=SE[labs]
    loc=np.searchsorted(labs,li); P=np.c_[xx,yy].astype(float)
    if len(labs)>1:
        d2=((P[:,None,:]-Sl[None])**2).sum(-1); own=d2[np.arange(len(P)),loc]
        sep=np.sqrt(((Sl[None]-Sl[loc][:,None])**2).sum(-1)); sep[np.arange(len(P)),loc]=1
        q=(d2-own[:,None])/(2*sep); q[np.arange(len(P)),loc]=np.inf
        Dv=np.where(np.argmin(d2,1)==loc,q.min(1)*r,Dedt[yy,xx])
    else: Dv=np.full(len(P),np.inf)
    D[yy,xx]=np.maximum(np.minimum(Dv,Dbor[yy,xx]),0)
idx=np.arange(1,L.max()+1)
rin=np.asarray(nd.maximum(D,L,idx)); ar=np.asarray(nd.sum(L>0,L,idx))*r*r
hh=np.minimum(HMAX,KMAX*rin)
X=np.where(L>0,hh[np.maximum(L-1,0)]*D/np.maximum(rin[np.maximum(L-1,0)],1e-6),0)
cells=[dict(rin=float(a),area=float(b_),h=float(c_)) for a,b_,c_ in zip(rin,ar,hh)]
Hn=np.where(ins,Hb+X,-1)
np.save('Hvor_orig.npy',Hn); np.save('Xvor.npy',X); np.save('Lvor.npy',L)
json.dump(cells,open('vor_cells.json','w'))
t=2.3; H3=np.where(Hn<=t,Hn*0.5,Hn-t/2); H3=np.where(ins,H3,-1); np.save('H2.npy',H3)
rin=np.array([c['rin'] for c in cells]); ar=np.array([c['area'] for c in cells]); hh=np.array([c['h'] for c in cells])
print('elements',len(cells),'min width mm',2*rin.min(),'min area mm2',ar.min(),'area range',np.percentile(ar,[5,50,95]),
      'height',hh.min(),np.median(hh),hh.max())
print('pyramid area mm2',A.sum()*r*r,'covered',(L>0).sum()*r*r,'left flat (too thin/small)',(A&(L==0)).sum()*r*r)
gy,gx=np.gradient(np.where(ins,Hn,0),r)
sh=(np.clip(0.55+0.45*(-gx+gy)/np.sqrt(1+gx**2+gy**2),0,1)*255).astype(np.uint8)[::-1]
Image.fromarray(sh).save('vor_shade.png')
Image.fromarray(sh).crop((60,40,460,300)).resize((800,520)).save('vor_M.png')
Image.fromarray(sh).crop((380,430,780,690)).resize((800,520)).save('vor_B.png')
