import numpy as np, json
from scipy import ndimage as nd
from PIL import Image
# printed heights (thin-base) of Voronoi_v8 and CleanLetters_v7
z=np.load('hf.npz'); H0=z['H']; r=float(z['r']); ins=H0>=0
t=2.3; thin=lambda A: np.where(ins, np.where(A<=t, A*0.5, A-t/2), -1)
H=np.load('Hv9_print.npy'); H7=thin(np.load('Hlevel_orig.npy'))
X=np.load('X2_all.npy')
Hs=np.where(ins,H,0); gy,gx=np.gradient(Hs,r); slope=np.degrees(np.arctan(np.hypot(gx,gy)))
D=nd.distance_transform_edt(ins)*r
L=np.zeros(H.shape,np.uint8)
NAMES={2:'Outer rim',3:'Middle layer',4:'Hole floors',5:'Letter wall',6:'Letter shoulder',7:'Letter top',8:'Grip elements'}
L[ins]=5
L[ins&(H<1.5)]=3
L[ins&(D<1.0)&(H<1.1)]=2
pk=nd.binary_opening(ins&(H>=1.6)&(H<1.9)&(slope<15),iterations=2)
lab,n=nd.label(pk); big=np.r_[False,np.bincount(lab.ravel())[1:]*r*r>=1.0]
pk=nd.binary_dilation(big[lab],iterations=1)&ins&(H>=1.55)&(H<1.95)
L[pk]=4
L[ins&(H>=2.7)]=6
L[ins&(H>=3.99)]=7
L[X>0]=8
np.save('layers.npy',L)
stats={}
for k,nm in NAMES.items():
    m=L==k; stats[k]=dict(name=nm,area=round(float(m.sum()*r*r)),lo=round(float(H[m].min()),2),hi=round(float(H[m].max()),2))
    print(k,stats[k])
json.dump(stats,open('layer_stats.json','w'))
# layer picture
COL={0:(255,255,255),2:(107,127,143),3:(140,192,132),4:(242,193,78),5:(150,85,35),6:(227,155,92),7:(243,239,230),8:(42,91,215)}
rgb=np.zeros(H.shape+(3,),float)
for k,c in COL.items(): rgb[L==k]=c
sh=np.clip(0.75+0.25*(-gx+gy)/np.sqrt(1+gx**2+gy**2),0.6,1.05)
rgb[ins]*=sh[ins,None]
edge=(L!=np.roll(L,1,0))|(L!=np.roll(L,1,1))
rgb[edge&ins]=rgb[edge&ins]*0.55
rgb=np.clip(rgb,0,255).astype(np.uint8)
im=Image.fromarray(rgb[::-1]).resize((H.shape[1]*2,H.shape[0]*2),Image.NEAREST); im.save('viewer/layers.png')
# heights for the viewer: printed mm*100 in R,G; layer id in B
def enc(A,B):
    hm=np.round(np.where(ins,A,0)*100).astype(np.uint16)
    return Image.fromarray(np.stack([hm>>8,hm&255,B],-1).astype(np.uint8)[::-1])
enc(H,L).save('viewer/h_full.png'); enc(H7,np.zeros_like(L)).save('viewer/h_flat.png')
# map pictures in printed heights
stops=[(0.0,(46,110,64)),(0.5,(84,150,82)),(0.9,(140,186,104)),(1.25,(196,214,140)),(2.05,(232,222,150)),(2.85,(214,180,112)),(3.45,(176,128,78)),(3.8,(150,104,70)),(3.95,(240,238,232)),(4.15,(236,234,230)),(4.9,(140,172,222)),(5.8,(40,80,180))]
hs=np.array([s[0] for s in stops]); cs=np.array([s[1] for s in stops],float)
def render(A,scale=2):
    A=np.where(ins,A,0); Az=nd.zoom(A,scale,order=1); m=nd.zoom(ins.astype(float),scale,order=1)>0.5
    c=np.stack([np.interp(Az,hs,cs[:,i]) for i in range(3)],-1)
    gy,gx=np.gradient(nd.gaussian_filter(Az,1.0)*4,r/scale)
    Lv=np.array([-1,1,1.2]); Lv/=np.linalg.norm(Lv)
    nrm=np.stack([-gx,gy,np.ones_like(gx)],-1); nrm/=np.linalg.norm(nrm,axis=-1,keepdims=True)
    c*=(0.55+0.6*np.clip(nrm@Lv,0,1))[...,None]
    k=np.floor(Az/0.25); e=(k!=np.roll(k,1,0))|(k!=np.roll(k,1,1))
    k1=np.floor(Az/1.0); e1=(k1!=np.roll(k1,1,0))|(k1!=np.roll(k1,1,1))
    c[e]=c[e]*0.6+np.array([120,80,50])*0.4; c[e1]=[95,60,35]
    c=np.clip(c,0,255); c[~m]=[214,232,242]
    return Image.fromarray(c.astype(np.uint8)[::-1])
render(H).save('viewer/topo_full.png'); render(H7).save('viewer/topo_flat.png')
