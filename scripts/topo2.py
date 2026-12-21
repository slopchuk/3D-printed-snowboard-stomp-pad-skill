import numpy as np
from scipy import ndimage as nd
from PIL import Image
z=np.load('hf.npz'); H=z['H']; r=float(z['r'])
ins=H>=0
X=np.load('Hlevel_orig.npy'); X=np.where(ins,X,0)
# classic hypsometric palette
stops=[(0.0,(46,110,64)),(1.0,(84,150,82)),(1.8,(140,186,104)),(2.4,(196,214,140)),(3.2,(232,222,150)),(4.0,(214,180,112)),(4.6,(176,128,78)),(4.95,(150,104,70)),(5.1,(240,238,232)),(5.3,(250,250,250))]
hs=np.array([s[0] for s in stops]); cs=np.array([s[1] for s in stops],float)
def render(X,scale=2):
    Xz=nd.zoom(X,scale,order=1); m=nd.zoom(ins.astype(float),scale,order=1)>0.5
    rgb=np.stack([np.interp(Xz,hs,cs[:,i]) for i in range(3)],-1)
    rr=r/scale; gy,gx=np.gradient(nd.gaussian_filter(Xz,1.0)*4,rr)
    L=np.array([-1,1,1.2]); L/=np.linalg.norm(L)
    n=np.stack([-gx,gy,np.ones_like(gx)],-1); n/=np.linalg.norm(n,axis=-1,keepdims=True)
    shade=np.clip(n@L,0,1); shade=0.55+0.6*shade
    rgb=rgb*shade[...,None]
    k=np.floor(Xz/0.25); e=(k!=np.roll(k,1,0))|(k!=np.roll(k,1,1))
    k1=np.floor(Xz/1.0); e1=(k1!=np.roll(k1,1,0))|(k1!=np.roll(k1,1,1))
    rgb[e]=rgb[e]*0.6+np.array([120,80,50])*0.4
    rgb[e1]=[95,60,35]
    rgb=np.clip(rgb,0,255); rgb[~m]=[214,232,242]   # water-blue outside
    return Image.fromarray(rgb.astype(np.uint8)[::-1])
render(X).save('viewer/topo_full.png')
Pl=nd.grey_opening(X,size=(5,5))
render(Pl).save('viewer/topo_flat.png')
render(X).crop((200,80,1300,760)).resize((1100,680)).save('topo2_crop.png')
