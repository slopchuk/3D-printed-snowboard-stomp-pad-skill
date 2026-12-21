import numpy as np, json
from PIL import Image
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
r=0.1; cm=plt.get_cmap('turbo'); z=np.load('hf.npz'); ins=z['H']>=0
def hk(k):
    if k=='Voronoi_v9': return np.load('Hv9_print.npy')
    if k=='Voronoi_v8': A=np.load('Hvor_orig.npy'); return np.where(ins,np.where(A<=2.3,A*0.5,A-1.15),-1)
    return np.where(ins,z['H'],-1)
def render(k,which='grip',scale=2):
    S=np.load(f'{which}_{k}.npy'); T=np.load(f'touch_{k}.npy'); Hs=np.where(ins,hk(k),0); gy,gx=np.gradient(Hs,r)
    sh=np.clip(0.75+0.3*(-gx+gy)/np.sqrt(1+gx**2+gy**2),0.55,1.1)
    rgb=cm(0.08+0.92*np.clip(S/100,0,1))[...,:3]*255
    g=np.interp(Hs,[0,6],[120,200]); rgb[ins&~T]=np.stack([g,g,g],-1)[ins&~T]
    rgb=rgb*sh[...,None]; rgb[~ins]=[214,232,242]
    im=Image.fromarray(np.clip(rgb,0,255).astype(np.uint8)[::-1]); return im.resize((im.width*scale,im.height*scale),Image.BILINEAR)
render('Voronoi_v9').save('viewer/grip.png'); render('Voronoi_v9','gripweak').save('viewer/gripweak.png')
S=np.load('grip_Voronoi_v9.npy'); W=np.load('gripweak_Voronoi_v9.npy'); T=np.load('touch_Voronoi_v9.npy')
assert (W<=S+1).all()
Image.fromarray(np.stack([np.round(S),np.round(W),T*255],-1).astype(np.uint8)[::-1]).save('viewer/gripdata.png')
st=json.load(open('grip_stats.json'))
f,ax=plt.subplots(1,3,figsize=(18,4.6))
for a,k in zip(ax,['Original','Voronoi_v8','Voronoi_v9']):
    a.imshow(render(k,scale=1)); a.axis('off'); a.set_title(f"{k}: average {st[k]['reach_mean']:.0f}/100 where the boot touches",fontsize=12)
f.tight_layout(); f.savefig('GripCompare_Original_v8_v9.png',dpi=70)
print('ok')
