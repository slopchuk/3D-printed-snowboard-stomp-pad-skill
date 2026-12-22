import numpy as np,trimesh
from scipy import ndimage as nd
from sc import pre
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from matplotlib.patches import Patch
g={};exec(pre.replace("import sys\n","import sys\nsys.argv=['x','5','0.2']\n"),g)
COL=[(214,48,39),(253,141,60),(254,217,92),(69,140,200)];LAB=['Highest, all the same height','Up to 0.5 mm lower','0.5 to 1 mm lower','More than 1 mm lower']
def shade(H):
    A=np.where(H>=0,H,0);gy,gx=np.gradient(A,.1);return np.clip(.62+.5*np.clip((-gx+gy+1)/3**.5/np.sqrt(1+gx**2+gy**2),0,1),0,1.1)
f=plt.figure(figsize=(17,12.6));cm=plt.get_cmap('turbo')
for r_,(p,t,name) in enumerate((('P170','s170_f','OnePiece170_v12'),('P240','s240_f','TwoPiece240_v12'))):
    H=np.load(p+'b.npy');L=np.load(f'L2_{t}.npy');ins=H>=0;n=L.max();h=np.asarray(nd.maximum(H,L,np.arange(1,n+1)));d=np.round(h.max()-h,2)
    k=np.where(d<.01,0,np.where(d<=.5,1,np.where(d<=1,2,3)));cnt=np.bincount(k,minlength=4)
    base=np.stack([np.interp(H,[0,1.3,3.24],[120,150,205])]*3,-1);rgb=np.where((L>0)[...,None],np.array(COL)[np.r_[0,k][L]],base)*shade(H)[...,None];rgb[~ins]=255
    o,w,C=g['grip'](H);S=100*o/np.percentile(o[C>.02],98);T=(nd.distance_transform_edt(C<=.02)*.1<=1.5)&(H>=3.2)
    G=np.where((T&ins)[...,None],cm(.08+.92*np.clip(S/100,0,1))[...,:3]*255,base)*shade(H)[...,None];G[~ins]=255
    if p=='P240':
        a=np.load('P240A.npy')>=0;b=np.load('P240B.npy')>=0;sm=nd.binary_dilation(ins&~a&~b,iterations=3)&ins;rgb[sm]=20;G[sm]=20
    y=.53-.485*r_
    for c,(im,ti) in enumerate(((rgb,f'{name}: height of each peak'),(G,f'{name}: where the boot grips (grey = barely touches)'))):
        ax=f.add_axes([.01+.495*c,y,.485,.405]);ax.imshow(np.clip(im,0,255).astype(np.uint8)[::-1]);ax.axis('off');ax.set_title(ti,fontsize=15)
    f.legend(handles=[Patch(color=np.array(c)/255,label=f'{l} ({v})') for c,l,v in zip(COL,LAB,cnt)],loc='center',bbox_to_anchor=(.25,y-.012),ncol=2,frameon=False,fontsize=11)
    ax=f.add_axes([.62,y-.012,.25,.012]);ax.imshow(cm(.08+.92*np.linspace(0,1,256))[None],aspect='auto');ax.axis('off');f.text(.615,y-.006,'weaker',ha='right',va='center',fontsize=11);f.text(.875,y-.006,'stronger',va='center',fontsize=11)
    print(name,cnt)
    if p=='P170':
        m=trimesh.load('out/OnePiece170_v12_MasterSloper.stl');ys,xs=np.nonzero(ins);v=m.vertices
        i=np.clip(np.round(v[:,0]*10+(xs.min()+xs.max())/2),0,H.shape[1]-1).astype(int);j=np.clip(np.round(v[:,1]*10+(ys.min()+ys.max())/2),0,H.shape[0]-1).astype(int)
        c=np.where((L[j,i]>0)[:,None]&(v[:,2]>3.25)[:,None],np.array(COL)[np.r_[0,k][L[j,i]]],np.stack([np.interp(v[:,2],[0,1.3,3.24],[120,150,205])]*3,-1)).astype(np.uint8)
        m.visual=trimesh.visual.ColorVisuals(m,vertex_colors=np.c_[c,np.full(len(c),255,np.uint8)]);m.export('out/Heatmap_v12_OnePiece170.glb')
f.savefig('out/Heatmap_v12_both_sizes.png',dpi=100)
