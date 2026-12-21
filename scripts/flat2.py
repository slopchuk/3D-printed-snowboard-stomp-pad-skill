import numpy as np, sys
from scipy import ndimage as nd
from skimage.segmentation import watershed
from skimage.morphology import remove_small_holes
from PIL import Image
dmin=float(sys.argv[1])
z=np.load('hf.npz'); H=z['H']; r=float(z['r'])
P=np.load('lat.npz')['P']; Z=np.load('zones.npy')
ins=H>=0; Hf=np.where(ins,H,0)
Rel=remove_small_holes(nd.binary_closing(P,iterations=2),max_size=60)&ins
base0=nd.grey_opening(Hf,size=(33,33)); R0=(Hf-base0)*Rel
peaks=(R0==nd.maximum_filter(R0,21))&(R0>0.3)&Rel
mk,_=nd.label(peaks); lab=watershed(-Hf,mk,mask=Rel)
idx=np.arange(1,lab.max()+1)
rb=np.array(nd.labeled_comprehension(Hf,lab,idx,lambda a:np.percentile(a,5),float,0))
RB=np.zeros(lab.max()+1); RB[1:]=rb
F=np.where(lab>0,RB[lab],0.0)
S=nd.gaussian_filter(Hf,1.0); Lm=S>=3.4
step=None
D=nd.distance_transform_edt(Lm)*r
zone=np.where(Z>0, Z, 0)
# grow zones to cover nearby letter pixels
_,(iy,ix)=nd.distance_transform_edt(zone==0,return_indices=True)
zg=np.where(Lm,zone[iy,ix],0)
Pl=np.zeros_like(Hf)
for k in range(1,zg.max()+1):
    m=(lab>0)&(zone==k)
    if not m.any(): continue
    num=nd.gaussian_filter(F*m,20); den=nd.gaussian_filter(m.astype(float),20)
    sel=zg==k
    Pl[sel]=num[sel]/np.maximum(den[sel],1e-6)
mask=nd.binary_dilation(Rel,iterations=10)&Lm&(D>dmin)&(zg>0)
Hn=np.where(mask&(Hf>Pl-0.2),Pl,Hf)
np.save('Hflat_orig.npy',np.where(ins,Hn,-1))
t=2.3; H3=np.where(Hn<=t,Hn*0.5,Hn-t/2); H3=np.where(ins,H3,-1); np.save('H2.npy',H3)
gy,gx=np.gradient(np.where(ins,Hn,0),r)
sh=(np.clip(0.55+0.45*(-gx+gy)/np.sqrt(1+gx**2+gy**2),0,1)*255).astype(np.uint8)[::-1]
Image.fromarray(sh).crop((50,20,520,330)).resize((940,620)).save('flat_crop.png')
Image.fromarray(sh).crop((380,430,780,690)).resize((800,520)).save('flat_cropB.png')
Image.fromarray(sh).save('flat_shade.png')
