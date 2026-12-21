import numpy as np
from scipy import ndimage as nd
from PIL import Image
T,T2=5.15,2.37
z=np.load('hf.npz'); r=float(z['r'])
Hn=np.load('Hflat_orig.npy'); ins=Hn>=0; X=np.where(ins,Hn,0)
gy,gx=np.gradient(nd.gaussian_filter(X,1),r); g=np.hypot(gx,gy)
def field(m,s=30):
    m=nd.binary_opening(m,iterations=2)
    den=nd.gaussian_filter(m.astype(float),s); num=nd.gaussian_filter(X*m,s)
    f=num/np.maximum(den,1e-6)
    # fill empty areas with nearest valid
    ok=den>1e-3; _,(iy,ix)=nd.distance_transform_edt(~ok,return_indices=True)
    return f[iy,ix]
Ltop=field(ins&(np.abs(X-T)<0.13)&(g<0.1))
Lmid=field(ins&(np.abs(X-T2)<0.2)&(g<0.1))
Ct,Cm=T-Ltop,0*Lmid
corr=np.where(X<=1.6,0,
     np.where(X<Lmid,Cm*(X-1.6)/np.maximum(Lmid-1.6,0.1),
     np.where(X<=Ltop,Cm+(Ct-Cm)*(X-Lmid)/np.maximum(Ltop-Lmid,0.1),Ct)))
Y=X+corr
Y=np.where(np.abs(Y-T)<0.06,T,Y); Y=np.where(np.abs(Y-T2)<0.06,T2,Y)
Y=np.where(ins,Y,-1); np.save('Hlevel_orig.npy',Y)
t=2.3; H3=np.where(Y<=T2+0.001,np.where(Y<=t,Y*0.5,Y-t/2),Y-t/2); H3=np.where(ins,H3,-1); np.save('H2.npy',H3)
for nm,L,TT in [('top',Ltop,T),('mid',Lmid,T2)]:
    m=ins&(np.abs(X-TT)<0.15)&(g<0.1); m2=ins&(np.abs(Y-TT)<0.15)&(g<0.1)
    print(nm,'std before %.3f after %.3f'%(X[m].std(),Y[m2].std()))
def dev(A,TT,tol):
    d=np.where(ins&(np.abs(A-TT)<tol),A-TT,np.nan); rgb=np.full(A.shape+(3,),235.0)
    m=~np.isnan(d); v=np.clip(d[m]/0.12,-1,1)
    rgb[m]=np.stack([128+127*v,128-60*np.abs(v),128-127*v],-1); return rgb.astype(np.uint8)[::-1]
rows=[dev(X,T,0.2),dev(Y,T,0.2),dev(X,T2,0.25),dev(Y,T2,0.25)]
sep=np.full((8,X.shape[1],3),255,np.uint8)
Image.fromarray(np.vstack([rows[0],sep,rows[1],sep,rows[2],sep,rows[3]])).resize((700,1700)).save('level_cmp.png')
# fill isolated dips inside letter tops
X2=np.where(ins,Y,0)
Lm=nd.gaussian_filter(X2,1.0)>=3.4; D=nd.distance_transform_edt(Lm)*r
gy,gx=np.gradient(nd.gaussian_filter(X2,1),r); g=np.hypot(gx,gy)
dip=Lm&(D>1.0)&(X2>4.7)&(X2<5.09)&(g<0.35)
lab,n=nd.label(dip); sz=nd.sum(dip,lab,range(1,n+1))*r*r
big=np.isin(lab,np.where(sz>1)[0]+1)
big=nd.binary_dilation(big,iterations=3)&Lm&(D>0.8)&(X2>4.6)
w=nd.gaussian_filter(big.astype(float),2)*Lm
Yf=X2+(T-X2)*np.clip(w*1.5,0,1)*(X2<T)
Y=np.where(ins,Yf,-1); np.save('Hlevel_orig.npy',Y)
H3=np.where(Y<=2.3,Y*0.5,Y-2.3/2); H3=np.where(ins,H3,-1); np.save('H2.npy',H3)
rows=[dev(X,T,0.2),dev(Y,T,0.2)]
Image.fromarray(np.vstack([rows[0],sep,rows[1]])).resize((700,850)).save('level_cmp.png')
print('dips filled', (sz>1).sum())
