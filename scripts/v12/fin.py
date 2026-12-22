import numpy as np,cv2
from scipy import ndimage as nd
from skimage.graph import route_through_array
from sc import full
H,X=full('s170','s170_f');np.save('P170.npy',H)
H,X=full('s240','s240_f');np.save('P240.npy',H);ins=H>=0
k=5;ny,nx=H.shape;h=H[:ny//k*k,:nx//k*k].reshape(ny//k,k,nx//k,k).max((1,3))
hm=H[:ny//k*k,:nx//k*k].reshape(ny//k,k,nx//k,k).mean((1,3))
L=hm>=3.1;d=nd.distance_transform_edt(L)*.5;c=np.where(L,60+20*d,np.where(hm>1.45,1+3*np.clip(hm-1.45,0,2),1.));c[h<0]=.3
xc=np.arange(c.shape[1])*.5;c+=.02*np.abs(xc-120);c[:,xc<72]=1e5;c[:,xc>168]=1e5
c=np.pad(c,((1,1),(0,0)),constant_values=.01)
p,cost=route_through_array(c,(0,240),(c.shape[0]-1,240),fully_connected=True,geometric=True)
p=np.array(p,float);p[:,0]-=1;q=np.c_[nd.gaussian_filter1d(p[:,1],1.5),nd.gaussian_filter1d(p[:,0],1.5)]
q=np.vstack([[q[0,0],-5],q,[q[-1,0],c.shape[0]+5]])
poly=np.vstack([q,[[-9,c.shape[0]+5],[-9,-5]]])*k+k/2
M=np.zeros(H.shape,np.uint8);cv2.fillPoly(M,[np.round(poly*16).astype(np.int32)],1,shift=4);M=M>0
sd=np.where(M,nd.distance_transform_edt(M),-nd.distance_transform_edt(~M))
out={}
for n,m in (('A',sd>1),('B',sd<-1)):
    m=m&ins;lab,z=nd.label(m);s=np.bincount(lab.ravel())[1:];m2=lab==1+np.argmax(s)
    op=nd.binary_opening(m2,iterations=1);ys,xs=np.nonzero(m2)
    print(n,'pieces',z,'lost mm2',(m.sum()-m2.sum())*.01,'size',np.ptp(xs)*.1,np.ptp(ys)*.1);np.save(f'P240{n}.npy',np.where(m2,H,-1));out[n]=m2
sm=nd.binary_dilation(M)&~M&ins;print('seam mm',sm.sum()*.1,'through letters mm',(sm&(H>=3.2)).sum()*.1,'grip mm',(sm&(X>0)).sum()*.1)
def rel(H):
    A=np.where(H>=0,H,0)[::-1];gy,gx=np.gradient(A,.1);v=np.clip((-gx+gy+1)/3**.5/np.sqrt(1+gx**2+gy**2),0,1)
    v=np.clip(.2+.9*v*np.interp(A,[0,1.2,3.2,6.7],[.5,.62,.85,1]),0,1);im=np.stack([v*.98,v*.96,v*.9],-1);im[(H<0)[::-1]]=1;return im
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
a=rel(np.load('P170.npy'));b=rel(H);b[out['A'][::-1]]*=[.8,.92,1.];b[(nd.binary_dilation(sm,iterations=4)&ins)[::-1]]=[.95,.2,.1]
f=plt.figure(figsize=(12,16));w=.95
for im,y,s,t in ((a,.6,170/240,'OnePiece 170 x 101 mm'),(b,.03,1,'TwoPiece 240 x 143 mm: red = seam, two pieces')):
    ax=f.add_axes([.5-w*s/2,y,w*s,w*s*im.shape[0]/im.shape[1]*12/16]);ax.imshow(im);ax.axis('off');ax.set_title(t,fontsize=15)
f.savefig('out/Preview_BigSizes_v11.png',dpi=95)
