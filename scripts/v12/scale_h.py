import numpy as np,sys
from scipy import ndimage as nd
import cv2
W=float(sys.argv[1]);tag=sys.argv[2]
H=np.load('Hlevel_orig.npy');ins=H>=0;s=W/119.8;ny,nx=H.shape
i=nd.distance_transform_edt(~ins,return_distances=False,return_indices=True);F=H[i[0],i[1]].astype(np.float32)
sz=(int(round(nx*s)),int(round(ny*s)))
Z=cv2.resize(F,sz,interpolation=cv2.INTER_LINEAR);M=cv2.resize(cv2.GaussianBlur(ins.astype(np.float32),(0,0),1),sz,interpolation=cv2.INTER_CUBIC)>.5
G=cv2.GaussianBlur(Z,(0,0),.6*s);Z=np.where(Z>=5.149,5.15,np.minimum(G,5.15))
lab,n=nd.label(M);M=lab==1+np.argmax(np.bincount(lab.ravel())[1:])
np.save(f'Hs_{tag}.npy',np.where(M,Z,-1.).astype(float));print(tag,sz,round(s,3))
