import numpy as np, trimesh, fast_simplification as fs, sys
z=np.load('hf.npz'); r=float(z['r']); x0=float(z['x0']); y0=float(z['y0'])
H=np.load('H2.npy'); ny,nx=H.shape
ins=H>=0
q=ins[:-1,:-1]&ins[1:,:-1]&ins[:-1,1:]&ins[1:,1:]   # quads fully inside
vid=-np.ones(H.shape,int)
used=np.zeros(H.shape,bool); used[:-1,:-1]|=q; used[1:,:-1]|=q; used[:-1,1:]|=q; used[1:,1:]|=q
vid[used]=np.arange(used.sum())
jj,ii=np.nonzero(used)
top=np.c_[x0+ii*r, y0+jj*r, H[used]]
nv=len(top)
bot=top.copy(); bot[:,2]=0
qj,qi=np.nonzero(q)
a=vid[qj,qi]; b=vid[qj,qi+1]; c=vid[qj+1,qi+1]; d=vid[qj+1,qi]
ft=np.r_[np.c_[a,b,c],np.c_[a,c,d]]
fb=ft[:,::-1]+nv
# boundary edges of top surface
e=np.r_[ft[:,[0,1]],ft[:,[1,2]],ft[:,[2,0]]]
key=np.sort(e,1); u,inv,cnt=np.unique(key,axis=0,return_inverse=True,return_counts=True)
be=e[cnt[inv.ravel()]==1]
fw=np.r_[np.c_[be[:,1],be[:,0],be[:,0]+nv],np.c_[be[:,1],be[:,0]+nv,be[:,1]+nv]]
V=np.r_[top,bot]; F=np.r_[ft,fb,fw]
m=trimesh.Trimesh(V,F,process=True)
print('raw', len(m.faces), m.is_watertight, m.volume)
vs,fs_=fs.simplify(m.vertices.astype(np.float32),m.faces.astype(np.int32),target_reduction=1-float(sys.argv[2])/len(m.faces))
m2=trimesh.Trimesh(vs,fs_,process=True)
m2.fix_normals()
print('simp', len(m2.faces), m2.is_watertight, m2.volume, m2.extents)
m2.export(sys.argv[1])
