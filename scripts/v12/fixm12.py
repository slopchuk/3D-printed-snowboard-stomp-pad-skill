import trimesh,pymeshfix,numpy as np,sys
from scipy import ndimage as nd
z=np.load('hf.npz')
for s,o in (('P170b','OnePiece170_v12_MasterSloper'),('P240Ab','TwoPiece240_v12_LEFT_MasterSloper'),('P240Bb','TwoPiece240_v12_RIGHT_MasterSloper')):
    m=trimesh.load(s+'.stl')
    f=pymeshfix.MeshFix(np.asarray(m.vertices),np.asarray(m.faces));f.repair(joincomp=False,remove_smallest_components=True)
    a=trimesh.Trimesh(f.points,f.faces,process=True);a.fix_normals()
    a.apply_translation(-np.r_[a.bounds.mean(0)[:2],a.bounds[0,2]]);a.export(f'out/{o}.stl')
    a=trimesh.load(f'out/{o}.stl');u,c=np.unique(a.edges_sorted,axis=0,return_counts=True)
    H=np.load(s+'.npy');ins=H>=0;ys,xs=np.nonzero(ins);cx=(xs.min()+xs.max())/2;cy=(ys.min()+ys.max())/2
    j,i=np.nonzero(nd.binary_erosion(ins,iterations=4));k=np.random.default_rng(0).choice(len(j),100000,replace=False);j,i=j[k],i[k]
    loc,ri,_=a.ray.intersects_location(np.c_[(i-cx)*.1,(j-cy)*.1,np.full(len(j),20.)],np.tile([0,0,-1.],(len(j),1)),multiple_hits=False)
    e=abs(loc[:,2]-H[j[ri],i[ri]])
    print(o,'watertight',a.is_watertight,a.is_winding_consistent,'bad',int((c!=2).sum()),a.extents.round(1),'cm3',round(a.volume/1000,1),'was',round(m.volume/1000,1),'hits',len(ri),'err p99/max',np.percentile(e,99).round(3),e.max().round(2))
