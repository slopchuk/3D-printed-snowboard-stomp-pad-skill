import numpy as np, json
from scipy import ndimage as nd
r=0.1
import sys
REACH=float(sys.argv[1]) if len(sys.argv)>1 else 5.0
LOAD=float(sys.argv[2]) if len(sys.argv)>2 else 0.20
SINKMAX=2.5   # mm: deepest the boot rubber can sink
SINK=1.0
MU=0.3        # friction share on flat contact
WIN=1.5       # mm: averaging patch (about one boot lug)
ND=16
z=np.load('hf.npz'); ins0=z['H']>=0
thin=lambda A,ins: np.where(ins,np.where(A<=2.3,A*0.5,A-1.15),-1)
models={'Original':np.where(ins0,z['H'],-1),
        'Voronoi_v8':thin(np.load('Hvor_orig.npy'),ins0),
        'Voronoi_v9':np.load('Hv9_print.npy')}
def grip(H):
    ins=H>=0; Hs=np.where(ins,H,0)
    env=nd.maximum_filter(Hs,size=int(2*REACH/r)+1)
    D=np.where(ins,env-Hs,np.nan)                      # depth below the local high points
    k=5; Dc=D[:D.shape[0]//k*k,:D.shape[1]//k*k].reshape(D.shape[0]//k,k,D.shape[1]//k,k).transpose(0,2,1,3).reshape(D.shape[0]//k,D.shape[1]//k,-1)
    Dc=np.nanmin(Dc,axis=2)                            # 0.5 mm grid
    Dc=np.where(np.isnan(Dc),99,Dc)
    s=nd.percentile_filter(Dc,100*LOAD,size=int(2*REACH/(r*k))+1)   # sink until LOAD of the area touches
    s=np.clip(s,0.3,SINKMAX)
    s=nd.zoom(s,k,order=1); s=np.pad(s,((0,D.shape[0]-s.shape[0]),(0,D.shape[1]-s.shape[1])),mode='edge')
    s=np.maximum(s,0.3)
    C=np.clip((s-np.where(ins,D,99))/s,0,1)*ins          # contact depth 0..1
    gy,gx=np.gradient(Hs,r)
    R=[]
    for a in np.arange(ND)*2*np.pi/ND:
        bite=np.clip(gx*np.cos(a)+gy*np.sin(a),0,1.7)/1.7   # face pushed against when sliding in direction a
        R.append(nd.gaussian_filter(C*(MU+(1-MU)*bite),WIN/r))
    R=np.array(R)
    return R.mean(0)*ins, R.min(0)*ins, C
out={k:grip(H) for k,H in models.items()}
ref=np.percentile(out['Voronoi_v9'][0][out['Voronoi_v9'][2]>0],99)
refw=ref
stats={}
for k,(o,w,C) in out.items():
    S=np.clip(100*o/ref,0,100); Wk=np.clip(100*w/refw,0,100)
    touch=nd.distance_transform_edt(~(C>0.02))*r<=WIN
    S=np.where(touch,S,0); Wk=np.where(touch,Wk,0)
    np.save(f'grip_{k}.npy',S); np.save(f'gripweak_{k}.npy',Wk); np.save(f'touch_{k}.npy',touch)
    ins=models[k]>=0
    top=ins&(C>0.02)  # area the boot can reach
    stats[k]=dict(pad_mean=float(S[ins].mean()),contact_pct=float(100*(C[ins]>0.05).mean()),
                  reach_mean=float(S[top].mean()),weak_mean=float(Wk[top].mean()),
                  good_pct=float(100*(S[ins]>=50).mean()),dead_in_reach_pct=float(100*(S[top]<15).mean()))
    print(k,{a:round(b,1) for a,b in stats[k].items()})
json.dump(stats,open('grip_stats.json','w'))
