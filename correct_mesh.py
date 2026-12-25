"""Move a published PHerc1667 "-on-20231107190228-3.24um.tifxyz" mesh to where the papyrus really is in that volume.
usage: python correct_mesh.py <in tifxyz dir> <out dir>     (needs numpy, tifffile, imagecodecs; run from any folder)
The published mesh is inv(M_published)(mesh traced on 20231117161658). Undo that and apply inv(M_repaired): p_new = inv(M_repaired) M_published p."""
import sys,os,json,numpy as np,tifffile
PUB=[[0.4155922380047027,0.003183129908139097,-0.0008521399929353689,69.06699837569994],[0.0003993645079494003,0.41809799461101,0.0030482254825336804,-60.87277464176055],[0.0021139334228769953,-0.00018336409867937136,0.41337991244719396,58.3979422734862]]
REP=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'transform.json')))['transformation_matrix']
h=lambda M:np.vstack([np.array(M,float),[0,0,0,1]]); C=(np.linalg.inv(h(REP))@h(PUB))[:3]
def area(P,ok):
    """Area in square voxels as in the published meta.json: every cell is cut from its first to its last corner, and each of the two triangles counts if its corners exist."""
    s=0.
    for i in range(len(ok)-1):
        a,b,c,d=(P[j,k].astype('f8') for j,k in ((i,slice(None,-1)),(i,slice(1,None)),(i+1,slice(None,-1)),(i+1,slice(1,None)))); both=ok[i,:-1]&ok[i+1,1:]
        for q,there in ((b,ok[i,1:]),(c,ok[i+1,:-1])): t=both&there; s+=np.linalg.norm(np.cross(q[t]-a[t],d[t]-a[t]),axis=1).sum()/2
    return float(s)
if __name__=='__main__':
    src,dst=sys.argv[1:3]; os.makedirs(dst,exist_ok=False); X=[tifffile.imread(os.path.join(src,a+'.tif')) for a in 'xyz']; ok=~np.all([x==-1 for x in X],0)      # nodes without a surface are -1 in all three. Others may lie outside the scan and stay, as in the published mesh
    Y=[np.where(ok,sum(C[r,c]*X[c].astype('f8') for c in range(3))+C[r,3],-1).astype('f4') for r in range(3)]
    for a,y in zip('xyz',Y): tifffile.imwrite(os.path.join(dst,a+'.tif'),y,compression='lzw',tile=(1024,1024) if min(y.shape)>=1024 else None)
    m=json.load(open(os.path.join(src,'meta.json'))); m['area_vx2']=area(np.stack(Y,-1),ok); m['bbox']=[[float(y[ok].min()) for y in Y],[float(y[ok].max()) for y in Y]]; json.dump(m,open(os.path.join(dst,'meta.json'),'w'),indent=1)
    d=np.sqrt(sum((y[ok].astype('f8')-x[ok])**2 for x,y in zip(X,Y)))*3.24; print(f'{ok.sum()} points moved by median {np.median(d):.1f} um, max {d.max():.1f} um; bbox now {m["bbox"]}')
