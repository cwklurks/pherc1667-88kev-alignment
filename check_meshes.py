"""Does the corrected mesh show the same papyrus as the 53 keV scan it was traced in?
For every mesh in PUBLISHED and CORRECTED (same folder names): small patches at fixed grid positions are read from the 88 keV scan along both meshes,
and from the 53 keV scan along the original position (the published transform undone). Reports the correlation with the 53 keV patch.
usage: python check_meshes.py PUBLISHED CORRECTED [picture.png] [patches per mesh]    needs numpy scipy tifffile numcodecs pillow"""
import os,sys,numpy as np,tifffile; from scipy import ndimage as ni
from check_registration import Arr,FIX,MOV,ap; from correct_mesh import PUB
M0=np.array(PUB); N=16; S=128                                       # a patch: 16 x 16 grid steps, drawn 128 x 128
def sample(A,p,f):                                                  # p in voxels of level 0, f = voxels of level 0 per voxel of A
    q=(p+.5)/f-.5; lo=np.floor(q.reshape(-1,3).min(0)).astype(int)-1; hi=np.ceil(q.reshape(-1,3).max(0)).astype(int)+2; c=A.read(lo[::-1],hi[::-1]); return ni.map_coordinates(c.astype('f4'),np.moveaxis(q-lo,-1,0)[::-1],order=1)
def ncc(a,b): a=a-a.mean(); b=b-b.mean(); return float((a*b).sum()/np.sqrt((a*a).sum()*(b*b).sum()+1e-9))
def load(d): return np.stack([tifffile.imread(os.path.join(d,a+'.tif')) for a in 'xyz'],-1).astype('f8')
if __name__=='__main__':
    pub,fix=sys.argv[1:3]; pic=sys.argv[3] if len(sys.argv)>3 else None; K=int(sys.argv[4]) if len(sys.argv)>4 else 4; F,G=Arr(FIX[0]+'0'),Arr(MOV[0]+'1'); R=[]; T=[]; empty=0
    for i,n in enumerate(sorted(os.listdir(pub))):
        a,b=load(f'{pub}/{n}'),load(f'{fix}/{n}'); ok=ni.minimum_filter((a[...,2]>0).astype('u1'),N+3)>0; rows=np.flatnonzero(ok.any(1)); rng=np.random.default_rng(100+i)
        for k in range(K):
            r=rows[int((k+.5)/K*len(rows))]; c=rng.choice(np.flatnonzero(ok[r])); g=np.meshgrid(np.linspace(r-N/2,r+N/2,S),np.linspace(c-N/2,c+N/2,S),indexing='ij')
            p,q=[np.stack([ni.map_coordinates(m[r-N//2-1:r+N//2+2,c-N//2-1:c+N//2+2,j],[g[0]-r+N//2+1,g[1]-c+N//2+1],order=1) for j in range(3)],-1) for m in (a,b)]
            f,u,v=sample(F,ap(M0,p),1),sample(G,p,2),sample(G,q,2)
            if min((x>0).mean() for x in (f,u,v))<.7: empty+=1; continue                          # mostly outside one of the masked scans
            x=(n.split('-on-')[0],r,int(c),float(np.linalg.norm(p-q,axis=-1).mean()*3.24),ncc(f,u),ncc(f,v)); R.append(x); T.append((x,f,u,v)); print('%s row %d column %d: mesh was off by %.0f um, match with the 53 keV scan %.2f -> %.2f'%x,flush=True)
    d=np.array([x[3:] for x in R]); print(f'{empty} patches left out, less than 70% inside both masked scans'); print(f'{len(R)} patches on {len({x[0] for x in R})} meshes. Match, median: published {np.median(d[:,1]):.2f}, corrected {np.median(d[:,2]):.2f}. Better on {(d[:,2]>d[:,1]+.01).sum()}, worse on {(d[:,2]<d[:,1]-.01).sum()}')
    for lo,hi in ((0,40),(40,80),(80,400)):
        s=(d[:,0]>=lo)&(d[:,0]<hi)
        if s.any(): print(f'  where the mesh was off by {lo} to {hi} um: {s.sum()} patches, {np.median(d[s,1]):.2f} -> {np.median(d[s,2]):.2f}')
    if pic:                                                         # of the patches with papyrus (contrast in the 53 keV scan), those at 1/8, 3/8, 5/8 and 7/8, sorted by how far the mesh was off
        from PIL import Image,ImageDraw,ImageFont; o=sorted((t for t in T if np.ptp(np.percentile(ni.gaussian_filter(t[1],2),[10,90]))>25),key=lambda t:t[0][3]); print(len(o),'of them with papyrus'); o=[o[int(len(o)*x)] for x in (.125,.375,.625,.875)]; W=300; H=Image.new('RGB',(4*(W+12)-12,3*(W+40)),'white'); D=ImageDraw.Draw(H); font=ImageFont.load_default(18)
        for j,(x,*t) in enumerate(o):
            for i,(a,s) in enumerate(zip(t,('53 keV scan',f'88 keV, published: {x[4]:.2f}',f'88 keV, corrected: {x[5]:.2f}'))):
                lo,hi=np.percentile(a,[1,99]); H.paste(Image.fromarray(np.clip((a-lo)/(hi-lo+1e-6)*255,0,255).astype('u1')).resize((W,W),Image.BICUBIC),(j*(W+12),i*(W+40)+30)); D.text((j*(W+12),i*(W+40)+6),s+(f', off by {x[3]/1000:.2f} mm' if i==0 else ''),(20,20,20),font)
        H.save(pic)
