"""PHerc1667: the published 88 keV -> 53 keV registration (20231107190228 -> 20231117161658, r1) misses by up to ~200 um.
Cuts random cubes from the 53 keV scan, finds the same papyrus in the 88 keV scan by 3-D correlation, and measures how far each transform is off.
usage: python check_registration.py [repaired transform.json] [cubes] [seed] [from depth quantile] [to]    needs numpy scipy numcodecs; downloads ~15 MB per cube"""
import os,sys,json,gzip,itertools,urllib.request,urllib.error,concurrent.futures as cf,numpy as np,numcodecs
from scipy import ndimage as ni,signal as sg
S3='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1667/'; V='https://data.aws.ash2txt.org/samples/PHerc1667/volumes/'
FIX=(V+'20231117161658-7.910um-53keV-masked.zarr/',7.91); MOV=(V+'20231107190228-3.240um-88keV-masked.zarr/',3.24)
def get(u):
    try: b=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=60).read()
    except urllib.error.HTTPError as e:
        if e.code in(403,404): return None
        raise
    return gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b
class Arr:
    def __init__(s,u): s.u=u; m=json.loads(get(u+'/.zarray')); s.shape,s.c,s.sep=m['shape'],m['chunks'],m.get('dimension_separator','.'); s.k=numcodecs.get_codec(m['compressor']) if m['compressor'] else None; assert m['dtype']=='|u1'
    def read(s,lo,hi):
        lo,hi=np.array(lo),np.array(hi); o=np.zeros(hi-lo,'u1')
        def one(i):
            b=get(s.u+'/'+s.sep.join(map(str,i)))
            if b is None: return
            a=np.frombuffer(s.k.decode(b) if s.k else b,'u1').reshape(s.c); c0=np.array(i)*s.c; l=np.maximum(lo,c0); h=np.minimum(hi,c0+s.c); o[tuple(slice(p,q) for p,q in zip(l-lo,h-lo))]=a[tuple(slice(p,q) for p,q in zip(l-c0,h-c0))]
        L=np.maximum(lo,0); H=np.minimum(hi,s.shape)
        if (H<=L).any(): return o
        with cf.ThreadPoolExecutor(int(os.environ.get("NT",4))) as ex: list(ex.map(one,itertools.product(*[range(l//c,(h-1)//c+1) for l,h,c in zip(L,H,s.c)])))
        return o
ap=lambda M,p:p@M[:,:3].T+M[:,3]                                   # points are xyz, voxels of level 0
inv=lambda M:np.linalg.inv(np.vstack([M,[0,0,0,1]]))[:3]
hp=lambda a:ni.gaussian_filter(a.astype('f4'),1)-ni.gaussian_filter(a.astype('f4'),6)
def offset(M,c,F,G,n=64,R=32):
    """how far (um) the papyrus that M sends to c (xyz) really is from c"""
    N=n+2*R; g=np.stack(np.meshgrid(*[np.arange(N)-N/2+x for x in c[::-1]],indexing='ij'),-1)[...,::-1]   # xyz grid, one 53 keV voxel apart
    f=F.read(np.array(c[::-1])-n//2,np.array(c[::-1])+n//2)
    if (f>0).mean()<.8: return None
    q=(ap(inv(M),g.reshape(-1,3))+.5)/2-.5; lo=np.floor(q.min(0)).astype(int)-1; hi=np.ceil(q.max(0)).astype(int)+2                # 88 keV level 1 = 6.48 um
    m=G.read(lo[::-1],hi[::-1]); m=ni.map_coordinates(m.astype('f4'),(q-lo).T[::-1],order=1).reshape(N,N,N)
    if (m>0).mean()<.8: return None
    t=hp(f)[6:-6,6:-6,6:-6]; m=hp(m)[6:-6,6:-6,6:-6]; t=t-t.mean(); one=np.ones_like(t); cc=lambda a,b:sg.fftconvolve(a,b[::-1,::-1,::-1],'valid')
    v=np.maximum(cc(m*m,one)-cc(m,one)**2/one.size,1e-3); z=cc(m,t)/np.sqrt(v*(t*t).sum()); i=np.unravel_index(z.argmax(),z.shape); w=z.copy(); w[tuple(slice(max(0,k-4),k+5) for k in i)]=-1
    if z[i]<.5 or z[i]-w.max()<.1 or any(k in(0,2*R) for k in i): return None                                    # keep unambiguous matches only
    return np.linalg.norm((np.array(i)-R))*FIX[1],float(z[i])
if __name__=='__main__':
    T={'published':np.array(json.loads(get(S3+'transforms/20231107190228-to-20231117161658-r1/fit/transform.json'))['transformation_matrix'])}
    if len(sys.argv)>1: d=json.load(open(sys.argv[1])); T['repaired']=np.array(d.get('transformation_matrix') or d['params'],float)[:3]   # also reads the older format with 'params'
    n=int(sys.argv[2]) if len(sys.argv)>2 else 12; rng=np.random.default_rng(int(sys.argv[3]) if len(sys.argv)>3 else 2024); F,G=Arr(FIX[0]+'0'),Arr(MOV[0]+'1'); O=Arr(FIX[0]+'5'); ov=O.read([0]*3,O.shape)
    P=np.argwhere(ni.binary_erosion(ov>0,iterations=2)); R={k:[] for k in T}; done=0
    for z in np.linspace(*([float(v) for v in sys.argv[4:6]] or (.02,.98)),n):
        for _ in range(4):
            S=P[np.abs(P[:,0]-np.quantile(P[:,0],z))<=1]; c=((S[rng.integers(len(S))]+.5)*32).astype(int)[::-1]; r={k:offset(M,c,F,G) for k,M in T.items()}
            if r.get('repaired') or r['published']: break
        else: print('no unambiguous cube near depth quantile %.2f'%z); continue
        print('53 keV xyz',c.tolist(),' | '.join(f'{k}: off by {v[0]:.0f} um (corr {v[1]:.2f})' if v else f'{k}: no match within 250 um' for k,v in r.items()),flush=True)
        for k,v in r.items():
            if v: R[k].append(v[0])
    for k,v in R.items(): print(f'{k}: {len(v)} cubes, median {np.median(v):.0f} um, max {max(v):.0f} um')
