"""Fixed position Chandra aperture audit. Requires numpy and astropy.
Run with no options to print CSV from pinned public products. Optional
--raw DIR reads verified local files. --patches DIR caches small cutouts.
"""
import argparse, csv, hashlib, io, gzip, sys, urllib.request
from pathlib import Path
from math import sin,cos,radians,degrees
import numpy as np
from astropy.io import fits

HERE=Path(__file__).resolve().parent
TARGETS={'A':(10.5638,41.1135),
         'reference':(10.793060268236816,41.29050370917079)}
# Fixed sky tangent-plane offsets from requested coordinates, east and north.
def offsets(events,ra,dec):
    h=events.header
    ids=[str([c.lower() for c in events.columns.names].index(k)+1) for k in ('x','y')]
    assert [h['TCTYP'+i] for i in ids]==['RA---TAN','DEC--TAN']
    a0,d0=[radians(h['TCRVL'+i]) for i in ids]
    da,d=radians(ra)-a0,radians(dec)
    z=sin(d)*sin(d0)+cos(d)*cos(d0)*cos(da)
    assert z>0.999
    xy=cos(d)*sin(da)/z,(sin(d)*cos(d0)-cos(d)*sin(d0)*cos(da))/z
    return [(np.asarray(events.data[k],float)-h['TCRPX'+i])*h['TCDLT'+i]*3600-degrees(v)*3600
            for k,i,v in zip(('x','y'),ids,xy)]

def extract(row,raw,keys):
    path=raw/row['url'].split('/')[-1] if raw else None
    data=path.read_bytes() if path else urllib.request.urlopen(row['url'],timeout=180).read()
    if hashlib.sha256(data).hexdigest()!=row['sha256']:
        raise ValueError('Input changed, check archive revision for '+row['obs'])
    out={}
    with fits.open(io.BytesIO(gzip.decompress(data))) as hd:
        ev=hd['EVENTS']
        h=ev.header
        a=ev.data
        assert int(h['OBS_ID'])==int(row['obs']) and h['TIMESYS']=='TT'
        cam=h['INSTRUME'].strip()
        out.update(camera=cam,exposure=h['EXPOSURE'],split=(h['TSTART']+h['TSTOP'])/2)
        for key in keys:
            assert cam=='HRC'
            x,y=offsets(ev,*TARGETS[key])
            m=(abs(x)<50)&(abs(y)<50)
            for k,v in zip(('x','y','t','cx','cy','chip','band'),(x,y,a['time'],a['chipx'],a['chipy'],
                             a['chip_id'],a['pi'])):
                out[key+k]=np.asarray(v[m])
    return out

def measure(row,d,key):
    cam=str(d['camera'])
    x,y,t,cx,cy,chip,band=[d[key+k] for k in ('x','y','t','cx','cy','chip','band')]
    if key=='reference':
        r,inner,outer=3,6,12
        good=np.ones(len(t),bool)
    elif key=='A':
        r,inner,outer=13,26,39
        good=(band>=20)&(band<=200)
    dist=np.hypot(x,y)
    on=good&(dist<r)
    off=good&(dist>inner)&(dist<outer)
    alpha=r*r/(outer**2-inner**2)
    n=int(on.sum())
    k=int(off.sum())
    first=t<float(d['split'])
    # Local, equal-area comparisons. Centers are outside the source aperture.
    angles=np.arange(7)*2*np.pi/7
    radius=30 if key=='A' else 18
    controls=[np.count_nonzero(good&(np.hypot(x-radius*np.cos(a),y-radius*np.sin(a))<r)) for a in angles]
    pix=np.stack([chip[on],cx[on],cy[on]],axis=1)
    freq=np.unique(pix,axis=0,return_counts=True)[1]
    exp=float(d['exposure'])
    return dict(target=key,obs=row['obs'],mjd_utc=row['mjd'],camera=cam,seconds=exp,
        inside=n,annulus=k,background=round(k*alpha,6),net_per_ks=round(1000*(n-k*alpha)/exp,6),
        sigma_per_ks=round(1000*np.sqrt(n+k*alpha**2)/exp,6),first=int(sum(on&first)),second=int(sum(on&~first)),
        first_bg=round(alpha*sum(off&first),4),second_bg=round(alpha*sum(off&~first),4),
        max_control=max(controls),pixels=len(freq),max_per_pixel=max(freq,default=0),

        core=int(sum(on&(dist<r/2))),east_median=round(np.median(x[on]),3) if n else '',
        north_median=round(np.median(y[on]),3) if n else '')
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--raw',type=Path)
    p.add_argument('--images',type=Path,help='Optional directory for HRC maps, requires scipy and Pillow')
    p.add_argument('--patches',type=Path)
    p.add_argument('--targets',default='A', choices=['A'])
    args=p.parse_args()
    keys=list(args.targets)+['reference']
    if args.patches:args.patches.mkdir(exist_ok=True,parents=True)
    writer=None
    images={}
    for row in csv.DictReader((HERE/'inputs.csv').open()):
        token=hashlib.sha256((row['sha256']+str([(k,TARGETS[k]) for k in keys])+Path(__file__).read_text()).encode()).hexdigest()
        cache=args.patches/(token+'.npz') if args.patches else None
        if cache and cache.exists():
            with np.load(cache,allow_pickle=False) as z: d=dict(z)
        else:
            d=extract(row,args.raw,keys)
            if cache:np.savez_compressed(cache,**d)
        if args.images:images[row['obs']]=d
        for key in keys:
            result=measure(row,d,key)
            if writer is None:
                writer=csv.DictWriter(sys.stdout,fieldnames=result)
                writer.writeheader()
            writer.writerow(result)
    if args.images:
        write_maps(images,args.images)

def write_maps(images,output):
    from scipy.ndimage import gaussian_filter
    from PIL import Image
    output.mkdir(parents=True,exist_ok=True)
    for name,obs in [('oct02',['27694']),('oct07',['27491']),('oct25',['27695']),
                     ('sep23',['23872','28911']),('year24',['27493','29482','23873','29518'])]:
        counts=np.zeros((160,160))
        seconds=0
        for i in obs:
            d=images[i]
            select=(d['Aband']>=20)&(d['Aband']<=200)
            # 0.5 arcsecond bins, north up and east left
            counts+=np.histogram2d(-d['Ay'][select],-d['Ax'][select],bins=160,
                                    range=[[-40,40],[-40,40]])[0]
            seconds+=float(d['exposure'])
        rate=gaussian_filter(counts,2.4)*4000/seconds
        scale=np.clip(np.arcsinh(rate/0.028)/np.arcsinh(1.8/0.028),0,1)
        palette=np.array([[3,6,15],[12,31,64],[40,84,131],[77,161,190],[180,227,219],[255,250,205]])
        rgb=np.stack([np.interp(scale,np.linspace(0,1,len(palette)),col) for col in palette.T],axis=-1)
        Image.fromarray(rgb.astype('uint8')).resize((512,512),Image.Resampling.BICUBIC).save(
            output/(name+'.webp'),quality=90,method=6)
if __name__=='__main__':main()
