"""Fixed position Chandra aperture audit. Requires numpy and astropy.
Run with no options to print CSV from pinned public products. Optional
--raw DIR reads verified local files. --images DIR writes ACIS maps. See --help for flux output.
"""
import argparse, csv, hashlib, io, gzip, sys, urllib.request
from pathlib import Path
from math import sin,cos,radians,degrees
import numpy as np
from astropy.io import fits

HERE=Path(__file__).resolve().parent
TARGETS={'B':(10.75299743,41.35864775),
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
            x,y=offsets(ev,*TARGETS[key])
            m=(abs(x)<50)&(abs(y)<50)
            for k,v in zip(('x','y','t','cx','cy','chip','band'),(x,y,a['time'],a['chipx'],a['chipy'],
                             a['ccd_id' if cam=='ACIS' else 'chip_id'],a['energy' if cam=='ACIS' else 'pi'])):
                out[key+k]=np.asarray(v[m])
    return out

def measure(row,d,key):
    cam=str(d['camera'])
    x,y,t,cx,cy,chip,band=[d[key+k] for k in ('x','y','t','cx','cy','chip','band')]
    if key=='reference':
        r,inner,outer=3,6,12
        good=((band>=300)&(band<7000)) if cam=='ACIS' else np.ones(len(t),bool)
    elif cam=='ACIS':
        r,inner,outer=6.6,11.88,21.12
        good=(band>=500)&(band<8500)
    else:
        r,inner,outer=3,12,22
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
    radius=18
    controls=[np.count_nonzero(good&(np.hypot(x-radius*np.cos(a),y-radius*np.sin(a))<r)) for a in angles]
    pix=np.stack([chip[on],cx[on],cy[on]],axis=1)
    freq=np.unique(pix,axis=0,return_counts=True)[1]
    edge=(cx>10)&(cx<=1014)&(cy>10)&(cy<=1014)
    exp=float(d['exposure'])
    return dict(target=key,obs=row['obs'],mjd_utc=row['mjd'],camera=cam,seconds=exp,
        inside=n,annulus=k,background=round(k*alpha,6),net_per_ks=round(1000*(n-k*alpha)/exp,6),
        sigma_per_ks=round(1000*np.sqrt(n+k*alpha**2)/exp,6),first=int(sum(on&first)),second=int(sum(on&~first)),
        first_bg=round(alpha*sum(off&first),4),second_bg=round(alpha*sum(off&~first),4),
        max_control=max(controls),pixels=len(freq),max_per_pixel=max(freq,default=0),
        acis_interior=int(sum(on&edge)) if cam=='ACIS' else '',
        core=int(sum(on&(dist<r/2))),east_median=round(np.median(x[on]),3) if n else '',
        north_median=round(np.median(y[on]),3) if n else '')

def flux(o, d):
    # Energy weighting is an approximation. Redistribution is ignored.
    table = np.loadtxt(HERE/'effective_exposure.csv',delimiter=',',skiprows=1)
    col = (HERE/'effective_exposure.csv').read_text().splitlines()[0].split(',').index(o)
    r = np.hypot(d['Bx'], d['By'])
    e = d['Bband'].astype(float)/1000
    keep = (e>=1.5)&(e<6)
    w = e*1.602176634e-9/np.interp(e,table[:,0],table[:,col])
    on, off = w[keep&(r<6.6)], w[keep&(r>11.88)&(r<21.12)]/7
    return [o,len(on),len(off),round((on.sum()-off.sum())*1e14,5),
            round(np.sqrt(on@on+off@off)*1e14,5)]


def write_maps(images,output):
    from scipy.ndimage import gaussian_filter
    from PIL import Image
    output.mkdir(parents=True,exist_ok=True)
    for name,obs in [('aug29',['27423']),('aug31',['27421']),('early',['27363','27422'])]:
        counts=np.zeros((160,160))
        seconds=0
        for i in obs:
            d=images[i]
            select=(d['Bband']>=500)&(d['Bband']<8500)
            counts+=np.histogram2d(-d['By'][select],-d['Bx'][select],bins=160,
                                    range=[[-40,40],[-40,40]])[0]
            seconds+=float(d['exposure'])
        rate=gaussian_filter(counts,2.2)*4000/seconds
        scale=np.clip(np.arcsinh(rate/0.004)/np.arcsinh(.26/0.004),0,1)
        palette=np.array([[3,6,15],[12,31,64],[40,84,131],[77,161,190],[180,227,219],[255,250,205]])
        rgb=np.stack([np.interp(scale,np.linspace(0,1,len(palette)),col) for col in palette.T],axis=-1)
        Image.fromarray(rgb.astype('uint8')).resize((512,512),Image.Resampling.BICUBIC).save(
            output/(name+'.webp'),quality=90,method=6)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--raw',type=Path,help='Directory containing the original gzip files')
    p.add_argument('--images',type=Path,help='Regenerate the three maps using SciPy and Pillow')
    p.add_argument('--flux',type=Path,help='Write approximate band fluxes to this CSV')
    args=p.parse_args()
    keys=['B','reference']
    writer=None
    images={}
    rows=[]
    for row in csv.DictReader((HERE/'inputs.csv').open()):
        d=extract(row,args.raw,keys)
        if d['camera']=='ACIS':
            images[row['obs']]=d
            rows.append(flux(row['obs'],d))
        for key in keys:
            result=measure(row,d,key)
            if writer is None:
                writer=csv.DictWriter(sys.stdout,fieldnames=result)
                writer.writeheader()
            writer.writerow(result)
    if args.images:
        write_maps(images,args.images)
    if args.flux:
        with args.flux.open('w',newline='') as f:
            out=csv.writer(f)
            out.writerow(['obs','source_events','annulus_events','flux_1e-14_cgs','sigma_1e-14_cgs'])
            out.writerows(rows)
    print('Ratio of mean late to early 1.5-6 keV fluxes',round(sum(x[3] for x in rows[2:])/sum(x[3] for x in rows[:2]),2),file=sys.stderr)


if __name__=='__main__':
    main()
