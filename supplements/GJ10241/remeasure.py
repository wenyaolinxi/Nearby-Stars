import csv,json,math,sys
from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy.optimize import least_squares
def csvsave(file,records):
 with file.open('w',encoding='utf-8-sig',newline='')as fileobj:
  w=csv.DictWriter(fileobj,list(records[0].keys()));w.writeheader();w.writerows(records)
def measure(folder,targets,output):
 results=[];curves=[];photos=[]
 for tic,sec,btjd in targets:
  name=next(folder.glob(f'*-s{sec:04d}-{tic:016d}-*_lc.fits'))
  with fits.open(name) as hd:
   assert hd[0].header['TICID']==tic and hd[0].header['SECTOR']==sec
   z=hd[1].data
   ok=(z['QUALITY']==0)&np.isfinite(z['TIME'])&np.isfinite(z['PDCSAP_FLUX'])&np.isfinite(z['SAP_FLUX'])
   t=z['TIME'][ok]; sap=z['SAP_FLUX'][ok];pdc=z['PDCSAP_FLUX'][ok]
   # Symmetric local reference excludes the eclipse. The input epoch is only a search seed.
   delta=np.abs(t-btjd);base=(delta>.25)&(delta<=.65)
   assert base.sum()>100
   a=sap/np.median(sap[base]);b=pdc/np.median(pdc[base])
   sm=(delta<.205)&(b<.97)
   assert sm.sum()>9
   weights=np.clip(1-b[sm],0,None)
   center=np.average(t[sm],weights=weights)
   inside=np.abs(t-center)<.0125
   outside=(abs(t-center)>.25)&(abs(t-center)<=.65)
   def pct(f):return round(100*(1-float(np.median(f[inside])/np.median(f[outside]))),3)
   depth=pct(b)
   row=dict(tic=tic,sector=sec,btjd_flux_center=round(center,6),pdc_depth_pct=depth,sap_depth_pct=pct(a),core_samples=int(inside.sum()),baseline_samples=int(outside.sum()),peak_3point_pct=round(100*(1-float(np.min(np.convolve(b[sm],np.ones(3)/3,'valid')))),3),file=name.name)
   for i in np.flatnonzero(np.abs(t-center)<=.40):
    curves.append(dict(tic=tic,sector=sec,btjd=round(t[i],7),hours=round((t[i]-center)*24,5),sap_rel=round(float(a[i]),7),pdc_rel=round(float(b[i]),7)))
  pp=Path(str(name).replace('_lc.fits','_tp.fits'))
  if pp.exists():
   with fits.open(pp)as hd:
    assert hd[0].header['TICID']==tic
    f=hd[1].data;h=hd[2].header
    good=(f['QUALITY']==0)&np.isfinite(f['TIME'])
    q=np.abs(f['TIME']-center)
    low=good&(q<.015);high=good&(q>.25)&(q<=.65)
    diff=np.nanmedian(f['FLUX'][high].astype(float),axis=0)-np.nanmedian(f['FLUX'][low].astype(float),axis=0)
    yy,xx=np.indices(diff.shape)
    tx,ty=h['CRPIX1']-1,h['CRPIX2']-1
    use=np.isfinite(diff)&(np.hypot(xx-tx,yy-ty)<3.2)
    assert use.sum()>16
    def r(v):
     x,y,w,s,b0=v
     return (b0+s*np.exp(-((xx-x)**2+(yy-y)**2)/(2*w*w))-diff)[use]
    fit=least_squares(r,[tx,ty,.9,np.nanmax(diff),0],bounds=([tx-2,ty-2,.2,0,-np.inf],[tx+2,ty+2,2.,np.inf,np.inf]))
    dx,dy=fit.x[:2]-[tx,ty]
    photos.append(dict(tic=tic,sector=sec,n_core=int(low.sum()),n_reference=int(high.sum()),difference_gauss_dx_px=round(dx,4),difference_gauss_dy_px=round(dy,4),distance_to_header_center_px=round(np.hypot(dx,dy),4),peak_diff_eps=round(float(np.nanmax(diff)),2)))
  results.append(row)
 csvsave(output/'events.csv',results);csvsave(output/'photometry.csv',curves);csvsave(output/'pixels.csv',photos)
 return results,photos
def alias(rows,series,output):
    for tic in [10863087]:
        x=sorted(r['btjd_flux_center'] for r in rows if r['tic']==tic)
        span=x[1]-x[0]
        bounds=sorted([t.min() for (i,_),(t,y) in series.items() if i==tic]+[t.max() for (i,_),(t,y) in series.items() if i==tic])
        results=[]
        for n in range(1,1+int(span/10)):
            p=span/n
            missed=[]
            for cycle in range(math.floor((bounds[0]-x[0])/p),2+math.ceil((bounds[-1]-x[0])/p)):
                if cycle in (0,n):continue
                y0=x[0]+p*cycle
                for (i,sector),(t,v) in series.items():
                    if i!=tic:continue
                    # Deep repeat assumed. Require >=8 good samples within 18 min.
                    a=v[np.abs(t-y0)<.0125]
                    if len(a)>=8 and np.median(a)>.97:
                        missed.append((sector,y0))
            results.append(dict(tic=tic,cycles=n,period_days=round(p,7),inconsistent_centers=len(missed),first_miss_sector=missed[0][0]if missed else '',first_miss_btjd=round(missed[0][1],6)if missed else '',retained='no' if missed else 'yes'))
        csvsave(output/f'aliases_{tic}.csv',results)
        print(tic,len(results),[r['cycles'] for r in results if r['retained']=='yes'])
def run(folder,output):
 targets=[(10863087,30,2133.14118),(10863087,97,3974.22309)]
 output.mkdir(exist_ok=True,parents=True)
 rows,pixels=measure(folder,targets,output)
 centers={(r['tic'],r['sector']):r['btjd_flux_center']for r in rows}
 ref={}
 stats=[]
 for name in sorted(folder.glob('*_lc.fits')):
  with fits.open(name) as hd:
   tic,sec=hd[0].header['TICID'],hd[0].header['SECTOR']
   if tic not in [10863087]:continue
   z=hd[1].data
   ok=(z['QUALITY']==0)&np.isfinite(z['PDCSAP_FLUX'])&np.isfinite(z['TIME'])
   x=z['TIME'][ok];y=z['PDCSAP_FLUX'][ok];y=y/np.median(y)
   ids=np.flatnonzero(y<.966)
   dips=[k for k in np.split(ids,np.where(np.diff(x[ids])>.05)[0]+1)if k.size>=4]
   assert len(dips)==int((tic,sec)in centers)
   stats.append(dict(tic=tic,sector=sec,n=int(ok.sum()),first_btjd=round(x.min(),6),last_btjd=round(x.max(),6),dip_groups=len(dips),max_relative_flux=round(float(y.max()),4),url='https://stpubdata.s3.amazonaws.com/tess/public/tid/s%04d/'%sec +'/'.join(str(tic).zfill(16)[j:j+4]for j in range(0,16,4))+'/'+name.name))
   ref[(tic,sec)]=(x,y)
 csvsave(output/'sectors.csv',stats)
 alias(rows,ref,output)
 return rows,pixels,ref
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
