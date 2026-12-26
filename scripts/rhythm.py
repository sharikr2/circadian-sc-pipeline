"""Conditional harmonic regression on exported linear CPM and independently validated phases."""
import csv,json,sys
from pathlib import Path
import numpy as np
from scipy.stats import f

def bh(p):
 p=np.asarray(p); o=np.argsort(p); q=np.empty_like(p); q[o]=np.minimum(1,np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return q

def nested(y,x0,x1):
 if np.linalg.matrix_rank(x1)!=x1.shape[1] or np.linalg.matrix_rank(x0)!=x0.shape[1] or len(y)<=x1.shape[1]: raise ValueError('Invalid model rank')
 b=np.linalg.lstsq(x1,y,rcond=None)[0]; r1=np.sum((y-x1@b)**2,axis=0);r0=np.sum((y-x0@np.linalg.lstsq(x0,y,rcond=None)[0])**2,axis=0);df=len(y)-x1.shape[1]; k=x1.shape[1]-x0.shape[1];p=f.sf(np.maximum(0,r0-r1)/k/np.maximum(r1/df,1e-30),k,df);return b,p

def run(c):
 if not c['phase_validated'] or not c['phase_file']: print('Rhythm skipped: validated phases required');return
 phases={}
 for r in csv.DictReader(open(c['phase_file'])):
  assert r['donor'] not in phases; v=float(r['phase_rad']);assert 0<=v<2*np.pi;phases[r['donor']]=v
 for p in Path(c['output']).glob('*/celltype_*/linear_cpm.csv'):
  rows=list(csv.DictReader(open(p))); m=list(csv.DictReader(open(p.parent/'rhythm_metadata.csv'))); m=[r for r in m if r[c['donor']] in phases and all(r.get(k,'') not in ('','NA') for k in c['covariates'])];
  if len(m)<c['min_phase_donors']:continue
  y=np.array([[float(r[a['pb_group']]) for r in rows] for a in m]); theta=np.array([phases[a[c['donor']]] for a in m]); cov=[np.ones(len(m))]
  for k in c['covariates']:
   vals=[a[k] for a in m]
   try:
    v=np.array(vals,float); 
    if np.std(v)>0:cov.append(v-v.mean())
   except ValueError:
    for v in sorted(set(vals))[1:]:cov.append(np.array([a==v for a in vals],float))
  x=np.column_stack(cov); h=np.column_stack([np.cos(theta),np.sin(theta)]); results=[]
  for label in (c['control'],c['case']):
   i=np.array([a[c['condition']]==label for a in m]);
   if i.sum()<c['min_phase_donors']:continue
   try:b,pv=nested(y[i],x[i],np.column_stack([x[i],h[i]]))
   except ValueError:continue
   amp=np.hypot(b[-2],b[-1]); mesor=np.mean(x[i]@b[:-2],axis=0); ratio=np.divide(amp,mesor,out=np.full_like(amp,np.nan),where=mesor>0);q=bh(pv)
   results.extend(zip([label]*len(rows),[r['gene'] for r in rows],mesor,amp,np.arctan2(b[-1],b[-2])%(2*np.pi),ratio,pv,q,(q<.1)&(ratio>=.2)))
  with open(p.parent/'rhythmicity.csv','w',newline='') as f1:w=csv.writer(f1);w.writerow(['condition','gene','mesor','amplitude','acrophase_rad','relative_amplitude','p','q','rhythmic']);w.writerows(results)
if __name__=='__main__':run(json.load(open(sys.argv[1])))
