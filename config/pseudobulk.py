import csv,json,sys,os
from pathlib import Path
from collections import Counter,defaultdict
import h5py,numpy as np
from scipy import sparse,io

def strings(a): return [x.decode() if isinstance(x,bytes) else str(x) for x in a]
def column(g,k):
    x=g[k]
    if isinstance(x,h5py.Group):
        cats=strings(x['categories'][:]); return [cats[i] if i>=0 else '' for i in x['codes'][:]]
    return strings(x[:])
def write(p,header,rows):
    with open(p,'w',newline='') as f:
        w=csv.writer(f); w.writerow(header); w.writerows(rows)
def run(c):
    out=Path(c['output']); out.mkdir(parents=True,exist_ok=True)
    with h5py.File(c['h5ad']) as f, open(c['metadata'],newline='') as mf:
        obs=f['obs']; ids=column(obs,c['id']); assert len(set(ids))==len(ids),'Nonunique H5AD IDs: choose a unique nucleus ID'
        reader=csv.DictReader(mf); rows={}
        for r in reader:
            k=r[c['id']]; assert k not in rows,'Duplicate CSV nucleus ID'; rows[k]=r
        assert set(ids)==set(rows),'Nucleus ID mismatch'
        u=f['layers'][c['layer']]; assert u.attrs.get('encoding-type') in ('csr_matrix',b'csr_matrix'),'Expected CSR'
        genes=column(f['var'],'index' if 'index' in f['var'] else f['var'].attrs['_index']); assert len(set(genes))==len(genes),'Duplicate gene identifiers'
        assert len(u['indptr'])==len(ids)+1
        for level in c['levels']:
            d=out/level; d.mkdir(exist_ok=True)
            keys=[]; counts=Counter(); meta=defaultdict(lambda:defaultdict(set)); fields=[c['donor'],level,c['condition'],*c['covariates']]+([c['pathology']] if c['pathology'] else [])
            for k in ids:
                r=rows[k]; key=(r[c['donor']],r[level]); used=r.get('Used in analysis','true').lower() in ('true','1','yes','t')
                if not used or not all(key): keys.append(None); continue
                keys.append(key); counts[key]+=1
                for field in fields: meta[key][field].add(r[field])
            groups=sorted(k for k in counts if counts[k]>=c['min_nuclei']); assert groups,'No eligible groups'
            lookup={k:i for i,k in enumerate(groups)}; labels=[f'PB{i:06d}' for i in range(len(groups))]; ix=np.array([lookup.get(k,-1) for k in keys]); pb=np.zeros((len(groups),len(genes)),dtype=np.int64)
            for start in range(0,len(ids),c['chunk']):
                end=min(start+c['chunk'],len(ids)); ptr=u['indptr'][start:end+1]; a,b=int(ptr[0]),int(ptr[-1]); v=u['data'][a:b]; assert np.all(np.isfinite(v)) and np.all(v>=0) and np.all(v==np.floor(v)),'Not raw integer counts'
                m=sparse.csr_matrix((v.astype(np.int64),u['indices'][a:b],ptr-ptr[0]),shape=(end-start,len(genes))); local=np.flatnonzero(ix[start:end]>=0); g=ix[start:end][local]
                agg=sparse.csr_matrix((np.ones(len(local),dtype=np.int64),(g,local)),shape=(len(groups),end-start))@m
                co=agg.tocoo(); np.add.at(pb,(co.row,co.col),co.data)
            io.mmwrite(d/'counts.mtx',sparse.coo_matrix(pb),field='integer'); write(d/'genes.csv',['gene'],((g,) for g in genes)); write(d/'samples.csv',['pb_group',*fields,'n_nuclei'],((label,*[next(iter(meta[k][x])) if len(meta[k][x])==1 else '' for x in fields],counts[k]) for label,k in zip(labels,groups))); write(d/'group_qc.csv',['donor','celltype','n_nuclei','kept'],((k[0],k[1],n,k in lookup) for k,n in sorted(counts.items())))
            print(level,pb.shape,flush=True)
if __name__=='__main__': run(json.load(open(sys.argv[1])))
