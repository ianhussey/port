import sys, os, re, json, numpy as np, pandas as pd
sys.path.insert(0,'/home/user/work2')
from xmltab import *
OUT='/home/user/port/application/metabus/source_checks'
def cands_from_xml(path):
    out=[]
    for t in tables(path):
        if not t['grid']: continue
        c=corr_matrix(t['grid'])
        if not c: continue
        for side in ('lower','upper'):
            if c[side] is not None: out.append(dict(label=t['label'],caption=t['caption'],side=side,names=c['names'],R=c[side],stars=c['stars'],foot=t['foot'],diag=c['diag']))
    return out
def align(c, mbn, M):
    from scipy.optimize import linear_sum_assignment
    import difflib
    an=c['names']
    S=np.array([[difflib.SequenceMatcher(None,norm(a),norm(b)).ratio() for b in mbn] for a in an])
    r,cc=linear_sum_assignment(-S)
    inv={j:(i,S[i,j]) for i,j in zip(r,cc) if S[i,j]>=0.45}
    method='names'
    if len(inv)<len(mbn)*0.7:
        h=best_alignment(np.nan_to_num(c['R']), M)
        if h: inv={j:(i,0) for j,i in h.items()}; method='profile'
    return inv,method
def compare(c, mbn, M, inv):
    A=c['R']; rows=[]
    for j1 in range(len(mbn)):
        for j2 in range(j1):
            if j1 in inv and j2 in inv:
                i1,i2=inv[j1][0],inv[j2][0]
                rows.append(dict(var1=mbn[j1],var2=mbn[j2],art_var1=c['names'][i1],art_var2=c['names'][i2],article_r=A[i1,i2],metabus_r=M[j1,j2]))
    d=pd.DataFrame(rows)
    if len(d): d['diff']=d.metabus_r-d.article_r
    return d
def run(art, path, write=True, force_label=None):
    res=[]
    C=cands_from_xml(path) if path.endswith('.xml') else []
    for k,(mbn,M) in MB['mb'][art].items():
        if k not in MB['flag']: continue
        tab=k.split('|')[1]
        best=None
        for c in C:
            if force_label and c['label']!=force_label: continue
            inv,meth=align(c,mbn,M); d=compare(c,mbn,M,inv)
            if not len(d): continue
            score=(d['diff'].abs()>0.0051).mean() + (len(mbn)-len(inv))*0.1 + (0 if c['label']==tab else 0.05)
            if best is None or score<best[0]: best=(score,c,inv,meth,d)
        if best is None: res.append(dict(matrix_id=k,status='no table parsed')); continue
        _,c,inv,meth,d=best
        A=c['R']; sub=[inv[j][0] for j in sorted(inv)]
        dec=max((len(f'{abs(x):.6f}'.rstrip('0').split('.')[-1]) for x in d.article_r.dropna() if x!=0),default=2)
        info=dict(matrix_id=k,art_table=c['label'],side=c['side'],align=meth,p_mb=len(mbn),p_matched=len(inv),p_art=len(c['names']),
            n_cells=len(d),n_diff=int((d['diff'].abs()>0.0051).sum()),n_signflip=int(((d.article_r+d.metabus_r).abs()<0.0051).sum()&0 + ((np.sign(d.article_r)!=np.sign(d.metabus_r))&(d.article_r.abs()>0)&((d.article_r.abs()-d.metabus_r.abs()).abs()<0.0051)).sum()),
            art_min_eig_full=mineig(A), art_min_eig_sub=mineig(A[np.ix_(sub,sub)]) if len(sub)>1 else np.nan, mb_min_eig=mineig(M),dec=dec,
            note_flags=','.join(sorted(set(re.findall(r'pairwise|listwise|ranged? from|ranges? from|varied|varies|vary|missing|latent|Spearman|polychoric|tetrachoric|partial|corrected|disattenuated|within-person|between-person|aggregat\w+|level',c['foot'],re.I)))).lower(),
            foot=c['foot'][:400])
        res.append(info)
        if write:
            od=f'{OUT}/{art}'; os.makedirs(od,exist_ok=True)
            pd.DataFrame(M,index=mbn,columns=mbn).to_csv(f'{od}/metabus_table{tab}.csv')
            pd.DataFrame(A,index=c['names'],columns=c['names']).to_csv(f'{od}/article_table{c["label"]}{"_upper" if c["side"]=="upper" else ""}.csv')
            d.to_csv(f'{od}/comparison_table{tab}.csv',index=False)
        res[-1]['_d']=d
    return res
if __name__=='__main__':
    art,path=sys.argv[1],sys.argv[2]
    for r in run(art,path):
        d=r.pop('_d',None)
        print(json.dumps({k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()},default=str))
        if d is not None and len(d): print(d[d['diff'].abs()>0.0051].head(25).to_string())
import subprocess, tempfile
def port_verdict(A, dec):
    if A is None or np.isnan(A).any(): return 'NA'
    f=tempfile.NamedTemporaryFile('w',suffix='.csv',delete=False); np.savetxt(f,A,delimiter=','); f.close()
    o=subprocess.run(['Rscript','/home/user/work2/portcheck.R',f.name,str(dec)],capture_output=True,text=True)
    return o.stdout.strip() or o.stderr.strip()[-200:]
