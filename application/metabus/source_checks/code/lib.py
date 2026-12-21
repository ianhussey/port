import re, numpy as np, pandas as pd, itertools, rdata
TOK=re.compile(r'(?<![\w.])(-?\d*\.\d+|-?\d+)(\**)(?![\w])|(?<![\w.])(-|—|–)(?![\d.])')
def tokens(s):
    s=re.sub(r'(?<![\d])\.\s+(\d)',r'.\1',s)
    s=s.replace('−','-')
    out=[]
    for m in TOK.finditer(s):
        if m.group(3): out.append(('-',''))
        else: out.append((m.group(1),m.group(2)))
    return out
def lower_from_rows(rowtexts, p, diag_present=True):
    """rowtexts: dict i(1-based)-> text after the variable name. returns lower-tri values (strings) and stars"""
    R=np.full((p,p),np.nan); S=[['']*p for _ in range(p)]; RAW=[['']*p for _ in range(p)]
    for i in range(1,p+1):
        t=tokens(rowtexts[i])
        if diag_present and i<=p and t and t[-1][0]=='-': t=t[:-1]
        cors=t[len(t)-(i-1):] if i>1 else []
        assert len(cors)==i-1,(i,t)
        for j,(v,st) in enumerate(cors):
            R[i-1,j]=R[j,i-1]=float(v); S[i-1][j]=st; RAW[i-1][j]=v
        R[i-1,i-1]=1
    return R,S,RAW
def decimals(v):
    v=v.lstrip('-'); return len(v.split('.')[1]) if '.' in v else 0
def load_metabus():
    return rdata.conversion.convert(rdata.parser.parse_file('../data/raw/matrixList.RData'))['matrixList']
def mineig(R): return np.linalg.eigvalsh(R)[0]
def round_bound(p,dec): return (p-1)*0.5*10**(-dec)
def compare(art_R, art_names, mb, mapping):
    """mapping: list of metabus names in article order (None if absent). returns long df"""
    mbn=[str(x) for x in mb.coords['dim_0'].values]; M=np.array(mb.values,float)
    rows=[]
    for i,j in itertools.combinations(range(len(art_names)),2):
        a=art_R[i,j]; mi,mj=mapping[i],mapping[j]
        m=M[mbn.index(mi),mbn.index(mj)] if mi is not None and mj is not None else np.nan
        rows.append(dict(var1=art_names[i],var2=art_names[j],article_r=a,metabus_r=m,diff=None if np.isnan(m) else round(m-a,4)))
    return pd.DataFrame(rows)
from scipy import stats
def p_of_r(r,n):
    r=min(abs(r),0.9999); t=r*np.sqrt((n-2)/(1-r**2)); return 2*stats.t.sf(t,n-2)
def star_check(R,S,n,levels=(0.05,0.01,0.001)):
    """flag cells where reported stars inconsistent with r at sample size n, allowing for rounding"""
    p=R.shape[0]; out=[]
    for i in range(p):
        for j in range(i):
            if np.isnan(R[i,j]): continue
            s=len(S[i][j]); r=R[i,j]
            # range of p over rounding interval
            plo=p_of_r(abs(r)+0.005,n); phi=p_of_r(max(abs(r)-0.005,0),n)
            exp_hi=sum(plo<l for l in levels[:3]); exp_lo=sum(phi<l for l in levels[:3])
            if not (exp_lo<=s<=exp_hi) and not (s==2 and exp_hi==3):
                out.append((i+1,j+1,r,'*'*s,round(p_of_r(r,n),4)))
    return out
def tf_minus(s):
    """Taylor & Francis PDFs render minus as '2'. Convert '20.53', '2 0.65', '2.31', '2 .31' to negatives."""
    s=s.replace('−','-').replace('–','-')
    s=re.sub(r'(?<![\d.])2\s?(0?\.\d+)',r'-\1',s)
    return s
def numbered_rows(block, pre=lambda s:s, maxrow=99):
    rows={}; cur=None
    for L in block.splitlines():
        m=re.match(r'\s*(\d{1,2})\s*\.?\s+([^\d−\-–.][^\d]*?)\s{2,}(.*)$',L)
        if m and int(m.group(1))<=maxrow:
            cur=int(m.group(1)); rows[cur]=pre(m.group(3))
    return rows
def build_lower(rows,p,lead=0,diag=('1','-','1.00','—'),strip_diag=True):
    R=np.eye(p); RAW={}
    for i,t in rows.items():
        v=[x for x,s in tokens(t)][lead:]
        if strip_diag and v and v[-1] in diag: v=v[:-1]
        if len(v)!=i-1: raise ValueError((i,v))
        for j,x in enumerate(v): R[i-1,j]=R[j,i-1]=float(x); RAW[(i,j+1)]=x
    return R,RAW
def run_compare(R,names,key,mapping=None,outdir=None,tab=None):
    mb=load_metabus()[key]; mapping=mapping or names
    df=compare(R,names,mb,mapping)
    print(key,'| article min eig',round(mineig(R),3),'| metabus',round(mineig(np.array(mb.values,float)),3),'| bound',round_bound(len(R),2),'| n diff',int((df['diff'].abs()>0.0005).sum()), '| unmatched', int(df.metabus_r.isna().sum()))
    if outdir:
        pd.DataFrame(R,index=names,columns=names).to_csv(f'{outdir}/article_table{tab}.csv'); df.to_csv(f'{outdir}/comparison_table{tab}.csv',index=False)
    return df
