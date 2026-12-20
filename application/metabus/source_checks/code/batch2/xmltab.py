import re, html, numpy as np, pandas as pd, pickle, difflib
from xml.etree import ElementTree as ET
MB=pickle.load(open('/home/user/work2/mb.pkl','rb'))
def txt(e):
    s=''.join(e.itertext()); s=html.unescape(s)
    s=s.replace('\u2212','-').replace('\u2013','-').replace('\u2014','-').replace('\u2002',' ').replace('\u2003',' ').replace('\u2009',' ').replace('\xa0',' ')
    return re.sub(r'\s+',' ',s).strip()
def tables(path):
    s=open(path,encoding='utf8').read()
    s=re.sub(r'<!DOCTYPE[^>]*>','',s)
    s=re.sub(r'&(?!amp;|lt;|gt;|quot;|apos;|#)\w+;',' ',s)
    root=ET.fromstring(s)
    out=[]
    for tw in root.iter('table-wrap'):
        lab=tw.find('label'); cap=tw.find('caption')
        t=tw.find('.//table')
        if t is None: out.append(dict(label=txt(lab) if lab is not None else '',caption=txt(cap) if cap is not None else '',grid=None,foot='')); continue
        rows=[]
        for sec in ('thead','tbody'):
            for tr in t.iter('tr') if False else []: pass
        for tr in t.iter('tr'):
            row=[]
            for c in tr:
                if c.tag not in('td','th'): continue
                row += [txt(c)] + ['']*(int(c.get('colspan','1'))-1)
            rows.append(row)
        foot=' '.join(txt(f) for f in tw.iter('table-wrap-foot'))
        tf=t.find('tfoot')
        if tf is not None: foot+=' '+txt(tf)
        out.append(dict(label=txt(lab) if lab is not None else '',caption=txt(cap) if cap is not None else '',grid=rows,foot=foot))
    return out
num=re.compile(r'^\(?(-?\s?\.\d+|-?\s?[01]\.\d+|-?\s?0|1)\)?[*†‡a-z]*$')
def parse_val(c):
    c=c.replace(' ','').replace('\u2217','*').replace('\u2010','-').replace('\u2011','-')
    m=re.match(r'^([\(\[]?)(-?(?:\d)?\.\d+|-?[01]|-?\d\.\d+)([\)\]]?)(\W*[a-zA-Z]?\W*)$',c)
    if not m: return None
    st=re.sub(r'[^*†‡a-zA-Z]','',m.group(4))
    return float(m.group(2)), bool(m.group(1)), st
def corr_matrix(grid):
    """find rows labelled '1. Name' / 'Name' and numeric correlation columns headed 1..k"""
    # header row containing '1','2',...
    hdr_i=None
    for i,r in enumerate(grid[:6]):
        cells=[c.strip().rstrip('.') for c in r]
        if '1' in cells and '2' in cells: hdr_i=i; hdr=cells; break
    if hdr_i is None: return None
    cols={}
    maxlen=max(len(r) for r in grid[hdr_i+1:] if r)
    # header shorter than data rows (row-label cell missing) -> right-align
    nonempty=[j for j,c in enumerate(hdr) if c]
    off=0
    if hdr and hdr[0] in ('M','Mean','Means'): off=1
    for j,c in enumerate(hdr):
        if re.fullmatch(r'\d+',c): cols[int(c)]=j+off
    names=[];vals=[];stars=[]
    section=''
    for r in grid[hdr_i+1:]:
        if not r or not r[0].strip(): continue
        m=re.match(r'^\s*(\d+)\s*\.?\s*(.*)$',r[0])
        if not m and all(not x.strip() for x in r[1:]) and len(r[0])<40 and not re.search(r'p\s*[<>=]|Note',r[0]):
            section=re.sub(r'(?i)time\s*(\d)',r'T\1',r[0].replace(' measures','').strip())
            continue
        if not m: 
            # section headings
            if all(not x.strip() for x in r[1:]): continue
            continue
        k=int(m.group(1)); names.append((k,m.group(2).strip()+(f' ({section})' if section else '')))
        row={}
        for c,j in cols.items():
            if j<len(r):
                v=parse_val(r[j])
                if v: row[c]=v
        vals.append((k,row))
    if len(names)<3: return None
    p=max(k for k,_ in names); idx={k:i for i,(k,_) in enumerate(names)}
    P=len(names); R=np.full((P,P),np.nan); np.fill_diagonal(R,1); S=[['']*P for _ in range(P)]; diag={}
    for k,row in vals:
        i=idx[k]
        for c,(v,par,st) in row.items():
            if c not in idx: continue
            j=idx[c]
            if i==j or par: diag[i]=v; continue
            if np.isnan(R[i,j]) or True:
                R[i,j]=v; S[i][j]=st
    # symmetrize: if both triangles present (e.g. two samples) keep lower in R, upper separately
    lower=np.tril(~np.isnan(R),-1).sum(); upper=np.triu(~np.isnan(R),1).sum()
    L=np.where(np.tril(np.ones((P,P)),-1)>0,R,np.nan); U=np.where(np.triu(np.ones((P,P)),1)>0,R,np.nan)
    def sym(A,lowerside=True):
        A=A.copy()
        if lowerside: A=np.where(np.isnan(A),A.T,A)
        else: A=np.where(np.isnan(A),A.T,A)
        np.fill_diagonal(A,1); return A
    out={'names':[n for _,n in names],'lower':sym(L) if lower else None,'upper':sym(U) if upper else None,'stars':S,'diag':diag}
    return out
def mineig(R): return np.linalg.eigvalsh(R)[0] if not np.isnan(R).any() else np.nan
def norm(s): return re.sub(r'[^a-z0-9]','',s.lower())
def match_names(art_names, mb_names):
    mp={}
    for i,a in enumerate(art_names):
        best=max(range(len(mb_names)),key=lambda j: difflib.SequenceMatcher(None,norm(a),norm(mb_names[j])).ratio())
        mp[i]=(best,difflib.SequenceMatcher(None,norm(a),norm(mb_names[best])).ratio())
    return mp
def best_alignment(A, M):
    """assign article vars to metabus vars to minimise |diff| (abs values, to be robust to sign flips) via Hungarian on profiles"""
    from scipy.optimize import linear_sum_assignment
    pa,pm=len(A),len(M)
    if pa<pm: return None
    # cost: compare sorted abs row values (permutation invariant)
    C=np.zeros((pa,pm))
    for i in range(pa):
        for j in range(pm):
            a=np.sort(np.abs(np.delete(A[i],i)))[::-1][:pm-1]; m=np.sort(np.abs(np.delete(M[j],j)))[::-1]
            k=min(len(a),len(m)); C[i,j]=np.abs(a[:k]-m[:k]).sum()
    r,c=linear_sum_assignment(C)
    return dict(zip(c,r))  # metabus j -> article i
