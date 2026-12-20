import re, subprocess, numpy as np
NUM=re.compile(r'(?<![\d.])[-−–⫺]?\s?\d?\.\d+|(?<![\d.])[-−–⫺]?1\.00?(?![\d])')
def nums(s, tf=False):
    s=s.replace('⫺','-').replace('−','-').replace('–','-').replace('\u2212','-')
    s=re.sub(r'\(\s*(\.\d+)\s*\)',r' \1 ',s)
    out=[]
    for m in re.finditer(r'(?<![\w.])(-\s?)?(\d?)(\.\d+)',s):
        sign,lead,frac=m.groups(); v=float((lead or '0')+frac)
        if tf and lead=='2' and v>=2: v=-(v-2)   # T&F minus rendered as 2
        elif lead and lead not in '01': continue
        if sign: v=-v
        out.append(v)
    return out
def pdftext(path): return subprocess.run(['pdftotext','-layout',path,'-'],capture_output=True,text=True).stdout
ROW=re.compile(r'^\s{0,12}(\d{1,2})\s?[.)]?\s+([A-Za-z(][^\d]{1,80}?)\s{2,}(.*)$')
def blocks(text):
    lines=text.splitlines(); out=[]; cur=[]; lastlab=''; labs=[]
    for li,l in enumerate(lines):
        m=re.match(r'\s*Table\s+(\d+)',l)
        if m: lastlab=m.group(1)
        r=ROW.match(l)
        if r:
            k=int(r.group(1))
            if k==1:
                if len(cur)>=3: out.append((labs[0],cur))
                cur=[(r.group(2).strip(),r.group(3))]; labs=[lastlab]
            elif cur and k==len(cur)+1: cur.append((r.group(2).strip(),r.group(3)))
    if len(cur)>=3: out.append((labs[0] if labs else '',cur))
    return out
def cands(path):
    t=pdftext(path); C=[]
    for lab,rows in blocks(t):
        names=[n for n,_ in rows]; V=[nums(s) for _,s in rows]; P=len(rows)
        for variant in ('lower','lower_diag','upper'):
            R=np.full((P,P),np.nan); np.fill_diagonal(R,1)
            for i,v in enumerate(V):
                if variant=='lower': w=v[len(v)-i:] if i else []; ok=len(v)>=i
                elif variant=='lower_diag': w=v[len(v)-i-1:len(v)-1] if i else []; ok=len(v)>=i+1
                else: w=v[len(v)-(P-1-i):] if P-1-i>0 else []; ok=len(v)>=P-1-i
                if not ok: continue
                for j,x in enumerate(w):
                    jj=j if variant!='upper' else i+1+j
                    if abs(x)<=1: R[i,jj]=R[jj,i]=x
            C.append(dict(label=lab,caption='',side=variant,names=names,R=R,stars=None,foot='',diag=None))
    return C
