import sys,re,numpy as np,pandas as pd,subprocess,os,pickle
sys.path.insert(0,'/home/user/work2')
from pdfcands import nums
import analyze
from analyze import align, compare, port_verdict, mineig, MB
OUT='/home/user/port/application/metabus/source_checks'
def text(art): return subprocess.run(['pdftotext','-layout',f'/home/user/work2/oa2/{art}.pdf','-'],capture_output=True,text=True).stdout
def region(art,start,end,occ=0):
    t=text(art); parts=t.split(start); s=parts[occ+1]
    return s.split(end)[0] if end else s
def rows_from(seg, pattern=r'^\s*(\d{1,2})\s?\.\s+(.*)$'):
    out=[]
    for l in seg.splitlines():
        m=re.match(pattern,l)
        if m: out.append(m.group(2))
    return out
def build(rows, names=None, upper=False, drop_paren=True):
    P=len(rows); R=np.eye(P); nm=[]
    for i,s in enumerate(rows):
        name=re.split(r'\s{2,}|\s(?=[-−–]?\d?\.\d)',s.strip())[0]
        nm.append(name)
        body=s[len(name):] if s.strip().startswith(name) else s
        body=re.sub(r'\(\s*-?\d?\.\d+\s*\)',' ',body) if drop_paren else body
        v=nums(body)
        k=(P-1-i) if upper else i
        w=v[len(v)-k:] if k else []
        assert len(w)==k,(i,name,v)
        for j,x in enumerate(w):
            jj=i+1+j if upper else j
            R[i,jj]=R[jj,i]=x
    return R, (names or nm)
def check(art, R, names, mbkey=None, tab_label='1', write=True, dec=2, inv=None):
    keys=[k for k in MB['mb'][art] if k in MB['flag']]
    k=mbkey or keys[0]; mbn,M=MB['mb'][art][k]
    c=dict(R=R,names=names)
    if inv is None: inv,_=align(c,mbn,M)
    d=compare(c,mbn,M,inv)
    sub=[inv[j][0] for j in sorted(inv)]
    print(k,'matched',len(inv),'/',len(mbn),'diffs',(d['diff'].abs()>0.0051).sum(),'/',len(d))
    print(d[d['diff'].abs()>0.0051].to_string(max_colwidth=28))
    print('article full mineig %.4f sub %.4f | MB %.4f'%(mineig(R),mineig(R[np.ix_(sub,sub)]),mineig(M)))
    print('port article full:',port_verdict(R,dec))
    print('port article sub :',port_verdict(R[np.ix_(sub,sub)],dec))
    if write:
        tab=k.split('|')[1]; od=f'{OUT}/{art}'; os.makedirs(od,exist_ok=True)
        pd.DataFrame(M,index=mbn,columns=mbn).to_csv(f'{od}/metabus_table{tab}.csv')
        pd.DataFrame(R,index=names,columns=names).to_csv(f'{od}/article_table{tab_label}.csv')
        d.to_csv(f'{od}/comparison_table{tab}.csv',index=False)
    return d
def page_png(art,page,out=None,res=110):
    out=out or f'/tmp/{art}_p{page}'
    subprocess.run(['pdftoppm','-r',str(res),'-f',str(page),'-l',str(page),'-png',f'/home/user/work2/oa2/{art}.pdf',out])
    return [f for f in os.listdir('/tmp') if f.startswith(os.path.basename(out))]
def find_page(art,pat):
    t=text(art); pages=t.split('\f')
    return [i+1 for i,p in enumerate(pages) if re.search(pat,p)]
def ftext(art, fffd='-'):
    """layout text via PyMuPDF; unmapped glyphs (U+FFFD, usually minus in symbol fonts) -> fffd"""
    import pymupdf as fitz, warnings
    doc=fitz.open(f'/home/user/work2/oa2/{art}.pdf'); pages=[]
    for p in doc:
        spans=[]
        for b in p.get_text('rawdict',flags=0)['blocks']:
            for l in b.get('lines',[]):
                for sp in l['spans']:
                    s=''.join(c['c'] for c in sp['chars']).replace('\ufffd',fffd)
                    if s.strip(): spans.append((sp['bbox'],s))
        spans.sort(key=lambda z:(round((z[0][1]+z[0][3])/2/3),z[0][0]))
        lines=[]; cur=[]; cy=None
        for bb,s in sorted(spans,key=lambda z:((z[0][1]+z[0][3])/2,z[0][0])):
            y=(bb[1]+bb[3])/2
            if cy is None or abs(y-cy)>3: 
                if cur: lines.append(cur)
                cur=[]; cy=y
            cur.append((bb,s))
        if cur: lines.append(cur)
        out=[]
        for ln in lines:
            ln.sort(key=lambda z:z[0][0]); txt=''; lastx=0
            for bb,s in ln:
                col=int(bb[0]/4.5)
                if col>len(txt): txt+=' '*(col-len(txt))
                elif txt and not txt.endswith(' ') and bb[0]-lastx>1.5: txt+=' '
                txt+=s; lastx=bb[2]
            out.append(txt)
        pages.append('\n'.join(out))
    return '\f'.join(pages)
def from_upper(rows):
    P=len(rows)+1; R=np.eye(P)
    for i,r in enumerate(rows):
        assert len(r)==P-1-i,(i,len(r))
        for j,x in enumerate(r): R[i,i+1+j]=R[i+1+j,i]=x
    return R
def from_lower(rows):
    P=len(rows)+1; R=np.eye(P)
    for i,r in enumerate(rows):
        assert len(r)==i+1,(i,len(r))
        for j,x in enumerate(r): R[i+1,j]=R[j,i+1]=x
    return R
def loc(R,names,dec=2):
    pd.DataFrame(R,index=names,columns=names).to_csv('/tmp/a.csv')
    o=subprocess.run(['Rscript','/home/user/work2/localize.R','/tmp/a.csv',str(dec)],capture_output=True,text=True).stdout
    print('\n'.join(l for l in o.splitlines() if re.search('Verdict|triple|Severity|largest|R\\^2|Cell|cell',l)))
