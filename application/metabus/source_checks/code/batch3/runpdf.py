import sys,json; sys.path.insert(0,'/home/user/work2')
import analyze, pdfcands, numpy as np, pandas as pd, os, pickle
from analyze import *
art=sys.argv[1]; path=f'/home/user/work2/oa2/{art}.pdf'
C=pdfcands.cands(path)
analyze.cands_from_xml=lambda p: C
print(art,'blocks:',sorted(set((c['label'],len(c['names'])) for c in C)))
for r in run(art,path.replace('.pdf','.xml'),write=False):
    d=r.pop('_d',None); r.pop('foot',None)
    print(json.dumps({k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()},default=str))
    if d is not None and len(d): print(d[d['diff'].abs()>0.0051].head(20).to_string())
