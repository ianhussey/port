import re, numpy as np, pandas as pd, sys
sys.path.insert(0,'/home/user/work2')
def vals(s):
    s=s.replace('⫺','-').replace('−','-').replace('–','-')
    s=re.sub(r'[ⴱ*†a-z]','',s)
    return [float(x) for x in re.findall(r'-?\d*\.\d+',s.replace('- .','-.'))]
def build(rowstrs, names, skip_lead=2, diag_in_row=False):
    P=len(names); R=np.eye(P)
    for i,s in enumerate(rowstrs):
        v=vals(s)
        if diag_in_row: v=v[:-1]
        v=v[len(v)-i:] if i else []
        assert len(v)==i, (i,names[i],v)
        for j,x in enumerate(v): R[i,j]=R[j,i]=x
    return R
