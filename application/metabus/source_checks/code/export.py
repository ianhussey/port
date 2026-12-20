import rdata, numpy as np, pandas as pd, itertools, json, sys
c=rdata.conversion.convert(rdata.parser.parse_file('../data/raw/matrixList.RData'))['matrixList']
b=pd.read_csv('../../../simulations/data/metabus_beyond_rounding.csv')
arts=list(dict.fromkeys(b.article))[:14]
out={}
for a in arts:
    rows=b[b.article==a]
    for _,r in rows.iterrows():
        m=c[r.matrix_id]; names=[str(x) for x in m.coords['dim_0'].values]; M=np.array(m.values,float)
        d=f'{a}'; import os; os.makedirs(d,exist_ok=True)
        pd.DataFrame(M,index=names,columns=names).to_csv(f'{d}/metabus_table{r.table}.csv')
        w,v=np.linalg.eigh(M); vec=v[:,0]
        top=sorted(zip(names,vec),key=lambda t:-abs(t[1]))[:5]
        # worst 3x3 minors
        bad=[]
        for i,j,k in itertools.combinations(range(len(M)),3):
            s=M[np.ix_([i,j,k],[i,j,k])]; e=np.linalg.eigvalsh(s)[0]
            if e<-0.0: bad.append((round(e,3),names[i],names[j],names[k]))
        bad.sort()
        print('=====',a,'table',r.table,'N',r.N,'p',r.p,'dec',r.decimals,'mineig',round(r.min_eigen,3))
        print(' eigvec loadings:',[(n[:30],round(x,2)) for n,x in top])
        print(' n non-PD triples:',len(bad),bad[:4])
        print(' vars:',names)
