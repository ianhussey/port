import sys; sys.path.insert(0,'code')
from lib import *
T=open('JVB-88-1-220_HirschiValero2015.txt').read().split('Intercorrelations of the Variables in Study 1 and Study 2')[1].split('Note.')[0]
names=['Concern','Control','Curiosity','Confidence','Career planning','Career decision-making difficulties','Career exploration','Occupational self-efficacy','Core self-evaluations','Proactivity']
lines=[L for L in T.splitlines() if L.strip()][1:]
U=np.eye(8); L2=np.eye(10)
# upper rows: lines starting with index 1..8 contain M SD a then '-' then upper values
i=0; up={}; low={}
cur=None
for L in lines:
    m=re.match(r'\s+(\d+)\s+',L)
    toks=[v for v,s in tokens(L)]
    if m:
        cur=int(m.group(1)); t=toks[1:]  # drop index
        # drop M SD alpha (numbers or '-')
        t=t[3:]
        up[cur]=t
    else:
        t=toks
        low[cur]=t[3:] if len(t)>3 else []
for k,t in up.items():
    vals=[x for x in t if x!='-']
    for j,x in enumerate(vals): 
        jj=k+j  # columns k+1..
        if k<=8 and jj<8: U[k-1,jj]=U[jj,k-1]=float(x)
for k,t in low.items():
    vals=[x for x in t if x!='-']
    assert len(vals)==k-1,(k,vals)
    for j,x in enumerate(vals): L2[k-1,j]=L2[j,k-1]=float(x)
n1=names[:8]
ML=load_metabus()
d='JVB-88-1-220'
for tab,R,nm in [(1,U,n1),(2,L2,names)]:
    mb=ML[[k for k in ML if k.startswith(f'JVB-88-1-220|{tab}|')][0]]
    df=compare(R,nm,mb,nm)
    print('Study',tab,'article min eig',round(mineig(R),3),'metabus',round(mineig(np.array(mb.values,float)),3),'ndiff',(df['diff'].abs()>0.0005).sum())
    print(df[df['diff'].abs()>0.0005].to_string())
    pd.DataFrame(R,index=nm,columns=nm).to_csv(f'{d}/article_table1_study{tab}.csv'); df.to_csv(f'{d}/comparison_table{tab}.csv',index=False)
R=L2.copy(); R[8,3]=R[3,8]=0.48; print('Study 2 with CSE-Confidence sign flipped to +.48:',round(mineig(R),3))
