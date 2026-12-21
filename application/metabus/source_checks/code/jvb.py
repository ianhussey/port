import sys; sys.path.insert(0,'code')
from lib import *
T=open('JVB-58-1-53_Boudreau2001_workingpaper.txt').read()
def build(block_main, block_cont, p, ncol_main, nmeta=2):
    names=[];R=np.eye(p)
    for L in block_main.splitlines():
        m=re.match(r'\s*(\d+)\.\s+([A-Za-z/ ]+?)\s{1,}(-?[\d.]+\s+.*)',L)
        if not m: continue
        i=int(m.group(1)); names.append(m.group(2).strip())
        t=[v for v,s in tokens(m.group(3)) if v!='-']
        cors=t[nmeta:]
        for j,v in enumerate(cors[:min(i-1,ncol_main)]): R[i-1,j]=R[j,i-1]=int(v)/100
    for L in block_cont.splitlines():
        m=re.match(r'\s*(\d+)\.\s+([A-Za-z/ ]+?)\s{2,}(.*)',L)
        if not m: continue
        i=int(m.group(1))-1   # continuation labels are off by one
        t=[v for v,s in tokens(m.group(3)) if v!='-']
        for k,v in enumerate(t): j=ncol_main+k; R[i-1,j]=R[j,i-1]=int(v)/100
    return names,R
t1=T.split('(American Sample)')[1]; m1,c1=t1.split('Table 1 (Continued)'); c1=c1.split('Notes:')[0]
t2=T.split('(European Sample)')[1]; m2,c2=t2.split('Table 2 (Continued)'); c2=c2.split('Notes:')[0]
n1,R1=build(m1.split('Table 1 Continues')[0],c1,26,14)
n2,R2=build(m2.split('Table 2 Continues')[0],c2,22,14)
print(len(n1),len(n2)); print('US min eig',mineig(R1),'EU min eig',mineig(R2),'bounds',round_bound(26,2),round_bound(22,2))
ML=load_metabus()
for tab,names,R,key in [(1,n1,R1,'JVB-58-1-53|1|1885'),(2,n2,R2,'JVB-58-1-53|2|1871')]:
    mb=ML[key]; mbn=[str(x) for x in mb.coords['dim_0'].values]
    def mapn(n):
        cands=[x for x in mbn if x.lower().startswith(n.lower()[:10])]
        if n.startswith('Business') or n.startswith('Economics'): cands=['Business/Econ degree']
        if n=='Ivy League graduate': cands=['Ivy League graduate']
        return cands[0] if cands else None
    mp=[mapn(n) for n in names]; print(list(zip(names,mp)))
    df=compare(R,names,mb,mp)
    print('table',tab,'metabus min eig',mineig(np.array(mb.values,float)),'n cells differ',(df['diff'].abs()>0.0005).sum())
    print(df[df['diff'].abs()>0.0005].head(40).to_string())
    import os; os.makedirs('JVB-58-1-53',exist_ok=True)
    pd.DataFrame(R,index=names,columns=names).to_csv(f'JVB-58-1-53/article_table{tab}_workingpaper.csv')
    df.to_csv(f'JVB-58-1-53/comparison_table{tab}.csv',index=False)
