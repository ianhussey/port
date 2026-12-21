import sys; sys.path.insert(0,'code')
from lib import *
T=open('EWOP-25-6-914_Mauno2016.txt').read().split('Table 1. Correlations of the study variables.')[1].split('Note: If r')[0]
rows={}
for L in T.splitlines():
    m=re.match(r'\s*(\d+)\.\s+(.*?)\s{2,}([−\-.\d].*)$',L)
    if m and int(m.group(1))<=22: rows[int(m.group(1))]=m.group(3)
R=np.eye(22); alpha={}
for i,t in rows.items():
    v=[x for x,s in tokens(t)]
    if i>=8: alpha[i]=float(v[-1]); v=v[:-1]
    assert len(v)==i-1,(i,v)
    for j,x in enumerate(v): R[i-1,j]=R[j,i-1]=float(x)
names=['Gender (1= women, 2 = men)','Age (in years)','Education (1 = comprehensive, 5 = PhD)','Personnel group (1 - academic, 2 = administrative)','Managerial position (1 = yes, 2 = no)','Type of employment contract (1 = permanent, 2 = temporary)','Working hours per week','Job control T1','Workload T1','Exhaustion Ti','Vigour Tl','Work-family enrichment T1','Job control T2','Workload T2','Exhaustion T2','Vigour T2','Work-family enrichment T2','Job control T3','Workload T3','Exhaustion T3','Vigour T3','Work-family enrichment T3']
mb=load_metabus()['EWOP-25-6-914|1|926']
df=compare(R,names,mb,names)
print('article min eig',mineig(R),'metabus',mineig(np.array(mb.values,float)),'bound',round_bound(22,2))
print('n diff',(df['diff'].abs()>0.0005).sum()); print(df[df['diff'].abs()>0.0005].to_string())
d='EWOP-25-6-914'
pd.DataFrame(R,index=names,columns=names).to_csv(f'{d}/article_table1.csv'); df.to_csv(f'{d}/comparison_table1.csv',index=False)
# hypothesis: in rows below each Exhaustion/Vigour pair, the two columns are swapped
F=R.copy()
for (e,v) in [(9,10),(14,15),(19,20)]:
    for r in range(v+1,22):
        F[r,e],F[r,v]=R[r,v],R[r,e]; F[e,r],F[v,r]=F[r,e],F[r,v]
print('min eig after swapping Exh/Vig columns in later rows:',mineig(F))
