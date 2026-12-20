import sys; sys.path.insert(0,'code')
from lib import *
T=open('IJHRM-22-5-1128_Lin2011.txt').read().replace("15. HRM 2        ","15. HRMfit        ").split('Table 1. Means, standard deviations and correlations.')[1].split('Notes: N')[0]
rows={}
for L in T.splitlines():
    m=re.match(r'\s*(\d{1,2})\.\s*([A-Za-z_ ]+?)\s+(\d\.\d{4}.*)$',L)
    if m: rows[int(m.group(1))]=tf_minus(m.group(3))
R=np.eye(23); RAW={}; S=[['']*23 for _ in range(23)]
for i,t in rows.items():
    tk=tokens(t)[2:]
    assert len(tk)==i-1,(i,tk)
    for j,(x,s) in enumerate(tk): R[i-1,j]=R[j,i-1]=float(x); RAW[(i,j+1)]=x; S[i-1][j]=s
names=['Industry','Company size','Log of company age','Privately owned enterprise','State owned enterprise','Collectively owned enterprise','Foreign investment enterprise','Beijing','Shanghai','Guangzhou','Shenzhen','Other cities','Trade union','Average salary level','HRM - strategy fit','Security needs benefit system','Personal development and work support benefit system','Felt obligation and rewards benefit system','Motivation and support HR system','Skill and development HR system','Attraction ability','Labor turnover','Flex plans']
df=run_compare(R,names,'IJHRM-22-5-1128|1|57',outdir='IJHRM-22-5-1128',tab=1)
print(df[df['diff'].abs()>0.0005].to_string())
import collections; print(collections.Counter(decimals(v) for v in RAW.values()))
own=[3,4,5,6]; city=[7,8,9,10,11]
print('ownership block min eig',round(mineig(R[np.ix_(own,own)]),3),'city block',round(mineig(R[np.ix_(city,city)]),3))
k=[i for i in range(23) if i not in (6,11)]; print('dropping one dummy per set:',round(mineig(R[np.ix_(k,k)]),3))
print('star inconsistencies N=57:',len(star_check(R,S,57,(0.05,0.01,0.001))))
