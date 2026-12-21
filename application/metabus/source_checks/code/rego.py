import sys; sys.path.insert(0,'code')
from lib import *
T=open('EWOP-21-2-244_Rego2012.txt').read().split('Means, standard deviations, and correlations')[1].split('**p 5')[0]
rows={}
for L in T.splitlines():
    m=re.match(r'\s*(\d{1,2})\.\s+(.*?)\s{2,}(.*)$',L)
    if m: rows[int(m.group(1))]=m.group(3)
R=np.eye(11)
for i,t in rows.items():
    v=re.findall(r'(?<![\w.])(7\.\d\d|\.\d\d|\d+\.\d+)',t)
    v=v[2:] if i>1 else []
    assert len(v)==i-1,(i,v)
    for j,x in enumerate(v): R[i-1,j]=R[j,i-1]=float('-'+x[1:]) if x.startswith('7.') else float(x)
names=['Gender','Age','Schooling','Tenure','Length of supervisor-employee working relationship','Positive affect','Negative affect','Positivity ratio','Positivity ratio square','Optimism','Creativity']
df=run_compare(R,names,'EWOP-21-2-244|1|595',outdir='EWOP-21-2-244',tab=1)
print(df[df['diff'].abs()>0.0005].to_string())
w,v=np.linalg.eigh(R); print(sorted(zip(names,v[:,0].round(2)),key=lambda t:-abs(t[1]))[:5])
k=[i for i in range(11) if i!=8]; print('w/o ratio square',round(mineig(R[np.ix_(k,k)]),3))
