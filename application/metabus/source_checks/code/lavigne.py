import sys; sys.path.insert(0,'code')
from lib import *
T=open('EWOP-21-4-518_Lavigne2012.txt').read().split("Correlation matrix involving all variables of Study 2")[1].split('N ¼ 325')[0]
rows=[]
for L in T.splitlines():
    if '(' in L and re.search(r'\(\.\d\d\)',L):
        s=L.split('(')[0]
        v=re.findall(r'(?<![\w.])(7?\.\d\d|\d\.\d\d)',s)
        rows.append(v)
R=np.eye(10)
for i,v in enumerate(rows):
    v=v[2:]  # M, SD
    assert len(v)==i,(i,v)
    for j,x in enumerate(v):
        x=float('-'+x[1:]) if x.startswith('7.') else float(x)
        R[i,j]=R[j,i]=x
names=['Harmonious passion T1','Obsessive passion T1','Flow experiences T1','Emotional exhaustion T1','Inefficacy T1','Cynicism T1','Flow experiences T2','Emotional exhaustion T2','Inefficacy T2','Cynicism T2']
df=run_compare(R,names,'EWOP-21-4-518|2|325',outdir='EWOP-21-4-518',tab=2)
print(df[df['diff'].abs()>0.0005].to_string())
w,v=np.linalg.eigh(R); print(sorted(zip(names,v[:,0].round(2)),key=lambda t:-abs(t[1]))[:5])
