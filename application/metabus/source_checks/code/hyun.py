import sys; sys.path.insert(0,'code')
from lib import *
T=open('IJHRM-26-6-806_Hyun2015.txt').read().split('Table 1. Descriptive statistics and correlation matrix.')[1].split('Notes: N')[0]
T=re.sub(r'(?<![\d.])2(0\.\d\d)',r'-\1',T)
rows={}
for L in T.splitlines():
    m=re.match(r'\s*(\d{1,2})\.\s*(.*?)\s{2,}(.*)$',L)
    if m: rows[int(m.group(1))]=m.group(3)
p=15;R=np.eye(p)
for i,t in rows.items():
    v=re.findall(r'-?\d+\.\d+',t)[2:]
    assert len(v)==i-1,(i,v,t)
    for j,x in enumerate(v): R[i-1,j]=R[j,i-1]=float(x)
names=['Subsidiary performance','Nationality comp. in SMT','Nationality comp. in SEG','Parent size','Subsidiary size','Subsidiary age','Entry mode','GDP','Population','Geographic distance','Cultural distance','Property right protection','Law and order','Bureaucracy quality','(Control of) corruption']
df=run_compare(R,names,'IJHRM-26-6-806|1|927',outdir='IJHRM-26-6-806',tab=1)
print(df[df['diff'].abs()>0.0005].to_string())
w,v=np.linalg.eigh(R); print(sorted(zip(names,v[:,0].round(2)),key=lambda t:-abs(t[1]))[:6])
for drop in range(p):
    k=[i for i in range(p) if i!=drop]; print(names[drop],round(mineig(R[np.ix_(k,k)]),3))
c=list(range(7,15)); print('country block',round(mineig(R[np.ix_(c,c)]),3))
