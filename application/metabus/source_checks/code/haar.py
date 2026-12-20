import sys; sys.path.insert(0,'code')
from lib import *
T=open('IJHRM-20-8-1827_HaarSpell2009.txt').read().split('Table 1. Correlations and descriptive')[1].split('N ¼ 184')[0]
T=tf_minus(T.replace('2 .','-.'))
rows={}
for L in T.splitlines():
    m=re.match(r'\s*(\d{1,2})\.\s*(.*?)\s{2,}(.*)$',L)
    if m: rows[int(m.group(1))]=m.group(3)
p=10;R=np.eye(p)
for i,t in rows.items():
    v=re.findall(r'-?\d*\.\d+',t)[2:]
    assert len(v)==i-1,(i,v,t)
    for j,x in enumerate(v): R[i-1,j]=R[j,i-1]=float(x)
names=['Tenure','Age','Total Hours Worked','Organizational Size','Male Workforce','Ethnic Workforce','Distributive Justice','Job Autonomy','Job Satisfaction','Turnover Intentions']
df=run_compare(R,names,'IJHRM-20-8-1827|1|184',outdir='IJHRM-20-8-1827',tab=1)
print(df[df['diff'].abs()>0.0005].to_string())
R2=R.copy();R2[8,9]=R2[9,8]=-.79;print('flip sat x TI',round(mineig(R2),3))
