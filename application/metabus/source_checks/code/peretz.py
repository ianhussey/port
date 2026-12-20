import sys; sys.path.insert(0,'code')
from lib import *
T=open('IJHRM-26-6-875_Peretz2015.txt').read().split('Table 2. Descriptive statistics and correlations.')[1].split('Note: N')[0]
rows={}
for L in T.splitlines():
    m=re.match(r'\s*(\d{1,2})\s+([A-Za-z][A-Za-z -]*?)\s{2,}(\d.*)$',L)
    if m: rows[int(m.group(1))]=tf_minus(m.group(3))
for i in rows: 
    t=[x for x,s in tokens(rows[i])][2:]
    rows[i]=' '.join(t)
R,_=build_lower(rows,21)
names=['Diversity (transformed)','Absenteeism','Turnover','Innovation','Performance','Institutional collectivism value','In-group collectivism value','Power distance value','Uncertainty avoidance value','Future orientation value','Gender egalitarianism value','Humane orientation value','Performance orientation value','Institutional collectivism practice','In-group collectivism practice','Power distance practice','Uncertainty avoidance practice','Future orientation practice','Gender egalitarianism practice','Humane orientation practice','Performance orientation practice']
df=run_compare(R,names,'IJHRM-26-6-875|1|5000',outdir='IJHRM-26-6-875',tab=2)
print(df[df['diff'].abs()>0.0005].to_string())
cv=list(range(5,21)); print('country-level block min eig',round(mineig(R[np.ix_(cv,cv)]),3))
