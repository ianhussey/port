import sys; sys.path.insert(0,'code')
from lib import *
T=open('IJHRM-20-12-2471_Garcia2009.txt').read().split('Table 1. Descriptive statistics and correlations for study variables.')[1].split('Notes: N')[0]
rows=numbered_rows(T,tf_minus)
for i in rows: rows[i]=re.sub(r'^\s*\S+\s+\S+','',rows[i])  # drop M SD
R,_=build_lower(rows,22)
mb=load_metabus()['IJHRM-20-12-2471|1|2290']; mbn=[str(x) for x in mb.coords['dim_0'].values]; print(mbn)
names=['Males preferred','Nationals preferred','Global measure: performance orientation','Global measure: future orientation','Global measure: gender egalitarian','Global measure: assertive','Global measure: institutional collectivism','Global measure: in-group collectivism','Global measure: power distance','Global measure: humane orientation','Global measure: uncertainty avoidance','Hofstede measure: power distance','Hofstede measure: uncertainty avoidance','Hofstede measure: individualism','Hofstede measure: masculinity','Buddhist','Christian','Hindu','Muslim','Age','Sex','Education']
df=run_compare(R,names,'IJHRM-20-12-2471|1|2290',outdir='IJHRM-20-12-2471',tab=1)
print(df[df['diff'].abs()>0.0005].to_string())
w,v=np.linalg.eigh(R); print(sorted(zip(names,v[:,0].round(2)),key=lambda t:-abs(t[1]))[:6])
