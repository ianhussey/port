import sys; sys.path.insert(0,'code')
from lib import *
T=open('JOHP-18-2-121_Wirtz2013.txt').read().split('Table 2. Correlation matrix')[1].split('UN: role uncertainty')[0]
labs=['UN','Age','BMI','MAP','OC','TP','Perf','PASA']+[f'Cort{i}' for i in range(1,9)]+[f'BPS{i}' for i in range(1,5)]+[f'BPD{i}' for i in range(1,5)]
R=np.eye(24); fixes=[]
for L in T.splitlines():
    m=re.match(r'(\w+)\s+(.*)$',L.strip())
    if not m or m.group(1) not in labs: continue
    i=labs.index(m.group(1)); raw=m.group(2).split()
    vals=[]
    for x in raw:
        y=re.sub(r'[*+]','',x)
        if y=='1': continue
        if re.fullmatch(r'-?\d\d',y): fixes.append((labs[i],x)); y=y.replace('-','-.') if y.startswith('-') else '.'+y
        if y.startswith('.-'): fixes.append((labs[i],x)); y='-'+y[2:].lstrip('.').join(['.',''])
        vals.append(float(y))
    assert len(vals)==i,(labs[i],vals)
    for j,v in enumerate(vals): R[i,j]=R[j,i]=v
print('fixes',fixes)
mbnames={'UN':'Role Uncertainty','Age':'Age','BMI':'BMI','MAP':'Mean Arterial Blood Pressue','OC':'Overcommitment','TP':'Time Pressure at Work','Perf':'Perfectionism','PASA':'Stress Appraisal'}
for i in range(1,9): mbnames[f'Cort{i}']=f'Cortisol{i}'
for i in range(1,5): mbnames[f'BPS{i}']=f'Systolic Blood Pressue{i}'; mbnames[f'BPD{i}']=f'Diastolic Blood Pressue{i}'
names=[mbnames[l] for l in labs]
df=run_compare(R,names,'JOHP-18-2-121|1|43',outdir='JOHP-18-2-121',tab=2)
print(df[df['diff'].abs()>0.0005].to_string())
no_map=[i for i in range(24) if i!=3]; print('without MAP:',round(mineig(R[np.ix_(no_map,no_map)]),3))
