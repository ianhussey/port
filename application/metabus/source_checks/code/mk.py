import sys; sys.path.insert(0,'code')
from lib import *
T=open('PID-35-7-1685_MartinKrumm2003.txt').read().split('Variable                        1')[1].split('Note.')[0]
R=np.eye(8)
for L in T.splitlines():
    m=re.match(r'\s*(\d)\.\s+(.*?)\s{2,}(.*)$',L)
    if not m: continue
    i=int(m.group(1)); v=[x for x,s in tokens(m.group(3))]
    v=[x for x in v if x!='-']
    for k,x in enumerate(v): j=i+k; R[i-1,j]=R[j,i-1]=float(x)
names=['Explanatory style','Gender','Perceived ability','Success expect 1','Rest heart rate','Success expect 2','State Anxiety','Percentage of rebound']
mb=load_metabus()['PID-35-7-1685|1|278']; print([str(x) for x in mb.coords['dim_0'].values])
print(np.round(R,2))
df=run_compare(R,names,'PID-35-7-1685|1|278',outdir='PID-35-7-1685',tab=1)
print(df[df['diff'].abs()>0.0005].to_string())
F=R.copy(); F[6,7]=F[7,6]=-0.56; print('with anxiety-rebound = -.56:',round(mineig(F),3))
print(star_check(R,[['']*8]*8,62)[:0])
