import sys; sys.path.insert(0,'/home/user/work2')
from analyze import *; from onecell import onecell
rows=""".22
-.15 .32
-.31 .19 .49
.40 .31 -.01 -.03
.10 -.25 -.46 -.49 -.19
.04 -.22 -.33 -.42 -.25 .43
.14 -.26 -.50 -.51 -.10 .61 .45
.12 -.23 -.43 -.52 -.15 .53 .52 .60""".splitlines()
names=['Observing','Describing','Acting with Awareness','Non-Judging','Non-Reactivity','Depressive Symptoms','Anxiety Symptoms (Worry)','Affective Lability','Distress Intolerance']
R=np.eye(9)
for i,l in enumerate(rows,1):
    for j,x in enumerate(l.split()): R[i,j]=R[j,i]=float(x)
art='PID-76-1-33'
for k,(mbn,M) in MB['mb'][art].items():
    if k not in MB['flag']: continue
    c=dict(R=R,names=names); inv,m=align(c,mbn,M); d=compare(c,mbn,M,inv)
    print(k,len(inv),len(mbn)); print(d[d['diff'].abs()>0.005].to_string()); print('art',mineig(R),'mb',mineig(M),port_verdict(R,2))
    od='/home/user/port/application/metabus/source_checks/'+art; import os; os.makedirs(od,exist_ok=True)
    tab=k.split('|')[1]; pd.DataFrame(M,index=mbn,columns=mbn).to_csv(f'{od}/metabus_table{tab}.csv'); pd.DataFrame(R,index=names,columns=names).to_csv(od+'/article_table1.csv'); d.to_csv(f'{od}/comparison_table{tab}.csv',index=False)
