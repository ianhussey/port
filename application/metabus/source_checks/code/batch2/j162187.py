import sys; sys.path.insert(0,'/home/user/work2')
from analyze import *; from onecell import onecell
cols=["D .12 .30 .04 -.13 -.15 -.18 .25 .33",
".36 D .30 .06 -.13 .08 -.12 .34 .29",
".30 .49 D .16 -.19 -.18 -.33 .25 .11",
".19 .12 .09 D -.02 -.08 -.22 .30 .02",
"-.13 .10 -.09 -.03 D .12 .28 .02 -.11",
".08 .05 -.23 .02 .17 D .62 .04 .04",
"-.12 -.16 -.31 .14 .19 .49 D -.15 .09",
".20 .28 .31 .21 -.17 -.14 -.06 D .44",
".30 .25 .25 .12 -.16 -.02 -.02 .48 D"]
C=np.array([[1.0 if x=='D' else float(x) for x in c.split()] for c in cols]).T  # C[row i, col j]
names=['Time pressure','Uncertainty','Social stressors','Customer stressors','Job control','Coworker support','Supervisor support','Job distress','Psychosomatic complaints']
L=np.tril(C); Lw=L+L.T-np.eye(9); U=np.triu(C); Up=U+U.T-np.eye(9)
art='JOHP-16-2-187'; od='/home/user/port/application/metabus/source_checks/'+art; import os; os.makedirs(od,exist_ok=True)
for tab,(A,lab) in {'1':(Lw,'immigrant_n89'),'2':(Up,'german_n146')}.items():
    k=f'{art}|{tab}|'+('89' if tab=='1' else '146'); mbn,M=MB['mb'][art][k]
    mbn2=[x.replace('Uncertainly','Uncertainty') for x in mbn]
    c=dict(R=A,names=names); inv,m=align(c,mbn2,M); d=compare(c,mbn,M,inv)
    print(k, k in MB['flag'],'| diffs:'); print(d[d['diff'].abs()>0.005].to_string()); print('art',mineig(A),'mb',mineig(M),port_verdict(A,2))
    for o in onecell(A,names,0.0,3): print(o)
    pd.DataFrame(M,index=mbn,columns=mbn).to_csv(f'{od}/metabus_table{tab}.csv'); pd.DataFrame(A,index=names,columns=names).to_csv(f'{od}/article_table1_{lab}.csv'); d.to_csv(f'{od}/comparison_table{tab}.csv',index=False)
