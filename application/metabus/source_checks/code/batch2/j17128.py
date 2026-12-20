import sys; sys.path.insert(0,'/home/user/work2')
from pdfrows import *; from analyze import *; from onecell import onecell
rows=""".21 .94
.08 .21 .88
-.12 -.15 -.34 .79
-.09 -.18 -.09 .31 .75
.19 .55 -.01 -.28 -.13 .90
.13 .25 .10 -.13 -.01 .55 .90
.17 .42 .14 -.22 -.22 .50 .27 .85
.13 .35 .16 -.17 -.22 .59 .31 .79 .87
-.15 -.44 -.12 .15 .15 -.53 -.29 -.87 -.84 .87
.06 .18 -.01 .02 -.06 .04 .12 .12 .16 .21 .97
.05 .22 .01 -.13 -.13 .05 .13 .29 .28 -.30 .62 .88
.03 .12 .01 -.02 .05 .004 .07 .20 .20 -.21 .71 .92 .89
-.03 .20 .11 -.06 -.07 .04 .15 .22 .21 -.21 .86 .73 .79 .90""".splitlines()
names=['Benefits available T1','FSSB T1','FSOP T1','WFC T1','FWC T1','WFE T1','FWE T1','Organizational commitment T2','Job satisfaction T2','Intention to leave T2','Task performance T2','Organizational support performance T2','Teamwork performance T2','Conscientious performance T2']
R=np.eye(14)
for i,l in enumerate(rows,1):
    v=[float(x) for x in l.split()][:-1]; assert len(v)==i
    for j,x in enumerate(v): R[i,j]=R[j,i]=x
art='JOHP-17-1-28'; k=[k for k in MB['mb'][art] if k in MB['flag']][0]; mbn,M=MB['mb'][art][k]
rn={'Family-supportive organizational perceptions':'FSOP','Family supportive supervisor behaviors':'FSSB','Work-family conflict':'WFC','Family-work conflict':'FWC','Work-family enrichment':'WFE','Family work enrichment':'FWE'}
mbn2=[rn.get(x,x) for x in mbn]
c=dict(R=R,names=names); inv,m=align(c,mbn2,M); d=compare(c,mbn,M,inv)
print(d[d['diff'].abs()>0.005].to_string()); print('art',mineig(R),'mb',mineig(M),port_verdict(R,2))
for o in onecell(R,names,0.0,4): print(o)
od='/home/user/port/application/metabus/source_checks/'+art; import os; os.makedirs(od,exist_ok=True)
pd.DataFrame(M,index=mbn,columns=mbn).to_csv(od+'/metabus_table1.csv'); pd.DataFrame(R,index=names,columns=names).to_csv(od+'/article_table1.csv'); d.to_csv(od+'/comparison_table1.csv',index=False)
