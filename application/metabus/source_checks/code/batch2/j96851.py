import sys; sys.path.insert(0,'/home/user/work2')
from analyze import *; from onecell import onecell
cols=""".31 -.30 -.29 -.18 .33 .40 .28 .10 .13 .46 .41 .54 .51 .44
-.28 -.27 -.16 -.33 -.30 -.36 .01 -.14 .01 -.01 -.20 -.04 .01
-.26 -.16 -.23 -.37 -.21 .17 .16 .06 -.02 .10 -.07 -.15
-.15 .32 .35 .31 -.03 .07 -.27 -.17 -.31 .24 -.19
-.12 -.17 -.04 -.21 -.29 -.30 -.21 -.21 -.24 -.20
.92 .73 -.10 .13 .09 .27 .14 .18 .04
.76 -.21 .04 .09 .25 .09 .18 .08
-.28 -.04 -.13 .07 .06 .03 -.01
.72 .32 .20 .42 .33 .37
.30 .12 .32 .33 .37
.59 .59 .48 .50
.60 .58 .46
.72 .58
.78""".splitlines()
names=['Organization 1','Organization 2','Organization 3','Organization 4','Organization 5','Team mean age (years)','Organizational tenure (years)','Mean team tenure (years)','Goal clarity','Process clarity','Team potency','Servant leadership','Team performance','Team-level OCB','Task interdependence']
R=np.eye(15)
for j,c in enumerate(cols):
    v=[float(x) for x in c.split()]; assert len(v)==14-j
    for k,x in enumerate(v): R[j+1+k,j]=R[j,j+1+k]=x
art='JAP-96-4-851'; k=[k for k in MB['mb'][art] if k in MB['flag']][0]; mbn,M=MB['mb'][art][k]
c=dict(R=R,names=names); inv,m=align(c,mbn,M); d=compare(c,mbn,M,inv)
print(d[d['diff'].abs()>0.005].to_string()); print('art',mineig(R),'mb',mineig(M),port_verdict(R,2))
sub=list(range(1,15)); print('without Org1', mineig(R[np.ix_(sub,sub)]), port_verdict(R[np.ix_(sub,sub)],2))
print('dummy block', np.round(R[:5,:5],2))
od='/home/user/port/application/metabus/source_checks/'+art; import os; os.makedirs(od,exist_ok=True)
pd.DataFrame(M,index=mbn,columns=mbn).to_csv(od+'/metabus_table1.csv'); pd.DataFrame(R,index=names,columns=names).to_csv(od+'/article_table1.csv'); d.to_csv(od+'/comparison_table1.csv',index=False)
