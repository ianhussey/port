import sys; sys.path.insert(0,'code')
from lib import *
rows="""
.02
-.22 -.27
-.57 -.05 .17
-.08 .08 .01 .17
.08 -.01 .06 -.02 .17
.05 .08 .02 -.01 .53 .29
.08 -.04 .01 .05 .59 .33 .07
.01 -.04 .06 -.01 .44 .43 .54 .15
-.02 -.09 .08 .11 .50 .28 .75 .49 .02
-.01 -.03 .12 -.01 .40 .35 .47 .76 .58 .10
.02 .03 -.06 .01 -.08 -.09 -.12 -.17 -.16 -.20 .05
-.06 -.12 .08 .06 .55 .29 .46 .39 .41 .34 -.08 .18
.11 -.08 .05 -.03 .47 .37 .33 .41 .30 .37 .01 .59 .17
.22 .01 -.03 .04 .31 .15 .47 .28 .47 .38 -.03 .37 .27 .20
.30 -.04 -.02 -.16 .26 .17 .34 .33 .31 .40 .04 .28 .36 .57 .17
.13 .17 -.05 .01 -.01 .04 -.13 -.14 -.18 -.16 .01 -.04 .05 -.04 .01 -.24
-.04 .27 -.22 .07 -.07 .04 -.16 -.17 -.24 -.20 .13 -.06 -.07 -.05 -.19 .61 -.26
-.02 -.06 .03 .05 .36 .26 .55 .34 .53 .31 -.01 .37 .20 .37 .24 .21 .18 .09
-.06 -.06 .11 .01 .30 .32 .32 .49 .37 .50 -.07 .31 .30 .21 .29 .17 .25 .52 .05
.05 -.04 .05 .05 .36 .08 .42 .27 .37 .28 -.10 .41 .26 .37 .31 .06 .05 .30 .18 .12
.07 -.11 .05 -.01 .24 .08 .20 .32 .17 .33 -.01 .26 .34 .22 .32 -.04 .10 .16 .23 .41 .15
""".strip().splitlines()
R=np.eye(22)
for i,L in enumerate(rows,start=1):
    v=[float(x) for x in L.split()]; assert len(v)==i,(i,len(v))
    for j,x in enumerate(v): R[i,j]=R[j,i]=x
names=['Legacy organization (0 = Standard\nlegacy, 1 = Luxury legacy)','First integration order"','Second integration order"','Individual performance (2011)','Premerger personal status (2013)','Organizational identification (2014)','Premerger organizational\nidentification (2013)','Job satisfaction (2014)','Job satisfaction (2013)','Intention to stay (2014)','Intention to stay (2013)','Employee turnover','Organizational valence (2014)','Organizational valence (2013)','Job security (2014)','Job security (2013)','Job continuity (2014)','Job continuity (2013)','Distributive justice (2014)','Distributive justice (2013)','Postmerger personal status (2014)','Personal status expectation (2013)']
mb=load_metabus()['JAP-102-6-910|1|599']
df=compare(R,names,mb,names)
print('article min eig',mineig(R),'metabus',mineig(np.array(mb.values,float)),'bound',round_bound(22,2))
print((df['diff'].abs()>0.0005).sum()); print(df[df['diff'].abs()>0.0005].to_string())
w,v=np.linalg.eigh(R); print(sorted(zip(names,v[:,0].round(2)),key=lambda t:-abs(t[1]))[:6])
d='JAP-102-6-910'
pd.DataFrame(R,index=names,columns=names).to_csv(f'{d}/article_table1.csv'); df.to_csv(f'{d}/comparison_table1.csv',index=False)
