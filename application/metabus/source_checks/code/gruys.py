import sys; sys.path.insert(0,'code')
from lib import *
rows="""-.13
-.21 -.34
-.16 -.23 .45
-.19 -.15 -.36 -.39
-.20 -.23 -.13 -.32 -.55
.13 .04 -.00 .07 .12 .11
.13 .18 .12 .12 .10 .08 -.73
-.18 -.19 -.05 -.13 -.06 -.13 .47 .43
-.15 -.09 -.03 -.06 -.02 .01 .55 .67 -.64
.19 .07 .13 .20 .03 -.09 -.08 -.17 -.01 .03
-.17 -.10 -.20 -.05 -.02 -.06 .14 .25 -.18 -.22 .07
.17 -.08 -.06 -.09 -.10 -.06 .05 .20 .02 -.09 .17 -.20
.21 .04 .14 .20 .04 -.10 -.11 -.20 -.01 .06 -.91 .11 .16
.21 -.07 -.07 -.05 -.18 -.10 .13 .05 -.21 -.17 .00 -.08 .10 -.00
-.00 .13 .10 .05 .07 .03 .01 -.14 .02 .14 -.12 .03 -.04 -.11 .18""".splitlines()
R=np.eye(16)
for i,L in enumerate(rows,1):
    v=[float(x) for x in L.split()]; assert len(v)==i
    for j,x in enumerate(v): R[i,j]=R[j,i]=x
names=['Reporting Drug/Alcohol Use','Aggression','Attitudes Toward Revenge','Work Locus of Control','Role Conflict','Organizational Constraints','Other Reports: OCB-I','Other Reports: OCB-O','Other Reports: CWB-I','Other Reports: CWB-O','Supervisory Ratings: Interpersonal Skill','Disciplinary Actions','Hours of Sick Leave Taken','Job Position Points','Gender','Age']
df=run_compare(R,names,'IJSA-18-4-439|2|262',outdir='IJSA-18-4-439',tab=3)
print(df[df['diff'].abs()>0.0005].to_string())
o=[6,7,8,9]; print('other-report block',np.round(R[np.ix_(o,o)],2).tolist(), round(mineig(R[np.ix_(o,o)]),3))
F=R.copy()
# hypothesis: signs within other-report block inverted
for a in o:
    for b in o:
        if a!=b: F[a,b]=-R[a,b]
print('flip signs in other-report block:',round(mineig(F),3))
k=[i for i in range(16) if i not in o]; print('without other-report vars',round(mineig(R[np.ix_(k,k)]),3))
print('flipped block alone', round(mineig(F[np.ix_(o,o)]),3))
k=[i for i in range(16) if i!=13]; print('flipped block, drop Job Position Points', round(mineig(F[np.ix_(k,k)]),3))
k=[i for i in range(16) if i!=10]; print('flipped block, drop Supervisory ratings', round(mineig(F[np.ix_(k,k)]),3))
G=F.copy(); G[10,13]=G[13,10]=0.91; print('flipped block and +.91', round(mineig(G),3))
w,v=np.linalg.eigh(F); print(sorted(zip(names,v[:,0].round(2)),key=lambda t:-abs(t[1]))[:6])
w,v=np.linalg.eigh(R); print('orig',sorted(zip(names,v[:,0].round(2)),key=lambda t:-abs(t[1]))[:6])
