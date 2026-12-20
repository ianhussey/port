import sys; sys.path.insert(0,'/home/user/work2')
from pdfrows import *; from analyze import *
L=open('JOHP-16-1-112__2011-01470-009.txt').read().split('Means, Standard Deviations (SD), and Correlations Between Study Variables')[1].split('p ⬍ .05')[0]
L=re.sub(r'(\.16ⴱⴱ\s+\.16ⴱⴱ)\s*\n\s*(\.12ⴱ)',r'\1 \2',L)
rows=[l for l in L.splitlines() if re.match(r'\s*\d+\.',l)]
names=['Work engagement (Men)','Vigor (Men)','Dedication (Men)','Absorption (Men)','Perspective taking (Men)','Work engagement (Women)','Vigor (Women)','Dedication (Women)','Absorption (Women)','Perspective taking (Women)']
R=build([re.sub(r'^\s*\d+\.','',l) for l in rows],names)
art='JOHP-16-1-112'; k=[k for k in MB['mb'][art] if k in MB['flag']][0]; mbn,M=MB['mb'][art][k]
c=dict(R=R,names=names); inv,m=align(c,mbn,M); d=compare(c,mbn,M,inv)
print(d[d['diff'].abs()>0.005].to_string()); print('art',mineig(R),'mb',mineig(M),port_verdict(R,2))
od='/home/user/port/application/metabus/source_checks/'+art; import os; os.makedirs(od,exist_ok=True)
pd.DataFrame(M,index=mbn,columns=mbn).to_csv(od+'/metabus_table1.csv'); pd.DataFrame(R,index=names,columns=names).to_csv(od+'/article_table2.csv'); d.to_csv(od+'/comparison_table1.csv',index=False)
