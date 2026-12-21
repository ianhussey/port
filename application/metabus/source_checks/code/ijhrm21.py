import sys; sys.path.insert(0,'code')
from lib import *
txt=open('IJHRM-21-10-1617_Wickramasinghe2010.txt').read().split('Table 1: Descriptive statistics')[1].split('Note:')[0]
lines=txt.splitlines()
names=['User satisfaction','System usage','Size of the organization','Sector of the organization','Age of the web-based human resource management system','Product type','Level of complexity','Reduced time spent on manual clerical tasks','Ensured timely completion of work','Decreased the time needed to do work','Enabled rapid communications','Ensured cost savings','Faster reactions to problems/opportunities','Increased control over operations','Reduced interruptions','Increased amount of available data','Provided better access to needed data','Improved decision making','Increased speed in document retrieval','Age','Gender','Prior experience with information technology-based human resource management systems at previous workplaces']
rows={}
for L in lines:
    m=re.match(r'\s*(\d+)\s+(\D+?)\s{2,}(.*)',L)
    if m and 1<=int(m.group(1))<=22: rows[int(m.group(1))]=m.group(3)
R,S,RAW=lower_from_rows(rows,22)
import os
mb=load_metabus()['IJHRM-21-10-1617|1|68']
df=compare(R,names,mb,names)
print('article min eig',mineig(R),' metabus min eig',mineig(np.array(mb.values,float)))
print(df[df['diff'].abs()>0.0005].to_string())
decs=[decimals(RAW[i][j]) for i in range(22) for j in range(i)]
import collections; print('decimals in article:',collections.Counter(decs))
print('bound @2dp',round_bound(22,2))
pd.DataFrame(R,index=names,columns=names).to_csv('IJHRM-21-10-1617/article_table1.csv')
df['article_stars']=[S[max(i,j)][min(i,j)] for i,j in itertools.combinations(range(22),2)]
df['article_raw']=[RAW[max(i,j)][min(i,j)] for i,j in itertools.combinations(range(22),2)]
df.to_csv('IJHRM-21-10-1617/comparison_table1.csv',index=False)
sc=star_check(R,S,68,levels=(0.05,0.01,0.01))
print('star inconsistencies at N=68:',len(sc)); print(sc)
