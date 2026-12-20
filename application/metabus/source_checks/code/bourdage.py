import sys; sys.path.insert(0,'code')
from lib import *
import pandas as pd
T=open('HP-25-3-179_Bourdage2012.txt').read().split('Intercorrelations Between Study Variables')[1].split('Note. N = 260')[0]
T=T.replace('−','-')
order=['Sex','Age','Tenure (months)','Honesty-Humility','Emotionality','Extraversion','Agreeableness','Conscientiousness','Openness','PRO OCB','ORG OCB','IM OCB','OCBI Rating','OCBO Rating']
rows={}
for L in T.splitlines():
    for nm in order:
        if L.strip().startswith(nm): rows[nm]=re.findall(r'\(?-?\d*\.\d+\)?',L[L.index(nm)+len(nm):])[2:]
print(rows)
# article: columns = Sex, Age, then HH..OCBO (no tenure column). Tenure only has r with Sex, Age.
cols=['Sex','Age']+order[3:]
P=len(order);R=np.full((P,P),np.nan);np.fill_diagonal(R,1)
for nm,v in rows.items():
    i=order.index(nm)
    vals=[x for x in v if not x.startswith('(')]
    for j,x in enumerate(vals):
        c=order.index(cols[j]); R[i,c]=R[c,i]=float(x)
pd.DataFrame(R,index=order,columns=order).to_csv('HP-25-3-179/article_table1.csv')
k=[i for i in range(P) if i!=2]
print('article min eig w/o tenure',round(mineig(R[np.ix_(k,k)]),3))
mb=pd.read_csv('HP-25-3-179/metabus_table1.csv',index_col=0)
mbn={'PRO OCB':'Prosocial OCB','ORG OCB':'Organizational OCB','IM OCB':'Impression Management OCB'}
M=mb.loc[[mbn.get(n,n) for n in order],[mbn.get(n,n) for n in order]].values
print('metabus min eig',round(mineig(M),3))
# hypothesis: MetaBUS read each row's numbers (incl. parenthesised alpha) left-to-right into columns Sex,Age,Tenure,HH,...
S=np.eye(P)
for nm,v in rows.items():
    i=order.index(nm)
    for j,x in enumerate(v[:i]): S[i,j]=S[j,i]=float(x.strip('()'))
out=[]
for i in range(P):
  for j in range(i):
    out.append((order[i],order[j],R[i,j],S[i,j],M[i,j]))
df=pd.DataFrame(out,columns=['var1','var2','article_r','shift_reconstruction','metabus_r'])
df['diff_shift']=df.metabus_r-df.shift_reconstruction
df.to_csv('HP-25-3-179/comparison_table1.csv',index=False)
print('max |metabus - shift reconstruction|',df.diff_shift.abs().max())
print(df[df.diff_shift.abs()>0.005].to_string())
print('shift recon min eig',round(mineig(S),3))
