import sys; sys.path.insert(0,'code')
from lib import *
txt=open('LQ-25-4-746_AntonakisHouse2014.txt').read().split('Table 4: Interfactor')[1].split('Note:')[0]
rows={}
for L in txt.splitlines():
    m=re.match(r'\s*(\d+)\.\s+([A-Z]+)\s+(.*)',L)
    if m: 
        t=tokens(m.group(3))[3:]  # drop mean, sd, alpha
        rows[int(m.group(1))]=' '.join(v for v,s in t)
R,S,RAW=lower_from_rows(rows,15,diag_present=False)
names=['idealized influence attributes','idealized influence behaviors','inspirational motivation','intellectual stimulation','individualized consideration ','contingent rewards','managemenet by exception-active','management by exception- passive','laissez-faire leadership','environmental monitoring','strategy formulation','path-goal facilitation','outcome monitoring','effectiveness','satisfaction']
mb=load_metabus()['LQ-25-4-746|4|418']
print([str(x) for x in mb.coords['dim_0'].values])
df=compare(R,names,mb,names)
print('article min eig',mineig(R),' metabus min eig',mineig(np.array(mb.values,float)), 'bound',round_bound(15,2))
print(df[df['diff'].abs()>0.0005].to_string())
import os; os.makedirs('LQ-25-4-746',exist_ok=True)
pd.DataFrame(R,index=names,columns=names).to_csv('LQ-25-4-746/article_table4.csv')
df.to_csv('LQ-25-4-746/comparison_table4.csv',index=False)
# test column-shift hypothesis: metabus row i = [alpha_i, r_i1, ..., r_i,i-2]
alphas=[]
for L in txt.splitlines():
    m=re.match(r'\s*(\d+)\.\s+([A-Z]+)\s+(.*)',L)
    if m: alphas.append(float(tokens(m.group(3))[2][0]))
Rs=np.eye(15)
for i in range(1,15):
    seq=[alphas[i]]+[R[i,j] for j in range(i)]
    for j in range(i): Rs[i,j]=Rs[j,i]=seq[j]
M=np.array(mb.values,float); mbn=[str(x) for x in mb.coords['dim_0'].values]
idx=[mbn.index(n) for n in names]; Mo=M[np.ix_(idx,idx)]
print('max abs diff shifted-reconstruction vs metabus:',np.nanmax(np.abs(Rs-Mo)))
