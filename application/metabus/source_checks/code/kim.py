import sys; sys.path.insert(0,'code')
from lib import *
T=open('IJHRM-24-5-966_Kim2013.txt').read().split('Table 2.    Descriptive statistics and correlations.a')[1].split('Note: n')[0]
names=['Gender','Age','Education level','Organizational rank','Organizational tenure','Turnover experience','LMX','Co-worker satisfaction','Turnover intention']
K=np.eye(9); C=np.eye(9); neg=0; tot=0
for L in T.splitlines():
    m=re.match(r'\s*(\d)\.\s+(.*?)\s{2,}(.*)$',L)
    if not m: continue
    i=int(m.group(1))-1
    v=[float(x) for x,s in tokens(tf_minus(m.group(3)))][4:]
    assert len(v)==8,(i,v)
    for k,x in enumerate(v):
        j=k if k<i else k+1
        if j<i: C[i,j]=C[j,i]=x
        else: K[i,j]=K[j,i]=x
        tot+=1; neg+= x<0
print('share of printed negative values',neg,'/',tot)
for R,key,tab in [(K,'IJHRM-24-5-966|1|288','2_korean'),(C,'IJHRM-24-5-966|2|230','2_chinese')]:
    df=run_compare(R,names,key,outdir='IJHRM-24-5-966',tab=tab)
    print(df[df['diff'].abs()>0.0005].to_string())
    A=np.abs(R); print('  all-positive version min eig',round(mineig(A),3))
