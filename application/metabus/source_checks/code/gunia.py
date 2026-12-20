import sys; sys.path.insert(0,'code')
from lib import *
T=open('JAP-96-4-774_Gunia2011.txt').read()
ML=load_metabus()
def get(block,p):
    rows={}
    for L in block.splitlines():
        m=re.match(r'\s*(\d)\.\s?([A-Za-z&().=+0-9, ]+?)\s{2,}(.*)',L)
        if m: rows[int(m.group(1))]=m.group(3)
    R=np.eye(p);RAW={}
    for i,t in rows.items():
        v=[x for x,s in tokens(t)]
        v=[x for x in v if x not in('1','1.00')]
        for j,x in enumerate(v[:i-1]):
            RAW[(i,j+1)]=x
            y=x[:-1] if re.fullmatch(r'-?0\.\d\d1',x) else x  # dagger superscript
            R[i-1,j]=R[j,i-1]=float(y)
    return R,RAW
t3=T.split('Table 3: Study 3 Correlations')[1].split('p<0.10')[0]
R3,raw3=get(t3,8)
n3=['Culture (United States = 1, India = 2)','Coded questions','Coded answers','Coded Q&A (2 plus 3)','Coded substantiation','Coded offers','Coded substantiation and offers (5 plus 6)','Joint gains']
mb=ML['JAP-96-4-774|3|50']; df=compare(R3,n3,mb,n3)
print('T3 article',mineig(R3),'metabus',mineig(np.array(mb.values,float)))
print(df[df['diff'].abs()>0.0005].to_string())
t2=T.split('Table 2: Study 2 Correlations')[1].split('p<0.10')[0]
R2,raw2=get(t2,8)
print('T2 article p=8 min eig',mineig(R2), [k for k,v in raw2.items() if v.endswith('1') and len(v.lstrip('-'))==5])
mb2=ML['JAP-96-4-774|2|56']; print([str(x) for x in mb2.coords['dim_0'].values])
d='JAP-96-4-774'
pd.DataFrame(R3,index=n3,columns=n3).to_csv(f'{d}/article_table3.csv'); df.to_csv(f'{d}/comparison_table3.csv',index=False)
# drop composites
keep=[0,1,2,4,5,7]; print('T3 without composites min eig',mineig(R3[np.ix_(keep,keep)]))
