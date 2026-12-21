import sys; sys.path.insert(0,'code')
from lib import *
T=open('IJHRM-24-17-3343_Darwish2013.txt').read().split('Table 2. Zero-order correlations.')[1].split('*Correlation')[0]
rows=numbered_rows(T,tf_minus)
R,_=build_lower(rows,11)
names=['Recruitment and selection','Training','Internal career opportunity','Performance appraisals','Extrinsic incentives and rewards','Intrinsic incentives and reward','Employee Turnover','ROA','ROE','Log firm size','Log firm age']
df=run_compare(R,names,'IJHRM-24-17-3343|1|99',outdir='IJHRM-24-17-3343',tab=2)
print(df[df['diff'].abs()>0.0005].to_string())
