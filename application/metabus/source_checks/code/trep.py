import sys; sys.path.insert(0,'code')
from lib import *
rows=[[-.64],[-.30,.47],[-.47,.53,.39],[.73,-.82,-.39,-.48],[-.36,.61,.50,.47,-.81]]
R=np.eye(6)
for i,v in enumerate(rows,1):
    for j,x in enumerate(v): R[i,j]=R[j,i]=x
names=['Workplace bullying','Need for autonomy','Need for competence','Need for relatedness','Burnout','Work Engagement']
df=run_compare(R,names,'WS-27-2-123|1|1179',outdir='WS-27-2-123',tab=1)
print(df[df['diff'].abs()>0.0005].to_string())
