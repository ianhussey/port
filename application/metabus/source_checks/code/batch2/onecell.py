import numpy as np, pandas as pd, sys
def onecell(A, names, tol=0.0, top=8):
    p=len(A); out=[]
    grid=np.round(np.arange(-0.99,1.0,0.01),2)
    for i in range(p):
        for j in range(i):
            ok=[]
            B=A.copy()
            for v in grid:
                B[i,j]=B[j,i]=v
                if np.linalg.eigvalsh(B)[0]>=-tol: ok.append(v)
            if ok:
                dist=min(abs(np.array(ok)-A[i,j]))
                out.append((dist,names[i],names[j],A[i,j],min(ok),max(ok)))
    out.sort()
    return out[:top]
if __name__=='__main__':
    d=pd.read_csv(sys.argv[1],index_col=0); A=d.values.astype(float)
    for r in onecell(A,list(d.index),float(sys.argv[2]) if len(sys.argv)>2 else 0.0): print(f'{r[0]:.2f} | {r[1][:35]} x {r[2][:35]} printed {r[3]} -> feasible [{r[4]}, {r[5]}]')
