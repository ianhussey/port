import sys,re,pickle,numpy as np,subprocess
MB=pickle.load(open('/home/user/work2/mb.pkl','rb'))
art=sys.argv[1]; n=int(sys.argv[2]) if len(sys.argv)>2 else 60
np.set_printoptions(linewidth=250,precision=2,suppress=True)
for k,(mbn,M) in MB['mb'][art].items():
    if k in MB['flag']:
        print('MB',k,'p',len(mbn),'mineig %.3f'%np.linalg.eigvalsh(M)[0])
        for i,nm in enumerate(mbn): print(f'{i+1:2d} {nm.replace(chr(10)," ")[:38]:38s}',' '.join(f'{x:5.2f}' for x in M[i,:i]))
import sys; sys.path.insert(0,"/home/user/work2"); from pdfhelp import ftext; t=ftext(art)
L=t.splitlines()
hits=[i for i,l in enumerate(L) if re.search(r'(?i)table\s*\d+.*$',l) and re.search(r'(?i)correl|intercorrel',' '.join(L[i:i+3]))]
print('HITS',hits[:6])
if hits:
    i=hits[int(sys.argv[3]) if len(sys.argv)>3 else 0]
    print('\n'.join(L[i:i+n]))
