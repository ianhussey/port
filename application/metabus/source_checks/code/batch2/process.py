import sys, glob, os, json, re, subprocess, numpy as np, pandas as pd
sys.path.insert(0,'/home/user/work2'); from analyze import *; from onecell import onecell
SRC='/home/user/port/application/metabus/source_checks'
def localize(csv,dec):
    o=subprocess.run(['Rscript','/home/user/work2/localize.R',csv,str(dec)],capture_output=True,text=True).stdout
    v=re.search(r'Verdict: (.*)',o); s=re.search(r'Structural: (.*)',o); t=re.search(r'(\d+) inconsistent triple\(s\); leave-one-out restoring vars: \{(.*?)\}',o)
    return dict(loc_verdict=v.group(1).strip() if v else '', loc_structural=(s.group(1).strip()[:300] if s else ''), loc_triples=t.group(1) if t else '', loc_loo=t.group(2) if t else '')
def process(art, path):
    rows=[]
    for r in run(art,path):
        d=r.pop('_d',None)
        if 'art_table' in r:
            C=[c for c in cands_from_xml(path) if c['label']==r['art_table'] and c['side']==r['side']][0]
            tab=r['matrix_id'].split('|')[1]
            csv=f"{SRC}/{art}/article_table{C['label']}{'_upper' if C['side']=='upper' else ''}.csv"
            # restrict to MetaBUS-matched variables if article table has extra variables
            pv=port_verdict(C['R'],r['dec']); r['port_full']=pv
            r['port_verdict']=pv.split()[0] if pv else ''
            try: r['s_star']=float(pv.split()[3])
            except: r['s_star']=np.nan
            if r['port_verdict']=='inconsistent':
                r.update(localize(csv,r['dec']))
                oc=onecell(C['R'],C['names'],0.0,3)
                r['one_cell_fix']='; '.join(f"{a[:25]} x {b[:25]}: {v} -> [{lo},{hi}]" for _,a,b,v,lo,hi in oc if _<=0.5)
            if d is not None and len(d):
                dd=d[d['diff'].abs()>0.0051]
                r['diff_examples']='; '.join(f"{a[:25]} x {b[:25]}: art {x} vs MB {y}" for a,b,x,y in zip(dd.var1,dd.var2,dd.article_r,dd.metabus_r))[:600]
        r['article']=art; r['source']=os.path.basename(path)
        rows.append(r)
    return rows
if __name__=='__main__':
    out=[]
    for art in sys.argv[2:]:
        fs=glob.glob(f'{sys.argv[1]}/{art}__*_fulltext.xml')
        if not fs: out.append(dict(article=art,status='no xml')); continue
        out+=process(art,fs[0])
    df=pd.DataFrame(out); df.to_csv(sys.stdin.name if False else 'last_batch.csv',index=False)
    print(df.drop(columns=[c for c in ['foot','diff_examples','loc_structural'] if c in df]).to_string())
