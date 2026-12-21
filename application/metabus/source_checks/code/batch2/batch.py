import sys, glob, os, json, numpy as np, pandas as pd
sys.path.insert(0,'/home/user/work2'); from analyze import *
APA='/mnt/user-data/uploads/port/application/metabus/source_checks/_work/apa'
arts=sys.argv[1:]
for art in arts:
    fs=glob.glob(f'{APA}/{art}__*_fulltext.xml')
    if not fs: print('##',art,'no xml'); continue
    print('########',art)
    for r in run(art,fs[0]):
        d=r.pop('_d',None)
        if 'art_table' in r:
            C=[c for c in cands_from_xml(fs[0]) if c['label']==r['art_table'] and c['side']==r['side']][0]
            r['port_full']=port_verdict(C['R'],r['dec'])
            # matched sub-matrix
        print(json.dumps({k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()},default=str))
        if d is not None and len(d): print(d[d['diff'].abs()>0.0051].head(20).to_string())
