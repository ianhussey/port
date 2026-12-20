import pandas as pd, json, urllib.request, urllib.parse, time, sys
J={'EWOP':'European Journal of Work and Organizational Psychology','IJHRM':'International Journal of Human Resource Management','JVB':'Journal of Vocational Behavior','JMP':'Journal of Managerial Psychology','HR':'Human Relations','LQ':'Leadership Quarterly','PID':'Personality and Individual Differences','JM':'Journal of Management','IJSA':'International Journal of Selection and Assessment','JAP':'Journal of Applied Psychology','JOHP':'Journal of Occupational Health Psychology','JASP':'Journal of Applied Social Psychology','JOB':'Journal of Organizational Behavior','AMJ':'Academy of Management Journal','PPsych':'Personnel Psychology','JBP':'Journal of Business and Psychology','JOOP':'Journal of Occupational and Organizational Psychology','HRM':'Human Resource Management','WS':'Work & Stress','GOM':'Group & Organization Management','OBHDP':'Organizational Behavior and Human Decision Processes','HP':'Human Performance','BJM':'British Journal of Management','ERRJ':'Employee Responsibilities and Rights Journal','HRMJ':'Human Resource Management Journal'}
b=pd.read_csv('../../../simulations/data/metabus_beyond_rounding.csv')
arts=list(dict.fromkeys(b.article))[int(sys.argv[1]):int(sys.argv[2])]
def get(u):
    for k in range(4):
        try: return json.load(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'metabus-check/0.1'}),timeout=30))
        except urllib.error.HTTPError as e:
            if e.code==429: time.sleep(3*(k+1)); continue
            raise
    raise Exception('429')
out=open('oa_scan.tsv','a')
for a in arts:
    j,v,i,p=a.split('-')[0],*a.split('-')[1:]
    try:
        r=get('https://api.crossref.org/works?rows=10&select=DOI,title,volume,page,author&query.bibliographic='+urllib.parse.quote(f"{J.get(j,j)} {v} {i} {p}"))
        hit=[x for x in r['message']['items'] if x.get('volume')==v and x.get('page','').split('-')[0]==p]
        if not hit: out.write(f"{a}\tNA\n"); continue
        d=hit[0]['DOI']; time.sleep(0.3)
        o=get('https://api.openalex.org/works/doi:'+d)
        urls=[l.get('pdf_url') or l.get('landing_page_url') for l in o.get('locations',[]) if l.get('is_oa')]
        au=', '.join(x['family'] for x in hit[0].get('author',[])[:3] if 'family' in x)
        out.write(f"{a}\t{d}\t{o['open_access']['oa_status']}\t{' '.join(u for u in urls if u)}\t{au}\t{hit[0]['title'][0][:70]}\n")
    except Exception as e: out.write(f"{a}\tERR {e}\n")
    out.flush(); time.sleep(0.3)
