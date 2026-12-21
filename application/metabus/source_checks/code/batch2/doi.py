import pandas as pd, requests, json, time, sys
issn={'JAP':'0021-9010','AMJ':'0001-4273','JVB':'0001-8791','PID':'0191-8869','IJHRM':'0958-5192','JOB':'0894-3796','JASP':'0021-9029','HR':'0018-7267','PPsych':'0031-5826','JMP':'0268-3946','JOHP':'1076-8998','LQ':'1048-9843','JBP':'0889-3268','IJSA':'0965-075X','JOOP':'0963-1798','EWOP':'1359-432X','GOM':'1059-6011','OBHDP':'0749-5978','WS':'0267-8373','JM':'0149-2063','HP':'0895-9285','HRM':'0090-4848','BJM':'1045-3172','HRMJ':'0954-5395','ERRJ':'0892-7545','AJOP':'0021-9029'}
a=pd.read_csv('/tmp/todo_articles.csv')
out=[]
for art in a.article:
    j,v,i,pg=art.split('-')[0],*art.split('-')[1:4]
    f=f"primary_location.source.issn:{issn[j]},biblio.volume:{v},biblio.first_page:{pg}"
    try:
        r=requests.get('https://api.openalex.org/works',params={'filter':f,'per-page':5},timeout=30).json()
        res=r.get('results',[])
    except Exception as e: res=[]; print('err',art,e)
    if res:
        w=res[0]
        out.append(dict(article=art,doi=(w.get('doi') or '').replace('https://doi.org/',''),title=w.get('title'),year=w.get('publication_year'),
          is_oa=w['open_access']['is_oa'],oa_status=w['open_access']['oa_status'],oa_url=w['open_access'].get('oa_url'),
          pdf_urls=';'.join(l.get('pdf_url') or '' for l in w.get('locations',[]) if l.get('pdf_url')),
          authors=';'.join(x['author']['display_name'] for x in w.get('authorships',[])[:3]),nhits=len(res)))
    else: out.append(dict(article=art,nhits=0))
    time.sleep(0.12)
pd.DataFrame(out).to_csv('dois.csv',index=False)
