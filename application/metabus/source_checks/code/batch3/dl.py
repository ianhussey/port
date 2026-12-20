import pandas as pd, subprocess, os, re, urllib.parse as u, sys
d=pd.read_csv('/home/user/work2/oa_urls.csv')
out='/home/user/work2/oa2'; os.makedirs(out,exist_ok=True)
done=set(f.split('.pdf')[0] for f in os.listdir(out) if f.endswith('.pdf'))
UA="Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120 Safari/537.36"
def get(url,dest):
    r=subprocess.run(['curl','-sL','-m','45','-A',UA,'-o',dest,'-w','%{http_code}|%{url_effective}',url],capture_output=True,text=True)
    return r.stdout
log=[]
for art,g in d.groupby('article'):
    if art in done: log.append((art,'cached','')); continue
    ok=False; note=''
    for url in g.url:
        tmp=f'/tmp/dl_{art}'
        st=get(url,tmp)
        if os.path.exists(tmp) and open(tmp,'rb').read(5)==b'%PDF-':
            os.rename(tmp,f'{out}/{art}.pdf'); ok=True; note=url; break
        # landing page: look for pdf links
        try: html=open(tmp,'rb').read().decode('utf8','ignore')
        except: html=''
        base=st.split('|')[-1] or url
        links=re.findall(r'href=["\']([^"\']+)["\']',html)+re.findall(r'citation_pdf_url" content="([^"]+)"',html)
        cands=[l for l in links if re.search(r'\.pdf|bitstream|download|retrieve|viewcontent|/files/',l,re.I)]
        for l in cands[:6]:
            full=u.urljoin(base,l.replace('&amp;','&'))
            st2=get(full,tmp)
            if os.path.exists(tmp) and open(tmp,'rb').read(5)==b'%PDF-':
                os.rename(tmp,f'{out}/{art}.pdf'); ok=True; note=full; break
        if ok: break
        note=f'{st} ({len(html)}b)'
    log.append((art,'pdf' if ok else 'fail',note))
    print(art,'pdf' if ok else 'FAIL',note[:120],flush=True)
pd.DataFrame(log,columns=['article','status','note']).to_csv('/home/user/work2/oa2_log.csv',index=False)
