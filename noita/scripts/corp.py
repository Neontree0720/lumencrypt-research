import re, csv, glob, html, io
out={}
out['fi_kalevala']=open('corpora/src/kalevalagpt/kalevala.txt',encoding='utf-8').read()
t=''
for f in sorted(glob.glob('corpora/src/kal_en/src/epub/text/chapter-*.xhtml')):
    s=open(f,encoding='utf-8').read(); s=re.sub(r'<[^>]+>',' ',s); t+=html.unescape(s)+'\n'
out['en_kalevala']=t
en=[]
for f in ['corpora/src/Noita-UA/Translation Files/translation_org.csv','corpora/src/Noita-UA/translation.csv']:
    r=csv.reader(io.open(f,encoding='utf-8'))
    hdr=next(r); i=hdr.index('en') if 'en' in hdr else 2
    for row in r:
        if len(row)>i: en.append(row[i].replace('\\n',' '))
out['en_noita']='\n'.join(dict.fromkeys(en))
import os, sys
_lic=['/usr/share/common-licenses/GPL-3','/usr/share/common-licenses/Apache-2.0']
if not all(os.path.exists(f) for f in _lic):          # Windows fallback: Python's own LICENSE text (English legal prose)
    _lic=[os.path.join(sys.base_prefix,'LICENSE.txt')]+glob.glob('corpora/src/*/LICENSE*')
out['en_license']=''.join(open(f,encoding='utf-8',errors='ignore').read() for f in _lic if os.path.isfile(f))
for k,v in out.items():
    open(f'corpora/{k}.txt','w',encoding='utf-8').write(v); print(k,len(v))
