import re,sys
def parse(lines, nvars, skip_desc=True):
    """lines: list of row strings each starting with index. returns dict idx->list of (value, stars) for lower triangle."""
    out={}
    for L in lines:
        m=re.match(r'\s*(\d+)\s+(.*)',L); i=int(m.group(1)); rest=m.group(2)
        rest=re.sub(r'(?<=[\s-])\.\s+(\d)',r'.\1',rest)  # ". 40" -> ".40"
        toks=re.findall(r'(-?\d*\.\d+|-?\d+)(\**)|(?<!\w)(-)(?!\d)',rest)
        vals=[]
        for t in toks:
            if t[2]=='-': vals.append(('-',''))
            else: vals.append((t[0],t[1]))
        out[i]=vals
    return out
