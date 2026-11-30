from PIL import Image; import numpy as np, sys
from scipy import ndimage
from collections import Counter
def extract(path):
    im=np.array(Image.open(path).convert('L')); b=im<128
    lab,n=ndimage.label(b,structure=np.ones((3,3)))
    boxes=[s for s in ndimage.find_objects(lab) if s[0].stop-s[0].start==7 and s[1].stop-s[1].start==11]
    # template outline = pixels set in ALL eyes
    stack=np.array([b[s] for s in boxes])
    tmpl=stack.all(0)
    res=[]
    for s in boxes:
        pup=b[s]&~tmpl
        res.append((s[0].start,s[1].start,pup))
    return tmpl,res
if __name__=='__main__':
    tmpl,res=extract(sys.argv[1])
    print('\n'.join(''.join('#' if x else '.' for x in r) for r in tmpl))
    c=Counter(r[2].tobytes() for r in res)
    for k,v in c.most_common():
        a=np.frombuffer(k,dtype=bool).reshape(7,11); print(v)
        print('\n'.join(''.join('#' if x else '.' for x in r) for r in a))
