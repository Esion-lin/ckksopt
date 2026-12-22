"""Store/cross-check the signed public coefficient tables, no evaluation keys."""
from array import array
from pathlib import Path
from hashlib import sha256
import json,sys
assert sys.byteorder=='little' and array('q').itemsize==8
it=Path('iterations')
dest=Path('public')
candidates=[it/'33',it/'34']+[it/'35'/('s'+str(2048*h)) for h in range(1,7)]
def pack():
    dest.mkdir(exist_ok=True)
    meta={}
    for f in ('R0','R1','W0','W1'):
        name=f+'.bin'
        data=(it/'34'/name).read_bytes()
        (dest/name).write_bytes(data)
        meta[name]=sha256(data).hexdigest()
    a=array('q',(dest/'W1.bin').read_bytes())
    for h,q in enumerate(candidates):
        data=(q/'W1.bin').read_bytes()
        meta[str(q)]=sha256(data).hexdigest()
        assert meta[str(q)] in (q/'cert.log').read_text()
        for key in ('W0','R0','R1'):
            assert meta[key+'.bin'] in (q/'cert.log').read_text()
        if h!=1:
            b=array('q',data)
            diff=array('b',(t-s for s,t in zip(a,b)))
            (dest/f'variant-{h}.diff').write_bytes(diff.tobytes())
    (dest/'hash.json').write_text(json.dumps(meta,indent=2)+'\n')
def getfile(path,tag,l):
    name=f'{tag}{l}.bin'
    if not (dest/'hash.json').is_file():return (path/name).read_bytes()
    meta=json.loads((dest/'hash.json').read_text())
    data=(dest/name).read_bytes()
    assert sha256(data).hexdigest()==meta[name]
    if name=="W1.bin":
        h=candidates.index(path)
        if h!=1:
            a=array('q',data)
            v=array('b',(dest/f'variant-{h}.diff').read_bytes())
            assert len(a)==len(v)
            data=array('q',(i+j for i,j in zip(a,v))).tobytes()
        assert sha256(data).hexdigest()==meta[str(path)]
    return data
if __name__=='__main__':
    pack()
    for path in candidates:
        assert getfile(path,'W',1)==(path/'W1.bin').read_bytes()
    print("8 public coefficient tables restored and checked")
