import re,struct,numpy as np
def read(path):
    raw=open(path,'rb').read(); n=int(re.search(rb"NumberOfPoints='(\d+)'",raw).group(1))
    s=raw.find(b"_",raw.find(b"<AppendedData encoding='raw'>"))+1; d={}
    for m in re.finditer(rb"<DataArray([^>]*)>",raw):
        a=dict(re.findall(rb"(\w+)='([^']*)'",m.group(1)))
        if a.get(b'type')!=b'Float32' or b'offset' not in a: continue
        c=int(a.get(b'NumberOfComponents',b'1')); b=s+int(a[b'offset']); nb=struct.unpack('<I',raw[b:b+4])[0]
        v=np.frombuffer(raw[b+4:b+4+nb],'<f4')
        if v.size==n*c: d[a.get(b'Name',b'pos').decode()]=v.reshape(n,c).squeeze()
    return d
