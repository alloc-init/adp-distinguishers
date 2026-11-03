"""Portable support-matching witnesses and independent direct verification.

The gzip payload is one UTF-8 JSON header line, then little-endian signed
32-bit matching indices, then little-endian unsigned 32-bit Hall indices.
Vertices always follow itertools.combinations(range(n), (n-3)//2).
No matching search is used by verify_certificate.
"""
from array import array
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import gzip
import json
import sys
import time


def _bytes(values, kind):
    a=array(kind,values)
    assert a.itemsize==4
    if sys.byteorder!='little':a.byteswap()
    return a.tobytes()


def write_certificate(path,n,triples,matching,hall_left=None):
    path=Path(path)
    hall=sorted(hall_left) if hall_left is not None else []
    N=comb(n,(n-3)//2)
    assert len(matching)==N
    header=dict(format='adp-support-matching-v1',n=n,a=(n-3)//2,vertices=N,
                vertex_order='itertools.combinations(range(n),a)',
                triples=[list(t) for t in triples],
                matching_entries=N,hall_entries=len(hall),
                matching_rank=sum(v>=0 for v in matching))
    raw=(json.dumps(header,sort_keys=True,separators=(',',':')).encode()+b'\n'
         +_bytes(matching,'i')+_bytes(hall,'I'))
    packed=gzip.compress(raw,mtime=0)
    path.write_bytes(packed)
    return dict(file=path.name,payload_sha256=sha256(raw).hexdigest(),
                compressed_sha256=sha256(packed).hexdigest(),
                matching_rank=header['matching_rank'],hall_source_dimension=len(hall),
                raw_bytes=len(raw),compressed_bytes=len(packed))


def read_certificate(path):
    packed=Path(path).read_bytes();raw=gzip.decompress(packed)
    line,data=raw.split(b'\n',1);header=json.loads(line)
    assert header['format']=='adp-support-matching-v1'
    N,H=header['matching_entries'],header['hall_entries']
    assert len(data)==4*(N+H)
    pu=array('i');pu.frombytes(data[:4*N])
    hall=array('I');hall.frombytes(data[4*N:])
    if sys.byteorder!='little':pu.byteswap();hall.byteswap()
    return header,pu,hall,dict(payload_sha256=sha256(raw).hexdigest(),
                             compressed_sha256=sha256(packed).hexdigest())


def verify_certificate(path,expected_n,expected_triples,expected_metadata=None):
    started=time.perf_counter()
    h,pu,hall,digests=read_certificate(path)
    n,a=h['n'],h['a'];N=comb(n,a)
    assert n==expected_n and a==(n-3)//2
    assert h['vertex_order']=='itertools.combinations(range(n),a)'
    assert h['vertices']==N==len(pu)
    assert h['triples']==[list(t) for t in expected_triples]
    if expected_metadata is not None:
        for k,v in digests.items():assert expected_metadata[k]==v
    vertices=[sum(1<<i for i in I) for I in combinations(range(n),a)]
    full=(1<<n)-1
    allowed={sum(1<<i for i in t) for t in expected_triples}
    seen=bytearray(N);count=0
    for u,v in enumerate(pu):
        assert -1<=v<N
        if v<0:continue
        assert not seen[v];seen[v]=1;count+=1
        left,right=vertices[u],vertices[v]
        assert not left&right
        assert (full^(left|right)) in allowed
    assert count==h['matching_rank']
    result=dict(n=n,size=N,verified_matching_rank=count,
                matching_edges_and_injection_verified=True,**digests)
    if hall:
        assert list(hall)==sorted(set(hall))
        assert all(u<N for u in hall)
        index={v:i for i,v in enumerate(vertices)}
        neighbors=bytearray(N)
        for u in hall:
            mask=vertices[u]
            for e in allowed:
                if not mask&e:neighbors[index[full^mask^e]]=1
        image=sum(neighbors)
        assert len(hall)-image==N-count>0
        result.update(hall_source_dimension=len(hall),hall_image_dimension=image,
                      hall_deficiency=len(hall)-image,exact_rank_certified=True)
    else:
        assert count==N
        result.update(hall_source_dimension=0,hall_image_dimension=0,
                      hall_deficiency=0,exact_rank_certified=True)
    result['seconds']=time.perf_counter()-started
    return result
