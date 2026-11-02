"""Generate once, then independently verify the two n=23 graph witnesses."""
from pathlib import Path
import argparse
from itertools import combinations
import json
from coherent_matching_search import matching
from local_triple_matching import local_triples,one as local_one
from cyclic_family import triples
from matching_certificates import verify_certificate
HERE=Path(__file__).resolve().parent


def independently_defined_triples(n,cyclic):
    candidates=list(combinations(range(n),3))
    if cyclic:
        return [I for I in candidates if any(max((v-start)%n for v in I)<4
                                            for start in range(n))]
    best={}
    for I in candidates:
        total=sum(I);weight=sum(v*v for v in I)
        if total not in best or weight<best[total][0]:best[total]=(weight,I,1)
        elif weight==best[total][0]:best[total]=(weight,I,best[total][2]+1)
    assert all(t[2]==1 for t in best.values())
    return [best[total][1] for total in sorted(best)]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--generate',action='store_true')
    args=ap.parse_args();n=23
    local_path=HERE/'local_n23_matching.bin.gz'
    cyclic_path=HERE/'cyclic_n23_matching.bin.gz'
    if args.generate:
        print('Generating local interval witness...',flush=True)
        local=local_one(n,local_path)
        path=HERE/'local_triple_matching.json';rows=json.loads(path.read_text())
        rows=[local if r['n']==n else r for r in rows]
        path.write_text(json.dumps(rows,indent=2)+'\n')
        print(json.dumps({k:v for k,v in local.items() if k!='hall_witness'}),flush=True)
        print('Generating cyclic witness...',flush=True)
        cyclic=matching(n,triples(n),certificate=True,artifact_path=cyclic_path)
        path=HERE/'cyclic_family.json';data=json.loads(path.read_text())
        for r in data['rows']:
            if r['n']==n:
                assert r['rank']==cyclic['rank']
                assert r['matching_sha256']==cyclic['matching_sha256']
                r['portable_certificate']=cyclic['portable_certificate']
        path.write_text(json.dumps(data,indent=2)+'\n')
        print(json.dumps(cyclic),flush=True)
        manifest=dict(n=n,local=local['portable_certificate'],cyclic=cyclic['portable_certificate'])
        (HERE/'portable_certificate_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    manifest=json.loads((HERE/'portable_certificate_manifest.json').read_text())
    assert manifest['n']==n
    results=[verify_certificate(local_path,n,independently_defined_triples(n,False),manifest['local']),
             verify_certificate(cyclic_path,n,independently_defined_triples(n,True),manifest['cyclic'])]
    for result in results:print(json.dumps(result),flush=True)
    (HERE/'portable_certificate_verification.json').write_text(json.dumps(results,indent=2)+'\n')

if __name__=='__main__':main()
