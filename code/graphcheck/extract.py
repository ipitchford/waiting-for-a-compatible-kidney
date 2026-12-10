"""Convert the original Glasgow archive into the minimum inputs for the replay."""
from pathlib import Path
import hashlib, math, collections, json, zipfile, csv, sys, gzip, struct
H="1dfcd9280c37ce830686220cd4200484a79c66ae402cbaa99a6cc385592773e0"
def main(archive,out):
    if hashlib.sha256(Path(archive).read_bytes()).hexdigest()!=H: raise ValueError('Unexpected source archive')
    out.mkdir(exist_ok=True,parents=True)
    with zipfile.ZipFile(archive) as z, (out/'instances.csv').open('w',newline='') as t,(out/'graphs.gz').open('wb') as raw,gzip.GzipFile(fileobj=raw,mode='wb',mtime=0,compresslevel=4) as b:
        w=csv.writer(t,lineterminator='\n')
        w.writerow('id,source,sha256,patients,donors,altruists,multiple,paired_donors,no_match_list,listed_edges,own_removed,repeat_edges,retained_edges,zero_indegree,high95'.split(','))
        files=sorted(f for f in z.namelist() if f.endswith('.json') and not f.endswith('config.json'))
        assert len(files)==4480 and len(set(files))==len(files)
        for i,f in enumerate(files):
            data=z.read(f)
            d=json.loads(data)
            pp=d['recipients']
            n=len(pp)
            keys=sorted(map(int,pp))
            ix={k:j for j,k in enumerate(keys)}
            c=[pp[str(k)]['cPRA'] for k in keys]
            assert len(ix)==n and all(isinstance(p,(float,int)) and 0<=p<=1 for p in c)
            donors=[[] for _ in keys]
            alt=miss=listed=own=dupe=used=seen=0
            for key,row in sorted(d['data'].items(),key=lambda kv:int(kv[0])):
                src=row.get('sources',[])
                if not src:
                    assert row.get('altruistic')
                    alt+=1
                    continue
                assert len(src)==1 and not row.get('altruistic')
                j=ix[src[0]]
                mask=0
                miss+='matches' not in row
                for edge in row.get('matches',[]):
                    k=ix[edge['recipient']]
                    listed+=1
                    if k==j: own+=1;continue
                    if mask>>k&1:dupe+=1;continue
                    mask|=1<<k
                    used+=1
                donors[j].append(mask)
                seen|=mask
            assert all(1<=len(s)<=255 for s in donors) and 2<n<=65535
            P=sum(map(len,donors))
            assert P+alt==len(d['data']) and used+own+dupe==listed
            w.writerow([i,f,hashlib.sha256(data).hexdigest(),n,P+alt,alt,sum(len(s)>1 for s in donors),P,miss,listed,own,dupe,used,n-seen.bit_count(),sum(p>=.95 for p in c)])
            b.write(struct.pack('<H',n))
            for p,dd in zip(c,donors):
                b.write(struct.pack('<BB',sum(p>=u for u in [.90,.95,.99]),len(dd)))
                for mask in dd:b.write(mask.to_bytes((n+7)//8,'little'))
            if i%500==0:print(i,f,flush=True)
if __name__=='__main__':
    if not __debug__: raise ValueError('Keep assertions enabled')
    main(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)>2 else Path('.'))
