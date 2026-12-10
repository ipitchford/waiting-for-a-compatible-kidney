"""A unit is one graph and one order/donor draw. No assumption of independence."""
import csv,collections,itertools,math
if not __debug__:raise RuntimeError("Enable assertions")
C=collections.Counter
def rows(name):
    with open(name,newline='') as f:yield from csv.DictReader(f)
files=list(rows('instances.csv'))
assert len(files)==4480 and all(int(r['id'])==i for i,r in enumerate(files))
gen=[r['source'].split('/')[0] for r in files]
assert len(set(gen))==7 and set(C(gen).values())=={640}
def save(name,head,body):
    with open(name,'w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head)
        for line in body:w.writerow([format(n,'.10f') if isinstance(n,float) else n for n in line])
def inventory(g):
    a=[r for j,r in enumerate(files) if g=='all' or g==gen[j]]
    sizes=[int(r['patients']) for r in a]
    return [g,len(a),min(sizes),max(sizes)]+[sum(int(r[k]) for r in a) for k in tuple(a[0])[3:]]
save('inventory.csv',['family','files','min','max']+list(files[0])[3:],(inventory(g) for g in ['all']+sorted(set(gen))))
cohorts=('all','hard','equal')
variants=('main','cut90','cut99','one_donor','control')
modes=('oldest','uniform','recent')
metrics=('fraction','matched_mean','accrued','outstanding','excess','second','late')
agg=collections.defaultdict(lambda:[0]*18)
signs=collections.defaultdict(C)
def sign(i):return (i>0)-(i<0)
import runs_io
reader=runs_io.reader();head=next(reader)
for i,g in enumerate(gen):
    for v,name in enumerate(variants):
        for rep in range(8 if v==0 else 1):
            abc=[list(map(int,next(reader))) for _ in modes]
            assert all(a[:4]==[i,rep,v,m] and len(a)==25 for m,a in enumerate(abc))
            N=abc[0][4]
            assert N==int(files[i]['patients'])-(int(files[i]['multiple']) if v==3 else 0)
            groups=['all',g]+(['rep'+str(rep)] if v==0 else [])
            for c,cohort in enumerate(cohorts):
                obs=[a[4+7*c:11+7*c] for a in abc]
                num=obs[0][0]
                assert c!=2 or num==N-N//2
                if v in [0,4] and c==1:assert num==int(files[i]['high95'])
                for mode,(n,m,s,u,e,z,l) in zip(modes,obs):
                    assert n==num and 0<=m<=n<=N and 0<=s<=m*N and 0<=u<=(n-m)*N
                    assert 0<=e<=4*(s+u) and (s+u)**2<=n*z and 0<=l<=n
                    if n==0:continue
                    raw=[m,s/N,(s+u)/N,u/N,e/(4*N),z/N**2,l]
                    val=[t/(m if j==1 else n) if m or j!=1 else 0 for j,t in enumerate(raw)]
                    for k in groups:
                        a=agg[name,k,cohort,mode]
                        a[0]+=1;a[1]+=m>0;a[2]+=n;a[3]+=m
                        for j,t in enumerate(val):a[4+j]+=t;a[11+j]+=raw[j]
                for j in (1,2):
                    (n,m,s,u,e,z,l),(_,M,S,U,E,Z,L)=obs[0],obs[j]
                    # m*(s/m - S/M) = (s+u-S-U) - (u-U) - (m-M)*S/M
                    assert s*M-S*m==M*((s+u-S-U)-(u-U))-(m-M)*S
                    if v==4 and c!=2:
                        assert m==M and s+u==S+U and u<=U and s>=S and e<=E and z<=Z
                        assert obs[1][3]<=obs[2][3] and obs[1][4]<=obs[2][4] and obs[1][5]<=obs[2][5]
                    for k in groups:
                        h=signs[name,k,cohort,modes[j]]
                        h['streams']+=1
                        if not n: h['empty']+=1;continue
                        h['matches_down' if m<M else 'matches_up' if m>M else 'matches_same']+=1
                        h['excess_down' if e<E else 'excess_up' if e>E else 'excess_same']+=1
                        if not m*M:h['undefined']+=1;continue
                        h['defined']+=1
                        x=sign(s*M-S*m);y=sign(e-E)
                        h['mean'+'-0+'[x+1]+'_excess'+'-0+'[y+1]]+=1
                        if m==M:
                            h['defined_same_count']+=1
                            h['opposed_same_count']+=x>0 and y<0
                        if m>=M:h['opposed_no_fewer']+=x>0 and y<0
assert next(reader,None)==None
def avgs():
    for key,a in sorted(agg.items()):
        for label,offset,den,dm in [('stream',4,a[0],a[1]),('entrant',11,a[2],a[3])]:
            yield list(key)+[label]+a[:4]+[a[offset+j]/(dm if j==1 else den) if dm or j!=1 else '' for j in range(7)]
save('means.csv',['variant','family','cohort','mode','weight','nonempty','has_match','entrants','matched']+list(metrics),avgs())
hh='streams empty matches_down matches_same matches_up excess_down excess_same excess_up undefined defined defined_same_count opposed_same_count opposed_no_fewer'.split()
hh+=['mean'+k+'_excess'+m for k in '-0+' for m in '-0+']
for h in signs.values():
    assert h['defined']==sum(h[k] for k in hh[-9:])
    assert h['defined']+h['empty']+h['undefined']==h['streams']
save('signs.csv',['variant','family','cohort','comparator']+hh,(list(k)+[h[j] for j in hh] for k,h in sorted(signs.items())))
print('Verified all 53,760 triplets, including 4,480 controls.')

