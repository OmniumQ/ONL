import sympy as s, csv, pathlib
out=pathlib.Path(__file__).parent
r=s.symbols('r'); rows=[]
def p(f): return s.Poly(f,r,domain=s.QQ)
for row in csv.DictReader(open(out/'certificates.csv')):
    m,kind=int(row['m']),int(row['kind']); e=s.Rational(row['epsilon'])
    F=s.expand(-s.prod(r*r-i*i for i in range(1,m+1))/10**(m-1)); E=e*(r if kind==1 else r+r*r)
    polys=[p(F-E),p(F+E)]; counts=[q.count_roots(0,s.oo) for q in polys]; bands=[]
    if counts==[m,m]:
        for i in range(1,m+1):
            for w in map(s.Rational,['1/20','1/10','3/20','1/5','1/4','3/10','7/20','2/5','9/20']):
                a,b=i-w,i+w; fa,fb=F.subs(r,a),F.subs(r,b)
                if fa*fb>=0 or abs(fa)<=E.subs(r,a) or abs(fb)<=E.subs(r,b): continue
                if any(q.count_roots(a,b)!=1 for q in polys):continue
                sg=s.sign(fb-fa); d=p(sg*s.diff(F,r)-s.diff(E,r))
                if d.eval(a)>0 and d.eval(b)>0 and d.count_roots(a,b)==0:
                    bands.append((a,b));break
            else:break
    success=len(bands)==m
    rows.append(dict(m=m,degree=2*m+1,kind=kind,epsilon=str(e),fixed=row['certified'],adaptive=success,cycles=m if success else '',positive_envelope_roots=str(counts),bands=';'.join(f'[{a},{b}]' for a,b in bands)))
with open(out/'adaptive.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('adaptive',sum(x['adaptive'] for x in rows),'of',len(rows),'certified cycle instances',sum(x['m'] for x in rows if x['adaptive']))
for x in rows:
    if x['fixed']=='False':print(x)
