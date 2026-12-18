"""13 reproducible table families; finite illustrative model states, not canonical laws."""
import csv, json, math, itertools, re
from pathlib import Path
import sympy as s
P=Path(__file__).parent
e=s.Symbol('eps',positive=True)
x=s.Symbol('x',positive=True)
M={'Klasik':s.Integer(0),'ONL':e,'OMNL':2*e,'OONL':-e,'ONNL+':e**2}
tables={}
notes={}
checks=0
def fmt(z):
    return re.sub(r'\bnan\b','NaN',re.sub(r'\boo\b','∞',str(z).replace('**','^').replace('eps','ε').replace('zoo','karmaşık sonsuzluk')))
def define(key,title,note,rows):
    tables[key]=(title,rows)
    notes[key]=note
def calc(rows,fn):
    return [[label]+[fmt(fn(m,h,*args)) for m,h in M.items()] for label,*args in rows]
def proj(f):
    if f is None:return 'FORMAL'
    return s.limit(f,e,0,dir='+')
def sign_near(f):
    f=s.cancel(f)
    if f==0:return 0
    return int(s.sign(f.as_leading_term(e).as_coeff_Mul()[0]))
def real_root(a,n):
    if n%2==0 and sign_near(a)<0:return 'reel tanımsız; karmaşık dal ayrı'
    return (-1 if sign_near(a)<0 else 1)*(-a if sign_near(a)<0 else a)**s.Rational(1,n)
def log_real(a,base=None):
    if sign_near(a)<=0:return 'reel tanımsız'
    return s.log(a) if base is None else s.log(a,base)
define('01_us','Üs alma','a+h taşıyıcısı; üs burada sabit klasik tamsayıdır; 0^0 için ayrı matematiksel politika gerekir.',
 calc([('2^2',2,2),('2^3',2,3),('0^2',0,2),('0^3',0,3),('1^(-1)',1,-1),('0^(-1)',0,-1),('0^0',0,0)],
 lambda m,h,a,n:'belirsiz (matematiksel politika)' if a+h==0 and n==0 else ('tanımsız' if a+h==0 and n<0 else s.expand((a+h)**n))))
define('02_kok','Kök alma','Pozitif ε ve yeterince küçük ε (<1/2); reel kök ve ayrıca açıkça seçilen karmaşık ana kök.',
 calc([('sqrt(0)',0,2),('sqrt(1)',1,2),('sqrt(4)',4,2),('cbrt(0)',0,3),('cbrt(8)',8,3),('sqrt(-1)',-1,2),('sqrt(0), karmaşık ana dal',0,'C'),('sqrt(-1), karmaşık ana dal',-1,'C')],lambda m,h,a,n: (s.I*s.sqrt(-(a+h)) if sign_near(a+h)<0 else s.sqrt(a+h)) if n=='C' else real_root(a+h,n)))
define('03_log','Logaritma','Reel doğal log veya taban 2/10; ek olarak karmaşık ana değer Arg∈(-π,π] seçilir. Log(0) tanımsızdır; klasik limit satırı sağdan lim ln(t), t→0+ anlamına gelir.',
 calc([('ln(0)',0,None),('ln(1)',1,None),('ln(2)',2,None),('log2(8)',8,2),('log10(100)',100,10),('ln(-1)',-1,None),('Log(0), karmaşık ana değer',0,'C'),('Log(-1), karmaşık ana değer',-1,'C'),('lim ln(S(0))',0,'L')],lambda m,h,a,b: ('tanımsız' if a+h==0 else s.log(-(a+h))+s.I*s.pi if sign_near(a+h)<0 else s.log(a+h)) if b=='C' else ('reel tanımsız' if sign_near(h)<0 else -s.oo) if b=='L' else log_real(a+h,b)))
# Local Euclidean remainder for positive divisor; epsilon sufficiently small.
def rem(a,b):
    if sign_near(b)<=0:return 'pozitif bölen gerekli'
    r=s.cancel(a/b);lim=proj(r)
    if lim in (s.oo,-s.oo):return 'floor ifadesi gerekli: '+str(a-b*s.floor(r))
    k=int(s.floor(lim))
    if lim.is_integer and sign_near(r-lim)<0:k-=1
    z=s.expand(a-b*k)
    assert sign_near(z)>=0 and sign_near(b-z)>0
    return z
define('04_mod','Modüler aritmetik','Klasik tamsayı mod ve aday yerel reel kalan: a-b floor(a/b), b>0. a=n+h, b=m+h; son satır ortak kaynak ölçeği belirlenmiş özel işlem.',
 calc([('5 mod 2',5,2),('7 mod 3',7,3),('4 mod 2',4,2),('-3 mod 2',-3,2),('0 mod 2',0,2),('5h mod 2h','h','h')],lambda m,h,a,b: rem(5*h,2*h) if a=='h' else rem(a+h,b+h)))
# Source equality and visible equality; source labels remain distinct for model contexts.
def eq(a,b):return ('eşit' if s.cancel(a-b)==0 else 'farklı')+' / '+('eşit' if proj(a)==proj(b) else 'farklı')
define('05_esitlik','Eşitlik ve eşdeğerlik','Hücreler: tam ifade eşitliği / sayısal limit eşitliği. Farklı bağlam kimliklerinin eşitliği ayrıca eşleme gerektirir.',
 calc([('S(0) vs -S(0)',0,0,'opposite'),('S(1) vs 1',1,1,'plain'),('S(1) vs S(1)',1,1,'same'),('S(1) vs S(2)',1,2,'same'),('S(1)+S(0) vs S(1)',1,1,'double')],lambda m,h,a,b,k:eq(a+h, {'opposite':-h,'plain':s.Integer(b),'same':b+h,'double':b+2*h}[k]) if k!='double' else eq(a+2*h,b+h)))
def ordering(a,b):
    d=sign_near(a-b);return {1:'>',0:'=',-1:'<'}[d]
define('06_siralama','Karşılaştırma ve sıralama','Reel kaynak germleri için yeterince küçük pozitif ε altında sıralama; geometrik, kısmi ve koşullu sıralama bundan ayrı politika gerektirir.',
 calc([('S(0) ? 0',0,0,'plain'),('S(1) ? 1',1,1,'plain'),('S(1) ? S(2)',1,2,'same'),('S(0) ? -S(0)',0,0,'opposite'),('S(2)+S(0) ? S(2)',2,2,'double')],lambda m,h,a,b,k:ordering(a+h,s.Integer(b) if k=='plain' else b+h if k=='same' else -h) if k!='double' else ordering(a+2*h,b+h)))
def infop(m,h,case):
    # J=1/h, classic extended IEEE positive infinity.
    if m=='Klasik':return {'add':'+∞','mul':'-∞','zero':'NaN','sqzero':'NaN','ratio':'NaN','diff':'NaN','inv':'0'}[case]
    I=1/h
    return {'add':I+7,'mul':-2*I,'zero':I*h,'sqzero':I*h*h,'ratio':I/I,'diff':s.cancel((I+7)-I),'inv':s.cancel(1/I)}[case]
define('07_sonsuz','Sonsuzluk işlemleri','I=1/h; OONL örneğinde I negatif sonsuzluğa yönelir. Klasik sütun IEEE +∞ ve 0 değerleriyle; kaynak sütunları işlem öncesi ifadelerle hesaplanır.',
calc([('I+7','add'),('I*(-2)','mul'),('I*h (klasik h=0)','zero'),('I*h^2','sqzero'),('I/I','ratio'),('(I+7)-I','diff'),('1/I','inv')],infop))
# Typed propagation policy. NULL is absent, not an IEEE type. NaN raw cannot be magically recovered.
def special(m,h,case):
    if m=='Klasik':return {'nulladd':'NULL: IEEE kapsamı dışı','nanadd':'NaN','zerozero':'NaN','nanrecover':'NaN: ifade yok','stored':'NaN (önce izdüşüm)','nullknown':'dış bağlam gerekir'}[case]
    return {'nulladd':'ABSENT (eksik veri)','nanadd':'INVALID (ifade yok)','zerozero':'FORMAL (kaynak koşulu yok)','nanrecover':'INVALID: kaynak izi yok','stored':fmt(s.cancel(h/h))+' (saklanan kaynak ifadesi)','nullknown':'PRESENT: '+fmt(7+h)+' (dış kanıtla)'}[case]
define('08_null_nan','NULL ve NaN kaynak durumları','Önerilen tipli geçiş politikası; NULL ve NaN özdeş değildir. Dış kanıt veya saklanan kaynak olmadan geri kazanım yapılmaz.',
calc([('NULL+7','nulladd'),('NaN+7','nanadd'),('tam 0/0 (bağlam yok)','zerozero'),('yalnız ham NaN geri kazanımı','nanrecover'),('iz saklanmış h/h','stored'),('NULL için doğrulanmış S(7) geldi','nullknown')],special))
# Belnap-Dunn pair; positive/negative evidence separate from source direction.
def op_logic(a,b,op):
    p,n=a;q,r=b
    return {'AND':lambda:(p&q,n|r),'OR':lambda:(p|q,n&r),'J':lambda:((1-p)|q,r&(1-n)),'NOT':lambda:(n,p)}[op]()
labels={(0,0):'B: kanıt yok',(1,0):'D: destek',(0,1):'Y: itiraz',(1,1):'Ç: ikisi'}
def ev(m,h):
    # toy independent admissibility rules: positive if nonzero lift; negative if negative or exponent > 1.
    if h==0:return (0,0)
    return (1,int(bool(sign_near(h)<0 or h.as_leading_term(e).as_powers_dict().get(e,0)>1)))
def logic(m,h,op,b):
    return labels[op_logic(ev(m,h),b,op)]
logic_rows=calc([('A: kaynak kabulü','AND',(1,0)),('NOT A','NOT',(0,0)),('A AND Ç','AND',(1,1)),('A OR Y','OR',(0,1)),('A J D','J',(1,0)),('A J Y','J',(0,1))],logic)
# Classical column: no four-valued semantics implied; use Boolean comparable operations for defined propositions, no evidence is not False.
for r,v in zip(logic_rows,['Yanlış','Doğru','Ç: Boolean karşılığı yok','Yanlış','Doğru','Doğru']):r[1]=v
define('09_mantik','Mantıksal operatörler','R04 tipi iki bağımsız kanıt: destek=nonzero source lift, itiraz=negative lift or order>1 (örnek seçim politikası). J arşivdeki residüel gerektirme, klasik maddi gerektirme yalnız Boolean altbölgede. Klasik sütunda A=(sıfır dışı kaynak kaldırımı var) önermesi yanlış, D/Y Boolean doğru/yanlış; Ç için Boolean karşılık yok.',logic_rows)
truth=[]
for a,b in itertools.product(labels,repeat=2):
    truth.append([labels[a],labels[b],labels[op_logic(a,b,'AND')],labels[op_logic(a,b,'OR')],labels[op_logic(a,b,'J')]])
with (P/'09b_mantik_tam_dogruluk.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['A','B','AND','OR','J']);w.writerows(truth)
def setstr(A):return '{'+', '.join(fmt(i) for i in sorted(A,key=str))+'}' if A else '∅'
def setop(m,h,op):
    A={h,1+h};B={-h,1+h}
    if op=='union':return setstr(A|B)
    if op=='intersection':return setstr(A&B)
    if op=='difference':return setstr(A-B)
    if op=='symdiff':return setstr(A^B)
    if op=='visible_intersection':return setstr({proj(a) for a in A}&{proj(b) for b in B})
    if op=='cardinality':return len(A)
    if op=='power':return 2**len(A)
    if op=='product':return len(A)*len(B)
    if op=='complement':return setstr((A|B)-A)
    raise ValueError(op)
define('10_kumeler','Kümeler teorisi','Sabit bağlamda arşiv SET kuralları. A={h,1+h}, B={-h,1+h}; evren U=A∪B; izdüşümde ±0 aynı görünür değerdir.',
calc([('A ∪ B','union'),('A ∩ B','intersection'),('A \\ B','difference'),('A △ B','symdiff'),('U \\ A','complement'),('π(A) ∩ π(B)','visible_intersection'),('|A|','cardinality'),('|P(A)|','power'),('|A×B|','product')],setop))
def calc_diff(m,h,case):
    f=(x+h)**2
    if case=='d':return s.diff(f,x)
    if case=='dd':return s.diff(f,x,2)
    if case=='int':return str(s.integrate(s.expand(f),x))+' + C'
    if case=='defint':return s.integrate(f,(x,0,1))
    if case=='dyn':
        hd=h.subs(e,x);return s.expand(s.diff((x+hd)**2,x))
    if case=='dynd':return s.integrate(s.expand((x+h.subs(e,x))**2),(x,0,1))
define('11_turev_integral','Türev ve integral','İlk 4 satırda h sabit kaynak parametresi; son iki satırda ε=x ile kaynak değişimine zincir kuralı katılır. Polinomlar dinamik örnekte [0,1] aralığına uzatılır; yerel işaret sıralaması bu uzatmadan türetilmez. Standart sembolik analizle aday hesap.',
calc([('d(S(x)^2)/dx','d'),('d²(S(x)^2)/dx²','dd'),('∫ S(x)^2 dx','int'),('∫[0,1] S(x)^2 dx','defint'),('dinamik h(x): d(S(x)^2)/dx','dyn'),('dinamik h(x): ∫[0,1] S(x)^2 dx','dynd')],calc_diff))
# Representative geometry vectors; model dimensionalities are illustrative only.
V={'Klasik':(1,), 'ONL':(1,), 'OMNL':(0,1), 'OONL':(1,1,1), 'ONNL+':(1,1,1,1)}
def vstr(v):return '('+', '.join(fmt(x) for x in v)+')'
def geo(m,h,op):
    v=s.Matrix([s.Integer(i) for i in V[m]])
    if op=='dir':return vstr(v)
    if op=='scale':return vstr(2*v)
    if op=='reflect':return vstr(-v)
    if op=='norm':return s.sqrt(v.dot(v))
    if op=='rotate':
        if len(v)<2:return '1B: düzlem dönüşü tanımsız'
        return vstr(s.Matrix([-v[1],v[0],*list(v)[2:]]))
    if op=='local':return vstr(h*v)
    if op=='share':return s.Rational(sum(z*z for z in v[:2]),v.dot(v))
define('12_geometri','Geometrik dönüşümler','Örnek yön vektörleri: klasik/ONL 1B, OMNL üst 2B, OONL örnek 3B, ONNL+ örnek 4B; bunlar genel boyut tanımı değildir. Dönüşler standart Öklidyen adaydır.',
calc([('yön v','dir'),('ölçek 2v','scale'),('yansıma -v','reflect'),('norm ||v||','norm'),('ilk düzlemde 90° dönüş','rotate'),('yerel kaynak h v','local'),('ilk iki bileşenin karesel payı','share')],geo))
def transform(f,k,r=1):return s.cancel(s.sympify(f).subs(e,s.Rational(k)*e**r))
def source_transform(m,h,case):
    if case=='scale':return transform(h,2)
    if case=='nonlinear':return transform(h,3,2)
    if case=='roundtrip':return transform(transform(h,2),s.Rational(1,2))
    if case=='s1':return transform(1+h,2)
    if case=='division':
        if h==0:return 'tanımsız'
        return transform(7/h,2)
    if case=='relative':
        if h==0:return 'tanımsız'
        return s.cancel(transform(7/h,2)*transform(h,2))
define('13_donusum','Kaynaklar arası dönüşümler','R03: ε_B=λ ε_A^r; λ>0, r pozitif tamsayı. r=1 tersinir; r>1 genel ters dönüşümü rasyonel fonksiyon alanında kapalı değildir. Ortak Ω₀ korunur.',
calc([('h, λ=2','scale'),('h, λ=3 r=2','nonlinear'),('h, λ=2 sonra λ=1/2','roundtrip'),('S(1), λ=2','s1'),('7/h, λ=2','division'),('T(7/h)T(h)','relative')],source_transform))
# Independently verify elementary identities across selected models.
for m,h in M.items():
    for n in [0,1,2,4,8]:
        z=n+h
        assert s.simplify(s.expand(z**2)-z*z)==0;checks+=1
        assert s.simplify(s.diff(s.integrate((x+h)**2,x),x)-(x+h)**2)==0;checks+=1
        assert transform(transform(z,2),s.Rational(1,2))==z;checks+=1
        if h!=0:
            assert s.cancel(transform(z/h,2)*transform(h,2)-transform(z,2))==0;checks+=1
for a,b,c in itertools.product(labels,repeat=3):
    le=lambda u,v:u[0]<=v[0] and v[1]<=u[1]
    assert le(op_logic(a,b,'AND'),c)==le(b,op_logic(a,c,'J'));checks+=1
# render Markdown and individual CSVs
lines=['# ONL matematiksel çözücüsü — 13 karşılaştırmalı işlem tablosu','',
'18 Aralık 2026 | Niyazi Öcal | YZ destekli örnek hesaplamalar','',
'Ortak kaynak merkezi Ω₀. Klasik h=0; ONL h=ε; OMNL h=2ε; OONL h=−ε; ONNL+ h=ε². S(n)=n+h, 0<ε<1/10. Bunlar her model için tek ve genel tanım değil; aynı koşullu temsil ailesinden seçilmiş sonlu örneklerdir. R02/R03 rasyonel fonksiyon adayına, R04 kaynak kümeleri ve kanıt mantığına dayanır. Klasik eşdeğer sembolik hesap aynı sonucu verir. Kaynak cebirsel sıfır, yönlü kaynak sıfırı, formal bölme ve NaN/NULL ayrı türlerdir. Kapalı deneylerin yeniden açılması değil, açıkça talep edilen örnek tablo çalışmasıdır.','']
headers=['İşlem',*M]
for key,(title,rows) in tables.items():
    with (P/(key+'.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(headers);w.writerows(rows)
    lines += ['## '+key[:2]+'. '+title,'',notes[key],'','| '+' | '.join(headers)+' |','|'+ '---|'*len(headers)]
    for row in rows:lines.append('| '+' | '.join(str(v).replace('|','\\|') for v in row)+' |')
    lines.append('')
lines += ['## Ek: tam dört durumlu mantık tablosu','','| A | B | AND | OR | J |','|---|---|---|---|---|']
for r in truth:lines.append('| '+' | '.join(r)+' |')
lines+=['',f'Ek cebirsel/çıkarım kontrolü: {checks} başarılı.','',
'Not: Örnekler sentetiktir. Yeni bir genel ONL cebiri, genel geometri veya algoritmik üstünlük ispatı değildir. Dönüşüm, kök, logaritma, modüler kalan ve özel durum kuralları deneysel tasarım tercihleri olarak belirtilmiştir. Her işlem tablosu aynı seçilmiş bağlamda geçerlidir.']
(P/'ONL_13_Matematiksel_Tablo_TR.md').write_text('\n'.join(lines))
summary={'table_families':len(tables),'comparison_rows':sum(len(v[1]) for v in tables.values()),'comparison_cells':5*sum(len(v[1]) for v in tables.values()),'full_logic_rows':len(truth),'additional_checks':checks,'rows_per_table':{k:len(v[1]) for k,v in tables.items()}}
(P/'results.json').write_text(json.dumps(summary,indent=2))
print(summary)
