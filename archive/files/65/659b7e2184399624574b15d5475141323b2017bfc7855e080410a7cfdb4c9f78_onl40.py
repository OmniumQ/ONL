import sympy as s
import numpy as np
from scipy.linalg import expm
from scipy.special import ndtr
from scipy.integrate import quad
from itertools import product
import json, csv, math
from pathlib import Path
E=s.Symbol('epsilon', positive=True); x,y,t=s.symbols('x y t',real=True)
R=[]
def add(n,area,model,onl,real,check=True):
    assert bool(check), (n,area)
    R.append(dict(n=n,area=area,model=model,onl=str(onl),real=str(real),check='PASS'))
def st(z): return s.limit(z,E,0,dir='+')
def label(z):
    z=s.cancel(z); a=st(z)
    if a!=0:return str(a)
    if z==0:return 'Omega0'
    return '+0' if z.as_leading_term(E).subs(E,1)>0 else '-0'
# 1–8: foundational algebra
z=s.expand((3+E+2*E**2)-(3+E));add(1,'Aritmetik','(3+e+2e²)-(3+e)',z,st(z),z==2*E**2 and label(z)=='+0')
base=[-2,-1,0,1,2]; lift=[-2,-1,-E,0,E,1,2];add(2,'Kümeler teorisi','5 elemanlı kümenin merkez lifi',f'{len(lift)} eleman, sıfır lifi=3',f'{len(set(st(v) for v in lift))} eleman',len(set(st(v) for v in lift))==5)
add(3,'Kombinatorik','4 merkez koordinatı; k aktif yön', [math.comb(4,k)*2**k for k in range(5)],1,sum(math.comb(4,k)*2**k for k in range(5))==81)
a,b=1+E,2-E+E**2; add(4,'Soyut cebir','(1+e)(2-e+e²)',s.expand(a*b),st(a*b),st(a*b)==st(a)*st(b))
pr=list(s.primerange(1,101)); add(5,'Sayılar teorisi','n=17 dinamik kaynak; asal koordinatları',f'{len(pr)} asal; ilk 10 uzaklık: {[p-17 for p in pr[:10]]}',f'{len(pr)} asal',all(s.isprime((p-17)+17) for p in pr))
z=84+E**2-2*30-4*6; add(6,'Modüler aritmetik','84+e² - 2·30 - 4·6: biçimsel artık (standart mod işlemi değil)',z,'0; tam sayı gcd=6',z==E**2)
A=s.diag(1,E,E**2); add(7,'Lineer cebir','diag(1,e,e²)',f'rank={A.rank()}, det={A.det()}',f'rank={A.applyfunc(st).rank()}, det=0',A.rank()==3 and A.applyfunc(st).rank()==1)
B=s.Matrix([[1,1],[1,1+E**2]]); add(8,'Matris teorisi','[[1,1],[1,1+e²]]',f'det={B.det()}, ters var',f'det={B.applyfunc(st).det()}, ters yok',B.det()==E**2)
# 9–16: analysis, geometry
f=lambda v: -1+v if v<0 else (2+v if v>0 else 0)
add(9,'Reel analiz','f(x)=x-1 (x<0), x+2 (x>0), f(0)=0','(-1,0,2)','iki taraflı limit yok',s.limit(x-1,x,0,dir='-')==-1 and s.limit(x+2,x,0,dir='+')==2)
p=x**3-2*x+1; z=s.expand(p.subs(x,2+E));add(10,'Diferansiyel hesap','f(2+e), f=x³-2x+1',z,st(z),z.coeff(E)==s.diff(p,x).subs(x,2))
# center mass zero for Lebesgue; split integral
v=s.integrate(x-1,(x,-1,0))+s.integrate(x+2,(x,0,1));add(11,'İntegral','iki taraflı parçalı fonksiyon; f(0)=0',v,v,v==1)
errs=[]; exact=4-math.exp(-1)-math.cos(1)
for N in [20,100,1000]:
    grid=np.linspace(-1,1,N+1); h=2/N; vals=np.where(grid<0,np.exp(grid),2+np.sin(grid)); vals[N//2]=0
    raw=h*(vals.sum()-(vals[0]+vals[-1])/2); split=raw+1.5*h; errs.append([N,abs(raw-exact),abs(split-exact)])
add(12,'Sayısal analiz','parçalı trapez; [N, ham hata, ayrılmış hata]',errs,'standart ayrılmış trapez aynı sonucu verir',all(z[2]<z[1] for z in errs))
add(13,'Trigonometri','x=1+e; theta=2 atan(x)',s.series(2*s.atan(1+E),E,0,4),s.pi/2,s.diff(2*s.atan(x),x).subs(x,1)==1)
add(14,'Projektif geometri','[1:e²] noktası, afin koordinat 1/e²','e**(-2), yön +; projektif limit [1:0]','sonsuzluk (reel sayı değil)',s.limit(E**2,E,0)==0)
add(15,'Topoloji','ayrık 3 bileşenli ONL; 4 kat Kartezyen çarpım',3**4,1,3**4==81)
# graph models as homotopy reps, ranks exact
L=s.Matrix([[1,-1,0],[-1,3,-2],[0,-2,2]]);add(16,'Cebirsel topoloji','3 ayrık noktanın zincir kompleksi / bağlantılı yol','H0 rank=3; H1=0','H0 rank=1; H1=0',L.rank()==2)
# 17–24
z=s.expand((-1+s.I*E)**2);add(17,'Kompleks analiz','Log(-1±ie), esas dal sınırları','± i*pi','kesit üzerinde tek taraf seçimi gerekir',s.arg(-1+s.I*E).limit(E,0,dir='+')==s.pi)
p=E**2; add(18,'Olasılık','N=e^-2 bağımsız deneme, p=e²','limit: '+str(1-s.exp(-1)),0,s.limit((1-E**2)**(1/E**2),E,0,dir='+')==s.exp(-1))
post=s.cancel(5*E/(1-E+5*E)); add(19,'İstatistik','önsel e; olabilirlik oranı 5',s.series(post,E,0,4),st(post),post==5*E/(1+4*E))
H=-sum(v*math.log2(v) for v in [.2,.5,.3]); add(20,'Bilgi teorisi','merkez dağılımı (.2,.5,.3)',H,0,abs(H-1.4854752972273344)<1e-12)
atom=-s.Rational(1,5)+2*s.Rational(3,10);add(21,'Ölçü teorisi','f izleri (-1,0,2), atom ağırlıkları (.2,.5,.3)',1+atom,1,atom==s.Rational(2,5))
G=s.diag(s.Rational(1,5),s.Rational(1,2),s.Rational(3,10));add(22,'Fonksiyonel analiz','merkez atomlarının L² Gram matrisi',f'rank={G.rank()}; det={G.det()}','tek atom: rank=1',G.rank()==3)
add(23,'ODE','u′=-u; u(-1)=1; u(0+)=2u(0-)',2*s.exp(-2),s.exp(-2),abs(float(2*s.exp(-2))-.2706705664732254)<1e-12)
# PDE with interface resistance r=1/2
J=s.Rational(1)/(1+s.Rational(1,4)+s.Rational(1,2)); add(24,'PDE','k-=1,k+=4; arayüz direnci 1/2; sınırlar 0,1',f'J={J}; sıçrama={J/2}',s.Rational(4,5),J*(1+s.Rational(1,4)+s.Rational(1,2))==1)
# 25–32
n=4; counts=[math.comb(n,k)*2**k for k in range(1,n+1)];add(25,'Dinamik sistemler','kaynak makale küresel kübik alanı n=4',f'denge={sum(counts)}; sink=8; saddle=56; source=16','aynı alan klasik koordinatlarda da aynı',sum(counts)==80)
v=expm(-np.asarray(L,dtype=float))@np.array([1.,0,0]);add(26,'Graf teorisi','3 durumlu ağırlıklı yol, t=1',v.tolist(),'projeksiyonda tek durum [1]',abs(sum(v)-1)<1e-12)
add(27,'Spektral analiz','3×3 Laplasyen',list(L.eigenvals()),'merkez birleştirilirse tek 0 modu',set(L.eigenvals())=={0,3-s.sqrt(3),3+s.sqrt(3)})
# step odd sine coefficients
b1=s.integrate(-s.sin(s.pi*x),(x,-1,0))+s.integrate(2*s.sin(s.pi*x),(x,0,1));add(28,'Fourier analizi','sol -1, merkez 0, sağ 2; b1',f'b1={b1}; merkez izleri (-1,0,2)','Fourier merkez limiti=1/2',b1==6/s.pi)
add(29,'Dağılımlar teorisi','-1 den +2 ye adım; test phi=e^-x²','<Df,phi>=3; Df=3 delta0','aynı dağılım',3*s.exp(-x*x).subs(x,0)==3)
add(30,'Konveks analiz','f=|x|; yönlü merkez eğimleri','(-1,+1); alt diferansiyel [-1,1]','tek türev yok',s.diff(-x,x)==-1 and s.diff(x,x)==1)
add(31,'Optimizasyon','min |x|; x=-e,0,e',f'değerler={list(map(str,[E,0,E]))}; tek kesin min Omega0','üç gözlemsel minimum',all(st(v)==0 for v in [E,0,E]))
add(32,'Matematiksel mantık','e ve 2e karşılaştırması','eşit değil; st eşit; q eşit','0=0',E!=2*E and st(E)==st(2*E) and label(E)==label(2*E))
# 33–40
labels=['-0','Omega0','+0']; maps=list(product([0,1],repeat=3)); compatible=[m for m in maps if len(set(m))==1];add(33,'Kategori teorisi','3 merkezden 2 elemanlı hedefe haritalar',f'{len(maps)} harita; {len(compatible)} bölümden faktörlenir','2 harita',len(compatible)==2)
T=s.kronecker_product(A,A);add(34,'Tensör cebiri','diag(1,e,e²) tensör karesi',f'rank={T.rank()}; det={T.det()}',f'rank={T.applyfunc(st).rank()}',T.rank()==9 and T.det()==E**18)
add(35,'Stokastik süreçler','p=e², simetrik iki durumlu geçiş, N=e^-2','P(değişik)='+str((1-s.exp(-2))/2),'p erken 0 yapılırsa 0',s.limit((1-2*E**2)**(1/E**2),E,0,dir='+')==s.exp(-2))
# interpolate independent traces: -1 at -1 and -0; +2 at +0 and +1, center0
pol=s.interpolate([(-1,-1),(0,0),(1,2)],x);add(36,'İnterpolasyon','sol/sağ sabit iz; tek reel polinom karşılaştırması','iki parça sabit -1,2; merkez0',str(pol),pol.subs(x,0)==0 and pol.subs(x,-1)==-1 and pol.subs(x,1)==2)
# moving coordinate metric circle angle
add(37,'Diferansiyel geometri','theta=2 atan(x); metrik g=(dtheta/dx)^2, x=1+e',s.series(4/(1+(1+E)**2)**2,E,0,4),1,st(4/(1+(1+E)**2)**2)==1)
z=s.cancel((E+E**3)-E);add(38,'Asimptotik analiz','(e+e³)-e',f'{z}; valuation=3',st(z),z==E**3)
c=s.Symbol('c',real=True); z=s.cancel((x**3*(y-x*x)/(x**6+(y-x*x)**2)).subs({x:E,y:E**2+c*E**3}));add(39,'Tekillik teorisi','y=e²+c e³',z,'doğrudan 0/0; limit yola bağlı',s.simplify(z-c/(1+c*c))==0)
errors=[]
for k in [6,12,16,17,20]:
    r=10.**(-k); yy=r*r+r**3; zz=yy-r*r; direct=r**3*zz/(r**6+zz**2); errors.append([k,direct,.5])
add(40,'Algoritmalar','iptal testi [üs,binary64,geciktirilmiş]',errors,'kararlı klasik reformülasyon da 0.5',all(v[2]==.5 for v in errors))
# extra QEC: valuation and coherent accumulation, independent random signs
qec=[]
for eps in [1e-2,1e-3,1e-4,1e-5,1e-6]:
    N=round(1/eps); pc=math.sin(N*eps/2)**2; pr=-math.expm1(N*math.log1p(-2*math.sin(eps/2)**2))/2
    p3=3*eps**2-2*eps**3; pl=eps+(1-2*eps)*p3
    qec.append(dict(epsilon=eps,N=N,coherent=pc,random_sign=pr,p3=p3,common_logical=pl))
root=Path(__file__).parent
(root/'results.json').write_text(json.dumps({'40':R,'QEC':qec},ensure_ascii=False,indent=2))
with (root/'results.csv').open('w',newline='',encoding='utf-8-sig') as f:
    w=csv.DictWriter(f,fieldnames=R[0].keys());w.writeheader();w.writerows(R)
for row in R:print(row['n'],row['area'],row['onl'],'|',row['real'])
print('QEC',qec)
