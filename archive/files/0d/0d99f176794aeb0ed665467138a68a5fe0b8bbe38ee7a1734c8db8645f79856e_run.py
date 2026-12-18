import math, random, time, csv, itertools, functools, heapq, bisect, hashlib, zlib, collections, json, os
from pathlib import Path
import numpy as np
import networkx as nx
from scipy import linalg
D=Path(__file__).parent
rng=np.random.default_rng(8128); rows=[]
CAT={
'Sorting':'Bubble Sort|Selection Sort|Insertion Sort|Merge Sort|Quick Sort|Heap Sort|Radix Sort|Counting Sort|Bucket Sort|TimSort|Shell Sort|Cocktail Shaker Sort',
'Search':'Linear Search|Binary Search|Jump Search|Interpolation Search|Exponential Search|Ternary Search|Fibonacci Search',
'Graph':'BFS|DFS|Dijkstra|A*|Bellman-Ford|Floyd-Warshall|Kruskal|Prim|Boruvka|Tarjan|Kosaraju|Kahn|Ford-Fulkerson|Edmonds-Karp|Dinic|PageRank',
'DP':'Knapsack|LCS|LIS|Levenshtein|Matrix Chain|Viterbi|CYK',
'String':'KMP|Rabin-Karp|Boyer-Moore|Z|Aho-Corasick|Manacher|Suffix Array / Suffix Tree (Ukkonen)',
'Math':'Euclid|Eratosthenes|FFT (Cooley-Tukey)|Karatsuba|Strassen|Miller-Rabin|Pollard Rho|Monte Carlo|Las Vegas',
'Crypto':'RSA|AES|DES / 3DES|Diffie-Hellman|ECC|SHA-256 / SHA-3|MD5|Argon2|bcrypt',
'Compression':'Huffman|LZW|LZ77 / LZ78|DEFLATE|RLE|BWT|Arithmetic Coding',
'Heuristic':'GA|Simulated Annealing|ACO|PSO|Tabu Search|Hill Climbing',
'ML':'Gradient Descent (SGD, Adam)|Backpropagation|Linear / Logistic Regression|SVM|Random Forest|XGBoost / LightGBM|KNN|K-Means|DBSCAN|Naive Bayes|PCA|Q-Learning|Minimax / Alpha-Beta',
'Distributed':'Paxos|Raft|PBFT|MapReduce|Chandy-Lamport|Lamport Timestamps|Consistent Hashing|Gossip'}
def check(group,name,method,fn,case='',status='direct'):
 t=time.perf_counter_ns()
 try:
  result=fn(); ok=bool(result); detail=''
 except Exception as e: ok=False; detail=repr(e)
 rows.append(dict(group=group,algorithm=name,case=case,method=method,status=status,passed=ok,elapsed_ns=time.perf_counter_ns()-t,detail=detail))

def sort(a,m):
 a=list(a); n=len(a)
 if m=='Bubble Sort':
  for i in range(n):
   for j in range(n-i-1):
    if a[j]>a[j+1]:a[j],a[j+1]=a[j+1],a[j]
 elif m=='Selection Sort':
  for i in range(n):
   j=min(range(i,n),key=a.__getitem__);a[i],a[j]=a[j],a[i]
 elif m=='Insertion Sort':
  for i in range(1,n):
   x=a[i];j=i
   while j and a[j-1]>x:a[j]=a[j-1];j-=1
   a[j]=x
 elif m=='Merge Sort':
  if n>1:return list(heapq.merge(sort(a[:n//2],m),sort(a[n//2:],m)))
 elif m=='Quick Sort':
  if n>1:
   p=a[n//2];return sort([x for x in a if x<p],m)+[x for x in a if x==p]+sort([x for x in a if x>p],m)
 elif m=='Heap Sort':heapq.heapify(a);return [heapq.heappop(a) for _ in range(n)]
 elif m=='Radix Sort':
  if not a:return a
  lo=min(a);a=[x-lo for x in a];p=1
  while p<=max(a):
   b=[[] for _ in range(10)]
   for x in a:b[x//p%10].append(x)
   a=sum(b,[]);p*=10
  return [x+lo for x in a]
 elif m=='Counting Sort':
  if not a:return a
  lo=min(a);c=[0]*(max(a)-lo+1)
  for x in a:c[x-lo]+=1
  return [i+lo for i,k in enumerate(c) for _ in range(k)]
 elif m=='Bucket Sort':
  if not a:return a
  lo=min(a);w=max(1,(max(a)-lo+1+9)//10);b=[[] for _ in range(10)]
  for x in a:b[(x-lo)//w].append(x)
  return sum([sort(x,'Insertion Sort') for x in b],[])
 elif m=='TimSort':return sorted(a)
 elif m=='Shell Sort':
  gap=n//2
  while gap:
   for i in range(gap,n):
    x=a[i];j=i
    while j>=gap and a[j-gap]>x:a[j]=a[j-gap];j-=gap
    a[j]=x
   gap//=2
 elif m=='Cocktail Shaker Sort':
  for i in range(n//2):
   for j in range(i,n-i-1):
    if a[j]>a[j+1]:a[j],a[j+1]=a[j+1],a[j]
   for j in range(n-i-2,i,-1):
    if a[j-1]>a[j]:a[j-1],a[j]=a[j],a[j-1]
 return a

def search(a,x,m):
 n=len(a);l=0;r=n-1
 if m=='Linear Search':return next((i for i,v in enumerate(a) if v==x),-1)
 if m=='Jump Search':
  step=max(1,math.isqrt(n));i=0
  while i<n and a[min(i+step,n)-1]<x:i+=step
  return next((j for j in range(i,min(i+step,n)) if a[j]==x),-1)
 if m=='Exponential Search':
  if not n:return -1
  if a[0]==x:return 0
  i=1
  while i<n and a[i]<x:i*=2
  l=i//2;r=min(i,n-1)
 if m=='Fibonacci Search':
  if not n:return -1
  a0,a1=0,1;f=a0+a1
  while f<n:a0,a1=a1,f;f=a0+a1
  off=-1
  while f>1:
   i=min(off+a0,n-1)
   if a[i]<x:f,a1,a0=a1,a0,a1-a0;off=i
   elif a[i]>x:f,a1,a0=a0,a1-a0,2*a0-a1
   else:return i
  return off+1 if a1 and off+1<n and a[off+1]==x else -1
 while l<=r:
  if m=='Interpolation Search':
   if not a[l]<=x<=a[r]:return -1
   i=l if a[l]==a[r] else l+(x-a[l])*(r-l)//(a[r]-a[l])
  elif m=='Ternary Search':
   i=l+(r-l)//3;j=r-(r-l)//3
   if a[i]==x:return i
   if a[j]==x:return j
   if x<a[i]:r=i-1
   elif x>a[j]:l=j+1
   else:l=i+1;r=j-1
   continue
  else:i=(l+r)//2
  if a[i]==x:return i
  if a[i]<x:l=i+1
  else:r=i-1
 return -1

for c in range(12):
 n=[0,1,16,64,128,256][c%6];a=rng.integers(-90,91,n).tolist();a=sorted(a) if c%3==0 else a
 for m in CAT['Sorting'].split('|'):
  s=int(rng.integers(-100000,100000));q=int(rng.integers(1,4));check('Sorting',m,'exact affine source',lambda a=a,s=s,q=q,m=m:[(x-s)//q for x in sort([q*x+s for x in a],m)]==sorted(a),str(c))
 a=sorted(a)
 for m in CAT['Search'].split('|'):
  for x in [a[len(a)//2] if a else 0,999]:
   s=-10**9+c;q=3
   def test():
    i=search([q*v+s for v in a],q*x+s,m);return (i==-1 and x not in a) or (0<=i<len(a) and a[i]==x)
   check('Search',m,'exact affine source',test,f'{c}:{x}')

# Graph: exact node relabel; edge weights kept unchanged; compare invariants.
for c in range(6):
 G=nx.gnp_random_graph(14,.3,seed=c,directed=True);G.add_edges_from((i,i+1) for i in range(13));
 for u,v in G.edges:G[u][v].update(weight=int(rng.integers(1,20)),capacity=int(rng.integers(1,10)))
 U=G.to_undirected();DAG=nx.DiGraph([(u,v) for u,v in G.edges if u<v]);DAG.add_nodes_from(G)
 p=dict(zip(G.nodes,rng.permutation(np.arange(100,114)).tolist())); inv={v:k for k,v in p.items()}
 for name in CAT['Graph'].split('|'):
  def test(name=name):
   if name=='BFS': f=lambda g,s:set(nx.bfs_tree(g,s));return {inv[x] for x in f(nx.relabel_nodes(G,p),p[0])}==f(G,0)
   if name=='DFS': f=lambda g,s:set(nx.dfs_tree(g,s));return {inv[x] for x in f(nx.relabel_nodes(G,p),p[0])}==f(G,0)
   if name in ['Dijkstra','A*','Bellman-Ford','Floyd-Warshall']:
    f={'Dijkstra':nx.dijkstra_path_length,'A*':nx.astar_path_length,'Bellman-Ford':nx.bellman_ford_path_length,'Floyd-Warshall':lambda g,s,t:nx.floyd_warshall(g)[s][t]}[name];return f(nx.relabel_nodes(G,p),p[0],p[13])==nx.dijkstra_path_length(G,0,13)
   if name in ['Kruskal','Prim','Boruvka']:
    # unique edge weights for Boruvka
    for i,(u,v) in enumerate(U.edges):U[u][v]['weight']=i+1
    return nx.minimum_spanning_tree(nx.relabel_nodes(U,p),algorithm=name.lower()).size(weight='weight')==nx.minimum_spanning_tree(U).size(weight='weight')
   if name in ['Tarjan','Kosaraju']:
    f=nx.strongly_connected_components if name=='Tarjan' else nx.kosaraju_strongly_connected_components
    return {frozenset(inv[x] for x in z) for z in f(nx.relabel_nodes(G,p))}=={frozenset(z) for z in nx.strongly_connected_components(G)}
   if name=='Kahn':
    order=list(nx.topological_sort(nx.relabel_nodes(DAG,p)));rank={x:i for i,x in enumerate(order)};return all(rank[p[u]]<rank[p[v]] for u,v in DAG.edges) and len(order)==len(G)
   if name in ['Ford-Fulkerson','Edmonds-Karp','Dinic']:
    from networkx.algorithms.flow import edmonds_karp,dinitz
    if name=='Ford-Fulkerson':
     # integral augmenting paths (DFS) on residual network
     R={u:{} for u in G}
     for u,v,a in G.edges(data=True):R[u][v]=a['capacity'];R[v].setdefault(u,0)
     s,t=0,13;total=0
     while True:
      par={s:None};stack=[s]
      while stack and t not in par:
       u=stack.pop()
       for v,w in R[u].items():
        if w>0 and v not in par:par[v]=u;stack.append(v)
      if t not in par:break
      v=t;path=[]
      while v!=s:u=par[v];path.append((u,v));v=u
      z=min(R[u][v] for u,v in path);total+=z
      for u,v in path:R[u][v]-=z;R[v][u]+=z
     return total==nx.maximum_flow_value(G,s,t)
    f=edmonds_karp if name=='Edmonds-Karp' else dinitz;return nx.maximum_flow_value(nx.relabel_nodes(G,p),p[0],p[13],flow_func=f)==nx.maximum_flow_value(G,0,13)
   if name=='PageRank':
    a=nx.pagerank(G);b=nx.pagerank(nx.relabel_nodes(G,p));return max(abs(a[k]-b[p[k]]) for k in G)<1e-12
  check('Graph',name,'DFS residual reference' if name=='Ford-Fulkerson' else 'lossless node permutation / invariant',test,str(c), 'baseline' if name=='Ford-Fulkerson' else 'direct')

# DP and strings: label translation invariance, exact integer optimization.
def lcs(a,b):
 r=[0]*(len(b)+1)
 for x in a:
  s=[0]
  for j,y in enumerate(b):s.append(r[j]+1 if x==y else max(r[j+1],s[-1]))
  r=s
 return r[-1]
def edit(a,b):
 r=list(range(len(b)+1))
 for i,x in enumerate(a,1):
  s=[i]
  for j,y in enumerate(b):s.append(min(r[j]+(x!=y),r[j+1]+1,s[-1]+1))
  r=s
 return r[-1]
def lis(a):
 r=[]
 for x in a:
  i=bisect.bisect_left(r,x)
  if i==len(r):r.append(x)
  else:r[i]=x
 return len(r)
def knap(w,v,c):
 d=[0]*(c+1)
 for a,b in zip(w,v):
  for j in range(c,a-1,-1):d[j]=max(d[j],d[j-a]+b)
 return d[-1]
def chain(p):
 @functools.lru_cache(None)
 def f(i,j):return 0 if i==j else min(f(i,k)+f(k+1,j)+p[i]*p[k+1]*p[j+1] for k in range(i,j))
 return f(0,len(p)-2)
def viterbi(em,tr):
 v=em[0].copy()
 for x in em[1:]:v=x+np.max(v[:,None]+tr,axis=0)
 return max(v)
def cyk(s):
 # grammar S -> SS | AB, A -> a, B -> b
 n=len(s);d={(i,i+1):{'A' if x=='a' else 'B'} for i,x in enumerate(s)}
 for k in range(2,n+1):
  for i in range(n-k+1):
   j=i+k;d[i,j]=set()
   for t in range(i+1,j):
    if ('S' in d[i,t] and 'S' in d[t,j]) or ('A' in d[i,t] and 'B' in d[t,j]):d[i,j].add('S')
 return 'S' in d.get((0,n),set())
for c in range(12):
 a=rng.integers(0,6,12).tolist();b=rng.integers(0,6,10).tolist();w=rng.integers(1,9,8).tolist();v=rng.integers(0,20,8).tolist();p=rng.integers(1,10,6).tolist();em=rng.normal(size=(5,3));tr=rng.normal(size=(3,3))
 funcs={'Knapsack':lambda:knap([3*x for x in w],v,36)==max(sum(v[i] for i in range(8) if m>>i&1) for m in range(256) if sum(w[i] for i in range(8) if m>>i&1)<=12),'LCS':lambda:lcs([x+71 for x in a],[x+71 for x in b])==lcs(a,b),'LIS':lambda:lis([3*x+71 for x in a])==lis(a),'Levenshtein':lambda:edit([x+71 for x in a],[x+71 for x in b])==edit(a,b),'Matrix Chain':lambda:chain([2*x for x in p])==8*chain(p),'Viterbi':lambda:abs(viterbi(em[:,::-1],tr[::-1,::-1])-max(sum(em[t,x] for t,x in enumerate(path))+sum(tr[x,y] for x,y in zip(path,path[1:])) for path in itertools.product(range(3),repeat=5)))<1e-12,'CYK':lambda:cyk('ab'*(c+1)) and not cyk('ab'*c+'a')}
 for name,f in funcs.items():check('DP',name,'scaled / relabeled source' if name!='CYK' else 'grammar baseline',f,str(c),'baseline' if name=='CYK' else 'direct')

def match(t,p,kind):
 n,m=len(t),len(p)
 if kind=='KMP':
  pi=[0]*m;j=0
  for i in range(1,m):
   while j and p[i]!=p[j]:j=pi[j-1]
   if p[i]==p[j]:j+=1
   pi[i]=j
  out=[];j=0
  for i,x in enumerate(t):
   while j and x!=p[j]:j=pi[j-1]
   if x==p[j]:j+=1
   if j==m:out.append(i-m+1);j=pi[j-1]
  return out
 if kind=='Rabin-Karp':
  mod=1000000007;base=257;hp=ht=0
  for a,b in zip(p,t):hp=(hp*base+ord(a))%mod;ht=(ht*base+ord(b))%mod
  factor=pow(base,m-1,mod);out=[]
  for i in range(n-m+1):
   if hp==ht and t[i:i+m]==p:out.append(i)
   if i+m<n:ht=((ht-ord(t[i])*factor)*base+ord(t[i+m]))%mod
  return out
 if kind=='Boyer-Moore':
  last={x:i for i,x in enumerate(p)};i=0;out=[]
  while i<=n-m:
   j=m-1
   while j>=0 and p[j]==t[i+j]:j-=1
   if j<0:out.append(i);i+=1
   else:i+=max(1,j-last.get(t[i+j],-1))
  return out
 if kind=='Z':
  s=p+'\0'+t;z=[0]*len(s);l=r=0
  for i in range(1,len(s)):
   if i<r:z[i]=min(r-i,z[i-l])
   while i+z[i]<len(s) and s[z[i]]==s[i+z[i]]:z[i]+=1
   if i+z[i]>r:l,r=i,i+z[i]
  return [i-m-1 for i in range(m+1,len(s)) if z[i]>=m]
 if kind=='Aho-Corasick':
  # one pattern plus a second distinct pattern; actual failure links
  nxt=[{}];fail=[0];out=[[]]
  for pat in [p,p+'!']:
   v=0
   for x in pat:
    if x not in nxt[v]:nxt[v][x]=len(nxt);nxt.append({});fail.append(0);out.append([])
    v=nxt[v][x]
   out[v].append(pat)
  q=collections.deque(nxt[0].values())
  while q:
   v=q.popleft()
   for x,u in nxt[v].items():
    q.append(u);f=fail[v]
    while f and x not in nxt[f]:f=fail[f]
    fail[u]=nxt[f].get(x,0);out[u]+=out[fail[u]]
  v=0;ans=[]
  for i,x in enumerate(t):
   while v and x not in nxt[v]:v=fail[v]
   v=nxt[v].get(x,0)
   if p in out[v]:ans.append(i-m+1)
  return ans

def manacher(t):
 s='^#'+'#'.join(t)+'#$';p=[0]*len(s);c=r=0
 for i in range(1,len(s)-1):
  if i<r:p[i]=min(r-i,p[2*c-i])
  while s[i+p[i]+1]==s[i-p[i]-1]:p[i]+=1
  if i+p[i]>r:c,r=i,i+p[i]
 return max(p)
for c in range(12):
 t=''.join(rng.choice(list('abcd'),100));p=t[20:24];tt=t.translate(str.maketrans('abcd','wxyz'));pp=p.translate(str.maketrans('abcd','wxyz'))
 ref=[i for i in range(len(t)-len(p)+1) if t.startswith(p,i)]
 for name in CAT['String'].split('|')[:5]:check('String',name,'lossless alphabet relabel',lambda name=name:match(tt,pp,name)==ref,str(c))
 check('String','Manacher','lossless alphabet relabel',lambda:manacher(tt)==max(j-i for i in range(len(t)) for j in range(i+1,len(t)+1) if t[i:j]==t[i:j][::-1]),str(c))
 check('String','Suffix Array / Suffix Tree (Ukkonen)','suffix array only, comparison sort',lambda:sorted(range(len(tt)),key=lambda i:tt[i:])==sorted(range(len(t)),key=lambda i:t[i:]),str(c),'partial')
# Numerical and number theory
import sympy as sp

def sieve(n):
 a=[True]*(n+1);a[:2]=[False,False]
 for i in range(2,math.isqrt(n)+1):
  if a[i]:a[i*i::i]=[False]*len(a[i*i::i])
 return [i for i,v in enumerate(a) if v]
def fft(x):
 n=len(x)
 if n==1:return x.copy()
 a,b=fft(x[::2]),fft(x[1::2]);c=np.exp(-2j*np.pi*np.arange(n//2)/n)*b
 return np.r_[a+c,a-c]
def kar(a,b):
 if min(a,b)<10:return a*b
 n=max(len(str(a)),len(str(b)))//2;m=10**n;x,y=divmod(a,m);u,v=divmod(b,m);p=kar(x,u);q=kar(y,v);return p*m*m+(kar(x+y,u+v)-p-q)*m+q
def strassen(a,b):
 n=len(a)
 if n<=2:return a@b
 h=n//2;A,B,C,E=a[:h,:h],a[:h,h:],a[h:,:h],a[h:,h:];F,G,H,I=b[:h,:h],b[:h,h:],b[h:,:h],b[h:,h:];m1=strassen(A+E,F+I);m2=strassen(C+E,F);m3=strassen(A,G-I);m4=strassen(E,H-F);m5=strassen(A+B,I);m6=strassen(C-A,F+G);m7=strassen(B-E,H+I);return np.block([[m1+m4-m5+m7,m3+m5],[m2+m4,m1-m2+m3+m6]])
def mr(n):
 if n<2:return False
 for p in [2,3,5,7,11,13,17]:
  if n%p==0:return n==p
 d=n-1;s=0
 while d%2==0:d//=2;s+=1
 for a in [2,3,5,7,11,13,17]:
  x=pow(a,d,n)
  if x in [1,n-1]:continue
  for _ in range(s-1):
   x=x*x%n
   if x==n-1:break
  else:return False
 return True
for c in range(12):
 a,b=int(rng.integers(1,10**12)),int(rng.integers(1,10**12));x=rng.normal(size=64)+1j*rng.normal(size=64);A=rng.integers(-10,11,(8,8));B=rng.integers(-10,11,(8,8));n=int(rng.integers(100,100000));p=1009;q=int(sp.nextprime(1010+c*30));m=p*q
 funcs={'Euclid':lambda:math.gcd(a+7*b,b)==math.gcd(a,b),'Eratosthenes':lambda:sieve(100+c*30)==list(sp.primerange(100+c*30+1)),'FFT (Cooley-Tukey)':lambda:np.allclose(fft(x*np.exp(1j*.71))*np.exp(-1j*.71),np.fft.fft(x),atol=1e-12),'Karatsuba':lambda:kar(a,b)==a*b,'Strassen':lambda:np.array_equal(strassen(A,B),A@B),'Miller-Rabin':lambda:mr(n)==sp.isprime(n),'Pollard Rho':lambda:(f:=sp.pollard_rho(m,seed=c)) is not None and 1<f<m and m%f==0,'Monte Carlo':lambda:abs(np.mean(np.sum(rng.uniform(-1,1,(20000,2))**2,axis=1)<=1)*4-math.pi)<.08,'Las Vegas':lambda:sort(random.Random(c).sample(list(range(30)),30),'Quick Sort')==list(range(30))}
 for name,f in funcs.items():check('Math',name,'exact rebase' if name=='Euclid' else 'phase transport' if name.startswith('FFT') else 'reference / randomized trial',f,str(c),'direct' if name=='Euclid' or name.startswith('FFT') else 'baseline' if name not in ['Las Vegas'] else 'partial')
# crypto: preserve byte stream, do not transform keys or change primitive
from cryptography.hazmat.primitives import hashes, serialization
from cryptography.hazmat.primitives.asymmetric import rsa, padding, ec, dh
from cryptography.hazmat.primitives.ciphers import Cipher, algorithms, modes
from argon2 import PasswordHasher
for c in range(4):
 data=rng.bytes(128+c*16);chunks=[data[i:i+17+c] for i in range(0,len(data),17+c)]
 for name,funcs in [('SHA-256 / SHA-3',[hashlib.sha256,hashlib.sha3_256]),('MD5',[hashlib.md5])]:
  def hash_test():
   for f in funcs:
    h=f()
    for x in chunks:h.update(x)
    if h.digest()!=f(data).digest():return False
   return True
  check('Crypto',name,'exact dynamic chunking',hash_test,str(c))
 def aes():
  key=bytes(range(32));iv=bytes(range(16));a=Cipher(algorithms.AES(key),modes.CTR(iv));e=a.encryptor();out=b''.join(e.update(z) for z in chunks)+e.finalize();b=a.encryptor();ref=b.update(data)+b.finalize();d=a.decryptor();return out==ref and d.update(out)+d.finalize()==data
 check('Crypto','AES','exact CTR chunking (test-only fixed key/IV)',aes,str(c))
 def triple():
  try:from cryptography.hazmat.decrepit.ciphers.algorithms import TripleDES
  except ImportError:from cryptography.hazmat.primitives.ciphers.algorithms import TripleDES
  a=Cipher(TripleDES(bytes(range(24))),modes.CBC(bytes(8)));e=a.encryptor();v=e.update(data)+e.finalize();d=a.decryptor();return d.update(v)+d.finalize()==data
 check('Crypto','DES / 3DES','3DES roundtrip only, legacy',triple,str(c),'partial')
 def ecc():
  a=ec.generate_private_key(ec.SECP256R1());b=ec.generate_private_key(ec.SECP256R1());return a.exchange(ec.ECDH(),b.public_key())==b.exchange(ec.ECDH(),a.public_key())
 check('Crypto','ECC','ECDH library invariant',ecc,str(c),'baseline')
 def rs():
  k=rsa.generate_private_key(public_exponent=65537,key_size=2048);pad=padding.OAEP(mgf=padding.MGF1(hashes.SHA256()),algorithm=hashes.SHA256(),label=None);return k.decrypt(k.public_key().encrypt(data[:32],pad),pad)==data[:32]
 check('Crypto','RSA','OAEP roundtrip',rs,str(c),'baseline')
 check('Crypto','Argon2','Argon2id library verification',lambda:(h:=PasswordHasher(time_cost=2,memory_cost=8192,parallelism=1)).verify(h.hash('test password'), 'test password'),str(c),'baseline')
 check('Crypto','Diffie-Hellman','small toy group only; algebra not security',lambda:pow(pow(5,7+c,23),11,23)==pow(pow(5,11,23),7+c,23),str(c),'partial')
# compression: reversible exact representations

def rle(s):return [(k,len(list(g))) for k,g in itertools.groupby(s)]
def unrle(r):return b''.join(bytes([x])*n for x,n in r)
def bwt(s):
 v=sorted((s[i:]+s[:i],i) for i in range(len(s)));return bytes(x[-1] for x,i in v),next(j for j,(x,i) in enumerate(v) if i==0)
def unbwt(s,i):
 v=[b'']*len(s)
 for _ in s:v=sorted(bytes([x])+z for x,z in zip(s,v))
 return v[i]
def lzw(s):
 d={bytes([i]):i for i in range(256)};out=[];w=b''
 for x in s:
  c=bytes([x]);v=w+c
  if v in d:w=v
  else:out.append(d[w]);d[v]=len(d);w=c
 if w:out.append(d[w])
 return out
def unlzw(c):
 d={i:bytes([i]) for i in range(256)};w=d[c[0]];out=w
 for k in c[1:]:
  v=d[k] if k in d else w+w[:1];out+=v;d[len(d)]=w+v[:1];w=v
 return out
for c in range(12):
 s=bytes(rng.integers(0,8,64+c).tolist());split=1+c
 check('Compression','RLE','lossless chunk concatenate',lambda:unrle(sum([rle(s[i:i+split]) for i in range(0,len(s),split)],[]))==s,str(c))
 check('Compression','BWT','exact reversible permutation',lambda:unbwt(*bwt(s))==s,str(c),'baseline')
 check('Compression','LZW','exact dictionary roundtrip',lambda:unlzw(lzw(s))==s,str(c),'baseline')
 def deflate():
  h=zlib.compressobj();v=b''.join(h.compress(s[i:i+split]) for i in range(0,len(s),split))+h.flush();return zlib.decompress(v)==s and v==zlib.compress(s)
 check('Compression','DEFLATE','dynamic input chunk size',deflate,str(c))
 def huff():
  q=[(v,i,bytes([k])) for i,(k,v) in enumerate(collections.Counter(s).items())];heapq.heapify(q);i=len(q)
  while len(q)>1:
   a,_,x=heapq.heappop(q);b,_,y=heapq.heappop(q);heapq.heappush(q,(a+b,i,(x,y)));i+=1
  root=q[0][2];codes={}
  def walk(node,b):
   if isinstance(node,bytes):codes[node[0]]=b or '0'
   else:walk(node[0],b+'0');walk(node[1],b+'1')
  walk(root,'');bits=''.join(codes[x] for x in s);rev={v:k for k,v in codes.items()};buf='';o=[]
  for x in bits:
   buf+=x
   if buf in rev:o.append(rev[buf]);buf=''
  return bytes(o)==s and not buf
 check('Compression','Huffman','exact prefix coding',huff,str(c),'baseline')
 check('Compression','LZ77 / LZ78','DEFLATE LZ77 component only, indirect',lambda:zlib.decompress(zlib.compress(s))==s,str(c),'partial')
# Heuristic optimization: bounded integer quadratic. Same random streams in translated coordinates.
def heuristic(name,seed,shift):
 r=random.Random(seed);f=lambda x:(x-shift-7)**2;lo,hi=shift-30,shift+30;clamp=lambda x:max(lo,min(hi,x));x=r.randint(lo,hi);best=x;tab=[]
 if name=='GA':
  pop=[r.randint(lo,hi) for _ in range(16)]
  for _ in range(60):
   pop=sorted(pop,key=f)[:8];pop+= [clamp((r.choice(pop)+r.choice(pop))//2+r.randint(-3,3)) for _ in range(8)]
  return min(map(f,pop))
 if name=='PSO':
  # integer PSO with translation-equivariant difference dynamics
  pop=[r.randint(lo,hi) for _ in range(12)];vel=[0.]*12;pb=pop.copy()
  for _ in range(80):
   g=min(pb,key=f)
   for i in range(12):
    vel[i]=.5*vel[i]+r.random()*(pb[i]-pop[i])+r.random()*(g-pop[i]);pop[i]=clamp(pop[i]+round(vel[i]));
    if f(pop[i])<f(pb[i]):pb[i]=pop[i]
  return min(map(f,pb))
 for k in range(100):
  cand=clamp(x+r.choice([-3,-2,-1,1,2,3]));df=f(cand)-f(x)
  if name=='Simulated Annealing':
   if df<=0 or r.random()<math.exp(-df/max(.1,10*(1-k/100))):x=cand
  elif name=='Tabu Search':
   choices=[clamp(x+i) for i in [-3,-2,-1,1,2,3]];valid=[v for v in choices if v not in tab];x=min(valid or choices,key=f);tab=(tab+[x])[-5:]
  elif df<=0:x=cand
  if f(x)<f(best):best=x
 return f(best)
for c in range(12):
 for name in ['GA','Simulated Annealing','PSO','Tabu Search','Hill Climbing']:
  check('Heuristic',name,'translated objective, common seed',lambda name=name:heuristic(name,c,0)==heuristic(name,c,1000),str(c))
# ACO on a small graph; node relabel preserves all costs, retain index map and random stream.
for c in range(8):
 dist=rng.integers(1,20,(6,6)).astype(float);np.fill_diagonal(dist,1000)
 def aco(D,seed):
  r=np.random.default_rng(seed);p=np.ones_like(D);best=math.inf
  for _ in range(30):
   deposit=np.zeros_like(D)
   for _ in range(10):
    tour=[0];left=list(range(1,len(D)))
    while left:
     w=p[tour[-1],left]/D[tour[-1],left]**2;v=int(r.choice(left,p=w/w.sum()));tour.append(v);left.remove(v)
    tour.append(0);cost=sum(D[u,v] for u,v in zip(tour,tour[1:]));best=min(best,cost)
    for u,v in zip(tour,tour[1:]):deposit[u,v]+=1/cost
   p=.8*p+deposit
  return best
 check('Heuristic','ACO','positive cost scaling, same seed',lambda: abs(aco(dist,81+c)-aco(dist*2,81+c)/2)<1e-12,str(c),'partial') # pheromone deposition scaling not invariant in general
# ML: orthogonal transport for metric models; scale/translation for coordinate models; use independent fitted reference
from sklearn.datasets import make_classification, make_blobs
from sklearn.linear_model import LinearRegression,LogisticRegression,SGDClassifier
from sklearn.svm import SVC
from sklearn.ensemble import RandomForestClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.cluster import KMeans,DBSCAN
from sklearn.naive_bayes import GaussianNB
from sklearn.decomposition import PCA
from sklearn.neural_network import MLPClassifier
from sklearn.metrics import adjusted_rand_score
for c in range(3):
 X,y=make_classification(n_samples=160,n_features=5,n_informative=4,n_redundant=0,random_state=c);Q,_=np.linalg.qr(rng.normal(size=(5,5)));Z=X@Q;T=X+10
 def pred(factory,Z):return np.mean(factory().fit(X,y).predict(X)==factory().fit(Z,y).predict(Z))
 check('ML','Linear / Logistic Regression','orthogonal transport',lambda:np.allclose(LinearRegression().fit(X,y).predict(X),LinearRegression().fit(Z,y).predict(Z)) and pred(lambda:LogisticRegression(max_iter=500),Z)>.99,str(c))
 check('ML','SVM','orthogonal metric transport',lambda:pred(lambda:SVC(gamma=.2),Z)==1,str(c))
 check('ML','KNN','orthogonal metric transport',lambda:pred(lambda:KNeighborsClassifier(n_neighbors=5),Z)==1,str(c))
 check('ML','Random Forest','positive affine features',lambda:pred(lambda:RandomForestClassifier(n_estimators=20,random_state=c,n_jobs=1),T)>.98,str(c))
 check('ML','K-Means','orthogonal transport / partition invariant',lambda:adjusted_rand_score(KMeans(3,n_init=5,random_state=c).fit_predict(X),KMeans(3,n_init=5,random_state=c).fit_predict(Z))>.99,str(c))
 check('ML','DBSCAN','orthogonal metric transport',lambda:adjusted_rand_score(DBSCAN(eps=1.2).fit_predict(X),DBSCAN(eps=1.2).fit_predict(Z))==1,str(c))
 check('ML','Naive Bayes','translated features',lambda:pred(GaussianNB,T)==1,str(c))
 check('ML','PCA','orthogonal transport, singular spectrum',lambda:np.allclose(PCA().fit(X).explained_variance_,PCA().fit(Z).explained_variance_),str(c))
 def gd():
  w=np.zeros(5);v=np.zeros(5)
  for k in range(80):
   w-=.03*X.T@(X@w-y)/len(y);v-=.03*Z.T@(Z@v-y)/len(y)
  return np.allclose(X@w,Z@v)
 check('ML','Gradient Descent (SGD, Adam)','full batch GD only, orthogonal transport',gd,str(c),'partial')
 def bp():
  # SGD/backprop library; independent orthogonal reparameterization not asserted
  m=MLPClassifier(hidden_layer_sizes=(8,),solver='lbfgs',max_iter=500,random_state=c).fit(X,y);return np.mean(m.predict(X)==y)>.75
 check('ML','Backpropagation','MLP baseline only',bp,str(c),'baseline')
 # Q-learning toy line; same updates after adding constant to state indices
 def qlearn(offset):
  r=random.Random(c);q=np.zeros((5,2))
  for _ in range(300):
   s=offset
   for _ in range(40):
    i=s-offset;a=r.randrange(2) if r.random()<.2 else int(np.argmax(q[i]));t=max(offset,min(offset+4,s+(1 if a else -1)));reward=1 if t==offset+4 else -.01;q[i,a]+=.2*(reward+(0 if t==offset+4 else .9*max(q[t-offset]))-q[i,a]);s=t
    if s==offset+4:break
  return q
 check('ML','Q-Learning','state relabel + same random path',lambda:np.array_equal(qlearn(0),qlearn(100)),str(c))
 vals=rng.integers(-10,11,16).tolist()
 def ab(v,maximize,alpha=-math.inf,beta=math.inf):
  if len(v)==1:return v[0]
  best=-math.inf if maximize else math.inf
  for x in [v[:len(v)//2],v[len(v)//2:]]:
   k=ab(x,not maximize,alpha,beta);best=max(best,k) if maximize else min(best,k)
   if maximize:alpha=max(alpha,best)
   else:beta=min(beta,best)
   if beta<=alpha:break
  return best
 def mm(v,m):return v[0] if len(v)==1 else (max if m else min)(mm(v[:len(v)//2],not m),mm(v[len(v)//2:],not m))
 check('ML','Minimax / Alpha-Beta','exact positive affine payoff',lambda:ab([2*x+30 for x in vals],True)==2*mm(vals,True)+30,str(c))
 try:
  from xgboost import XGBClassifier
  from lightgbm import LGBMClassifier
  check('ML','XGBoost / LightGBM','translated features, prediction agreement',lambda:pred(lambda:XGBClassifier(n_estimators=10,max_depth=3,n_jobs=1,random_state=c,verbosity=0),T)>.98 and pred(lambda:LGBMClassifier(n_estimators=10,verbosity=-1,n_jobs=1,random_state=c),T)>.95,str(c))
 except Exception as e:print('boost imports',e)
# Distributed: only executable local invariants, no consensus claim.
for c in range(12):
 data=rng.integers(-20,21,100).tolist();s=1+c
 check('Distributed','MapReduce','exact partition and associative reduce',lambda:sum(sum(data[i:i+s]) for i in range(0,len(data),s))==sum(data),str(c))
 def lamport(offset):
  clocks=[offset]*4;events=[]
  for u,v in [(0,1),(2,3),(1,2),(3,0),(0,2)]:
   clocks[u]+=1;send=clocks[u];clocks[v]=max(clocks[v],send)+1;events.append((send-offset,clocks[v]-offset))
  return events
 check('Distributed','Lamport Timestamps','clock origin shift',lambda:lamport(0)==lamport(1000) and all(a<b for a,b in lamport(0)),str(c))
 def gossip():
  r=random.Random(c);sets=[{i} for i in range(10)]
  for _ in range(300):
   a,b=r.sample(range(10),2);sets[a]=sets[b]=sets[a]|sets[b]
  return all(len(s)==10 for s in sets)
 check('Distributed','Gossip','local set union simulation',gossip,str(c),'partial')
 def ring():
  h=lambda x:int.from_bytes(hashlib.sha256(str(x).encode()).digest()[:8],'big');keys=[h(i) for i in range(100)];nodes=sorted(h('node'+str(i)) for i in range(5));new=h('new');p=sorted(nodes+[new]);assign=lambda x,ns:ns[bisect.bisect_left(ns,x)%len(ns)];return all(assign(k,p) in [assign(k,nodes),new] for k in keys)
 check('Distributed','Consistent Hashing','single-node join movement invariant',ring,str(c),'baseline')
# record catalog, never count missing rows as tests
import pandas as pd
r=pd.DataFrame(rows);r.to_csv(D/'tests.csv',index=False)
inv=[]
for group,names in CAT.items():
 for name in names.split('|'):
  q=r[(r.group==group)&(r.algorithm==name)];inv.append(dict(group=group,algorithm=name,tests=len(q),passed=int(q.passed.sum()),status='not_run' if q.empty else '+'.join(sorted(q.status.unique())),failures=int((~q.passed).sum())))
pd.DataFrame(inv).to_csv(D/'inventory.csv',index=False)
print(pd.DataFrame(inv).groupby('group').agg(items=('algorithm','size'),tested=('tests',lambda x:sum(x>0)),tests=('tests','sum'),passed=('passed','sum'),failures=('failures','sum')).to_string());print('FAILURES',r[~r.passed].to_string(index=False));print('TOTAL',len(inv),len(r),r.passed.sum())
