# Conversation transcription; NOT re-executed, original stdout absent.
import networkx as nx
from itertools import combinations
from collections import Counter
for name,G in [('cube',nx.cubical_graph()),('Petersen',nx.petersen_graph()),('Heawood',nx.heawood_graph()),('4x4 grid',nx.grid_2d_graph(4,4))]:
 G=nx.convert_node_labels_to_integers(G); n=len(G); adj=[sum(1<<j for j in G[i]) for i in range(n)]; full=(1<<n)-1; hist=Counter()
 for A in combinations(range(n),n//2):
  am=sum(1<<i for i in A); bm=full^am; forced={0}; stack=[(am,0)]
  while stack:
   avail,nb=stack.pop()
   if not avail: forced.add(nb&bm);continue
   bit=avail&-avail;i=bit.bit_length()-1; rem=avail^bit
   stack.append((rem,nb));stack.append((rem&~adj[i],nb|adj[i]))
  hist[len(forced)]+=1
 print(name,n,G.number_of_edges(),sum(hist.values()),min(hist),max(hist))
