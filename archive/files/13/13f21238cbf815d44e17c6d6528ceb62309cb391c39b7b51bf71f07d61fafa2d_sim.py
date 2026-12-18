import numpy as np, json, time
from pathlib import Path
from r03_reference import data,closed,quad,macro,controls,fields,bench
P=Path(__file__).parent
N,T=64,256
D,ck=data(N,T)
# Trace replay: the archived data generator computes feedback with closed(); it is not a new autonomous trajectory.
models=[('ONL',0,False),('OMNL',1,False),('ONL_tau_minus1',-1,False),('OONL',1,True)]
class ONLRAM:
    # Native descriptor storage: 15 float64 per node. One 4 x 4 complex128 macro record per time step.
    def __init__(self, descriptors):
        self.descriptors=descriptors
        self.macro=np.zeros((T,4,4),complex)
        self.read_bytes=0;self.write_bytes=0
    def load(self,t):
        v=self.descriptors[t*N:(t+1)*N];self.read_bytes+=v.nbytes;return v
    def store(self,t,x):
        self.macro[t]=x;self.write_bytes+=x.nbytes
class ONLCPU:
    # Fused mathematical instruction: descriptor -> continuous four operations -> weighted reduction.
    # This is Python/NumPy emulation, not an ISA-level or RTL implementation.
    def execute(self,ram,tau,o):
        for t in range(T):
            x=ram.load(t)
            y=closed(x,tau,o)
            ram.store(t,np.einsum('n,nij->ij',x[:,11],y))
        return ram.macro
# Faster vectorized equivalent kernel to expose output materialization vs streaming in a batched backend.
def native_batched(tau,o):
    y=closed(D,tau,o).reshape(T,N,4,4)
    return np.einsum('tn,tnij->tij',D[:,11].reshape(T,N),y)
def ordinary_stream(tau,o):
    # Same mathematics and scheduling, without virtual CPU/RAM objects.
    out=np.empty((T,4,4),complex)
    for t in range(T):
        x=D[t*N:(t+1)*N];out[t]=np.einsum('n,nij->ij',x[:,11],closed(x,tau,o))
    return out
results={'nodes':len(D),'descriptor_bytes':D.shape[1]*D.itemsize,'models':{},'control_checks':controls(D),'feedback_trace_checks':ck,'assumptions':'Trace replay with R03 reference; 15 float64 descriptor; 16 complex128 coefficients per local four-operation output; local outputs are not externally written in fused logical traffic model; no cache or clock assumptions; all models simulated on current CPU.'}
for name,tau,o in models:
    ram=ONLRAM(D);cpu=ONLCPU();out=cpu.execute(ram,tau,o);ref=native_batched(tau,o);match=ordinary_stream(tau,o)
    # Cross-check a deterministic subset spanning all time intervals via original quadrature.
    sub=D[::64];qerr=float(np.max(np.abs(closed(sub,tau,o)-quad(sub,12,tau,o))))
    results['models'][name]={'macro_scalar':out.mean(axis=0)[:,0].real.tolist(),'max_stream_vs_batched':float(np.max(np.abs(out-ref))),'max_vs_ordinary_stream':float(np.max(np.abs(out-match))),'sample_quadrature_error':qerr,'fused_emulator_ms':bench(lambda:cpu.execute(ONLRAM(D),tau,o),3),'ordinary_stream_ms':bench(lambda:ordinary_stream(tau,o),3),'ordinary_batch_ms':bench(lambda:native_batched(tau,o),5)}
# Validate feedback recurrence using OONL macro outputs and R03 generator's reported final feedback.
y=native_batched(1,True);q=0.
for x in y:
    q=.6*q+.4*np.tanh((x[3,0]+x[3,1:]@np.array([.2,.3,.4])).real-.6)
results['feedback_replay_error']=float(abs(q-ck['feedback_final']))
# RAM traffic: model logical transfers, not DRAM/cache counters. Materialized pipeline writes and reads full local output.
local_bytes=len(D)*4*4*16;macro_bytes=y.nbytes;inp=D.nbytes
fused=inp+macro_bytes;materialized=fused+2*local_bytes
results['traffic']={'descriptor_read':inp,'local_output_bytes':local_bytes,'macro_write':macro_bytes,'materialized_total':materialized,'fused_total':fused,'reduction_fraction':1-fused/materialized,'factor':materialized/fused,'matched_standard_fused_total':fused,'materialized_peak_explicit_arrays':inp+local_bytes+macro_bytes,'streamed_peak_explicit_arrays_if_descriptors_resident':inp+N*4*4*16+macro_bytes,'streamed_peak_explicit_arrays_if_inputs_streamed':N*D.shape[1]*8+N*4*4*16+macro_bytes}
# R03 division series adaptive work. Schedule an illustrative 16-lane execution engine, one term per lane per abstract step.
a,b,v,w,al,be,ga=fields(D,1,True);r2=np.sum(w*w,axis=1);q=r2/(b*b);dot=np.sum(v*w,axis=1);cross=1j*np.cross(v,w);mu=al/3;nu=be/3;k=ga/9;m=mu[:,None]*v
coef0=np.maximum(abs(a*b),np.max(abs(b[:,None]*m),axis=1));coef2=np.maximum(3*abs(k*dot),np.max(abs(3*(a*nu)[:,None]*w+3*k[:,None]*cross),axis=1));L=np.ones(len(D),int)
while True:
    bound=(coef0+coef2)*q**L/(b*b*(2*L+1)*(1-q));mask=bound>1e-10
    if not np.any(mask):break
    L[mask]+=1
lanes=16;fixed=int(len(L)//lanes*L.max());masked=int(L.reshape(-1,lanes).max(axis=1).sum());local_sorted=int(np.sort(L.reshape(T,N),axis=1).reshape(-1,lanes).max(axis=1).sum());ideal=int(np.ceil(L.sum()/lanes))
results['schedule']={'lanes':lanes,'term_count_fixed':int(len(L)*L.max()),'term_count_adaptive':int(L.sum()),'fixed_abstract_steps':fixed,'masked_original_order_steps':masked,'sorted_within_macro_step_steps':local_sorted,'perfect_load_balance_lower_bound':ideal,'masked_factor':fixed/masked,'local_sorted_factor':fixed/local_sorted,'ideal_factor':fixed/ideal,'max_analytic_bound':float(bound.max()),'excluded':'field generation, selector, sort, load/store, interconnect, reduction, clock rate and hardware resource cost. Identical scheduling available to conventional accelerator.'}
# Isolated actual timings of OONL reference quadrature and analytic, same outputs.
results['reference_quadrature_ms']=bench(lambda:macro(D,quad(D,12),T),3)
results['reference_analytic_ms']=bench(lambda:macro(D,closed(D),T),5)
(P/'results.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
