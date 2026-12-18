from pathlib import Path
import csv, datetime as dt, numpy as np, hashlib, struct, json, time, platform, statistics
p=Path(__file__).parent
rows=list(csv.DictReader((p/'usgs.csv').open()))
def epoch(s):
    delta=dt.datetime.fromisoformat(s.replace('Z','+00:00'))-dt.datetime(1970,1,1,tzinfo=dt.timezone.utc)
    return (delta.days*86400+delta.seconds)*1000+delta.microseconds//1000
def score(a,b):
    d=np.asarray(a,dtype='float64')-np.asarray(b,dtype='float64')
    return {'mae':float(np.mean(abs(d))),'max':float(np.max(abs(d)))}
t=np.array([epoch(r['utc'])//1000 for r in rows],dtype='int64')
i=2; origin=t[i]; delta=t-origin
abs32=(t.astype('float32')-np.float32(origin)).astype('float64')
abs64=t.astype('float64')-float(origin)
local32=delta.astype('float32')
assert np.array_equal(local32,delta)
# source state: source id, signed offset, scale; sign is implicit in offset, zero state is center.
# classical centered implementation has exactly the same numerical encoding.
tm=np.array([epoch(r['utc_ms']) for r in rows if r['utc_ms']],dtype='int64')
om=epoch(rows[i]['utc_ms']); exactms=tm-om
ms32=(tm.astype('float32')-np.float32(om)).astype('float64')
ms64=tm.astype('float64')-float(om)
localms=exactms.astype('float32')
dynamic_origin=(tm//86400000)*86400000
dynamic_delta=tm-dynamic_origin
# exact adaptive local blocks: integer millisecond offsets
assert np.array_equal(dynamic_origin+dynamic_delta.astype('int32').astype('int64'),tm)
# geodesic distances on a spherical Earth, same model in all methods
lat=np.array([float(r['lat']) for r in rows]); lon=np.array([float(r['lon']) for r in rows])
def dist(a,b,da,db):
    a,b,da,db=[np.deg2rad(x) for x in (a,b,da,db)]
    h=np.sin(da/2)**2+np.cos(a)*np.cos(b)*np.sin(db/2)**2
    return 6371000*2*np.arcsin(np.sqrt(np.clip(h,0,1)))
# evaluate rounding of coordinates only; common binary64 geodesic evaluation
ref=dist(lat[i],lat,lat-lat[i],lon-lon[i])
lat32=lat.astype('float32').astype('float64'); lon32=lon.astype('float32').astype('float64')
globdist=dist(lat32[i],lat32,lat32-lat32[i],lon32-lon32[i])
dla=(lat-lat[i]).astype('float32').astype('float64'); dlo=(lon-lon[i]).astype('float32').astype('float64')
locdist=dist(lat[i],lat[i]+dla,dla,dlo)
# scaled integer coordinates, published 0.001 degree and 0.1 km resolution
coord=np.array([[round(float(r['lat'])*1000),round(float(r['lon'])*1000),round(float(r['depth_km'])*10)] for r in rows],dtype='int64')
offset=coord-coord[i]; assert np.max(abs(offset))<32768
assert np.array_equal(coord[i]+offset.astype('int16'),coord)
# data fidelity experiment, no encryption or hash security claim
h_abs=[hashlib.sha256(struct.pack('>q',int(x))).hexdigest() for x in t]
h_rel=[hashlib.sha256(struct.pack('>qi',int(origin),int(x))).hexdigest() for x in delta]
assert len(set(h_abs))==len(set(h_rel))==len(t)
# context collision when only zero residual is serialized across distinct source origins
shared=len({hashlib.sha256(struct.pack('>i',0)).digest() for x in t})
tagged=len({hashlib.sha256(struct.pack('>qi',int(x),0)).digest() for x in t})
# equivalent classical tagged encoding is byte-identical
# CPU microbench, repeated real rows only; kernel and full conversion measured separately
N=800000
T=np.resize(t,N); D=(T-origin).astype('int32'); expected=T-origin
def bench(fn):
    fn(); times=[]
    for _ in range(15):
        a=time.perf_counter_ns(); z=fn(); times.append((time.perf_counter_ns()-a)/1e6)
        assert z.shape==(N,)
    return round(statistics.median(times),4)
def classic(): return T-origin
def local(): return D.astype('int64')
def full(): return (T-origin).astype('int32').astype('int64')
assert np.array_equal(classic(),local()) and np.array_equal(full(),expected)
benchmarks={k:bench(v) for k,v in [('absolute_int64_subtract',classic),('centered_preencoded_int32_decode',local),('centered_encode_decode',full)]}
res={'n':len(rows),'origin':rows[i]['id'],'timestamp_seconds':{'fp32_absolute':score(abs32,delta),'fp64_absolute':score(abs64,delta),'source_fp32':score(local32,delta),'classical_centered_fp32':score(local32,delta)},'millisecond_subset':{'n':len(tm),'absolute_fp32_ms':score(ms32,exactms),'absolute_fp64_ms':score(ms64,exactms),'fixed_source_fp32_ms':score(localms,exactms),'daily_source_int32_ms':score(dynamic_delta.astype('int32'),dynamic_delta),'fixed_source_int64_ms':score(exactms,exactms)},'distance_m':{'absolute_fp32_coords':score(globdist,ref),'source_fp32_coords':score(locdist,ref),'classical_centered_fp32_coords':score(locdist,ref)},'int16_coordinate_roundtrip':bool(np.array_equal(coord[i]+offset.astype('int16'),coord)),'counting':{'traditional_indices':list(range(1,len(rows)+1)),'zero_indices':list(range(len(rows))),'relative_source_indices':list(range(-i,len(rows)-i))},'storage_seconds_bytes':{'absolute_int64':8*len(t),'source_int32_with_one_int64_anchor':4*len(t)+8},'hash_distinct':{'absolute':len(set(h_abs)),'source':len(set(h_rel)),'zero_without_context':shared,'zero_with_context':tagged},'cpu':{'n_repeated':N,'median_ms':benchmarks,'python':platform.python_version(),'numpy':np.__version__,'platform':platform.platform()},'ulp_seconds_absolute_fp32':float(np.spacing(np.float32(origin))),'ulp_seconds_local_fp32_max':float(np.spacing(np.float32(max(abs(delta))))),'records':[{'id':r['id'],'relative_seconds':int(d),'fp32_absolute_seconds':float(g),'distance_m':float(v),'absolute_fp32_distance_m':float(w),'source_fp32_distance_m':float(z)} for r,d,g,v,w,z in zip(rows,delta,abs32,ref,globdist,locdist)]}
(p/'results.json').write_text(json.dumps(res,indent=2))
print(json.dumps(res,indent=2))
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.exceptions import InvalidTag
import os
aes=AESGCM(AESGCM.generate_key(bit_length=256))
aad=b'EX21 timestamps UTC seconds'
plain_abs=struct.pack('>8q',*map(int,t))
plain_src=struct.pack('>q8i',int(origin),*map(int,delta))
def enc_test(payload):
    nonce=os.urandom(12); encrypted=aes.encrypt(nonce,payload,aad)
    decoded=aes.decrypt(nonce,encrypted,aad)
    assert decoded==payload
    tamper=False
    try: aes.decrypt(nonce,encrypted[:-1]+bytes([encrypted[-1]^1]),aad)
    except InvalidTag: tamper=True
    assert tamper
    return decoded, len(nonce)+len(encrypted)
a,sa=enc_test(plain_abs); b,sb=enc_test(plain_src)
o,*ds=struct.unpack('>q8i',b)
assert tuple(o+x for x in ds)==struct.unpack('>8q',a)==tuple(t)
res['aes_gcm']={'absolute_bytes_with_nonce_and_tag':sa,'source_bytes_with_nonce_and_tag':sb,'both_roundtrip':True,'both_reject_one_bit_tamper':True,'security_improvement_established':False}
(p/'results.json').write_text(json.dumps(res,indent=2))
print(res['aes_gcm'])
