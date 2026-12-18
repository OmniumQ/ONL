import json,numpy as np
from pathlib import Path
from r03_reference import data,mat
P=Path(__file__).parent
X,_=data(64,256);X=X[::16];N=len(X)
v=X[:,2:5];w=X[:,5:8];w/=np.linalg.norm(w,axis=1)[:,None]
A=mat(np.column_stack((X[:,0],v)));B=mat(np.column_stack((np.zeros(N),w)));Z=np.zeros_like(B);I=np.eye(2)
# Same decorated zero operator independent of source label. Erasing internal state is a different model.
ops=[A+B,A-B,A@B,A@np.linalg.inv(B)];scalar_zero=[A+Z,A-Z,A@Z];norm=lambda x:np.linalg.norm(x,axis=(-2,-1))
r={'N':N,'source_label_vs_zero_label_max_error':max(float(np.max(abs(a-b))) for a,b in zip(ops,[A+B,A-B,A@B,A@np.linalg.inv(B)])),'erasure_max_Frobenius_differences':{n:float(norm(a-b).max()) for n,a,b in zip(['add','subtract','multiply'],ops,scalar_zero)},'true_zero_division_defined':0,'decorated_zero_division_defined':N,'inverse_residual':float(np.max(abs(B@np.linalg.inv(B)-I))),'ordinary_inverse_identity_error':float(np.max(abs(B@np.linalg.inv(B)-I))),'source_identity_vs_ordinary_I_min_Frobenius_difference':float(norm(B-I).min())}
(P/'zero_control.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
