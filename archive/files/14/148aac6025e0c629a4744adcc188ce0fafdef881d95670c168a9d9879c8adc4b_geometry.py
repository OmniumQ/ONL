import numpy as np
M=('ONL','OMNL','OONL','ONNL+')
# Ω₀ is shared reference; labels are not periodically shifted. Zero fibers share base coordinate.
labels=('−2','−1','−0','Ω₀','+0','+1','+2')
base=np.array([-2,-1,0,0,0,1,2],float)
# All models retain all fields. 8 events, 6 visible selectable, 2 latent.
# label, upper direction, local sign, radius, angle
E=[(0,-1,-1,.5,0),(2,-1,1,1,.3),(2,1,-1,2,1.2),(4,-1,1,.5,2),(4,1,-1,1,3),(6,1,1,2,4),(2,1,1,.5,.6),(4,-1,-1,2,2.6)]
L=np.array([e[0] for e in E]); U=np.array([e[1] for e in E]); S=np.array([e[2] for e in E]); R=np.array([e[3] for e in E]); T=np.array([e[4] for e in E]);
N=64; masks=np.arange(N); bits=(masks[:,None]>>np.arange(6))&1; A=np.pad(bits,((0,0),(0,2))).astype(bool); B=A.copy(); classic=A[:,None,:]&B[None,:,:]
shadow=lambda x: np.stack([np.any(x[...,L==i],axis=-1) for i in range(7)],axis=-1)
# Feature map is rooted, injective on tested events, all fields retained in all models.
# Each model changes the metric by an explicit positive weight, not by removing ontology.
weights={'ONL':(1,1,1,1),'OMNL':(2,1,1,1),'OONL':(1,1,2,1),'ONNL+':(1,1,2,2)}
def dist(m,c,d=32):
 w=weights[m]; th=T+c*(.2*U+.1*S); rad=R*(1+.1*c*S)
 j=np.arange(1,d+1); ang=th[:,None]*j; h=np.concatenate((np.cos(ang),np.sin(ang)),axis=1)*np.tile(2.**(-j/2),2)
 # signed zero fiber labels are internal, not distinct spatial centers
 z=np.where(L==2,-1,np.where(L==4,1,0))
 x=np.column_stack((base[L],.25*z,.3*w[0]*U,.3*w[1]*S,.4*w[3]*rad,.5*w[2]*rad[:,None]*h))
 return np.linalg.norm(x[:,None,:]-x[None,:,:],axis=-1)
