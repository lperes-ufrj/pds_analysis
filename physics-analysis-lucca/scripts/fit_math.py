import numpy as np

DT = .016
FAST = .006
TIME = np.arange(1024) * DT

def solution(slow, fast, target):
    ss,ff,sf=slow@slow, fast@fast, slow@fast
    ys,yf=slow@target,fast@target
    candidates=[(max(ys/ss,0),0), (0,max(yf/ff,0))]
    determinant=ss*ff-sf*sf
    if determinant>1e-12*ss*ff:
        a=(ys*ff-yf*sf)/determinant
        b=(yf*ss-ys*sf)/determinant
        if a>=0 and b>=0:
            candidates.append((a,b))
    return min((float(np.linalg.norm(target-a*slow-b*fast)**2),a,b) for a,b in candidates)

