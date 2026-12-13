"""两根轴的条件延拓、根号次数及熵费。有限近邻隐变量格，不作 YM 近似。"""
from itertools import product
from math import log

import numpy as np
from scipy.special import logsumexp


def spins(n):
    return np.asarray(list(product((-1,1),repeat=n)), dtype=int)


def entropy(w):
    a = w[w>0]
    return -(a*np.log(a)).sum()


def information(p):
    return entropy(p.sum(0))+entropy(p.sum(1))-entropy(p)


def log_w_open(c, beta, lam, q):
    # 2q × 2q 个原点，各读两条正边和一个观测。最外两条重复壁不作为锚点。
    m = 2*q
    states = spins(m+1)
    vertical = states[:,:-1] @ states[:,:-1].T
    horizontal = np.sum(states[:, :-1]*states[:, 1:],axis=1)
    w = np.zeros(len(states))
    for j in range(m):
        anchor = np.tile(c[j%2,:], q)
        e = beta*horizontal+lam*(states[:, :-1]@anchor)
        w = logsumexp((w+e)[:,None]+beta*vertical,axis=0)
    return logsumexp(w)


def run(beta, lam, q):
    # C 是 2×2 实现，在压强差中可省一切两端计数一致的归一项。
    obs = spins(4).reshape(-1,2,2)
    y = obs.copy()
    bonds = (y*np.roll(y,1,axis=1)+y*np.roll(y,1,axis=2)).sum((1,2))
    logw = beta*bonds[None,:]+lam*(obs.reshape(-1,4)@y.reshape(-1,4).T)
    logZ = logsumexp(logw)
    logwc = logsumexp(logw,axis=1)
    pc = np.exp(logwc-logZ)
    y_given_c = np.exp(logw-logwc[:,None]).reshape(-1,4,4)
    m = 2*q+1
    strips = np.indices((4,)*m).reshape(m,-1)
    idx0 = (2**np.arange(m)) @ (strips%2)
    idx1 = (2**np.arange(m)) @ (strips//2)
    cost = 0.
    ext = []
    for c,P,w in zip(obs,y_given_c,pc):
        # 给定 C，x 轴前后两壁即两根双比特变量。相邻条转移交替取向。
        probs = P.sum(1)[strips[0]]
        for i in range(2*q):
            p = P if i%2==0 else P.T
            probs *= p[strips[i],strips[i+1]]/p.sum(1)[strips[i]]
        if abs(probs.sum()-1)>1e-10:
            raise ValueError("x 条件转移质量")
        pair = np.zeros((2**m,2**m))
        pair[idx0,idx1] = probs
        wall_x, wall_y = information(P), information(pair)
        if abs(entropy(probs)-entropy(P.sum(1))-q*(entropy(P)-wall_x))>1e-9:
            raise ValueError("SC3 第一根轴")
        # y 轴再作 q 个周期。两个半周没有内部，所以两次条件熵均取等。
        hxy = entropy(pair.sum(1))+q*(entropy(probs)-wall_y)
        predicted = entropy(P)-wall_x-wall_y/q
        if hxy/q**2 < predicted-1e-10:
            raise ValueError("U3 高层费用")
        lw = log_w_open(c,beta,lam,q)
        expected_local = np.sum(P*logw[len(ext)].reshape(4,4))
        if lw/q**2 < expected_local+hxy/q**2-1e-9:
            raise ValueError("逐 C 条件配分方向")
        ext.append(lw/q**2)
        cost += w*(wall_x+wall_y/q)
    bound = logsumexp(ext)+cost
    if bound < logZ-1e-9:
        raise ValueError("O8 双轴开根次数")
    return logZ,bound,cost


if __name__ == "__main__":
    count = 0
    for q,b,l in product((2,3),(-.9,-.22,0.,.35,.8),(0.,.4,1.1)):
        v,u,c = run(b,l,q)
        count += 1
        if (b,l)==(.35,.4):
            print(f"重复 {q}×{q}，短盒 log Z={v:.8f}，逐级上端 {u:.8f}，信息费用 {c:.8f}")
    print(f"{count} 组非均匀条件表通过，含正负近邻作用。有限格仅检验延拓与根次。")
