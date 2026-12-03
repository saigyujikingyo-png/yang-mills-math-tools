# 渐变换接的正配分比、有限步偏差与旧梯复读

2026-12-03，资料线。目标为普通 Wilson 热纯度 \(p=Z(2m)/Z(m)^2\) 的下端。这里有两种抽样合同。第一种能在已有 97 个窗口上复读，需要各子梯在保存时刻服从窗口的乘积平衡律。第二种从真正的两张普通圆起步，允许所有中间核只走有限步，不要求中间状态已经平衡。

**复读结果。** 在 \(12^3\times6,\ \beta=2.299188\) 的 64 份生产梯上，逐窗把四左四右的标签改成三左五右，所得正向配分比估值为 **0.59266521**。反向估计的是 \(1/p\)，得 **0.79768242**。后者低于物理下限 1，反映抽样波动。按固定规则和理想平衡假设，正向单项 Markov 下端的代入值为 **0.02963326**。这是旧档上的探索性复读，远未达到扩盒要求。未把一次估计当作真实自由能，亦未从往返次数推出平衡。

## 1. 对称化的相邻窗正比率

沿用[真实缝合几何](../../../../scalar/mixed_paired_cold_absolute.md)，每个未启用的接缝时间链接按归一 Haar 积掉。将所有耦合不变的部分收进参考测度，得到
\[
 Z(t)=\int e^{t W(x)}\,d\nu(x),\quad F(t)=\log Z(t),\quad
 W=\beta(S_c-S_d),\quad \mu_t=e^{tW-F(t)}\nu .
\]
本稿内 \(t\) 是换接参数，\(Z(1)/Z(0)=p\)。格上 \(W\) 有界，令 \(B=\sup W-\inf W\)。一步宽 \(h=1/M\)，相邻点 \(a,b=a+h\)。各取 \(n\) 个独立的 \(\mu_a,\mu_b\) 样本，合并并随机打乱，设 \(v_i=e^{h W_i}\)，\(e_j(v)\) 为 \(2n\) 个数的初等对称多项式，\(E_j=e_j/\binom{2n}j\)。定义
\[
             R^+=E_{n+1}/E_n,\qquad R^-=E_{n-1}/E_n.                \tag{1}
\]
**有限样本恒等式。** 记 \(P_j\) 为池中恰有 \(j\) 个右窗样本的随机排列律，\(r=Z(b)/Z(a)\)。相对于全左窗乘积律，\(dP_j/dP_0=E_j/r^j\)。故
\[
 \frac{dP_{n+1}}{dP_n}=R^+/r,\qquad
 \frac{dP_{n-1}}{dP_n}=rR^-,\qquad
 E_{P_n}R^+=r,\quad E_{P_n}R^-=1/r.
\]
这两个统计量均为正，且无需拟合局部自由能。也可先在有标签样本中取左窗的 \(v_i\) 平均，再给定无序池取条件期望。固定池时，右窗标签集合 \(I\) 按 \(\prod_{i\in I}v_i\) 加权。把每个左窗依次加入 \(I\) 得 \((n+1)e_{n+1}/(n e_n)\)，恰为 \(R^+\)。因此其方差不超过原左窗均值。若 \(n=1\)，正向就是两个 \(v_i\) 的调和平均。

**如何连乘。** 一个生产子梯有 13 个窗口。每个窗口有来自 8 条独立梯的场，取 0–3 号给出向右一步的左池，取 4–7 号给进入该窗的右池。每个场只用一次。给定每条梯选用的保存时刻，同一时刻的 13 个窗口须具有乘积平衡律。不同梯可选不同时刻。于是 12 个边比对这次选择独立，乘积的期望恰为该段配分比。对多次选择先在**每段内算术平均乘积**，再乘八段的平均。各段原始随机流独立，所以总量仍然无偏。不同时间选择之间可以高度相关。没有把相邻边重复使用同一份场，也没有把整梯时间记录当作独立样本。

## 2. 波动和对数偏差的有限网格证书

令 \(a_j=jh\)。对一次固定时间选择，得正向全梯乘积 \(X\)。由上述条件平均及独立性，
\[
 1+\frac{\operatorname{Var}X}{p^2}
 \le\prod_{j=0}^{M-1}
 \left[1+\frac{\exp(F(a_{j+2})-2F(a_{j+1})+F(a_j))-1}{n}\right]
 \le e^{hB}.                                                       \tag{2}
\]
确实，左窗 \(e^{hW}\) 的二阶矩只多走一个窗口。凸性给各二阶差非负，总和为 \(F(1+h)-F(1)-F(h)+F(0)\le hB\)。最后一个虚拟点只用来证明，有限格无需采样该点。平均多种时刻的选择不会增大这个统一二阶矩界，段间独立时可仍按原段乘回。更细地，令 \(d_j\) 为式内二阶差，则 \(\sum d_j\le hB,\ \sum(e^{d_j}-1)\le e^{hB}-1\)，故也可取 \(1+\operatorname{Var}X/p^2\le\exp((e^{hB}-1)/n)\)。

这给出一个避免直接单缝指数损失的充分规模。只要能独立取得各窗的真平衡样本，\(M\) 与 \(B\) 同阶即可把相对二阶矩界限在常数内，增加 \(n\) 还能收紧。原生产盒两组各 \(6L^3\) 张缝面，所以可取 \(B=24\beta L^3=95351.924736\)。\(M=96\) 时该最坏界的 \(hB=993.249216\)，不能用来认证原梯精度。这个成本指平衡样本数，未给 Wilson 取样器的混合复杂度。

**正反向日志有可观测的偏差上限。** Newton 不等式给 \(R^+R^-\le1\)。令 \(T=(\log R^+-\log R^-)/2,\ G=-\log(R^+R^-)\)。由 (1)
\[
 \log r-E\log R^+=D(P_n\Vert P_{n+1}),\qquad
 -E\log R^--\log r=D(P_n\Vert P_{n-1}).
\]
于是
\[
   |ET-\log r|\le EG/2,\qquad
   EG\le D(\mu_a\Vert\mu_b)+D(\mu_b\Vert\mu_a)
        =h(F'(b)-F'(a)).                                         \tag{3}
\]
后式来自打乱标签前只改变一个样本的分布，再用相对熵的数据处理。全梯右端精确望远镜到 \(h(F'(1)-F'(0))\)。这是对**期望**的确定性结论，实测 \(G\) 仍有统计误差。

**常数 \(1/2\) 的饱和例。** 取两点正律，左窗高点概率 \(\epsilon\downarrow0\)，右窗高点概率固定为 \(q\in(0,1)\)。它们就是指数倾斜，令两点的 \(hW\) 差为 \(\log[q(1-\epsilon)/(\epsilon(1-q))]\) 即可。打乱后充分统计量是高点总数，\(P_{n+k}\) 对应 \(\operatorname{Bin}(n-k,\epsilon)+\operatorname{Bin}(n+k,q)\) 的独立和。\(D(P_n\Vert P_{n+1})\) 有有限极限，\(D(P_n\Vert P_{n-1})=q^n\log(1/\epsilon)+O(1)\)，后项来自恰有 \(n\) 个高点。因此 \(|ET-\log r|/EG\to1/2\)。若只给正律与两向对数，不能统一缩小该系数。这里允许斜率振幅随例子增长。取 \(n=4,q=0.9,\epsilon=10^{-7},10^{-16},10^{-33}\) 时，直接二项卷积依次给 0.405102、0.459665、0.480665。

## 3. 真起点的渐变换接，不要求各窗平衡

保留全部内部场和两套接缝时间链接。从 \(X_0\sim\mu_0\) 出发，依次计算 \(hW(X_j)\)，到 \(a_{j+1}\) 后作任意保 \(\mu_{a_{j+1}}\) 的更新。最后一个更新可省。记总功 \(\mathcal W=h\sum_{j=0}^{M-1}W(X_j)\)。反向路径从 \(\mu_1\) 起步，按逆序使用各个中间核关于自身窗口的伴随。对齐时间顺序后，路径律 \(P_F,P_R\) 满足
\[
 \frac{dP_R}{dP_F}=e^{\mathcal W}/p,\qquad
 E_F e^{\mathcal W}=p,\qquad
 \boxed{E_F\min(1,e^{\mathcal W})\le p.}                           \tag{4}
\]
逐层代入 \(\mu_i(dx)K_i(x,dy)=\mu_i(dy)K_i^*(y,dx)\)，中间配分消去。即使每层只作一步，成立性不变。反向若是顺扫热浴，须将各单键条件更新逆序。把该路径作为换标提议并按 \(\min(1,e^{\mathcal W})\) 接受，在两标签等先验、两种未归一端点权下满足详细平衡。固定四端片时把 \(p\) 改成相应的条件配分比即可；此时统计对象与全局单缝纯度不同。可把这种保平衡步接到[同起点四臂上界](../net-orbit/PROOF.md)，仍须按该处要求使用真实外根与其内部场。

**有限步会损失多少。** 假定各中间核的伴随在对应 \(L^2_0(\mu_j)\) 上的算子范数至多 \(\rho\)，令 \(x=hB,\ \rho e^{x/2}<1\)。本稿的条件界为
\[
 D(P_F\Vert P_R)\le x\left(1+\frac{\rho e^x}{1-\rho e^{x/2}}\right)=:d,
 \qquad E_F\min(1,e^{\mathcal W})\ge
       \min(1,p)(1-\sqrt{d/2})_+.                                 \tag{5}
\]
证明如下。以 \(\eta_j\) 表示当前场律，\(u_j=\sqrt{\chi^2(\eta_j\Vert\mu_j)}\)，\(v_j=\sqrt{\chi^2(\mu_{j-1}\Vert\mu_j)}\)。由换测度和伴随收缩
\[
 u_0=0,\quad u_j\le\rho(e^{x/2}u_{j-1}+v_j),\quad
 \sum_{j=1}^{M-1}v_j^2\le xe^x .
\]
最后一个界用 \(\log(1+v_j^2)=F(a_{j-2})-2F(a_{j-1})+F(a_j)\) 及 (2) 的倒向望远镜。几何卷积给 \(\|u\|_{\ell^2}\le\rho\sqrt{xe^x}/(1-\rho e^{x/2})\)。在同一小区间，概率密度比至多 \(e^x\)，故以方差的最小平方误差表示，\(\sum_j h^2\operatorname{Var}_{\mu_j} W\le h e^x\int_0^1F''(t)dt\le xe^x\)。将 \(\log p-E_F\mathcal W\) 分为凸函数左矩形误差和 \(\sum_j h(E_{\mu_j}W-E_{\eta_j}W)\)，前者至多 \(x\)，后者用两次 Cauchy 即得。最后用 \(\int\min(dP_F,p\,dP_R)\ge\min(1,p)(1-\operatorname{TV}(P_F,P_R))\) 以及 Pinsker。这里 \(\rho\) 是额外输入，旧梯的往返数不能提供它。

如果只需要实际的正下端，可直接用 (4)，不需要 (5) 的速率假设。对 \(N\) 个独立真起点及独立路径的 \(Y_i=\min(1,e^{\mathcal W_i})\)，\((\gamma\prod_iY_i)^{1/N}\) 是单侧 \(1-\gamma\) 下置信界。即使全部 \(Y_i=1\)，在 \(\gamma=0.05\) 下，24 和 32 个起点的最佳读数也仅为 0.88265、0.91063。要达到 0.9336 至少需 44 个，达到 0.94636 至少需 55 个。这仅限制该乘积读法。旧 24 根保存的是端片，无法从它们复原 (4) 的真实完整起点或已行路径。97 窗中的行者也没有按这条单向协议运行。

## 4. 64 个原梯文件的复算

[原设计](../../../../scalar/mixed_paired_cold_absolute_data/design.md)为八段、每段八梯，每梯 13 窗、256 个保存时刻。原采样器[先交换再按窗口存分数](../../../../scalar/mixed_paired_cold_absolute.cpp)，原始档案与[64 个压缩文件散列](../../../../scalar/mixed_paired_cold_absolute_data/sha256.json)相符。对梯号 \(r=0,\dots,7\) 选记录 \((t+kr)\bmod256\)，遍历 \(t,k=0,\dots,255\)。这是同一批档案上的确定性平均，65,536 个时刻组合不算作独立样本。用 4 左 4 右的 (1)，每段先平均正乘积，再跨段相乘。

| 读数 | 正向 | 反向 |
|---|---:|---:|
| 八段的对数算术均值之和 | −0.52312560 | −0.22604473 |
| 指数还原，分别估 \(p\) 和 \(1/p\) | 0.59266521 | 0.79768242 |
| 先取对数再平均的全程结果 | −23.82480143 | −23.17865314 |
| 任一段中最大单个组合对其段和的份额 | 13.32% | 7.58% |

式 (3) 的全梯中心估值为 \(-0.32307415\)，全梯 \(G\) 的估值 47.00345，显示直接取对数的方向性代价很大。正向只用同一时刻 \(k=0\) 时，得到 \(\log\hat p=-3.01179\)。作为灵敏度检查，按固定随机种子 265 另洗牌保存时刻和各窗口出入池，256 批的结果为 \(-0.64571\)。原来[相邻 Bennett 与多态 Bennett](../../../../scalar/mixed_paired_cold_absolute.md)的 \(\log p\) 分别为 \(-0.4894,-0.3742\)。这些结果同源，不能选高值代替联合推断。

对预先固定的正向规则，乘积平衡前提下 \(\Pr(\gamma\hat p>p)\le\gamma\)。若另有整份记录与理想平衡记录的总变差上端 \(\epsilon\)，真实失效概率至多 \(\gamma+\epsilon\)。可以将 64 条梯分别在其首个保存时刻与平衡场耦合，之后用相同随机更新，故 \(\epsilon\) 可取各梯首刻总变差上端之和，截于 1。无需对后续 256 行逐行再付误差。现档没有该上端。浮点复算使用原有 14 位有效数字的保存分数，未作区间舍入证明。

从工作树根目录运行以下只读复算。

~~~python
import hashlib, json, sys
import numpy as np
from scipy.special import logsumexp
sys.path.insert(0, "scalar")
import mixed_paired_cold_absolute as a

hashes = json.loads((a.DIR/"sha256.json").read_text())
names = [f for f in hashes if f.endswith(".txt.gz")]
assert len(names) == 64
assert all(hashlib.sha256((a.DIR/f).read_bytes()).hexdigest() == hashes[f] for f in names)
S = np.array([[a.read(s,r)[0] for r in range(8)] for s in range(8)])/96

def logs(v):
    c = v.mean(-1)
    E = np.zeros(v.shape[:-1]+(6,))
    E[...,0] = 1
    for x in np.moveaxis(np.exp(v-c[...,None]), -1, 0):
        E[...,1:] += x[...,None]*E[...,:-1]
    f = c+np.log(1.25*E[...,5]/E[...,4])
    b = -c+np.log(1.25*E[...,3]/E[...,4])
    assert np.max(f+b) <= 1e-11
    return f,b

def audit(shuffle=False):
    rng = np.random.default_rng(265)
    rows = []
    for k in range(256):
        times = (np.arange(256)[None,:]+k*np.arange(8)[:,None]) % 256
        if shuffle:
            times = np.array([rng.permutation(256) for _ in range(8)])
        x = np.take_along_axis(S,times[None,:,:,None],axis=2)
        if shuffle:
            order = np.argsort(rng.uniform(size=(8,8,1,13)),axis=1)
            x = np.take_along_axis(x,order,axis=1)
        v = np.concatenate((x[:,:4,:,:-1],x[:,4:,:,1:]),axis=1).transpose(0,2,3,1)
        f,b = logs(v)
        rows.append([f.sum(-1),b.sum(-1)])
    out = np.concatenate(rows,axis=2)
    val = (logsumexp(out,axis=2)-np.log(out.shape[2])).sum(1)
    print("log of averages",val,"estimates",np.exp(val))
    print("same times", (logsumexp(rows[0],axis=2)-np.log(256)).sum(1))
    print("average logs",out.mean(2).sum(1),"G",-out.mean(2).sum())
    print("largest share",np.exp(out.max(2)-logsumexp(out,2)).max(1))

audit()
audit(True)
~~~

## 5. 原文核查与实证迁移

* [Dupuis、Liu、Plattner、Doll，§4 第 10–11 页](https://arxiv.org/pdf/1110.4984#page=10)给固定样本的温度排列条件权。式 (1) 只用两个温度，按右标签数合并排列，进而比较不同占用数的无序池。这里不需要真的让交换率趋于无穷。
* [Neal，第 4–5 页式 (7) 附近及 §2](https://arxiv.org/pdf/math/0511216#page=5)区分普通桥接样本比、退火重要性抽样和链接重要性抽样。式 (4) 用路径比，有限步无偏只要求正确起点与保平衡中间核。[Nilmeier 等，式 (6)–(12)](https://arxiv.org/pdf/1105.2278#page=3)给路径详细平衡及接受率。式 (5) 的有限步损失另由本稿的指数族和收缩推导。
* [OpenAI，完美匹配计数 §8.1 式 (8.1)–(8.4)、第 36–37 页](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-Fully-Polynomial-Randomized-Approximation-Scheme-for-Perfect-Matchings-in-General-Graphs-September-23-2026/main.pdf#page=33)把配分写成逐层正比率乘积，利用每个匹配共有的顶点因子重标，最后按首次近似抽样失配计费。本稿对每个八元池先减共同对数中心 \(c\)，按 \(E_j(e^{-c}v)=e^{-jc}E_j(v)\) 精确还原相邻比，并把整梯误差只计到首个保存时刻。原图匹配采样器的混合界不适用于 Wilson 链。
* [Claude（Anthropic），无自旋模自举 §2.2 式 (2.4)–(2.6)](https://hexagonmath.org/pdf/2611.00174v1#page=9)把两方向指数核的约束交给线性泛函，区分严格可行与仅达到边界的候选。这里对两向池密度取共同的对数测试，保留两个非负相对熵，再用两点正律反检系数是否能缩小。数值检验和饱和例见 (3)。没有假设 Wilson 作用满足二维模不变性。
