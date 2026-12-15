# 复用整圆时，起点平均能把每组样本量降到线性

这是 [RINGS](../physical-balance92/RINGS.md) 的一条条件加强。它只用原圆，
每个矩阵元仍从原始副本出发。截断仅用于证明，实施时无须知道 \(Q\)。

## 条件和结论

用 [RETURN](../physical-balance92/RETURN.md) 的 \(\mu,\mathbb P,Q,\Lambda=1/K\)。
原圆 \(z,z'\) 独立，起点为 \(x,y\)。非负读数 \(Y\) 满足
\[
   \mathbb E[Y^2\mid x,y]\le Q(x,y)^2,\qquad
   C(x,y)=\mathbb E[Y\mid x,y],\qquad \|C\|_{\rm op}\ge c\Lambda,\quad 0<c\le1 .
\]
假定给定整圆的读数分布对称，必要时对每个矩阵元独立抽公平币交换输入。
取偶数 \(k\ge2\)，每组 \(d\ge1\) 个独立普通圆，组间独立。
给定所有圆后，各矩阵元的算法随机数相互独立，\(k=2\) 时两张表也独立地抽取算法随机数。
设 \(Z_k=d^{-k}\operatorname{Tr}(Y_1\cdots Y_k)\)，如 (61)。
对任意 \(0<\theta<1\) 有
\[
   \Pr\{Z_k\ge\theta(c\Lambda/2)^k\}
         \ \ge\ (1-\theta)^2\exp[-kK/(dc^4)] .                         \tag{A}
\]
因此 \(c\) 固定、\(K\le M\) 时，每组 \(d\) 取 \(kM/c^4\) 的固定倍数就有固定成功概率。
全部 \(kd\) 个真圆和 \(kd^2\) 次读数的工作量须分别计入。
检验的单侧风险仍用 (62)，不需事先知道 \(c\) 或判定 \(K\le M\)。
后两项只在预测检验功效时使用。多批取最大值须分配风险。

## 证明

取 \(h>0\)，令 \(Y'=\min(Y,hQ(x,y))\)。
记 \(C'\) 为起点条件平均，\(B'\) 为整圆条件平均，\(\lambda'=\|B'\|_{\rm op}\)。
因 \((w-t)_+\le w^2/(4t)\) 对 \(t>0,w\ge0\) 成立，逐点有
\[
  0\le C-C'\le Q/(4h),\qquad
  (c-1/(4h))\Lambda\le\|C'\|_{\rm op}\le\lambda'\le h\Lambda .
\]
其中起点空间按 \(f(x)\mapsto f(x(z))\) 等距嵌入，\(C'\) 正是压缩。
上端用 \(0\le B'(z,z')\le hQ(x,y)\) 逐点比较。
由 \(Q^2\preceq\Lambda Q\) 和 \(Q(x,x)=1\)，
\[
  \int B'(z,w)^2\,d\mathbb P(w)\le h^2\!\int Q(x,y)^2\,d\mu(y)\le h^2\Lambda .
\]
原格核连续，用对角取值合法。\(Q=0\) 处可直接取 \(Y'=0\)。

写 \(Z'\) 为全表都按上述方式截断的闭路量，\(G'=\mathbb EZ'=\operatorname{Tr}(B')^k\ge(\lambda')^k\)。
独立均匀选两条索引闭路，交点个数 \(J\sim\operatorname{Bin}(k,1/d)\)。
若 \(J=0\)，交乘期望为 \(G'^2\)。若 \(J\ge1\)，给定第一条的所有圆和算法随机数。
第二条被 \(J\) 个交点分成 \(J\) 段，长度之和为 \(k\)。
长度 \(a\ge2\) 的段积掉内部后为 \((B')^a(z,w)\)，由两侧行范数及中间算子范数，
至多 \(h^2\Lambda(\lambda')^{a-2}\)。同端点也适用。
长度一的段是已给定的矩阵元，至多 \(h\le h^2\Lambda/\lambda'\)。
所以任意交点图样的交乘期望至多
\[
    G'(\lambda')^k \big(h^2\Lambda/(\lambda')^2\big)^J\qquad(J\ge1).
\]
于是
\[
   \frac{\mathbb E (Z')^2}{G'^2}
   \le \left(1+\frac{h^2\Lambda/(\lambda')^2-1}{d}\right)^k
   \le \exp\!\left[\frac{k}{d}\frac{h^2\Lambda}{(\lambda')^2}\right].
\]
这里用 \(\lambda'>0\)，因 \(\|C\|>0\) 且 \(Q>0\)。
取 \(h=1/(2c)\)，就有 \(\lambda'\ge c\Lambda/2\)。由 \(Z_k\ge Z'\ge0\)，
将 \((1-\theta)G'\le\mathbb E[Z'\mathbf1_{\{Z'\ge\theta G'\}}]\) 用 Cauchy 即得 (A)。
证明只对截断量使用二矩。可允许原始 \(Y\) 无统一上限，(57) 仍控制其闭路一阶矩。

## 保留率接近一时

给定 \(0<\varepsilon\le1/2\)，取
\[
    r=(1-\varepsilon)c,\qquad
    h=r+\frac{1-c^2}{4(c-r)} .
\]
在 (A) 中可把 \(c/2\) 换成 \(r\)，把 \(1/c^4\) 换成
\[
    (h/r)^2=\left(1+\frac{1-c^2}{4\varepsilon(1-\varepsilon)c^2}\right)^2.   \tag{B}
\]
确实，取 \(C\) 的非负单位首函数 \(f\)。以 \(f(x)Q(x,y)f(y)/\Lambda\)
给两圆及算法随机数的联合概率加权，总质量至多一。用一个原子补足为概率，
令 \(U=Y/Q\)，补点取零。此概率下 \(\mathbb EU\ge c,\ \mathbb EU^2\le1\)。
于是
\[
 \frac{\lambda'}{\Lambda}\ge\mathbb E\min(U,h)
   =\frac{\mathbb EU+h-\mathbb E|U-h|}{2}
   \ge \frac{c+h-\sqrt{1-2hc+h^2}}2=r .
\]
末等号用 \(h+c-2r>0\) 后平方验证。取 \(\varepsilon=1/2\) 还原 (A)。
若 \(K\le M\)，取 \(0<\delta<1\)，
\[
 k-1\ \ge\ \frac{\log(M/(\eta\theta r))}{-\log(1-\delta)} .
\]
在上述成功事件上，(62) 的读数至少为 \((1-\delta)r\Lambda\)。
若还要求读数不超过真值，两件事的共同概率下端需再减 \(\eta\)。

## 何时可用

若已知任一只依赖起点的非负单位测试函数 \(f\) 满足
\(\mathbb E[f(x)Yf(y)]\ge c\Lambda\)，即可使用。
也可由 [DURATION (59)](../physical-balance92/DURATION.md) 的积分上端
不超过 \((1-c)^2\Lambda^2\) 推出，或直接以 [SEAMS (66)](../physical-balance92/SEAMS.md)
中的起点核作 \(C\)。这不保证内步数、普通圆采样或积分成本随格距可控。

仅知整圆核范数 \(\|B\|\ge c\Lambda\) 仍不够。
[RINGS 第 3 节](../physical-balance92/RINGS.md) 的稀有位反例有 \(\|C\|=2p(1-p)=O(u^2)\)，
而 \(\Lambda\sim u\)。因此 (A) 不能直接从 (54) 的条件二矩独自推出。
本页未得到真实物理盒上的 \(c\) 或一致热迹界。

## 有限原格和复算

在 [SEAMS](../physical-balance92/SEAMS.md) 的 \(Q_8\) 一顶点例取 \(s=2b\)，
恰好积分末尾 \(b\) 步。此处的 \(b\) 与每组样本数无关。
用原表中 \(\|C\|\) 和 \(K\) 的两个下端相乘，得到以下 \(c\) 的可用下端，全部向下保留六位。

| \(b\) | \(n=1\) | \(n=\infty\) 的静态根 |
|---:|---:|---:|
| 2 | .896584 | .952009 |
| 4 | .851854 | .932439 |
| 8 | .818255 | .917945 |
| 12 | .801708 | .910823 |

四例共同可取 \(c=4/5\) 或 \(9/10\)。每个 \(n\) 都是相应的静态读法。
这两个常数依赖半段的确切积分。

在项目根运行

    python3 -B math_tools/handoffs/2026-12-13/physical-probeaudit92/verify.py

只使用 Python 标准库，读取同级原目录的 [results.json](../physical-balance92/results.json)，不改写文件。
脚本还在两个起点、每圆一枚独立稀有位的例子上直接计算 25 组闭路二矩。
两条闭路在每一组的点对分布是
\((1-1/d)\mathbb P^{\otimes2}+(1/d)\operatorname{diag}_*\mathbb P\)。
对其转移矩阵取幂可枚举全部相交图样，不依赖上面的分段估计。
另用 90 组形式幂级数逐因子相乘，再对本原分圆多项式取余，
独立核对 [PHASES (9)](../physical-balance92/PHASES.md) 的首个非平凡相位次数和归一系数。
原始 Wilson 区间应另由

    python3 -B math_tools/handoffs/2026-12-13/physical-balance92/check.py

重建，需 NumPy。两项复算都只给有限代数和原格对照。
