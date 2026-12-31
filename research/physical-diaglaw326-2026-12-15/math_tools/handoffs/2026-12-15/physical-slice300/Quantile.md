# SW8 的分位数与调和平均

沿 [SW1–8](Window.md)，可代入 [交替接点](Contacts.md) 的常数。令 \(X_D=(1+T_D)/v,\ v=cb,\ E=\bigcap_D\{i_D\ge v\},\ p=\mu(E)>0\)。固定概率权 \(\lambda_D\)，省去零权项。下式先对 SW4 实得总费陈述，在 SW6 适用时可换成硬窗总费，右端减 \(o(1)\)。

## 保留预算的停止式

取任意 \(A\subset E,\ \rho=\mu(A)>0\)。对每个 \(D\)，SW1 的同一停止证明给
\[
 v\Pr_\mu(A,T_D\le h)\le 1+E_\mu\min(T_D,h).
\]
确实，读前支付和未超支的读后支付合计逐路径至多为 \(\min(T_D,h)\)，包含超支步的残差在期望中由已付的读前费覆盖。先按原律消掉鞅差，再限制左端到 \(A\)。若 \(F(s)=\mu(A,X_D\le s)\)，取 \(h=vs-1\)，由 \(E\min(T_D,h)=h-\int_0^h\Pr(T_D\le u)\,du\) 得
\[
 F(s)+G(s)\le s,\qquad G(s)=\int_0^s F(t)\,dt .
\]
\(\smash{s<1/v}\) 时左端为零。对 \(G'+G\le s\) 乘 \(e^s\) 积分得 \(G(s)\le s-1+e^{-s}\)。在 \(1-e^{-s}=\rho\) 之后再用 \(G'\le\rho\)，故
\[
 E_\mu[{\bf1}_A(s-X_D)_+]\le\int_0^\rho (s+\log(1-u))_+\,du.       \tag{2}
\]
这里比较的是积分分布函数，无须断言 \(F(s)\le1-e^{-s}\)。

对 \(0<\alpha<1\) 按 \(\alpha(1+\alpha)s^{-2-\alpha}\,ds\) 积分，并对 \(D\) 加权，得
\[
 E_\mu[\textstyle\sum_D\lambda_D X_D^{-\alpha}\mid A]\le
 U_\alpha(\rho):=\frac1\rho\int_0^\rho[-\log(1-u)]^{-\alpha}du
 \le \frac{\rho^{-\alpha}}{1-\alpha}.
\]
取 \(A\) 为违反下式的那部分 \(E\)。因 \(U_\alpha\) 递减，对任意 \(0<r<p\)，在 \(E\) 内至少保留原概率 \(p-r\) 有
\[
 \left[\sum_D\lambda_D\left(\frac{1+T_D}{b}\right)^{-\alpha}\right]^{-1/\alpha}
 \ge c\,U_\alpha(r)^{-1/\alpha}\ge cr(1-\alpha)^{1/\alpha}.       \tag{3}
\]
取 \(r=p/2,\ \alpha=1/2\)，已给 \(cp/8\)，尚可用中间项。取 \(\alpha\downarrow0\) 时几何平均至少 \(cp/(2e)\)。各阈值单独保证保留概率。

## 指数一

令 \(H=-\sum_D\lambda_D\log\lambda_D\)，任取 \(0<\delta\le1/2\)。在 \(E\) 内至少保留原概率 \(p-r\) 有
\[
 \left[\sum_D\lambda_D\left(\frac{1+T_D}{b}\right)^{-1}\right]^{-1}
 \ge \frac{cr(1-\delta)}{1+H+\log((1-\delta)/\delta)}.             \tag{4}
\]
证明用 \(Y_D=1/X_D\)。由 SW1，\(\mu(E,Y_D>t)\le1/t\)。若违反 (4) 的场有质量大于 \(r\)，去掉其中任一 \(Y_D>1/(\delta r\lambda_D)\) 的场，所余 \(A\) 的质量 \(\rho>(1-\delta)r\)。将 \(\min(\rho,1/t)\) 积分到各自截点，可得
\[
 E_\mu[\textstyle\sum_D\lambda_D Y_D\mid A]\le
 [1+H+\log(\rho/(\delta r))]/\rho .
\]
右端在所需区间递减，矛盾。取 \(\delta=1/(2+H)\) 时，分母连同 \(1/(1-\delta)\) 共为 \(H+O(1+\log(1+H))\)。统一权时 \(H=\log|\mathcal D|\)。

SW6 替换时，(3) 的条件均值右端补 \(\alpha v^\alpha\sum_D\lambda_D/d_D\) 除以 \(r\) 即够。(4) 仍按原 SW4 的 \(Y_D\) 去掉例外，再给条件均值补 \(v\sum_D\lambda_D/d_D\) 除以 \((1-\delta)r\)。两者在原限序消失。无须对一切位置同时控制余项的最大值。

## 仅凭前缀与有限传播时的反向对照

固定 \(0<p<1,\ p/2<r<p\)，表长 \(N\)，权均匀。用 [Stopping §3](../physical-collar299/Stopping.md) 的首中阶段构造，参数 \(s\to\infty,\ m=s^2,\ M=s+1\)，阶段数改为 \(n=\lceil-s\log(1-p)\rceil\)，\(v=m\log(1+1/s)\)，\(b=v/c\)。给 \(N\) 项共用一个 \(U\sim{\rm Uniform}(0,1)\)。若 \(U<r\)，第 \(j\) 项取 \(U_j=(U+(j-1)r/N)\bmod r\)，否则取 \(U_j=U\)。各 \(H_j\) 由 \(U_j\) 作几何律分位数，单步命中率 \(1/s\)，超出 \(n\) 写 \(n+1\)。其余隐藏字独立。端点含整组阶段与隐藏字，给定后各观测独立。每项只读自己的字和旗标，故原单项计算不变，
\[
 i_j=v{\bf1}_{H_j\le n}-\log p_H(H_j),\quad
 T_j=m\min(H_j,n)\log(1+1/s^2)-\log p_H(H_j).
\]
这里用的是实得 \(\log(1+\chi^2)\) 总费。共同过线概率趋 \(p\)。在 \(U<r\) 上有 \(X_j\to-\log(1-U_j)\)。再增 \(N\)，负 \(\alpha\) 次均值趋 \(U_\alpha(r)\)，由等距和及截断尾的一致一阶矩控制。又 \(0\le1/u-1/[-\log(1-u)]\le1\)，等距点可写 \((k+V)r/N,\ 0\le k<N,\ V\) 均匀，故
\[
 \frac{1}{N\log N}\sum_j X_j^{-1}\ \longrightarrow\ 1/r
 \quad\text{依概率},\qquad \min_j X_j=O(1/N)
\]
均在这批质量 \(r>p/2\) 的场上按先 \(s\) 后 \(N\) 理解。送 \(r\downarrow p/2\) 表明 (3) 中间常数、(4) 统一权时的对数主项均不可在一般前缀模型中提高。

此对照还能给局部热浴的有限传播。做 \(d\ge2\) 个隐藏端点的整值副本串成链，末端为 \(B\)，所有观测叶接第一点，叶到 \(B\) 距离 \(d\)。相邻副本先要求严格相等。每一步真实首读 \(Q_e I\) 给定全其余场的密度只依赖第一副本，等于给 \(B\) 的读数密度。故 \(s_x=\chi^2(\nu_j\Vert\nu_{j-1})\)。需要严格正律时，在每条复制信道和每只观测信道中混入任意小的均匀噪声，根先验也一样。用按图着色的随机一色完整热浴，所有站点均可动，SW4 的同一传播证明适用。固定有限表、\(s,d\) 后送噪声到零，在原正概率路径上 \(\chi^2\) 与 \(s_x\) 均连续，故夹在其间的 \(\mathcal C_l\) 也收敛。再对硬窗用 SW5–6 夹逼，单叶密度峰值至多 \(s+1\)，先固定 \(s,N\) 送 \(d\to\infty\)，噪声依格取足够小即可。此图中心度数和隐藏字母表无统一上界，不是四维 Wilson 场。结论只限制靠前缀、有限传播和单叶峰值的推导。
