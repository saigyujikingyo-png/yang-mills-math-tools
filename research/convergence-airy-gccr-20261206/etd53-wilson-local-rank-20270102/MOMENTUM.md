# MP · 真 Wilson 的局部动量指数尾和不可见频率数

**PROVED-DRAFT / CONDITIONAL。** 目标是 [ETD52 ST3](../etd52-dyadic-wilson-spectrum-20270101/SECTOR.md) 的最后动量开销。MP1–4 直接在四维周期各向同性 SU(2) Wilson 律上证明局部插入的动量转移指数界，常数与 $\beta>0$ 和体积无关。MP5–6 把动量开销缩到单轴频率的可见性问题。缺口是未证明的不可见频率数和零动量中心偶内部重数。

依 [Newton 家族读记](NEWTON.md) 把可见投影和未测部分分开。对角反射的入口参考 [Hostetler, Lemma 3.1](https://hexagonmath.org/pdf/2612.06251v1#page=25)。该文的无限格标量假设不能直接用于 Wilson 路径。本页逐格构造有限 Hankel 型，利用空间和时间**两个独立窗口**分离动量，避免频率碰撞及能差改权造成的符号问题。

## MP1 · 可在有限格验证的结论

空间轴 i 的周期 $N=L_i$ 为偶数，取完整时间周长同样为 N。只在这对方向上需要正方形，另外两个空间周期任意且至少 4。物理传递 T 除过首根，$Z_s=\operatorname{Tr}T^s=e^{F(s)}$，本征值 $e^{-E_a}$ 和单轴动量 $p_a\in(2\pi/N)\mathbb Z\bmod 2\pi$ 同时对角，重根全部计入，取 $p_a$ 的主值。设 $N\ge256$，$R=\lfloor N/64\rfloor$。取任意有界规范不变复片函数 f，支撑只要求所有涉及顶点的第 i 坐标在 $[-R,R]$ 内，可平移，可横跨另两条轴。记 $M_f$ 为乘法算子，$B_f=\|f\|_\infty^2$。对单轴离散频率 q 有
$$
 \boxed{
 \frac1{Z_N}\sum_{a,b:\ p_a-p_b=q}
 e^{-N(E_a+E_b)/2}|\langle a,M_f b\rangle|^2
 \le 2B_f e^{2F(N/2)-F(N)-\gamma N |q|},
 \qquad \gamma=\frac{\log2}{1536\pi}.}\tag{MP1}
$$
$|q|$ 为模 $2\pi$ 的最短距离。左边是局部可见的跃迁热权。**没有**把它当作所有 p=q 态的热权。

## MP2 · 对角镜及完整 Gauss 积分

在时间与该空间方向上记坐标 $(t,x)$，$u=t+x\bmod N$，$D=(1,1)$。镜 $\theta_c(t,x)=(c-x,c-t)$，记 $\tau_v$ 为把插入支撑平移 v，镜作用在正向键上时按路径方向决定是否取逆。**普通正方形周期格的第二镜面不能直接用反射正性。** 它逐点固定 $u=c$，但在 $u=c+N/2$ 上附加沿切向的半周期平移。直接将其当反射正型会错，脚本保留这个失败对照。

取改接后的斜格 $\Lambda_d$，周期基为 $(N/2,N/2),(-N,N)$，基本域仍有 $N^2$ 个点。用 $(u,x)$ 坐标表示，切向周期 N，跨 u 周期 N 还需平移 $N/2$。两镜面此时均逐点固定。对同一个正半部 $0\le u-c\le N/2$ 内的插入，有
$$
 (g,h)_{c,d}=\mathbb E_d[\overline{\theta_c g}\ h]\succeq0,\qquad
 |\mathbb E_N[\overline{\theta_c g}\ h]|\le\Xi\|g\|_{c,d}\|h\|_{c,d},\qquad
 \Xi=\mathcal Z_d/\mathcal Z_N.
$$
此处 $\mathcal Z$ 用原 Haar 积分未除首根，半部函数在相同的提升坐标上定义。证明用完整 Gauss 积分。镜面内的键作共同变量。半部内的面在另一侧有反射伙伴，镜面内的权为正，给两侧各一半。跨镜的面只能是 $(t,x)$ 面，其两对角顶点在镜上。从一镜顶点走到另一顶点，正负半部各有一条长二路径，互为镜像。权除去常数后为 $e^{\beta P_+\cdot P_-}$，点积取单位四元数实内积。按张量幂展开是正 Gram 核。所有跨镜面取乘积后，固定共同键与这些张量指标，每个半部积分给一个边界向量。斜格是普通内积，原方格则在远端的全部共同键和对应张量指标上插入同一个半周置换，近端不动。置换酉，Cauchy 给第二式。因而 $\Xi\ge1$。原两周期不等时不能直接作此切分。

按原时间方向，斜格相当于空间周期 $2N$、时间 $N/2$、平移 $N/2$，对原配分用正迹与酉作用，再沿 x 用两倍周长的正谱，
$$
 \mathcal Z_d\le\mathcal Z(N/2,2N)\le\mathcal Z(N/2,N)^2,\qquad
 1\le\Xi\le e^{2F(N/2)-F(N)} .
$$
两个矩形中第一坐标为时间。这一步恰以同一原传递的交换费支付改接。

在斜格上写 $m_j(g,h)=\mathbb E_d[\overline{\theta_0 g}\,\tau_{jD}h]$。只要 g,h 和下述平移均在两条镜 $\theta_0,\theta_{-1}$ 的正半部，矩阵
$$
 m_{a+b}(g,h)=(\tau_{aD}g,\tau_{bD}h)_{0,d},\qquad
 m_{a+b+1}(g,h)=(\tau_{aD}g,\tau_{bD}h)_{-1,d}
$$
对联合指标 $(a,g),(b,h)$ 半正定。第二个等式用 $\theta_{-1}=\tau_{-D}\theta_0$。两个奇偶类均需要。

## MP3 · 有限差分界

记 $C(s,x)=\mathbb E_N[\overline f\,\tau_{(s,x)}f]$。以下仅在 $|s-N/2|,|x|\le 3R$ 使用。平移第一份 f 到 $(-\lfloor N/4\rfloor,0)$，再取镜像为 g。第二份平移到 $(s-\lfloor N/4\rfloor,x)$ 为 h。于是在原格上 $\mathbb E_N[\overline{\theta_0 g}\,\tau_{jD} h]=C(s+j,x+j)$。在斜格上两函数平方范数均至多 $B_f$。两支撑到正半部边界的 u 距离至少 $N/4-7R-1$，故额外 $\tau_{aD}, |a|\le 3R+1$ 仍容于两镜的正半部。

写 $\Delta$ 为沿 D 前向差分，$\delta^2$ 为中心二阶差分。在 $1\le k\le R/2$，取 $l=\lfloor R/k\rfloor$，有
$$
 |\Delta^k C(s,x)|\le \Xi B_f(2/l)^k . \tag{MP2}
$$
为证此式，先取单一 v 为 g 或 h，写 $m_j=m_j(v,v)$。对所需下标，$(\delta^2)^r m_j\ge0$，因为恰是 $\tau_{aD}\Delta^r v$ 的反射平方范数，$j=2a+r+\epsilon$，取 $c=-\epsilon,\epsilon\in\{0,1\}$。同理这个序列关于 j 凸，只需再多取一次中心二阶差分。对 $1\le r\le k$、$j=r$，以步长 l 的中心二阶差分 $\delta_l^2$ 有
$$
 l^{2r}(\delta^2)^r m_r
 \le (\delta_l^2)^r m_r\le 4^r B_f .
$$
因为 $\delta_l^2$ 等于 $\delta^2$ 之后与三角列 $(l-|b|)_+$ 卷积，r 次卷积质心为 0、质量 $l^{2r}$，用离散凸性。右端由 Cauchy 和平移对称。这里用的镜内平移均不超过 $3R+1$，因 $rl\le R$。因此 $\|\Delta^r v\|_{0,d}\le (2/l)^r\sqrt{B_f}$，$r=0$ 由 Cauchy。最后对原格 $\Delta^k C=\mathbb E_N[\overline{\theta_0 g}\,\Delta^k h]$ 用 MP2 节的两种闭合比较即得上式。

## MP4 · 两个窗，正号留在正确的方向

令 $U$ 为 $0,\ldots,l-1$ 上均匀分布，$\check U(a)=U(-a)$，$w=(U*\check U)^{*k}$。它偶、非负、总和为 1、支撑在 $[-R,R]$；傅里叶变换为 $|\widehat U|^{2k}$。取
$$
 J=\sum_{a,b}w(a)w(b)e^{-iqb} C(N/2+a,b).
$$
选动量符号使 $C$ 的展开相位为 $e^{i(p_a-p_b)x}$，交换记号也只会把 q 换成 $-q$。时间方向在能量差上的乘子是偶权的实指数和，至少 1。空间方向的乘子是非负核且在目标差上等于 1。因此 J 是 MP1 左端的上界。只沿对角线做同一个傅里叶窗可能因能量差破坏正号。

令 $W(a,b)=w(a)w(b)$。沿 $(1,1)$，$\|\Delta^r W\|_1\le(4/l)^r$，$0\le r\le k$。确实 W 含 k 个独立卷积因子 $U\otimes U$，可各付一次差分，单因子平移差的 1 范数不超过 $4/l$。在整数平面作 k 次分部求和，乘积差分展开中的平移不超过 k，仍在 MP3 区间。得到
$$
 |1-e^{iq}|^k J\le\Xi B_f(6/l)^k\le \Xi B_f(12k/R)^k.
$$
若 $k=\lfloor R|1-e^{iq}|/24\rfloor\ge1$，得 $J\le2^{-k}\Xi B_f$。更小频率直接用所有跃迁之和 $C(N/2,0)\le B_f$。由 $R\ge N/128$ 及 $|1-e^{iq}|\ge2|q|/\pi$ 得 MP1，包含动量 $\pi$。

## MP5 · 不要求每一个低态都可见

现在取 $n=\min_i L_i$，所有 $L_i$ 为偶数且与 n 同阶，$V=\prod L_i$。以 $T_{\max}\asymp n$ 为最后一档。对每个 i 使用**同一空间盒与同一裸参数**、时间长度分别为 $N=L_i$ 的辅助方形。传递和能级不随辅助时间长度变化。

在三个中心荷均偶、动量任意的扇区内，令 $\mathcal P(r)$ 为能量 $E\le r/n$ 所占的不同动量三元组，$\mathcal P_i(r)$ 为这些三元组的第 i 轴投影。定义
$$
 D_i(q,r)=\sup_{B_f\le1}\ \sum_{\substack{nE_a,nE_b\le r\\ p_a-p_b=q}}
   |\langle a,M_f b\rangle|^2 .
$$
上确界取 MP1 允许的单轴条带，$p_a,p_b$ 只取第 i 分量。此和允许**所有**中心荷和低态之间的跃迁，不限于从真空出发。只要同一 q 有一对足够可见即可。MP1 逐项给出
$$
 D_i(q,r)\le 2\exp[2F(N/2)+Nr/n-\gamma N|q|]. \tag{MP3}
$$
因而在 $\mathcal P_i(r)$ 中，除
$$
 B_i(r)=\#\{q\in\mathcal P_i(r):D_i(q,r)<e^{-\gamma N|q|/2}\}
$$
个例外，余下频率数至多 $C[1+F(n/2)+r]$。这里用 $F(N/2)\le F(n/2)$，频率间距 $2\pi/N$。所以
$$
 \#\mathcal P(r)\le\prod_{i=1}^3 [B_i(r)+C(1+F(n/2)+r)]. \tag{MP4}
$$
$\mathcal P(r)$ 只数标签，重数仍完整计在每个扇区的热权中。MP3 的指数上端在很高动量上也允许单个矩阵元为零，绝不推出 $B_i$ 很小。

有限维试探可先选一组条带函数 $f_j$，计算 $G$ 使任意系数 $a$ 满足 $\|\sum_j a_j f_j\|_\infty^2\le a^*G a$（如 $G=\mathrm{Id}\sum_j\|f_j\|_\infty^2$），$H_{jk}$ 取 MP5 开头定义 $D_i$ 的矩阵元内积和（可只保留部分确认过的项）。在 $\ker G$ 的正交补上，$\lambda_{\max}(G^{-1/2} H G^{-1/2})$ 给出 $D_i$ 下端。验证阈值要扣掉误差，近奇异 G 不能直接求逆。试探失败不能用来判定不可见。这是 [Newton III](NEWTON.md) 中分离条件的实际用法，未假定动量无碰撞。

## MP6 · 条件闭合最后的动量开销

本节 t 取整数。假设零动量中心偶热迹满足 $F_{00}(s)\le C[1+(n/s)^3]$，只需整数 $n/(3\sqrt[3]{\log n})\le s\le C_1 n$，取 $C_1$ 足够覆盖 $2T_{\max}$ 和 n。半时长均向下取整，以便对整数周长使用 ST1。此条件可由覆盖该区间的零动量中心偶 MC4 通过及单调性给出，亦可单独使用。再假设有与 n 无关的 $C$、$0\le\alpha<3/4$ 使
$$
 \log(1+B_i(r))\le C(1+r)^\alpha,\qquad
 i=1,2,3,\quad r\in\{1,\ldots,\lceil(\log n)^2\rceil\}. \tag{MP5}
$$
则
$$
 F(n/2)=O(1),\qquad
 h(t)=F(t)-F_{00}(t)\le C'[1+(n/t)^{4\alpha}]
 \quad(n/\sqrt[3]{\log n}\le t\le 2T_{\max}). \tag{MP6}
$$
特别是 [ST3](../etd52-dyadic-wilson-spectrum-20270101/SECTOR.md) 的全链右端有界。若 $B_i$ 仅按 r 多项式增长，可将 MP6 的右端改为 $C'[1+\log_+(n/t)]$。MP5 容许一部分条带完全看不到的频率。此假设尚未在真实 Wilson 序列上验证。

**先消去右侧未知的 $F(n/2)$。** 设 $U=\lceil(\log n)^2\rceil$，只需在中心偶扇区求和，其他中心荷总付至多因子 8。对 $m\le nE<m+1$，每个占用的三元组在时长 $n/2$ 贡献至多 $e^{-m/4+F_{00}(\lfloor n/4\rfloor)}$，由 [ST1](../etd52-dyadic-wilson-spectrum-20270101/SECTOR.md) 的扇区热权支配。前 U 个壳用 MP4–5，剩余全部只付 $V e^{-U/4+F_{00}(\lfloor n/4\rfloor)}$。故
$$
 e^{F(n/2)}\le C(1+F(n/2))^3
 \sum_{m\ge0}(m+2)^3 e^{C'(m+2)^\alpha-m/4}+o(1).
$$
级数有限，从而 $F(n/2)$ 一致有界。这一步允许 MP3 右边出现整个热迹。

**逐档估计。** 写 $\tau=\min(1,t/n)$，取 $m_0=\lceil K\tau^{-4}\rceil$，K 固定且充分大。对充分大 n 有 $m_0\le U$。低于 $m_0$ 的所有中心偶热权至多 $\#\mathcal P(m_0)e^{F_{00}(t)}$。余下 $m_0\le m<U$ 各壳用
$$
 \#\mathcal P(m+1)e^{F_{00}(\lfloor t/2\rfloor)-m\tau/2}.
$$
由 $4\alpha<3$，$C(m+2)^\alpha+3\log(m+2)+F_{00}(\lfloor t/2\rfloor)\le m\tau/4$ 对这些 m 成立，固定 K 可统一选择。求和得 $O(\tau^{-1} e^{-m_0\tau/4})=O(1)$；更高尾部至多 $V e^{C\tau^{-3}-U\tau/2}=o(1)$。取对数并恢复中心投影得 MP6，使用多项式假设时直接保留 $\log(1+m_0)$。最后的加倍和仅需 $\sum (t/n)^{3-4\alpha}=O(1)$。更早档由 ST3 的 $\log(8V)$ 控制。

**无条件边界。** MP1、MP3–4 是实际场上端，未得 MP5 或 $F_{00}$ 上端。只靠反射正性和单个真空向量不保证局部检测到所有动量。若 $F_{00}(\lfloor n/4\rfloor)$ 有界而 $F(n/2)$ 无界，以上第一步对任一固定 $\alpha<1$ 都会迫使某轴某能窗违反相应的统一不可见频率界。单独控制一个方向的动量二阶矩或在固定物理能窗漏掉所有不可见态，都不足以宣称四维结论。

[orbit.py](orbit.py) 核对对角镜几何、有限 Hankel 差分、双窗乘子和遗漏不可见频率时的失败例。没有在生产场上测量 MP5。
