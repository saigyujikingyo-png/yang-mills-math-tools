# L · 真实 Wilson 圆上，噪声信息只向可观测回路收费

**PROVED-DRAFT。** [TH2](../etd49-seam-response-20270101/THERM.md) 的正周期四维 SU(2) 场。两张不同的空间片 X,Y，各有 V 个点，Y 片每条正空间键是一个单位四元数。三个空间周期最短为 L，所有周期至少 4。用自然对数，$\beta>0$ 是 Wilson 单面耦合，四元数实部等于矩阵半实迹。记
$$
 J_{[0,t]}=\int_0^t\|M_v^+-M_v^-\|^2\,dv,\qquad
 p=t e^{1-t},\quad r=5p.
$$
若 $0\le t<1$ 且 $r<1$，有
$$
 \boxed{\ \mathbb E J_{[0,t]}
 \le \frac{12 V}{5}\left(1+\frac{4p}{1-5p}\right)
 \left[\frac{48}{\beta^2}\sum_{l=4}^{L-1} l^8 r^l
 +\frac{16 r^L}{1-r}\right].\ } \tag{L1}
$$
空和为零。这里的大常数可另取 [TH3](../etd49-seam-response-20270101/THERM.md) 与 $3Vt$ 的最小值。特别地，在 $V\asymp n^3,L\asymp n,\beta\asymp\log n$ 时，$t=O(\sqrt\beta\,n^{-3/4})$ 的总预算有界，若改为小 o 则趋零。只看量级时 $O(Vt^4/\beta^2)$ 适用于任意 $5p\le r_0<1$，另加上式绕回项。这里保留了信噪比四次方，且比原来的体积估计多得 $\beta^{-2}$。不能用它直接覆盖固定正 t 的总预算。

## L2 · 先换成稀疏的有限精度读数

令 $G$ 为标准高斯。TH2 的有限时似然式给 $\mathbb E J_{[0,t]}=2 I(X;\sqrt tY+G)$。先对单个单位键 U、任意辅助量 A 令 $i(v)=I(A;\sqrt v U+G)$。噪声与 $(A,U)$ 独立。边缘密度 q 的负对数 Hessian 为
$$
 I-v\operatorname{Cov}(U\mid z)\succeq (1-v) I.
$$
这里是单键的四维矩阵，不能直接这样估整个片。条件于 A 的密度记作 $q_A$。对 $0<v<1$，强凸对数 Sobolev 不等式和热流恒等式给
$$
 i(v)\le\frac{1}{2(1-v)}\mathbb E_A\!\int q_A|\nabla\log(q_A/q)|^2
      =\frac v{1-v} i'(v).
$$
最后一步也可由有限时似然导数核对，两个得分之差是 $\sqrt v$ 倍的条件预测差。强凸不等式可取生成元 $\Delta+\nabla\log q\cdot\nabla$，其同步流的导数范数至多 $e^{-(1-v)s}$。对密度比 f 的半群 $P_s$，带权 Cauchy 给 $|\nabla P_s f|^2/P_s f\le e^{-2(1-v)s}P_s(|\nabla f|^2/f)$。积分熵耗散即得常数，先用有正下界的有界光滑函数并由收缩取平衡极限，再用截断。此处密度比至多指数线性增长，高斯尾足够。故 $i(v)e^v/v$ 非减，取 $v\uparrow1$ 得
$$
 i(t)\le p\,i(1).
$$
这一不等式在其余键的已有读数条件下仍成立。按互信息链式逐键用独立概率 p 留下信噪比 1 的读数，其余只给擦除标志，所得独立选边集为 S。于是
$$
 I(X;\sqrt tY+G)\le \mathbb E_S I(X;Y_S+G_S).
$$
右端对每个固定 S 计算，不把 S 本身当作场信息。若直接揭开精确的 $Y_S$，下一步的四阶小量就会丢失。

来源对照 [Klartag–Ordentlich，The strong data processing inequality under the heat flow，定理 1.6、1.11](https://arxiv.org/pdf/2406.03427#page=8) 和 [Polyanskiy–Wu，第 6 节命题 15、16](https://arxiv.org/pdf/1508.06025#page=18)。这里保留最终噪声，逐键证明比较，不假设原场满足全局对数 Sobolev 界。

## L3 · 连通分量只有一次共同的共轭平均

每个 S 的连通分量 C 固定一棵树，把树边规约到 1，弦边变成各自基本圈的 holonomy $W_e$（允许共轭及反向）。给定 X，Y 在片内任意局域规范下不变。对每个分量先作**一个**独立 Haar 元 g 的共同共轭，再作逐点独立 Haar 变换，就恢复选边的原律。树规约依赖场无妨，因为最后一组独立 Haar 吸收该变换。高斯噪声在每条键的左右乘下正交不变。

取与 X 无关的比较输出，把所有弦边也设为 1 后同样随机化和加噪。用 $I(X;Z)\le\mathbb E_X D_{\rm KL}(P_{Z|X}\Vert Q_Z)$，再用凸性，固定原始 Y 的代表、揭示最后一组 Haar，保持 g **未揭示**。条件于代表后各分量独立，KL 可相加。减去比较中心后每个分量只需比较 $G+H$ 和 G，其中
$$
 H_e=g(W_e-1)g^{-1},\quad S_C=\|H\|^2=\sum_e|W_e-1|^2,\qquad
 \|\mathbb EH\|^2=\tfrac14\sum_e|W_e-1|^4 .
$$
最后一步来自 $\operatorname{Re}W_e-1=-|1-W_e|^2/2$。若 $S_C\le1$，高斯移位似然的二次矩给
$$
 D_{\rm KL}\le\chi^2=\mathbb E e^{H\cdot H'}-1
 \le\|\mathbb EH\|^2+e S_C^2/2\le2S_C^2 ,
$$
$H'$ 为独立副本。若 $S_C>1$，揭示 g 后上界为 $S_C/2$。故两种情形都至多 $2|E(C)|\sum_e|W_e-1|^4$。树分量完全免费。把各个弦边独立共轭一般会改变输出律，不能这样做。

## L4 · 单面四阶矩，包括有限周期

选目标面的一个方向为时间，沿该方向消去至最后一层的时间键，如 [SP1](../etd49-seam-response-20270101/SPREAD.md)。将目标面耦合从 $\beta$ 减至 $\beta/2$，用亏损 $d=1-\operatorname{Re}U_p$ 的权 $e^{-\beta d}$。则
$$
 \mathbb E e^{\beta d/2}\le 2^{3/2},\qquad
 \mathbb E |1-U_p|^4\le 48/\beta^2 .
$$
证明关键是**算子序**。单键核 $e^{-u(1-x\cdot y)}$ 的 SU(2) 自旋 $(k-1)/2$ 本征值为 $2 e^{-u} I_k(u)/u$，$k\ge1$，由 Haar 角密度 $(2/\pi)\sin^2\theta$ 配合角色 $\sin(k\theta)/\sin\theta$ 积分并分部即得。$I_{k+1}(u)/I_k(u)$ 是 $[-1,1]$ 上权 $e^{u z}(1-z^2)^{k-1/2}$ 的 z 均值，随 u 非减（[DLMF 10.32.2](https://dlmf.nist.gov/10.32#E2)，求导或分部）。故新旧本征值比至多为平凡角色的比。后者由
$$
 \int_0^2 e^{-u w} w^{1/2}(2-w)^{1/2}\,dw
$$
在 $u=\beta/2$ 时置 $w=2z$，至多原来的 $2^{3/2}$ 倍。张量其余正键核并同乘两侧磁权不破坏序。另一段为未变的正传递幂乘可交换的 Gauss 投影，取迹保持序。目标步取在闭合切口以外，不要求改动后的单键单独规范不变。第二界用 $x^2\le e^x$、$x=\beta d/2$ 和 $|1-U_p|^4=4d^2$。

## L5 · 计数

长度 $l<L$ 的简单圈提升后闭合。相邻异轴步交换、同轴往返消去，用不超过 $l^2$ 个面即可填充。双不变弦距三角及四次幂均值给 $\mathbb E|W-1|^4\le48l^8/\beta^2$。不要求填充面独立或互异。更长圈用 16。每个弦对应不同的简单圈，故可将 L3 的和放大到所有打开的简单圈。长度 l 的候选不超过 $6V5^{l-1}/(2l)$，每圈打开概率 $p^l$。已知该圈打开，所属连通分量的期望边数不超过
$$
 l+\sum_{j\ge1}4l\,5^{j-1}p^j .
$$
任一额外边可由圈上某点沿无重复边、不使用圈边的路径到达，第一步至多四种，之后至多五种。选边独立于场，乘 L3 的系数 2 及 TH 的系数 2 即得 L1。见 [loops.py](loops.py)。
