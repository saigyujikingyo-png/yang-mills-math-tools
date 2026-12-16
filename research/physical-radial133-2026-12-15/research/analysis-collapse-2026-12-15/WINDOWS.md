# 从一个塌缩层到一段塌缩层

本文的「塌缩」指有子列 $X_n\to\infty,\ c_n\to0$。$c$ 是对数谱比。它和四维原场首指数 $a$ 只在指定的大热秩假设下接近。

## 1　有限表的整数次检验

沿用 [A1](LABELS.md) 的 $B,X,\kappa,c,V$，记 $F(t)=\sum_i u_i^t$，$F(1)=F(2)=X$。给定奇整数 $q\ge3$，令

$$
U_q=(BB^*)^{(q-1)/2}B,\quad A_q=U_q/\|U_q\|_{\rm HS},\quad
P_q=A_q^{\circ2},\quad
M_q=\frac{F(q)}X=\frac{\operatorname{Tr}[(BB^*)^q]}
                          {\operatorname{Tr}[(BB^*)^2]^{q-1}}.
\tag{W1}
$$

满幅原对径表且传递步整齐时，$P_q$ 是时长乘 $q$ 后同一空间两对径片的真实联合律。粗带表上 W1 是一张普通短圆联合表的代数量。它只用非负矩阵的整数次乘法。两者之间的比较在 §3 单列。

对一切整数 $q\ge3$ 有

$$
\boxed{\quad
\max(1,\kappa^q/X)\le M_q
 \le1+\frac{(q-1)(q-2)}{2X}\,\kappa^{q-3}V .\quad}
\tag{W2}
$$

上界令 $D_q(u)=u^q-(q-1)u^2+(q-2)u$，则
$D_3=u(u-1)^2$，$D_{q+1}=uD_q+(q-1)u(u-1)^2$。
对 $0\le u\le\kappa$ 归纳后求和即得，也是 [Lean](Collapse.lean) 中的 moment_bound。另一端用首根及 $D_q\ge0$。

### 1.1　只用有界的比较量

写 $L=\log X$，取固定正整数 $b$，使 $q=2\lceil bL/2\rceil+1$，只考虑 $X>1$。取

$$
D_q^{\rm TV}=d_{\rm TV}(P_q,P_1),\qquad
R_q=1-1/M_q.
$$

若 $V=O(1)$，由 $\kappa(\kappa-1)^2\le V$ 有 $\kappa=O(1)$。对任意固定 $\epsilon>0$，随 $X\to\infty$ 有

| 条件 | $M_q$ | $D_q^{\rm TV}$ |
|---|---|---|
| $bc\le1-\epsilon$ | $1+O_b(L^2X^{-\epsilon})$ | 趋零 |
| $bc\ge1+\epsilon$ | 至少 $X^\epsilon$ | 趋一 |

第一列结论由 W2。第二列可用下面的有限误差 W4。也可直接用正振幅精确亲和度 $F((q+1)/2)/\sqrt{XF(q)}$。在第一种情形该式至少为 $1/\sqrt{M_q}$。在第二种情形，对分子的 $(q+1)/2$ 次矩使用 W2 或 $F(2)=X$，亲和度至多 $M_q^{-1/2}+O_b(L^2/\sqrt X)$。用 $1-\operatorname{Aff}\le d_{\rm TV}\le\sqrt{1-\operatorname{Aff}^2}$ 即得。这里不外推 $bc=1$ 处的极限。

### 1.2　全实轴误差与截尾

取实数 $t\ge2$，仅按奇异值分解 $B=\sum_i\sqrt{u_i/X}\,l_i r_i^*$ 定义 $A_t=\sum_i u_i^{t/2}l_i r_i^*/\sqrt{F(t)}$。实数次的 $A_t$ 可以有符号。令 $P_t=A_t^{\circ2}$。令 $\alpha^2=X/F(t)\le1$。取 $I=\{u_i>1+1/t\}$，对应 $A_t$ 的部分记为 $H$，秩为 $r$。由 $\sum_I u_i\le t^2 V$ 得 $r\le t^2 V$。在补集上
$|u^{(t-1)/2}-1|\le t|u-1|$，指数小于一时用 $u^{(t-1)/2}$ 在 $1$ 与 $u$ 之间，其余用导数上界。于是

$$
\|A_t-H-\alpha B\|_{\rm HS}^2
=\frac{\sum_I u_i+\sum_{I^c}u_i(u_i^{(t-1)/2}-1)^2}{F(t)}
\le\delta_t^2,\qquad \delta_t=2t\sqrt{V/X}.
\tag{W3}
$$

设 $h=\sqrt{r\kappa/X}$。由 $B$ 逐项非负，对 $H$ 的每个奇异向量取绝对值后有 $\sum B|H|\le h$。把 $P_t$ 换成 $\alpha^2P_1+H^{\circ2}$ 的一范数误差至多 $2\delta_t+\delta_t^2+2h$。该近似表与 $P_1$ 的逐项最小值之和在 $\alpha^2$ 和 $\alpha^2+h$ 间，因 $\min(P_1,H^{\circ2})\le B|H|$。

对固定双端标签，记 $D_t^{[k]}$ 为同标签矩形的概率和删去最大的 $k$ 项后的值。每个同标签块上 $H$ 的 HS 范数之和至多 $\|H\|_*\le\sqrt r$，直接对奇异向量逐项 Cauchy 即得。故 $H^{\circ2}$ 删去最大的 $k$ 块后总和至多 $r/(k+1)$。截尾是所有删法的最小值，随各格质量单调且对一范数为 1-Lipschitz。合并得

$$
\begin{aligned}
|D_t^{\rm TV}-(1-\alpha^2)|&\le 2\delta_t+\delta_t^2+3h,\\
|D_t^{[k]}-\alpha^2|&\le 1-D_1^{[k]}+2\delta_t+\delta_t^2+2h+r/(k+1).
\end{aligned}\tag{W4}
$$

所以 $V=O(1)$ 时，即使没有 T2，在 $2\le t\le bL+3$ 取 $k=\lfloor\sqrt X\rfloor$，两行除短圆标签损失外的误差均为 $O_b((1+L)^2/\sqrt X)$。在 [A3](LABELS.md) 的塌缩情形，$1-D_1^{[k]}\le847\Delta+k/m$。

**T2 下对所有 $t\ge2$ 用同一个 $I$。** 沿 [T2–T5](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d98d479024f01526620c214d85176e55e8c10f7d/research/physical-label118-2026-12-15/math_tools/handoffs/2026-12-15/physical-heat117/TRANSITION.md) 的列，$c>0$，$T>2$ 由 $F(T)=2X$ 定义。改取 $I=\{u_i>1+1/(3T)\}$，$r\le9T^2V$。在补集用
$|u^{(t-1)/2}-1|\le t e^{t/(6T)}|u-1|$。对 $2\le t\le T$ 使用 $F(t)\ge X$。对 $t\ge T$，由 $\log F$ 的 $2,T$ 割线得 $F(t)/X\ge2^{(t-2)/(T-2)}\ge2^{t/T}$。所以

$$
t e^{t/(6T)}\sqrt{X/F(t)}\le 3T .
$$

在 W3 中头、尾采用的是互不相交的 $V$ 分量，故可统一取 $\delta_t=3T\sqrt{V/X}$。因 $T\le\log(2X)/c$，T2 给 $T^2V\le X^{o(1)}$，$\kappa\le X^{o(1)}$。W4 两行除 $1-D_1^{[k]}$ 外同时为 $O(X^{-1/2+o(1)})$。在 $t=T(1+z/L)$ 处代入 T3 即回到 [第 118 轮 PEAK](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d98d479024f01526620c214d85176e55e8c10f7d/research/physical-label118-2026-12-15/math_tools/handoffs/2026-12-15/physical-label118/PEAK.md) 的峰窗双等式。配对半群若体宽为固定正数除以 $T$，则须查 T2，不能仅凭热容主项代入。

## 2　同一历史上的连续层

**物理前提。** 以下保留 [第107轮 (3)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d98d479024f01526620c214d85176e55e8c10f7d/research/physical-label118-2026-12-15/math_tools/handoffs/2026-12-14/physical-mark107/README.md) 的全部实表前提和全尾 $\sup_n X_nJ_n<\infty$。特别是同一普通 Wilson 历史、全 Gauss 空间、整数标记、共同四体积减法、逐轴压力单调、实际换轴和一致的正紧形状估计。先固定每个有限物理前缀，在原外盒按同一提取加细、扩盒，才在得到的实表上送层数到无穷。全尾条件尚未在四维原作用上证明。

以 $u_n=2^nu_0$ 为单位，记 $S_*=(4,8,32)$，无形状参数时取 $S_*$。定义
$a_n(S)=u_n^4\operatorname{vol}(S)P(\infty,u_nS)$，
$Z_n(t;S)=\sum_i e^{t(a_n(S)-w_{ni}(S))}$，
$K_n(t;S)=e^{-ta_n(S)}Z_n(t;S)$。令 $X_n=K_n(1)^2/K_n(2)$，$c_n=\log[K_n(1)/K_n(2)]$，$J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2)$。

固定任一正紧形状集 $\mathcal S$。由 #107 (3)、[WT1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d98d479024f01526620c214d85176e55e8c10f7d/research/physical-label118-2026-12-15/math_tools/handoffs/2026-12-15/physical-weighted117/README.md) 和 [C24](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d98d479024f01526620c214d85176e55e8c10f7d/research/physical-label118-2026-12-15/math_tools/handoffs/2026-12-15/physical-cross118/README.md)，高秩处一致有

$$
|X_{n+1}-X_n|=O(1),\quad X_n(S)=X_n+O_{\mathcal S}(1),\quad
c_n(S)=a_n(S)+O_{\mathcal S}(1/X_n),\quad V_n(S)=O_{\mathcal S}(1).
\tag{W5}
$$

确实 $Z_n(1;S),Z_n(2;S)=h_n+O(1)$，$X_n=h_n+O(1)$，取比值和对数即可。最后一项用 $\lambda=a-w$ 有上端，$u_i=e^{\lambda_i}Z(1)/Z(2)$，且 $\sum_i\lambda_i^2 e^{\lambda_i}=O(1)$。本段 $\lambda_i$ 是未归零的实指数。

**前向窗口。** 若沿一列 $X_n\to\infty,\ c_n\to0$，置

$$
\epsilon_n=c_n+1/X_n,\qquad
R_n=\left\lfloor \frac{\log(1/\epsilon_n)}{2\log16}\right\rfloor .
$$

选固定 $j_0\ge0$ 使 $2^{j_0}S\ge S_*$ 逐坐标对全部 $S\in\mathcal S$ 成立。对单个标准形状可取 $j_0=0$。则 $R_n\to\infty$，$R_n=O(\log X_n)$，并且

$$
\boxed{\quad
\sum_{j=j_0}^{R_n}\sup_{S\in\mathcal S}c_{n+j}(S)
      = O_{\mathcal S}(\sqrt{\epsilon_n}),\qquad
X_{n+j}(S)=X_n+O_{\mathcal S}(1+j).
\quad}\tag{W6}
$$

事实上 $a_{n+j}(S)\le16^j\operatorname{vol}(S)a_n(S_*)/\operatorname{vol}(S_*)$ 由逐轴压力单调。求和后首项花 $O(16^{R_n}\epsilon_n)$，W5 的总误差花 $O((R_n+1)/X_n)$。两项均为 $O(\sqrt{\epsilon_n})$。这里没有逐层取新的历史。

据 C24，取窗宽 $X_n^{-1/4}$，有常数 $C_{\mathcal S}$ 使每一层、每个形状的全零动量计数满足

$$
N^0_{n+j}(C_{\mathcal S}\sqrt{\epsilon_n}+X_n^{-1/4};S)
=X_n+O_{\mathcal S}(\sqrt{X_n}) .
\tag{W7}
$$

下界直接用 $a_{n+j}(S)+X_n^{-1/4}$，上界用 C24 在更宽的正窗，误差仍至多相同阶。反过来，若某固定紧形状窗内存在趋零能窗的全零标记计数沿子列发散，C24 强制 $a_n(S)\to0$、$X_n\to\infty$。一次固定层移使 $2^j S_*$ 逐坐标罩住该形状窗，压力单调及 W5 再给 $c_{n+j}\to0$。这证明在上述物理前提下两种失败等价。该结论既不配对不同盒的单根，也没有认同两盒的事件。

### 2.1　一个固定系数的检验

任取无穷层列 $\mathcal I$，相邻间隔有固定上端。在以上同一历史上，以下三项等价。

1. 没有子列 $X_n\to\infty,\ c_n\to0$。
2. 存在固定正整数 $b$、有限 $X_0,n_0$，使所有 $n\in\mathcal I,\ n\ge n_0,\ X_n\ge X_0$ 在 $q_n=2\lceil b\log X_n/2\rceil+1$ 处满足 $D_{q_n}^{\rm TV}\ge1/2$。
3. 同 2，但改验 $M_{q_n}\ge2$。

若 1 成立，高秩尾部必有一致的 $c_n\ge c_*>0$，否则可逐个阈值对角抽列。取一个 $bc_*>1$ 的整数 $b$，§1.1 便给 2、3，热秩有界时二者允许空真。若 1 失败，W6 给越来越长的坏段，对每个预先固定的 $b$，段上 $0\le M_{q_n}-1\le X_n^{-1+o(1)}$ 与 $D_{q_n}^{\rm TV}\le X_n^{-1/2+o(1)}$ 同时成立。每一段终将命中 $\mathcal I$。这就否定 2、3。

$b$ 是乘在 $\log X$ 前面的固定系数，实际时长倍率 $q_n$ 随层增长。不能选定一次普适的 $b$ 就用一处失败宣称存在塌缩。任意固定 $0<\theta<1$ 可替换 2 的 $1/2$，任意固定 $M>1$ 可替换 3 的 $2$。

**时间量级的下限。** 若 $3\le q=o(\log X)$，则 $V=O(1)$ 已经保证 $\kappa^q=X^{o(1)}$，由 W2、W4，所有高秩层都有 $M_q-1\to0$ 和 $D_q^{\rm TV}\to0$。所以用这两个量与固定正阈值作比较，次对数时长无法辨出塌缩与否。这个限制不涉及任意估计器或任意精度的谱反演。

## 3　不放大高次矩的粗带比较

设在同一对端点空间上两振幅 $B,C$ 的 HS 范数为一，$\|B-C\|_{\rm HS}\le\delta$，$d=\max(\|B\|_{\rm op},\|C\|_{\rm op})$。对任意奇整数 $q$，逐因子换掉交替乘积中的 $B,B^*$，

$$
\|U_q(B)-U_q(C)\|_{\rm HS}\le q d^{q-1}\delta,\qquad
\max(\|U_q(B)\|_{\rm HS},\|U_q(C)\|_{\rm HS})\ge d^q .
$$

用较大的分母比较归一化向量，得

$$
\boxed{\quad
\|A_q(B)-A_q(C)\|_{\rm HS}\le 2q\delta/d\le2q\sqrt{X_B}\delta .
\quad}\tag{W8}
$$

总变差由振幅 HS 距离上控。若 $B,C$ 分别以两端局部条件核的平方根提升，保留本端原字母，则奇数交替乘积与提升交换，且各自的 $D_q^{\rm TV}$ 在提升下不变，故两读数相差至多 $(1+2q\sqrt{X_B})\delta$。这里用到提升的概率结构，单纯任意等距嵌入不能保留逐元平方的 TV。

另有仅用奇异值的版本。记 $s_B,s_C$ 为奇异值列，补零使长度一致。由扰动界 $\|s_B-s_C\|_2\le\delta$，且 $\|s_B\|_{2q}\ge1/\sqrt{X_B}$，$\|s_B\|_4=X_B^{-1/4}$。当 $\sqrt{X_B}\delta\le1/2$ 时，

$$
|\log M_q(B)-\log M_q(C)|\le12q\sqrt{X_B}\delta .
\tag{W9}
$$

直接对 $\log M_q=2q\log\|s\|_{2q}-4(q-1)\log\|s\|_4$ 使用范数的反三角和 $|\log(1+z)|\le2|z|$ 即得。

故在 [A25](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d98d479024f01526620c214d85176e55e8c10f7d/research/physical-label118-2026-12-15/math_tools/handoffs/2026-12-15/physical-action117/README.md) 与 [T15–T16](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d98d479024f01526620c214d85176e55e8c10f7d/research/physical-label118-2026-12-15/math_tools/handoffs/2026-12-15/physical-heat117/TRANSITION.md) 的普通粗带接口下，$X_n=O(1+n)$，$\delta_n\le u_n^{-1/2+o(1)}$，在 $q=O(1+\log X_n)$ 两种误差均趋零。§2.1 的 2、3 可以完全改用粗表的 $X^\ell,c^\ell,V^\ell$ 与读数。不同表可跨过取整门槛，比较时在两边取同一个粗表选出的 $q$，仍有 $q=b\log X+O(1)$。这里只在**回传**时使用 A25。对粗表本身做 [A3](LABELS.md) 或 W1 不用 A25。

## 4　带一个固定激发的正半群对照

令 $P_N$ 是常向量投影，$D=(e_1-e_2)(e_1-e_2)^*/2$，$0<g\le1/4$。取

$$
Q_{N,g}(t)=P_N+e^{-gt}(I-P_N-D)+e^{-t}D .
\tag{W10}
$$

这是实对称正定半群。相异坐标至少有 $(1-e^{-gt})/N>0$，对角元也正。取平凡空间平移作用，所有根均带零标记。首根为零，另有 $N-2$ 根 $g$ 和一根 $1$。短圆使用 $Q(1/2)/\sqrt{K(1)}$，两端用状态本身作标签。同名概率为 $1-O(1/N)$，因为两类偏离单位阵的方向总秩至多二，$K(1)\asymp N$。边缘至均匀的 TV 也是 $O(1/N)$。

令 $a=e^g,\ z=e^{g-1}$。有 $e^{gt}K(t)=N-2+a^t+z^t$，

$$
\begin{aligned}
N-X&=\frac{(N-2)((a-1)^2+(z-1)^2)+(a-z)^2}{N-2+a^2+z^2},\\
c&=g+\log\frac{N-2+a+z}{N-2+a^2+z^2}=g+O(1/N),\\
XJ&=\tfrac12\left[(a^{16}-a^{1/2})^2+(z^{16}-z^{1/2})^2\right]+O(1/N).
\end{aligned}
$$

末式由两个向量 $(a^{1/2},1,\ldots,1,z^{1/2})$、$(a^{16},1,\ldots,1,z^{16})$ 的 Gram 行列式逐对展开得到，误差对 $g$ 一致。特别是

$$
\liminf XJ\ge (e^{-1/2}-e^{-12})^2/2>1/2000,\qquad
\sup XJ<\infty,\qquad V=O(1).
$$

依次遍历 $N\ge4$，普通层取 $g=1/4$。当 $N=4^k$ 且 $k\ge3$ 时先取 $g=1/(4k)$，在同一个 $N$ 上逐次翻倍并截到 $1/4$ 才前进。于是 $c\gtrsim1/\log X$，T2 在全尾成立，普通层有固定 $c$ 下端。相邻 $X$ 只变 $O(1)$，上式给 $|\Delta X|+E'\le C E$，其中 $E=XJ$。若只在这个形状上设模拟首指数为 $g$，还满足下一层至多为本层的两倍。每个特殊段第一层却有 $N-1$ 根落入 $[0,1/(4k)]$。

这排除了从上述单盒条件、正半群及标量层移单独推出 P1b 的做法。该例没有四轴共同换盒、非平凡空间动量和 Wilson 裸历史，不能反驳上述物理输入。仅在同一形状给一条首指数列，也不能代替真正的压力函数。

**有界间隔的作用。** 在这个抽象模型中，令 $g$ 恒为足够小的固定正数，使 $bg<1$，便可让一个预先选定的 $b$ 在无塌缩时也给出 $D_q^{\rm TV}\to0$。又若测量层列的空段长无界，改取层号本身为 $N$，选互不交叠的未测空段，起点 $n_k\ge4^k$、长度至少 $1+\lceil\log_2 k\rceil$。在段内从 $g=1/(4k)$ 开始逐层翻倍至 $1/4$，其余层取 $1/4$。各式仍成立，因为 $N$ 每层仅增一且 $g\gtrsim1/\log N$。所有测量层都可以通过 $b=8$ 的检验，未测层仍会塌缩。因此有界间隔在这组标量条件下有实质作用。
