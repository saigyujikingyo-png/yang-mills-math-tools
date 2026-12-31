# 后选整层左乘的两种控制

2026-12-29。沿 [R1–17](Wilson.md) 的原作用、形状与符号，\(L=\log k,\ p=\log(2+\beta),\ \rho=\sqrt{Lp}\)，\(\beta\to\infty,\ \beta=O(L)\)。[逐项核对与尺度证明](Scale.md)给 \(D>L/10\Rightarrow W\gtrsim\rho\)，并给同阶例子。本页直接控制 \(K_>\) 的两头正热窗，保留 \(H=e^{mE/k}\operatorname{Tr}T^m\)。若要接成原词和近首列结论，仍用 [SKT §1–3](../physical-socket261/README.md) 与 R12 的热迹、控制带、余量及分组假设。

* 未改键可任意选系数。预定分块内常值，块数 \(o(\sqrt{L/p})\) 且每块只邻有界个块时，无需块宽下限。若各类边的根数至少 \(cL\)，块数可到 \(o(L)\)。两档近似半径见 §2。
* 若只向未改键的**点规不变量**询问连续参数，表可多得多。每层按两轴的预定分段划成边长在 \([b,2b]\) 的矩形格块，\(b\ge cL\)，每块可各选任意左乘、独立选中心号。也允许 §3 的连续慢变条件。实际动作可看场后选。
* [单个预置判决](Scale.md)把 R15 加强成真实普通圆上的一位输出，辅助随机量和外场都不随输出交出。

## 1　只给判决需要的量编码

四元数按四维实坐标取张积。对所有层内正横边 \(e=ij\)，置
\[
 T_e(g)=g_i\otimes g_j-1\otimes1,\quad
 u_e=\|T_e(g)\|_F^2=2-2\Re g_i\Re g_j
 =|e^{\mathrm i\theta_i}-e^{\mathrm i\theta_j}|^2+2b_i b_j,
 \quad U=\sum_e u_e=\|T(g)\|^2 .                              \tag{C1}
\]
这里的 \(T(g)\) 是边张量表。每层共同翻号在此完全消失。对固定 \(P,V\)，\(g_i P V g_j^{-1}V^{-1}\) 是 \(g_i\otimes g_j\) 的线性像。十六个基向量的像皆为单位四元数，故两个表的像之差至多 \(4\|T_e(g)-T_e(h)\|_F\)。R7 中按近似表 \(h\) 选匹配、判决 \(Z_h,E_h\) 与 \(D_V(h)\)。于是
\[
 |Z_h(S_gq)-Z_h(S_hq)|\le 4\sqrt{D_V(h)}\,\|T(g)-T(h)\| .       \tag{C2}
\]
若 \(D_V(h)\ge aU(h)\)，相对误差 \(\|T(g)-T(h)\|\le\eta\sqrt{U(h)}\) 在 \(\eta<\sqrt a/32\) 时保留 R17 的 \(D_V/8\) 余量。

以下 \((g,h)\) 按只读未改键的同一核产生，墓地补足。只在实际 \(D(g)>L/10\) 处要求相应近似，失败质量 \(\delta\) 按原圆联合律计。失败部分在源头用一次 Cauchy 花 \(\sqrt{H\delta}\)。其余部分分 \(S_gq\in E_h\) 与否。前者在目标端用积 Haar 换元，后者在源端，分别花
\(\sqrt{H P(q\in E_h)}\)、\(\sqrt{H P(S_gq\notin E_h)}\)，事件保留成功近似和大 \(D\) 限制。以下均用只含 \((q,h)\) 的事件覆盖两项。如此即使实际 \(g\) 是确定连续选择，也只需给近似判决付费。

**R16 只需一个条件。** 在大 \(D(g)\) 部分只要求 \(\beta\|T(g)-T(h)\|^2\le\epsilon W(g)\)，\(\epsilon\) 足够小，则 R17 以 \(\rho\) 代 \(r_\beta\) 成立，无须再查 \(W(h)\) 门槛。确实逐边有
\[
 W_e(g)\le C\big(W_e(h)+\beta\|T_e(g)-T_e(h)\|^2\big).
\]
在两端内积 \(x=\langle g_i,h_i\rangle,\ y=\langle g_j,h_j\rangle\) 上，选共同号使两弦差平方和为 \(4-2|x+y|\le4(1-xy)\)。角弦项由三角不等式及同时翻号不变得上界。对数项用 \(2b_i b_j\le u_e\)、\(u_e(g)\le2u_e(h)+2\|T_e(g)-T_e(h)\|^2\) 与 \(\log(1+\beta u_e(h))\le 2W_e(h)\)。求和移项给 \(W(h)\gtrsim W(g)\gtrsim\rho\)，故 C2 可在 R17 的好事件上吸收。若右侧原先就取 \(\epsilon W(h)\)，证明相同。小 \(D\) 时近似表可取墓地。特别地，逐键误差条件蕴涵相应张量误差条件，因每点只接四条边。

## 2　允许原控制任意选表

设大 \(D\) 表的 \(T(g)\) 距预定 \(M\) 个实线性子空间之一至多 \(\eta r\|T(g)\|\)，维数至多 \(d\)，\(\eta\) 充分小。条件失败的质量算入 \(\delta\)。有两档估计
\[
 \|\Pi K_>\Pi\|\le C\sqrt H\left[
    \sqrt\delta+\sqrt{ML}\,\exp\{C d\log(2/r)-c R\}\right].       \tag{C3}
\]
1. 一般表取 \(r=\sqrt{p/\beta},\ R=\rho\)。
2. 若还满足 \(\max_e u_e\le C_0 U/L\)，取 \(r=1,\ R=L\)。违反分散条件的质量也放入 \(\delta\)。

第一档由 C1 和 \(\log(1+x)\) 的凹性得 \(c p U\le W\le C\beta U\)。按 R17 对固定 \(h\) 取最大 \(W\) 色，则除去 \(C e^{-cW(h)}\) 概率后有 \(\beta D_V(h)\ge c W(h)\) 和严格判决余量。故 C2 允许相对半径 \(O(\eta r)\)，而 [A1](Scale.md) 保证 \(W(h)\gtrsim\rho\)。

第二档先注意 \(\beta U\gtrsim L\)。若某层实部有异号或零，某边 \(u_e\ge2\)，分散条件蕴涵 \(U\gtrsim L\)。否则逐层校正共同号，\(D\lesssim\beta\sum_i b_i^2\lesssim\beta U\)。预定七色分解中，按 \(h\) 取 \(U\) 和最大的一色。其上 \(d_e^2=|h_i-V_e h_j V_e^{-1}|^2\) 对固定 \(h\) 相互独立，均值 \(u_e\)，且 \(0\le d_e^2\le2u_e\)。由弦上界 \(e^{-x}\le1-(1-e^{-1})x\) 于 \([0,1]\)，取 \(x=d_e^2/(2\max u_e)\) 再作指数 Markov，得
\[
 \Pr\{D_V<U/14\}\le e^{-c U/\max u_e}\le e^{-c'L}.             \tag{C4}
\]
此后 R7 的带余量版本给 \(C e^{-c\beta U}\)，故 C2 只需固定小相对误差。

两档均把 \(\sqrt U\) 分二倍壳。正下端来自 \(W\gtrsim\rho\) 或 \(\beta U\gtrsim L\)，上端为多项式，故至多 \(O(L)\) 壳。每空间每壳取实际合格表作网心，半径为壳下端乘 \(8\eta r\)。极大分离集正交投影到该空间后仍分离至少 \(4\eta r\) 倍壳下端，故体积比给 \((C/(\eta r))^d\) 个网心。预先固定网，再按实得表挑首个可用者。两头坏事件都在这些固定网心上取并，得到 C3。这里各档先固定一只充分小的常数 \(\eta\)，实际误差更小时仍沿用同一网。分块常值时，每种有向块对只需十六维，边可不连通，孤立单点块也可用第一档。第二档的简单充分条件是每种非空有向块对至少有 \(cL\) 条边。

## 3　给定单片点规轨道后再算信息

令 \(\mathcal F\) 是单片 \(q\) 的完整点规轨道，\(P=p_m(dq)\Lambda_{c(q)}(dg,dh)\)。只在估计概率时用
\[
 Q(dq,dh)=p_m(dq)P(dh\mid\mathcal F(q)),\qquad
 I_*=D_{\rm KL}(P_{q,h}\Vert Q)=I_P(c;h\mid\mathcal F).
\]
实际核仍只看不动键。若 \(h\) 的条件核只看未改键的点规不变量，则 \(I_*=0\)，即使 \(I(c;h)=\infty\)。令大 \(D(g)\) 部分的合格条件为
\[
 \|T(g)-T(h)\|\le\eta\sqrt{U(h)},\quad
 \beta U(h)\ge aL,\quad \max u_e(h)\le C_0 U(h)/L .            \tag{C5}
\]
\(a>0\) 固定，\(\eta\) 充分小。另要求在原联合律下
\[
 \sum_e u_e(h) v(P_e(q))\le C_1 U(h)/\beta .                  \tag{C6}
\]
以 \(\delta\) 计大 \(D\) 下 C5 或 C6 失败概率。则
\[
 \|\Pi K_>\Pi\|\le C\sqrt H\left(\sqrt\delta+
   \sqrt{(I_*+\log 2)/L}\right).                                \tag{C7}
\]
\(I_*=0\) 时末项换成 \(C e^{-cL}\)。特别地，\(h=g\) 时只须查分散、C6 与条件信息，\(\beta U\) 下端由 §2 自动给出。

证明。在 \(Q\) 下给定 \(\mathcal F,h\)，\(q\) 是同一轨道的均匀点规变换，故 C4 仍成立，且 C6 已定。给定匹配的 \(V\)，虚部仍按各自模长独立均匀，见[核对](Scale.md)。由 C6，
\(\sum d_e^2 v(P_e)\le 2 C_1 U/\beta\le D_V/2\)
在 C4 好事件上成立。两种判决的虚部项系数模长至多 \(d_e\)，由 \(\cosh z\le e^{z^2/2}\)，其指数矩至多
\(\exp(C t^2 U/\beta)\)。因此偏差 \(D_V/8\) 的单侧尾至多 \(e^{-c\beta U}\)。用 C2 后，两头误判在 C5–6 限制内由仅含 \((q,h)\) 的事件覆盖，在 \(Q\) 下各为 \(O(e^{-cL})\)。覆盖时保留 C5 的后两项及 C6，去掉与实际 \(g\) 有关的约束。对这两个事件分别用二元熵界即得 C7。**C6 若在源头失败或在换元后的目标端失败，须在对应端各用一次原律付费。** 不要求 C6 在 \(S_g\) 下不变。\(Q\) 不参与 Haar 换元。

**可检验的慢变条件。** 将横边预分成多项式多个不重叠集合 \(B\)，每组至少 \(c L\) 条。若
\[
                \sum_B |B|\max_{e\in B} u_e\le C_2 U ,            \tag{C8}
\]
则 C5 的分散项成立。由原 R4 对任意不同穿面的无条件版本及并界，对任意固定 \(N\)，除 \(O(k^{-N})\) 概率每组同时有 \(\sum_{e\in B} v(P_e)\le C_N |B|/\beta\)。故 C6 对所有满足 C8 的表同时成立。块常值时把内部和界面按块对分组即可。矩形块例子用两轴各自分段所得的直积划分，界面至少长 \(b\)。

也可按每层每横向在边起点格上划边长 \(\asymp\sqrt L\) 的方盒。置 \(w_e=\sqrt{u_e}\)，\(\nabla\) 表同向边之间的两个普通横向差。只需
\[
       \sum_e |\nabla w_e|^2\le C U/(L\log(2+L)).                \tag{C9}
\]
确实盒上 \(\max |w|^2\lesssim |B|^{-1}\sum_B w^2+
\log(2+L)\sum_{B,\rm int}|\nabla w|^2\)。将盒关于两端偶反射成二倍周期矩形，均值项用 Cauchy。余下作正交离散 Fourier 展开，点值平方至多总差能量乘
\(|2B|^{-1}\sum_{m\ne0}[4\sum_j\sin^2(\pi m_j/(2b_j))]^{-1}\lesssim\log(2+L)\)，其中 \(2B\) 的两边为 \(2b_j\)，按频率方环求和即可。乘盒面积再求和给 C8。由 C1，\(\sum |\nabla w|^2\le C\sum_{ij}|g_i-g_j|^2\)。此处使用原坐标中的普通差。只将各轴按下端键平行搬运可能恰好使 \(d_e=0\)，不保证 C4。

## 4　复算与边界

从项目根运行 `OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-orbit283/check_angle.py`。依赖 Python 和 NumPy，不写文件。独立验算项目及失效示例见 [Audit.md](Scale.md)。C3、C7 仅用于两头热窗，均保留 \(H\)。没有从物理能量推出慢变、信息预算或质量隙。
