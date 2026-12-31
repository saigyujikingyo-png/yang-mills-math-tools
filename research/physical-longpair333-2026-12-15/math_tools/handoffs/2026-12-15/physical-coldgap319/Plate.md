# 原峰平台之外的真低能尾与两参数刚性

2026-12-30，同史条件稿。结论适用于每只充分晚的 [A277.9](../physical-peakrelay277/README.md) 原立方峰，不要求下穿导数。以立方边为单位，\(a=A_n(1)\to1/m,\ q=q_0=P_{\rm unit}(\infty,\infty,1,1)\)。把增长截面 \((S,1,1)\) 的真能量写成
\[
 Z_n(S,x)=\sum_j e^{S\lambda_j(x)}=\sum_i e^{x\mu_i(S)},\qquad
 A_n(x)=\max_j\lambda_j(x),\qquad w_i(S)=A_n(S)-\mu_i(S)\ge0 .
\]
这里 \(x\) 是短热时间。记 \(\Delta=a-q,\ D_S=S\Delta\)。由 [#85 P3](../../2026-12-12/physical-thermal85/PRESSURE.md)，
\[
           0\le B_n(x):=A_n(x)-qx\le\Delta/x\quad(x\ge1).
\]
平台核心位于 \(w=qS+O(\Delta/S+e^{-cT})\)，保留 \(qS\) 的全量。另一参数 \(D_T=\log h_n-qT+O_m(1)\) 决定平台以外的真低能权。

## 1　原峰上的两个判据

在 [E1](../physical-plateau313/Exponential.md) 的区间内适当缩小固定 \(d>0\)，取任意 \(S/T\in[1-d,1+d]\)。从 \(P_i=0,\ |\mu_i(S)|\le e^{-\sigma T}\) 的真全零根取至多 \(\lfloor h_n\rfloor\) 份，若不足，再从其余 \(|\mu_i|\le1\) 的根补至该数，用尽即止。记所得为 \(I_S\)。补入者不限制动量。仅换热时 \(x\) 时始终用同一批。至少 \(h_n(1-e^{-cT})\) 份位于 E1 的指数窄窗且全零，至多 \(h_ne^{-cT}\) 份是补入的。令 \(\rho_S\) 为删去 \(I_S\) 后按 \(e^{\mu_i(S)}\) 重新归一的真热律。

* 对 \(D_S>0,\ 0<\theta\le1\)，
\[
       \rho_S\{w\le\theta D_S\}\le C_{m,\theta}
                         e^{-(1-\sqrt\theta)^2D_S}.                \tag{G1}
\]
  特别对任一固定 \(W\ge0\)，\(\rho_S\{w\le W\}\to0\) 当且仅当 \(D_S\to\infty\)。若 \(D_S=O(1)\)，[F1](Finite.md) 给出更强刚性。在同一子列，所有 \(S=tT,\ t>0\) 的有界真能最终均由固定有限份根承载，极限为 \(t\nu_j\)，三维真整数全零。对所有 \(x>1\) 及 \(t>0\)，
\[
          e^{-qx tT}[Z_n(tT,x)-h_n]\longrightarrow
                            \sum_{j=1}^{k}e^{-x t\nu_j}.
\]
  其中 \(0=\nu_1\le\dots\le\nu_k\)。特别 \(T[A_n(x)-q x]\to0\) 于每个固定 \(x>1\)。低能结论无需先选双长方盒。

* 若 \(\Delta\to0,\ D_S\to\infty\)，则对每个固定 \(C>0\)，
\[
      \boxed{\quad \log\rho_S\{w\le C(1+D_S)\}=-D_S+o(D_S).\quad}  \tag{G2}
\]
  这排除了真能为 \(O(D_S)\) 的群体带有正比例剩余热权，哪怕 \(D_S\) 仅缓慢发散。于 \(S=T\) 用完整原热概率 \(p_1\) 代替 \(\rho_T\) 仍有 G2，并有等价式
\[
 \boxed{\quad
  \forall C>0,\quad p_1\{w\le C(1+D_T)\}\longrightarrow0
       \quad\Longleftrightarrow\quad
   a-q\to0\ \text{且}\ T(a-q)\to\infty .
 \quad}                                                           \tag{G3}
\]
  因此若 \(qT\to\infty\) 而 \(a-q\) 没有趋零，不能据此断言 G2。若 \(qT\) 有界，平台自己可以占有界真能带的约一半原权。

[有限重数证明 F1–2](Finite.md) 的关键是让两根边分别取 \(tU_n\) 和固定 \(x>1\)，其中 \(U_n\to\infty,\ U_n\Delta=O(1)\)。同一余迹沿 \(x\) 读是正整数重数热和，沿 \(t\) 读是有限指数和。用 Newton 恒等式把第一种读法中可能存在的无限尾完全排除。于是即使 \(T\Delta\to\infty\)，也可另取 \(U_n=1/\Delta\) 得到
\[
          \Delta\to0\quad\Longrightarrow\quad
           B_n(x)=o(\Delta)\quad\text{对每个固定 }x>1 .            \tag{G4}
\]
G4 是 G2 的关键。只用 \(xB_n(x)\le\Delta\) 会停在 G1。[F2a](Finite.md) 还表明，沿任意固定递增的有限热时串，正的压强差逐个缩为上一项的 \(o(1)\) 倍。

另有独立的[中心计数与移动窗 Z1–7](../physical-peaklaw318/Central.md)。不论 \(qT\) 如何，所有固定 \(|\mu|\le R\) 窗扣掉 E1 的指数窄全零核心后原权至多 \(C_{m,R}/\sqrt T\)。若 \(a-q\) 有固定正下端，同一上端同时适用于**任意位置**的单位窗。证明排除了在碰撞处斜率和曲率同时为零的峰头芽。原 [#302 L1](../physical-peakturn302/Negative.md) 处理负线性带，[#307](../physical-axialband307/README.md) 给深负带的整数反查，本页的真低能结论不把这些带移到谱底。

## 2　同一批平台根上的变温估计

令 \(R_S(x)=\sum_{i\notin I_S} e^{x\mu_i(S)}\)。对任意固定 \(M>1\) 有
\[
     R_S(1)\asymp_m e^{Sa},\qquad
     R_S(x)\le C_{m,M}e^{S(qx+\Delta/x)}
                   \quad(1\le x\le M).                             \tag{G5}
\]
若 \(A_n(x)\) 有固定正下端，右端可精确用 \(C e^{S A_n(x)}\)。

先证上端。对任一紧段上的 \(A_n(x)\ge c_0>0\)，沿长时间从一积分两次，保留 \(\lambda_j(x)\ge A_n(x)/2\) 的有界多份头根，有
\[
 Z_n(S,x)-h_n=\sum_{\lambda_j(x)\ge A_n(x)/2}e^{S\lambda_j(x)}
                +O_{c_0,M}((1+S)^2 e^{S A_n(x)/2}).
\]
这是 [#302 C6](../physical-peakturn302/Cone.md) 的紧段版本，只需 A277.2 的一时二阶和及实割线。一般 \(A_n(x)\ge0\) 用 [R4](../physical-plateau313/Right.md) 得 \(|Z_n-h_n|\le C(1+S)^2 e^{S A_n(x)}\)。

E1 给 \(\sum_{I_S}e^{x\mu_i}=h_n+O_M(h_n e^{-cT})\)。在 \(x=1\)，缩小 \(d\) 使该误差为 \(o(e^{Sa})\)，头根就给 G5 的第一式。对较小首压强，单凭这一误差未必够。若 \(A_n(x)\ge c_0\)，[中心计数引理 Z1](../physical-peaklaw318/Central.md) 给出
\[
 \left|\#\{|\mu|\le1\}-h_n\right|+
 \left|\sum_{|\mu|\le1} e^{x\mu}-h_n\right|
                  \le C e^{S A_n(x)}/\sqrt S.                     \tag{G6}
\]
窗外由头根式减去整窗热和。窗内余下的根数恰为 \((\#\{|\mu|\le1\}-\lfloor h_n\rfloor)_+\)，这就给精确上端。若 \(A_n(x)<c_0=1/(4mM)\)，用步长 \(1/S\) 的割线、二差及紧段 Lipschitz 得
\[
 |\partial_x Z_n(S,x)|+\sum_i\mu_i^2 e^{x\mu_i}
           \le C(1+S)^C e^{S A_n(x)} .
\]
窗外的零阶和一阶绝对和由二阶和支付。窗内用
\(\left|1-e^{x\mu}(1-x\mu)\right|\le C_M\mu^2e^{x\mu}\)
估计总计数与 \(h_n\) 的差，故 \(R_S(x)\) 也有这个多项式上端。因 \(qx+\Delta/x\ge a/M\ge2c_0\)，多项式可以吸收。G5 得证。

## 3　真能尾和等价式

对 \(1\le x\le M\)，在 \(\rho_S\) 下
\[
 \begin{split}
 \rho_S\{w\le W\}
 &\le e^{(x-1)(W-A_n(S))} R_S(x)/R_S(1)\\
 &\le C_{m,M}\exp\{(x-1)W-D_S+D_S/x\}.                           \tag{G7}
 \end{split}
\]
取 \(W=\theta D_S,\ x=\theta^{-1/2}\) 得 G1。对 \(\theta\in[1/4,1]\) 可用同一常数，故 \(w\) 的左尾在 \(D_S-O(\sqrt{D_S})\) 以下受控。若 \(D_S\to\infty\)，每个固定真低窗概率趋零。若有界子列存在，该列 \(q\to1/m\)，真首根 \(\mu=A_n(S)>1\) 未被删，单份真首根概率 \(\asymp_m e^{-D_S}\) 有正下端，证第一条等价。

若 \(\Delta\to0,\ D_S\to\infty\)，则 \(q\to1/m\) 且 \(A_n(x)\) 有固定正下端。用 G5 的精确版将 G7 中 \(D_S/x\) 换成 \(S B_n(x)\)。每个固定 \(x>1\) 由 G4 得 \(S B_n(x)=o(D_S)\)。取 \(W=C(1+D_S)\)，除以 \(D_S\) 后上极限至多 \(-1+(x-1)C\)，再令 \(x\downarrow1\)。一份真首根给相反下端，证 G2。这里 \(qS\gg1+D_S\)，故整个 \(I_S\) 与此低窗分离。在 \(T\) 处 \(Z_n(T,1)=2h_n+O_m(T)\)，\(\Pr_{p_1}(I_T)=1/2+O(e^{-cT})\)，完整原权只多一个有界因子。

反向，若 \(D_T\) 有界子列，真首根原权同样有正下端。若 \(\Delta\) 有正下端子列，则其上 \(w_i\le A_n(T)+1=O_m(1+D_T)\) 的 \(I_T\) 已占约一半。故 G3 成立。对一般原峰上固定真低窗，若 \(D_T\to\infty\)，在 \(W\) 与 \(A_n(T)\) 相距超过 E1 窄窗时其原权为
\[
       p_1\{w\le W\}=\tfrac12{\bf1}_{W>A_n(T)}+o(1).
\]
贴着窄窗的边界仍需看里面的真实根。若 \(D_T=O(1)\)，可再取 \(D_T\to D_*,\ Ta-\log h_n\to b_*\) 及 F1 的共同列。在每个非原子 \(W\ge0\) 上，
\[
       p_1\{w\le W\}\longrightarrow
         \tfrac12 e^{b_*-D_*}\sum_{\nu_j\le W}e^{-\nu_j}.
\]
该极限仅指有界窗。F1 在 \(x>1\) 的总迹不外推到 \(x=1\)。

另一个完全以原概率表述的等价式是
\[
  \left(\forall W<\infty,\ W\ge0,\quad p_1\{w\le W\}\to0\right)
       \quad\Longleftrightarrow\quad
             \min(qT,D_T)\to\infty .
\]
充分性用 G1 和 E1。必要性分别来自一份真实首根和整个指数窄全零核心。这个检验不要求知道补入名额的标记。

## 4　条件及反查

四维各向同性纯基本表示 \(SU(2)\) Wilson，同一原提取。正边概率 Haar，反向取逆，每正面一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。保留真实时间键、完整 Gauss 迹、通量、真平移、整数重数、指定支撑相和按实际四体积的共同减法。沿普通全尾 \(X_jJ_j=O(1)\)、A277.2、标记上升 A277.5 及固定紧形状全零近零堆积 A277.4 反设。E1 另承接 [Noether376](../physical-plateau313/Angle.md) 的共同算子及原格正核条件。先定每个有限物理前缀、分母和余量，原盒相容整步加细，再沿原提取扩盒，最后在同一实表作所需极限。固定充分大 \(m\) 后取任意晚层，才可逐个对角升 \(m\)。本稿未反证 A277.4，未验证普通 S1、单尺度 32 或指定相正隙。

* 紧致 \(U(1)\) 仍需保留平坦及通量扇区。三色自由 Maxwell 的纵模 \(E=2\pi/x\) 在 \(x=Y\) 有 \(YE=2\pi\)，固定 \(Y,Z\) 后令 \(x\to\infty\) 则 \(YE\to0\)。本稿不交换这两个限序。
* Banks–Zaks 与热边界 \(\mathcal N=4\) 若在固定比例共同放大下普通热迹有界，则无发散平台前件。本稿没有排除共形行为。
* 固定物理厚度 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界响应满足 \(Z_c/u_j\to0\)，不能作为四边同比的晚层反查。

## 5　离线复算

从项目根运行 `python3 -IB math_tools/handoffs/2026-12-15/physical-coldgap319/platecheck.py`，只用 Python 标准库。用有理数核查 2,516 组 Newton 及正项幂不等式、201 个连续谱反向例、1,971 个 Vandermonde 矩、360 组有限重数面积换基、3,744 个 G7 优化点和 2,616 个余弦倍角及六重卷积矩。另用浮点数检查 Z4 的 16,004 个采样点。有限例只核代数及误差方向，谱延拓、整数极限和原 Wilson 物理前件仍由纸面论证或所引输入承担。
