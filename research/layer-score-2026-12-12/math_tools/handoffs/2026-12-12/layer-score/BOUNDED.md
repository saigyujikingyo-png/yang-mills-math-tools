# 真方环路径的有界单边替换

使用 [LAYER (24)–(29)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/arc-pressure62/LAYER.md)。只改一层电面和中片的磁面，系数分别为 \(\beta/s\) 与 \(s\beta\)，其中 \(0<s\le1\)。两条臂的参数可以不同。取普通四维格，周期足够使面不重复边，\(m=3L^3\) 为片上空间正边数。取 \(\beta\ge1\)。所有常数可依赖固定紧连通群及实际酉表示，不依赖体积、时间宽度或外场。

## 一　乘积 Haar 与端点

固定第一臂上连续的三片 \(A,B,C\)，\(B\) 是严格内片。\(A\) 到 \(B\) 的时间键记 \(v_i\)，\(B\) 到 \(C\) 的记 \(w_i\)。对从 \(i\) 指向 \(j\) 的正空间边，以 \(v_i B_e v_j^{-1}\) 代 \(B_e\)，以 \(v_iw_i\) 代 \(w_i\)。取实际外部时间键不动。变换保 Haar，\(B\) 的磁价规范不变，\(v_i\) 的自由坐标积分为一。第一层电价只看 \(A_e^{-1}v_iB_ev_j^{-1}\)。在这根边的局部框架中记此元为 \(x\)。

在表示的像群上工作，Haar 归一。令
\[
 V(x)=1-\Re\operatorname{tr}\rho(x)/n,\quad
 \lambda=\beta/s,\quad
 d\mu_\lambda=Z_\lambda^{-1}e^{-\lambda V(x)}\,dx,\qquad
 \bar V_\lambda=E_{\mu_\lambda}V.
\]
这里 \(n=\dim\rho\)，一切迹用同一表示。除以 \(Z_\lambda^m\) 是单臂公共倍数的调整。固定有限格，\(V\) 在像群上只有单位元为零。将单位元邻域外的正下端与更小邻域内的上端相比，得 \(\mu_\lambda\Rightarrow\delta_I\)。有界连续的剩余积分在紧外参上等度连续，整臂核一致趋于少一步的原核。两侧半磁价没有被删。这个参数端点先在固定格上取。删片时若不同时合成两根时间键，就没有这个等式。

## 二　逐边读法

给定除了 \(B_e\) 以外的全场，\(x\) 的条件律为
\[
       d\nu_{\lambda,H}=\frac{e^H d\mu_\lambda}{E_{\mu_\lambda}e^H},
       \qquad H(x)=\beta\phi_0(x)+s\beta\sum_{j=1}^4\phi_j(x).
                                                                  \tag{1}
\]
\(\phi_0\) 来自另一层电面，四个 \(\phi_j\) 来自磁面，均为固定外部时的归一实迹线性函数。给每根空间边分四分之一的相邻磁价，记 \(M_e(x)=1-\sum_{j=1}^4\phi_j(x)/4\in[0,2]\)。对单臂正规化后的导数，原行、替换行分别为
\[
 \begin{split}
    L_e(x)&=\frac{\lambda^2}{\beta}(V(x)-\bar V_\lambda)-\beta M_e(x),\\
    \Psi_e&=\frac{\lambda^2}{\beta}(E_{\nu_{\lambda,H}}V-\bar V_\lambda),
       \qquad \Lambda_e=\Psi_e-\beta E_{\nu_{\lambda,H}}M_e .
 \end{split}                                                       \tag{2}
\]
\(\Lambda_e\) 是 \(L_e\) 关于其余全部边的真实条件均值。记 \(\Lambda=\sum_e\Lambda_e\)。它的各项一般关于不同的条件场取均值。给共同两端 \(\mathcal E\)，由嵌套性和两臂独立，
\[
 E[\Lambda\mid\mathcal E]=E[\sum_e L_e\mid\mathcal E],\qquad
 \operatorname{Cov}_{s,t}(\Lambda_s,\theta\Lambda_t)
     =\operatorname{Cov}_{s,t}(L_s,\theta L_t).                      \tag{3}
\]
右侧可用未正规化的 LAYER (28)，公共常数消失。还可以只替换电项。等式要求保持每条臂内完整场分布与共同两端，不能把单臂自乘直接代替双臂交叉。

## 三　所有原群的统一界

像群取归一实 Hilbert–Schmidt 内积诱导的双不变度量，拉普拉斯 \(\Delta=\mathrm{div}\,\nabla\) 取非正号。\(D\) 为群维数。正规坐标 \(X\) 下
\(V(\exp X)=|X|^2/2+O(|X|^4)\)。取逆为等距变换，故 \(\Delta V\) 偶。紧性给出全局界
\[
    |\Delta V-D|\le C V,\qquad
    \left|V-\tfrac12\|\nabla V\|^2\right|\le C V^2,\qquad
    |\Delta H|+|\nabla H|\le C\beta .                              \tag{4}
\]
每个固定 \(p\ge1\) 有
\[
      \|V\|_{L^p(\nu_{\lambda,H})}
        \le C_p\left(\lambda^{-1}+\beta^2/\lambda^2\right).          \tag{5}
\]
确实 \(Z_\lambda\asymp\lambda^{-D/2}\) 以及 \(E_{\mu_\lambda}V^p=O_p(\lambda^{-p})\) 由上述坐标和补集正价得到。把 \(H(I)\) 减去。由取逆对称性，\(E_{\mu_\lambda}H\ge-C\beta/\lambda\)，因为偶部的绝对值至多 \(C\beta V\)。Jensen 给条件分母常数下端。又 \(|H|\le C\beta\sqrt V\)。在 \(V\ge 4C^2\beta^2/\lambda^2\) 的区域积分时可把 \(\lambda\) 换为 \(\lambda/2\) 控制分子，余区直接用阈值，得到 (5)。

两次对 Haar 分部积分，先用 \(V\) 再用 \(H\)，给
\[
 \lambda^2 E_\nu V= E_\nu\left[
    \lambda^2(V-\tfrac12|\nabla V|^2)
     +\tfrac{\lambda}{2}\Delta V
     +\tfrac12(\Delta H+|\nabla H|^2)\right].                       \tag{6}
\]
第二次使用 \(\lambda E_\nu\langle\nabla V,\nabla H\rangle=E_\nu(\Delta H+|\nabla H|^2)\)。把 (6) 对 \(H=0\) 的式子相减，抵消 \(\lambda D/2\)。用 (4)–(5)、\(\lambda\ge\beta\ge1\)，得
\[
       |\Psi_e|\le C_G\beta,\qquad |\Lambda|\le(C_G+2)m\beta .
                                                                    \tag{7}
\]
这是任意固定外部下的逐点结论。若保留 (6) 右侧未平均的读数，减 \(\lambda^2\bar V_\lambda\) 后除以 \(\beta\)，再减 \(\beta M_e\)，记为 \(P_e\)。它在当前边的表示坐标上次数至多二，\(\|P_e\|_{L^p(\nu)}\le C_{G,p}\beta\)。因为 \(\lambda^2\bar V_\lambda-\lambda D/2=O(1)\)，极限处不存在未抵消的 \(\lambda D\) 项。\(P_e\) 的逐点最大值不受此界约束。

给定两端后，\(P_e-\Lambda_e\) 对其余边中心化。两根不共磁面的不同边之间该差正交，因为另一差根本不读这一边。每根空间边至多与十二根其他边共面。于是对确定系数 \(c_e\)，或给定两端后已确定的系数，
\[
 E\left[\left|\sum_e c_e(P_e-\Lambda_e)\right|^2
            \ \bigg|\ \mathcal E\right]\le
          13 C_{G,2}'\beta^2\sum_e|c_e|^2 .                         \tag{8}
\]
这只对替换产生的中心化误差成立。不能把 (8) 用于整个 \(\sum_e\Lambda_e\)。

固定格时还有正则端值。\(s\to0\) 使 \(H\to H_0=\beta\phi_0\)。对 \(H=0\) 与 \(H\) 的两种平均，(6) 的前两项减去常数后差趋于零。理由是 \(e^{H-H(I)}/E_\mu e^{H-H(I)}\to1\) 于 \(L^2(\mu)\)，这两项扣常数后在 \(L^2(\mu)\) 一致有界。故
\[
      \Psi_e(0)=\frac{\Delta H_0(I)+|\nabla H_0(I)|^2}{2\beta}.      \tag{9}
\]
在整片端值中其他中片边也按原时间框折回。没有将该端值当成整个路径积分。

## 四　参数积分与上界需要的精度

在两臂的 \(s,t\) 上独立均匀取值，再按该参数对的真实双臂律独立取两份完整圆。定义
\[
  X=\tfrac12(\Lambda_s^{(1)}-\Lambda_s^{(2)})
              (\theta\Lambda_t^{(1)}-\theta\Lambda_t^{(2)}).
\]
在每一份圆内两臂共用真端点。由 (3) 与 [LAYER (27)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/arc-pressure62/LAYER.md)，
\[
 EX=F(R)+F(R-2a)-2F(R-a),\qquad |X|\le 2(C_G+2)^2 m^2\beta^2 .    \tag{10}
\]
先在正参数闭子段对 \(\log\) 配分作矩形差分，再用 (7) 支配两参数积分并取端点。没有对非对角参数的协方差预设符号。两份完整圆使用同一参数对，若各自独立抽参数就会混入参数均值的变化。独立真样本上可用有界变量浓缩，真实 Markov 模拟还须另核平衡和相关性。整盒代价仍以 \(m^2\) 增长。物理结论要求 (10) 的均值有 \(O(a^2)\) 的上端且随 \(R\) 指数下降，(7) 只清除了参数端点的奇异性。
