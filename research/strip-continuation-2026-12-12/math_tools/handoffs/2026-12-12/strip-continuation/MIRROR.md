# 最远镜对足以支付全部空间对

主控提出把调和上端只用在正对面，再逐时间频率插回。这里给一份同一有限格的推导，保留全部离散频率和全部热权。所有词、\(a,b,R\) 沿用 [STRIP](STRIP.md)。以下 \(d\) 为两空间锚在某一轴上的环距。第三和第四坐标不动。

## 1　谱和与真实切口

令 \(d_0=R/2,\ \ell=2a\lceil b/a\rceil\)。设 \(R/2\ge 2^{21}b\) 且 (2) 在 \(d_0\) 成立。在普通 \(x\) 正转移中，用宽 \(\ell\) 的整数带插入 \(C\)，\(\|W\|_\infty\le1\)。记时间平移的酉算子为 \(U\)，它在这里是 \(x\) 片内平移，与自由传播 \(K\) 交换。以 \(s\in[\ell,d_0]\) 为实数，定义正谱权
\[
 d\mu_s(\omega)=\frac1{\mathcal Z_\square}
  \sum_{ij}|C_{ij}|^2\,\lambda_j^{(s-\ell)/a}
       \lambda_i^{(R-s-\ell)/a}\,\delta_{\omega_i-\omega_j}(d\omega),
                                                                  \tag{6a}
\]
其中 \(\lambda_i\) 为一步原转移特征值，\(U\) 的一步相位为 \(a\omega_i\)，角频率取模 \(2\pi/a\)。两者可同时对角化。若有核，零次幂在全空间取一。带边缘接触时两个带仍用真实共同片，故
\(\int1\,d\mu_\ell\le 1,\ \int1\,d\mu_{d_0}\le1\)。
两式分别是接触或最远镜对的整圆期望。原核插入中输出的端片保持原布置，并未删去任何真实热初端。

记 \(C_\Delta=(1-\operatorname{Ad}U^{H/a})^k C\)，\(H>0\) 是整格步。用
\(q(\omega)=|1-e^{iH\omega}|\)，定义
\[
 M_C(s,k)=\int q^{2k}\,d\mu_s
   =\operatorname{Tr}(C_\Delta K_{s-\ell} C_\Delta^* K_{R-s-\ell})/
        {\cal Z}_\square.
\]
给两把任意词 \(C,C'\)，原 \(x\) 方向的两空隙 \(d-\ell,R-d-\ell\) 在 Hilbert–Schmidt Cauchy 两侧各劈一半，得
\[
 \left|E_\square\,\Delta_H^k W_1\,\Delta_H^k W_2\right|
    \le\sqrt{M_C(d,k) M_{C'^*}(d,k)} .                              \tag{7}
\]
若取复内积，第一份先换成其共轭。\(C'^*\) 在中心镜对的插入对应反射后的词，不需要假定原词空间对称。

## 2　插回及常数

当 \(d\ge2\ell\) 时令 \(\theta=(d-\ell)/(d_0-\ell)\)。在 (6a) 的每一对谱标上做 Hölder，再对有限质量测度做一次幂均值，\(n=\lceil k/\theta\rceil\)，有
\[
 \begin{split}
 M_C(d,k)
 &\le\mu_\ell(1)^{1-\theta}
       \left(\int q^{2k/\theta}\,d\mu_{d_0}\right)^\theta
 \le M_C(d_0,n)^{k/n}.                                             \tag{8}
 \end{split}
\]
\(\theta=1\) 时直接使用末端。即使 \(C\) 只有零频，式子仍成立。不能用相邻能量行的平均值代替这个逐项插值。

\(M_C(d_0,n)\) 是镜对原词相关在时间 \(-nH\) 到 \(nH\) 的中心 \(2n\) 阶差，整体符号 \((-1)^n\)。实际核是
\(E[W_1\tau_t(\theta_x\overline{W_1})]\)，所有整数点均由 (1) 的同一多项式给出。本页 \(r>d_0/16384=R/32768\)。当 \(d\ge 2^{19} kH\) 时
\[
 n\le 2kR/d,\qquad nH\le R/262144<r/8.
\]
故 (3) 的第一项给
\[
 M_C(d_0,n)\le 2(16nH/r)^{2n},\qquad
 M_C(d,k)\le 2(2^{20}kH/d)^{2k}.                                   \tag{9}
\]
常数没有乘 \(p\) 或 \(n\) 的额外幂。\(k\) 和 \(n\) 带来的全部次数费用在上式中。同样的结论适用于 \(C'^*\)。

## 3　真实三维合计

取 \(x\) 为任一实现最大空间环距的轴，\(k=2\)。设锚在半径 \(L\ge1\) 的立方体中至多 \(C_0L^3\) 个，近邻以 \(4^k\) 控制，远邻由 (7)–(9) 得 \(d^{-4}\)。以 \(D_*=\max(1,2\ell,2^{20}kH)\) 计，远处第 \(j\) 二进壳对一行的贡献不超过 \(16 C_0 D_*^3 2^{-j}\)，近处至多 \(16 C_0 D_*^3\)。故
\[
 \|E[\Delta^2_H W\,(\Delta^2_H W)^*]\|_{\mathrm{op}}
 \le 48 C_0 D_*^3 .                                                 \tag{10}
\]
这用的是原方环的所有空间交叉和最大的绝对行和。若 \(W_i=P_i U_i\)，给定两张整片后两份来自反侧弧的词独立，则
\[
 E[\operatorname{Cov}(U\mid{\cal E})\circ E[PP^*\mid{\cal E}]]
   \preceq E[\Delta^2_H W\,(\Delta^2_H W)^*] .
\]
必须把**整个乘积**平移到原旧弧里，选符号使每个正次项可由旧弧读出。证明是对每个确定系数向量先取给整条旧弧的条件方差。另一侧用反向平移重复。如果 \(H\) 可取 \(O(1+b)\)，[第 60 轮 LABEL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0c26ff6fc7dff707052efdf9824770f916f913f3/research/dual-innovation60-2026-12-12/math_tools/handoffs/2026-12-12/innovations60/LABEL.md) 中两份四点费均至多 \(C M(1+b)^3\)。位移差分归一后的附加词也必须满足相同支架和幅度条件。此处没有将核的条件协方差逐项取绝对值后再用矩阵序。

设上游的低窗输入和反射匹配成立，\(1\le t\le K\log R\)，\(b\le C'(1+t)\)。若在所用细格上满足 (2) 的最远处条件，(10) 代 PRESSURE (P5) 得
\[
             H_R(t)/R^3\ \ge\ c_g e^{-gt}/(1+t)^3
\]
在低能窗非空的分支成立。共同常数来自原布局及固定源。在该分支只需对 \(H_R(t)\) 偏小的格核查几何条件。若 \(\log(10+\limsup_a\Gamma)=o(R/\log R)\)，则对充分大 \(R\) 和各自的充分细格，最远处 (2) 已满足。取 \(t\sim C\log R\)，再有 \(H_R(t)\le R^{\delta+o(1)},\ \delta<3\) 同序上端，即排除 \(0<g<(3-\delta)/C\) 内有质量。这是条件推论。没有在本页给出两项原格上端。
