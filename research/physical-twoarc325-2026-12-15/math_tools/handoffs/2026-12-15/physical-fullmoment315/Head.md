# 原峰的热权、斜率区间与等号

沿 [A277.2、9](../physical-peakrelay277/README.md)、[P1、P8](Tilt.md)、[R1](Rigid.md) 及 [H1](Peak.md)、[H4](Horizon.md)、[H13–14](Curvature.md) 的同史前件与实表限序。固定充分大 \(m\) 后取晚峰，以下只读 \(x=1\) 上的长轴普通谱和相邻短边。以 \(R=M/Z\) 记完整纵整数二阶矩。

## 1　同层可读的谱隙

记 \(a=A(1)\)，按副本排序，\(g=\min(1,a-\lambda_2(1))\)。重首根时取 \(g=0\)，无第二根取 \(g=1\)。有
\[
 R(T,1)\le C_m T^5\left(1+\frac{T}{1+Tg}\right).                    \tag{1}
\]
在 H4 的真矩阵 \(K_n(x)\) 上取 \(K_n(1)=\operatorname{diag}(\lambda_i)\)，\(J_n=K_n'(1)\)。固定秩上端 \(d\le C_m\) 与余谱间隔只需逐层在 \([1/(2m),3/(4m)]\) 中挑切点。令 \(g_{ni}=T(a-\lambda_i)\)。在 P8 的最小式试 \(r=(J_n)_{11}\)，则 \(11\) 项为零。其余每一项的积分权至多 \(C/[(1+g_{ni})(1+g_{nj})]\le C/(1+Tg)\)，见 H6。故 \(W_T\le C_m/(1+Tg)\)。H4 及 \(Z(T,1)=2h+O_m(T)\) 给该簇的权 \(1/2+O_m(e^{-c_mT})\)，可直接对该簇重作 P8 的混合方差计算。代入 P1 得 (1)。尤其 \(Tg\to\infty\) 即排除六次幂。

## 2　只保留具有正极限热权的副本

沿 \(R(T,1)/T^6\to D\) 的列进一步取 \(d\) 固定、\(J_n\to J_\infty\)、\(g_{ni}\to g_i\in[0,\infty]\)。令 \(S=\{i:g_i<\infty\}\)，\(P\) 为到 \(S\) 各副本上的正交投影，置
\[
 G=\operatorname{diag}(g_i)_{g_i<\infty},\qquad
 J=PJ_\infty P|_{\operatorname{Ran}P},\qquad
 l_*=\lambda_{\min}(J),\quad r_*=\lambda_{\max}(J).
\]
沿同列取 R1 的无缝极限剖面，则每个实 \(u\) 上
\[
 H(u,0,0)=\frac{\operatorname{Tr}\exp(-G+uJ)}{\operatorname{Tr}\exp(-G)}.
                                                                    \tag{2}
\]
确实在固定 \(u\) 紧段，
\[
 T[K_n(1+u/T)-aI]=-\operatorname{diag}(g_{ni})+uJ_n+O_m(u^2/T).
\]
右侧分成 \(P,1-P\) 两块。若有第二块，其最大根趋于 \(-\infty\)，非对角块有界。把交叉二次型上控为 \(\epsilon\|v_P\|^2+C\epsilon^{-1}\|v_{1-P}\|^2\)，取 \(\epsilon=(\min_{i\notin S}g_{ni})^{-1/2}\)。由极小极大原理及压缩交错，前 \(\operatorname{rank}P\) 根收敛到第一块的根，其余趋于 \(-\infty\)。H4 中的误差除以 \(e^{Ta}\) 后趋零，再用原点归一化即得 (2)。这里仅对 \(u/T\) 变化的剖面删掉 \(g_i=\infty\) 的副本，不能在估算 \(T W_T\) 时照删。

若 \(A_n\to A_\infty\)，则 \([l_*,r_*]\subseteq[l,r]\)，其中 \(l,r\) 为 H13 的极限左右导。对每个 \(P\) 中单位向量，用其 Rayleigh 商在 \(1\pm s\) 处下控 \(A_n\)，先 \(n\to\infty\) 再 \(s\downarrow0\) 即得。由 (2) 的极值上、下界，\(\log H(u,0,0)\) 于正、负无穷的渐近斜率恰为 \(r_*,l_*\)。因此仅用 H14 证明中 \(v=0\) 的能量比较，可将 H13、H14 的 \(l,r\) 全部换成 \(l_*,r_*\)，特别地
\[
                D\le (r_*-l_*)^2/(16\pi^2).                         \tag{3}
\]
若 \(J\) 是标量，或 \(G,J\) 对易且 \(J\) 只有两个不同特征值，则由 (2) 和 [G1 的两斜率判据](Profile.md) 得 \(D=0\)。

## 3　正等号强迫交换与热容亏量

若 (3) 取正等号，令 \(p=(r_*+l_*)/2,\ \Delta=r_*-l_*\)。H13 的等号论证用 \(v=0\) 即给
\[
 H(u,0,0)=e^{pu}\cosh^2(\Delta u/4).
\]
由此可证 \(GJ=JG\)，且 \(J\) 的谱恰为 \(l_*,p,r_*\)，在 \(e^{-G}/\operatorname{Tr}e^{-G}\) 中三组权为 \(1/4,1/2,1/4\)。

令 \(E\) 为 \(J\) 的最大根投影。由上节的两块比较，
\[
 \lim_{u\to+\infty} e^{-r_*u}\operatorname{Tr}e^{-G+uJ}
     =\operatorname{Tr}_{E}e^{-EGE}.
\]
右边等于 \(\operatorname{Tr}(e^{-G})/4\)，且左边依等号剖面以指数速度趋近。若 \((1-E)GE\ne0\)，在 \(EGE\) 的标准正交本征基中取 \(v\) 使 \(q=-(1-E)Gv\ne0\)。把这一个向量换为 \((v+cq/u)/\|v+cq/u\|\)，仍与其余基向量正交。对 \(-G+u(J-r_*I)\) 的 Rayleigh 商变化为
\[
 u^{-1}\big(2c\|q\|^2-c^2\langle q,(r_*I-J)q\rangle\big)+O(u^{-2}).
\]
取小固定 \(c>0\)，首项严格正。对这组正交向量分别用指数函数的标量谱 Jensen 不等式，左边就至少为右边加 \(c'/u\)，矛盾。因此最大根空间约化 \(G\)。对 \(-J\) 同理。移去两端后剩余迹正比于 \(e^{pu}\)，取 \(u\to\pm\infty\) 得剩余块上 \(J=pI\)，从而证得所述交换性和三组权。

此外 H1 的热容峰满足
\[
 \lim\frac{(\log h)^2/4-C_1(t_{\rm heat})}{\log h}
   =\tfrac12\operatorname{Ent}\big(e^{-G}/\operatorname{Tr}e^{-G}\big)
   \ \ge\ \tfrac34\log 2 .                                         \tag{4}
\]
等式对一般 (2) 子列也成立，因 \(T_1-T=O_m(T/h)\)，H1 和 H4 两种取头方式相差的副本均有固定间隔，归一热权收敛，H1 方差项有界。不等式使用正等号的三组权和熵的分组公式。因此 H13 正等号至少需要三份正极限热权，且强迫 (4) 的热容亏量。这些条件均不构造 Wilson 等号例。

## 4　核查时的两个细节

* [Horizon 的三支标量例](Horizon.md) 用 \(T=m\log(h/3)\) 可检验所列标量界。若还配 A277.9 的网格精度，取 \(D_h=2^{\lceil\log_2 h\rceil}\)，\(T=\lfloor D_h m\log h\rfloor/D_h\)，改用 \(a_h=\log(h/3)/T\)。于是 \(Z(T,o)=2h\)，\(X=(h+3e^{a_h})^2/(h+3e^{2a_h})=h+O(1)\)，\(T=m\log X+O(m/X)\)，剖面不变。原例没有主张完整实表。
* H8 的 \(T^6\) 可降为 \(T^4\)，相应 H7 可降为 \(T^8\)。对 O1 所需的三个 \(s\)，若 \(A(s)\ge A(x)/2\)，直接积分 A277.2 两次，前因子只付 \(C_m\)。若 \(A(s)<A(x)/2\)，用 \(R_r=Y\sqrt{(q^2-(r+\delta)^2)/(q^2-\delta^2)}\le Y\) 和 \(YA(x)\gtrsim_m T\) 吸收原 \(T^2\)。两种情形的 \(r^2/T\) 增长率仍独立于 \(m\)。这项改进只影响左段的粗界。
