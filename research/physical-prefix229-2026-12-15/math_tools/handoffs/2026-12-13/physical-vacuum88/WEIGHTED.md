# 任意原场词在非零光锥附近的进一步限制

这里把 [MULTISCALE](MULTISCALE.md) 的分块论证用于没有点张量协变公式的任一固定局域词。核心问题是实验室高能尾。在实时间只作紧支撑平均，同时让两个频率方向都有所需的指数衰减，余项可压到任意给定幂。临时权随半径改变，其支撑和导数阶数在每一步固定。

## 一　逐相结论

设 \(A\) 是任一固定光滑紧支撑原场词或有限线性组合，\(\nu_A\) 为 \(A\Omega\) 的四动量谱测度。若对某个固定 \(N\ge10,\ \alpha>0\) 有 \(F_N(R)=O(R^{-2\alpha})\)，则对所有固定 \(0<a<b<\infty\) 与 \(\epsilon>0\)，
\[
 \boxed{\quad
    \nu_A\{a\le E\le b,\ 0\le p^2\le R^{-2}\}
                       \lesssim R^{-\max(1+\alpha,2\alpha)+\epsilon}.
 \quad}                                                         \tag{A1}
\]
\(2\alpha\) 部分已经由 [CONE (C1)](CONE.md) 得到。若前提逐相一致，结论也逐相一致。若只有混合表的 \(\int_{(0,1]}s^{-3-\alpha}d\sigma<\infty\)，则先用 Tonelli 在几乎处处的相上应用 (A1)，它不保证较强的 \(1+\alpha\) 幂逐相可积。在同一有限能带，由 (A1) 可得所有 \(b'<\max((1+\alpha)/2,\alpha)\) 的不变质量平方负 \(b'\) 次矩有限。

## 二　实验室权与单步命题

先取对称 \(A\)，固定 [CONE §二](CONE.md) 的 \(f,g\)，特别 \(|\widehat f|\ge1/2\) 在 \([a,b]\)。设 \(r=|\mathbf p|\)。记
\[
 G_K(u,L)=\int_{E>0} E^{2K-2}|\widehat f(E)|^2
          e^{-u(E+L^2(E-r))}\,d\nu_A(p),\qquad u\ge0.
\]
给定任意 \(0<\epsilon_0<1,\ P>4\)。对足够大的固定整数 \(K\) 和每个 \(u\ge0\)，存在固定 \(u'>0\) 使
\[
 \boxed{\quad
 G_{K+1}(u',R)
   \le C R^{\epsilon_0}\sqrt{F_N(R)}
       \frac{1+\sup_{1\le L\le R} L G_K(u,L)}R+C R^{-P}.
 \quad}                                                         \tag{A2}
\]
可用同一个 \(K\) 下限覆盖有限多步，所需时间核的支撑大小可随 \(u\) 改变。若已有 \(G_K(u,L)=O(L^{-q})\)，\(0\le q\le1\)，则右侧至多为 \(C R^{-\alpha-q+\epsilon_0}+C R^{-P}\)。从 \(u=0,\ q=0\) 开始，在每一步提高一次 \(K\) 并用上一步的 \(u'\)。取 \(P>4+2\alpha,\ \epsilon_0<\alpha/2\)，有限步达到 \(q=1\)，再取所需的小 \(\epsilon_0\)。最后在 \(a\le E\le b,\ p^2\le R^{-2}\) 上 \(R^2(E-r)\le1/a\)，权有固定正下界，即得 (A1)。一般词分为两个对称部分作估计。

## 三　实紧支撑的额外时间权

固定很小的 \(\kappa>0\)，取 \(J\) 为预先给定的大整数。可以在实验室时间增添实偶有符号平均 \(b_R\)，其支撑半径固定，
\[
 \|b_R\|_1\le C R^\kappa,\quad
 |\widehat b_R(E)|\le C R^\kappa e^{-u|E|}+C R^{-J},\quad
 \widehat b_R(E)\ge \tfrac12 e^{-t_0 |E|}-C R^{-J} .             \tag{A3}
\]
其中 \(t_0=2u+1\)。为证，取 \(T_0\) 足够大，置
\[
      m_0=\lceil C_J\log(eR)\rceil,\qquad
      q_\infty(x)=-\frac1{2\pi i}
                \frac{(1+i(x+it_0)/T_0)^{-m_0}}{x+it_0}.
\]
以 \(b_R\) 为其在 \([-T_0,T_0]\) 内的实部，并在外面置零。先取 \(C_J\) 足够大保证尾部 \(O(R^{-J})\)，再取 \(T_0\) 大到
\(2(C_J+1)(t_0+u)/T_0<\kappa,\ T_0>4(t_0+u)\)。
和 [CONE (C14)](CONE.md) 一样的两条移线给前两式。为核对第三式，采用 \(\widehat q(E)=\int e^{-iEx}q(x)dx\)。若 \(Y\) 服从形状 \(m_0\)、率 \(T_0\) 的 Gamma 分布，则
\[
             \widehat q_\infty(E)=e^{-t_0E}\Pr\{Y\ge -E\}.
\]
可直接对右端作逆 Fourier 变换。它在负半轴迅速衰减，交换 \(Y\) 平均和从 \(-Y\) 起的积分由 \(t_0<T_0\) 合法。故全实轴 Fourier 值非负，且在 \(E\ge0\) 等于 \(e^{-t_0E}\)。取实部得到两频率的对称平均，即得下界。\(b_R\) 只用于平移已有光滑词，端点截断没有改变场的测试正则性。

## 四　把分块用于各旋转词

对各个 \(O\in SO(3)\)，把 [MULTISCALE §三](MULTISCALE.md) 的基本场改为整体实旋转后的 \(A\)，并在每层加入同一实验室时间平均 \(b_R\)。先把 \(b_R\) 除以 \(C R^\kappa\)，使其总变差至多一。所有固定阶粗范数和孤立点的频率切分仍以原 \(f^{(K)}\) 核完成，额外时间平移有界。因 \(O\) 属紧群，所有实坐标支撑半径、测试半范数与每个分量的系数都可共同选定。无需对 \(A\) 逐点指定 tensor 极化。最后把归一化乘回时，二次词至多损失 \(C R^{2\kappa}\)。

说明 (M4) 的替代。令 \(T=T_i,\ L=T_{i+1}\)，\(w=O\mathbf p/r\)。在归一化的词上，所有分割中出现的 \(g_j\) 都有共同的迅速衰减界。除 \(O(R^{-J})\) 误差外，\(T^2\) 倍的方差上界可取为
\[
 V_i(O)=C T^2\int d\nu_A(p)\ E^{2K}|\widehat f(E)|^2
     e^{-2uE}(1+T r |w_\perp|)^{-M}
             (1+L^2(E+r w_3))^{-M}.                            \tag{A4}
\]
\(M\) 可任意预选大。因 \(T\le R\)，选择 (A3) 的尾精度时多留几个幂即可。这里保留 \(j=i+1\) 的光状平移，其他层平均的模至多一。(M5) 只须将 \(B_m(T_{i+1})\) 替换为 \(V_i(O)+R^{-J}\)。各步的粗多项式界仍适用，且 \(U_i\ge R^{-1}\)。因此 (M6) 和 (M9) 对每个 \(O\) 仍成立。

对 \(r\ge E/2,\ E>0\)，球面均值满足
\[
 \mathbb E_w(1+Tr|w_\perp|)^{-M}\le C_M(1+Tr)^{-2}.
\]
另有 \(E+r w_3\ge E-r\)。对 \(r<E/2\)，\(E-r>E/2\)，可直接用
\(E^{2K}(1+L^2E/2)^{-M}\lesssim L^{-4K}\)（\(M\ge2K\)）。网格末端 \(\theta_n>0\) 固定，先选 \(K\) 足够大使 \(R^2 T_n^{-4K}\le R^{-J}\)。故
\[
 \int V_i(O)\,dO
    \le C\int E^{2K-2}|\widehat f(E)|^2 e^{-2uE}
                         (1+L^2(E-r))^{-M}d\nu_A+C R^{-J}
    \le \frac{C}{L}\left(1+\sup_{1\le v\le R}vG_K(u,v)\right).
 \tag{A5}
\]
最后一步对 \(L^2(E-r)\) 分 \(4^j\) 窗，每窗用 \(v=L/2^j\) 处的指数下界，余下 \(v<1\) 的尾巴用固定总能量矩。常数允许依赖 \(u\)。当 \(u=0\) 时同样成立。此方向只在 (M6) 的右侧对 \(O\) 积分，未用平方均值替代均值。各块的 \(V_i\) 不必在实旋转间单调。

现在令 \(P_O\) 为最外层词，已恢复 \(b_R\) 的原归一，在 \(\Lambda_{\lambda R}\) 后取值，其中 \(\lambda=\lambda_0>0\) 按原归纳从内至外固定。对所有保持至少 \(R\) 类空裕量的两个平移，由 (M5)、(M6)、(A5) 得
\[
 \int\|P_O(x)P_O(y)\Omega\|\,dO\le C R^{-2}\mathcal B_R,\qquad
 \mathcal B_R= R^{\epsilon_0/2}
           \frac{1+\sup_{1\le v\le R}vG_K(u,v)}R .
 \tag{A6}
\]
这里先选网格使每段长度与末端指数均小于 \(\epsilon_0/10\)，再选 \(30n\eta<\epsilon_0/10\) 及 \(2\kappa<\epsilon_0/10\)。每个层数有限，常数吸收其总和。所有额外实时间平移的支撑虽可很大，却只需选固定的分离几何。粗幂不依赖 \(u,K\)，它们只影响常数和充分大半径。

## 五　角继续后的符号与光状平均误差

使用 [CONE §三](CONE.md) 的 \(\Phi,\mathcal D\)，这次以 \(P_O\Omega\) 代替 \(v_O\)。在该公式中将
\[
     A_0=(\lambda R^2+\lambda^{-1})/2,\qquad
     B_0=(\lambda R^2-\lambda^{-1})/2 .
\]
此时 \(Q=A_0E+B_0r w_3\ge0,\ A_0-B_0=1/\lambda\)，故 (C7)–(C9) 仍成立，常数可依赖 \(\lambda\)。先将各层光状平均全部省去，保留实验室 \(b_R\)，所得量加一个圆圈上标。特别
\[
 Z_R^\circ(v)=R^2\int E^{2K}|\widehat f(E)\widehat b_R(E)|^2
             \,\mathbb E_w[|\widehat g(Rr w_\perp)|^2e^{-vQ}]\,d\nu_A .
\]
(C9) 在去掉光状平均后的形式为
\[
      Z_R^\circ(v')\le C_{t,\ell}\mathcal D^\circ(-it,\ell)
                                             +C R^{2-4K+2\kappa}.
 \tag{A7}
\]
其中 \(v'\) 是由任一固定 \(t,\ell\) 给出的有限常数。

光状平均的影响必须单独估计，不能在球面积分内忽略符号。记
\(\gamma=2(1-\theta_1)>0\)。因为
\(Q=\lambda R^2(E+r w_3)/2+(E-rw_3)/(2\lambda)\)，
有
\[
 0\le 1-\prod_{j=1}^{n}
       |\widehat q(T_j^2(E+r w_3))|^2
            \le C R^{-\gamma} Q .
\]
导数乘子由前锥界 \(|R r w_1|\le Q\) 至多 \(C_{t,\ell}Q\)，故
\[
   |\mathcal D^\circ(-it,\ell)-\mathcal D(-it,\ell)|
                   \le C_{t,\ell} R^{-\gamma} Z_R^\circ(t/2).
 \tag{A8}
\]
实平移端用 (C10)、(C11) 中**未作时间平均**的导数版本和 (A6)。对任意固定大实区间 \([-T_*,T_*]\)，取 \(\ell\) 足够大以留出 \(R\) 的类空裕量。于是
\[
               |\mathcal D(x,\ell)|
                       \le C_{T_*,t}\sqrt{F_N(R)}\mathcal B_R
                          \qquad (|x|\le T_*).
\]
对虚时间 \(t\) 采用 (C13) 的有理核，\(m_*=\lceil C_J\log(eR)\rceil\)。先取 \(T_*\gg t C_J/\epsilon_0\)，再按它取 \(\ell\)。实区间内核的总变差至多 \(C R^{\epsilon_0/3}\)，外部尾巴可压到 \(O(R^{-J})\)。这里 (C6) 对 \(P_O\) 可用 \(C R^{2\kappa}\) 代替常数，因为固定的内部光状平移在每个 \(O\) 的真空向量上都是酉平移，对每一份平移后的横向平均用 (T2) 再用三角不等式。与 (A7)、(A8) 合并，在 \(J,K\) 预留足够大时
\[
   Z_R^\circ(v')\le
     C R^{\epsilon_0/3}\sqrt{F_N(R)}\,\mathcal B_R
      + C R^{-\gamma} Z_R^\circ(t/2)+C R^{-P-2}.                 \tag{A9}
\]
从 \(Z_R^\circ(0)\le C R^{2\kappa}\) 开始，每次选 \(t/2\) 至少为上一步的 \(v'\)，沿用同一批原探针。已知 \(Z_R^\circ\) 递减。因 \(\gamma>0\)，只需固定有限次就能将初始项压入 \(O(R^{-P-1})\)。每步只增大几个固定几何数，\(\lambda\) 和实验室 \(b_R\) 不改变。

最后取此时的固定 \(v'\)。在 \(E\ge R^{-2}\) 的球面，限制到 \(-e_3\) 的角半径 \(c/[R(1+E)]\)。横向因子有固定正下界，球面质量至少 \(c'/[R^2(1+E)^2]\)，且 \(Q\le C_\lambda(E+R^2(E-r))\)。由 (A3)
\[
           |\widehat b_R(E)|^2\ge \tfrac18 e^{-2t_0 E}-C R^{-2J}.
\]
取 \(u'\) 足够大，吸收 \((1+E)^{-2}\) 及固定的指数。\(E<R^{-2}\) 上 \(E^{2K}\) 给充分小的余项。于是
\[
               G_{K+1}(u',R)\le C Z_R^\circ(v')+C R^{-P-1}.
\]
这与 (A9) 给出 (A2)。所有镜像或 Fourier 权都只在固定阶惯性坐标中使用。没有对随 \(R\) 任意变化的局域制备词给出共同常数。
