# 高斯支撑直线对选场费用的精确解

本页的有限维变分恒等式独立于格场。将它用于格场时仍需 (45) 与
[有限标签](COMPRESS.md)，并在原片一侧用 [独立外带 (A5)](OPEN.md)。
记 \(H=I(J:X,Y)\)，\(D_J=I(X:Y|J)\)，\(e=D(P_{XY}\Vert G)\)。
\(G\) 为独立标准正态对之积，相关 \(r_i\in[0,1)\)，写
\(\gamma_i=\operatorname{atanh}r_i\)，\(g(z)=\log\cosh z\)。
无配对的额外方向可添独立正态补齐，赋相关零。

## 一、有限维的精确下确界

固定 \(0<s\le1,\ \lambda>0\)。令
\[
 \phi_s(u)=\int_0^u\min(1,\tanh v/s)\,dv,\qquad
 \psi_{s,\lambda}(\gamma)=
   \min_{0\le u\le\gamma}\{\phi_s(u)+\lambda g(\gamma-u)\}.
\]
\(\phi_s(c(r))=a_s(r)+b_s(r)/s\)，端点 \(s=1\) 时即 \(i(r)\)。
允许所有两栏改权和任意共同变量，则
\[
 \boxed{\ \inf_{P,J}\{H+D_J/s+\lambda e\}
       =\sum_i\psi_{s,\lambda}(\gamma_i).\ }                      \tag{D1}
\]
因各项非负，以下只需讨论三项有限者。令 \(u_i\) 为各自唯一最优点，
\[
 \rho_i=\tanh u_i,\quad
 \delta_i=\tanh(\gamma_i-u_i),\quad
 w_i=\min(1,\rho_i/s)=\lambda\delta_i,\quad
 v_i=(1-r_i^2)/(1-r_i\rho_i).
\]
当 \(r_i=0\) 时以上解取 \(u_i=0\)。其余由严格凸的一元目标及两端导数给出。
取 \(Q\) 为各对方差 \(v_i\)、相关 \(\rho_i\) 的独立高斯积。
在 \(Q\) 的标准化和差坐标
\[
 U_i=(X_i+Y_i)/\sqrt{2v_i(1+\rho_i)},\qquad
 V_i=(X_i-Y_i)/\sqrt{2v_i(1-\rho_i)}
\]
中，写 \(Z_w=\frac12\sum_i w_i(U_i^2-V_i^2)\)。
由 \(v_i(1\pm\rho_i)/(1\pm r_i)=1\mp\delta_i\) 得逐点相消式
\[
 \lambda\log(dQ/dG)=\lambda\sum_i g(\gamma_i-u_i)-Z_w.             \tag{D2}
\]

当 \(\lambda\ge1\) 时，在 [TRADE §1](../../2026-12-13/physical-source98/TRADE.md)
以 \(Q\) 为参考，各坐标先除以 \(\sqrt{v_i}\)。
该页在对随机项估计**之前**已给出
\[
 H+D_J/s\ge\sum_i\phi_s(u_i)+E_P Z_w-D(P_{XY}\Vert Q).
\]
这一步由辅助相关 \(\min(s,\rho_i)\) 的高斯投影熵不等式和对坐标对的熵链给出，
同样适用于 \(s=1\)。加上 \(\lambda e\) 并用 (D2)，剩余项
\((\lambda-1)D(P_{XY}\Vert Q)\ge0\)。

当 \(0<\lambda<1\) 时，所有 \(\rho_i<s\)，且 \(\rho_*=\max_i\rho_i\le s\lambda\)。
对每个条件律 \(L=P_{XY|J}\)，由同页的高斯投影熵不等式有
\[
 D(L_X\Vert Q_X)+D(L_Y\Vert Q_Y)\le(1+\rho_*)D(L\Vert Q).
\]
逐坐标用此式时，两边的边缘 KL 均可再给全体更早的坐标对，故乘积版成立。
展开 \(I_L(X:Y)\) 并用 \(E_J D(L\Vert Q)=H+D(P_{XY}\Vert Q)\)，得
\[
 \begin{split}
 H+D_J/s
 &\ge \sum_i i(\rho_i)/s+E_P Z_w+
       (1-\rho_*/s)E_J D(L\Vert Q)-D(P_{XY}\Vert Q)\\
 &\ge \sum_i\phi_s(u_i)+E_P Z_w-\lambda D(P_{XY}\Vert Q).
 \end{split}
\]
再用 (D2) 即给全部下端。这里的补强必要，直接沿用上一段会留下负系数。
取 \(P_{XY}=Q\)，再逐模按
[TRADE §2](../../2026-12-13/physical-source98/TRADE.md)
用独立共同正态将条件相关降至 \(\min(s,\rho_i)\)，两项和恰为
\(\sum_i\phi_s(u_i)\)。又 \(D(Q\Vert G)=\sum_i g(\gamma_i-u_i)\)，故到达 (D1)。

## 二、保留原有模态积分

\(\psi_{s,\lambda}\) 为凸、递增、零点值与右导数均为零的函数。
其导数为最优 \(w\)，在 \([0,1]\) 内，故有有限正测度 \(\mu\) 使
\(\psi_{s,\lambda}(\gamma)=\int_0^\infty(\gamma-z)_+\,\mu(dz)\)。
被积函数在 \(\gamma=c(r)\) 时即 \(a_{\tanh z}(r)\)。
由 [MODES (16)](../physical-seam100/MODES.md) 对 \(a_s\) 的结论及
对 \(c\) 的一致上界，支配收敛给首项系数
\[
 \Psi_{s,\lambda}=2D\int_{\mathbb R^3}
    \psi_{s,\lambda}(\operatorname{atanh}e^{-|k|})\,{d^3k\over(2\pi)^3}.
\]
参考谱的微小缩放按 [有限标签 §三](COMPRESS.md) 无损。
在 (C1) 对每个标签用 (D1) 再平均，经该页 §四和 (A5) 得
\[
 \boxed{\ I'(J:X,Y)+s^{-1}I'(X:Y|J)+\lambda D(P'\Vert P_b)
                \ge (\Psi_{s,\lambda}-o_{s,\lambda}(1))\mathcal N.\ } \tag{D3}
\]
这里 \(P'\) 是两原片任意改权，\(J\) 是其任意共同变量。
当 \(D(P'\Vert P_b)>(\Psi_{s,\lambda}+1)\mathcal N/\lambda\) 时结论直接成立，
故仅在原 \(O(\mathcal N)\) 范围内用比较。对两核心的同式只用 (C1)。
(D1) 的等号指高斯优化，(D3) 暂只给原片下界。
固定 \(s\) 先令 \(\lambda\to\infty\) 得 \(\Psi_{s,\lambda}\to\mathcal F_s\)，
再令 \(s\downarrow0\) 得 \(c_D\)，均可由 \(0\le\psi_{s,\lambda}(\gamma)\le\gamma\)
支配收敛。

## 三、最大亲和度和有限秩的直接推论

对 \(s=\lambda=1\)，\(u_i=\gamma_i/2\)，
\(\psi_{1,1}=2\log\cosh(\gamma/2)\)。
任意两栏表用 Gibbs 变分有
\[
 -2\log\sup_{\mu,\nu}\operatorname{Aff}(P,\mu\otimes\nu)
      =\inf_{P'}\{D(P'\Vert P)+I_{P'}(X:Y)\}.
\]
固定乘积时取归一的几何平均，再对两边缘优化即证。
由 (D3) 取常 \(J\)，得到原片的负二倍对数亲和度下界
\((\Psi_{1,1}-o(1))\mathcal N\)。其系数可用正项复算
\[
 \Psi_{1,1}=\frac{D}{8\pi^2}
 \sum_{k\ge1}\frac{1-\binom{2k}{k}/4^k}{k^4}.                     \tag{D4}
\]
令 \(x=r^2\)，对 \(\log[(1+(1-x)^{-1/2})/2]\) 求导得到
\(((1-x)^{-1}-(1-x)^{-1/2})/(2x)\)，逐项积分即得。
截到 \(K\) 项的级数尾至多 \(1/(3K^3)\)。

若 \(Q\) 是至多 \(r\) 项的非负乘积混合，\(\eta=1-\operatorname{TV}(P_b,Q)>0\)，
取 \(P'=(P_b\wedge Q)/\eta\)，接 \(Q\) 的分量后验。
\(D(P'\Vert P_b)\le-\log\eta\)，且 \(I'(X:Y|J)\le D(P'\Vert Q)\le-\log\eta\)，
因为联合 KL 链的每个条件项以乘积作参考。故
\[
 \log r+(\lambda+s^{-1})\log(1/\eta)
              \ge (\Psi_{s,\lambda}-o_{s,\lambda}(1))\mathcal N.    \tag{D5}
\]
固定任一速率严格小于 \(c_D\)，先选小 \(s>0\) 再选大而有限的 \(\lambda\)
便给正的重叠衰减指数。

## 四、原格步数较小时

在 [SHORT](../physical-seam100/SHORT.md) 的分支 \(1\le b\le y_N^{2P}\)
直接从原片出发，无须 (A5)。原格 \(M_l=I\)，
[压缩 §二](COMPRESS.md) 的 (C3) 可直接取 \(\kappa=\min(\rho,1)\)，
因为 \(\|u\|\le\rho^{-1}\|Lz\|\)，且 \(M_\alpha=M_l\)。
故在 \(T\asymp b y^2\) 下同样有 \(T\min(\rho,1)\ge y^{4/3}\)
对 \(\rho\ge y^{4/3}/T\) 成立。其余秩、标架和熵的计数以 \(b\)
代 \(t\) 即可，\(h=y^{30P+200}\) 足够大。原 (42)、(45) 和压缩的
(C1) 在这里都用真实原片。于是 (D3)、(D5) 的系数替换为
\[
 \Psi_{s,\lambda,b}=2D b^3\int_{[-\pi,\pi]^3}
  \psi_{s,\lambda}(\operatorname{atanh}e^{-b\omega(p)})\,{d^3p\over(2\pi)^3},
\]
其中 \(\omega\) 按 (47)。这由同页的相对边界模态求和及
\(\psi\le c\) 的支配即得。随 \(b\to\infty\) 缩放 \(k=bp\)
给上述连续系数。原片 (48) 两处线性散度系数也可同时改为 \(2\)。
