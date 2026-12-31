# 原峰全零谱的指数精度回传

2026-12-30。独立核查 [Noether376](Angle.md) 时所得的条件加强。沿用其中的同一历史、实表和原限序，特别采用 [U3](Return.md) 的共同算子及 [O1](Odd.md)。固定充分大 \(m\)，令 \(T\) 为任一充分晚的 [A277.9](../physical-peakrelay277/README.md) 峰，\(a_n\to a_*=1/m,\ T a_n=\log h_n+O_m(1)\)。不需要下穿导数、R1 或择子列。记 \(h=h_n\)。

存在 \(d,\sigma>0\)，只依赖固定 \(m\) 和同史上端，在同一表上对每个 \(S\in[(1-d)T,(1+d)T]\) 成立
\[
 \boxed{\quad
 \#\{i:P_i(S)=0,\ |\mu_i(S)|\le e^{-\sigma T}\}
                    \ \ge\ h(1-e^{-\sigma T}).
 \quad}                                                        \tag{E1}
\]
这里空间为 \((S,1,1)\)，\(P\) 为三维真整数，\(\mu\) 保留共同四体积减法。特别在 \(S=T\)，该窗原概率至少 \(1/2-O_m(e^{-\sigma T})\)，按需缩小 \(\sigma\)。在增长截面归首后窗心仍为 \(A(S)=q_0 S+O(1/S)\)。E1 只给计重下端，未将其余一半质量判成深谱。

## 1　略短一段上的计重和正间隙

先令 \(d>0\) 充分小，最后固定。写
\[
 t(z)=T(1-2d+dz),\qquad N=\lceil T\rceil,\qquad \gamma=a_*/1000.
\]
在实段 \(|z|\le1\)，用 [R4](Right.md) 于 \(x=1,1+1/(2N),1+1/N\)。因 \(t(z)A_n(x)\le Ta_n-dTa_n+O(1)\)，三迹距 \(h\) 均至多 \(h e^{-100\gamma d T}\)。各式均对先固定的 \(d\) 取充分晚层。由 O1 和正二差，
\[
 \sum_{\{P_i\ne0\}\ \cup\ \{|\mu_i|>e^{-10\gamma dT}\}}e^{\mu_i}
       \le h e^{-60\gamma dT}.                                  \tag{E2}
\]
确实 O1 只损失 \(O(T^4)\)，且后一集合上
\(|1-e^{\mu_i/(2N)}|\ge cT^{-1}e^{-10\gamma dT}\)。因此真全零、\(|\mu_i|\le e^{-10\gamma dT}\) 的计重为 \(h(1+O(e^{-10\gamma dT}))\)。E2 的坏集合再交 \(\mu_i\ge-\gamma dT\)，计重至多 \(h e^{-59\gamma dT}\)。后者给出下文所用的间隙，单有平台计重下端不够。

任取固定有限群模数 \(Q\)，只读平凡角色。按 U3 取本组的共同全纯算子 \(B(v)\)，实点紧、正半定，非零谱为 \(e^{\mu_i((1+v)T)/N}\)，其中 \(P_i\equiv0\bmod Q\)。取
\[
 F(z)=d^{-1}[I-B(-2d+dz)]=\sum_{j\ge0}F_j z^j .
\]
U3 的盘和模界对 \(Q,T\) 一致，故存在与小 \(d\) 无关的 \(C\ge1\)，使
\[
       \|F_j\|\le C^j d^{j-1}\quad(j\ge1).                     \tag{E3}
\]
不要求 \(\|F_0\|\) 对 \(d\) 一致。取 \(b=\gamma/8,\ \varepsilon=e^{-5\gamma dT}\)，以 \(P_z\) 表示 \(F(z)\) 在 \([-\varepsilon,\varepsilon]\) 上的实谱投影。对 \(|z|\le1\) 的实点，
\[
 \left|\operatorname{rank}P_z-h\right|\le h\varepsilon,\qquad
 \operatorname{rank}{\bf1}_{(-\infty,b)\setminus[-\varepsilon,\varepsilon]}
                      (F(z))\le h\varepsilon .                  \tag{E4}
\]
因为上述真全零好根全在 \(P_z\)，而 \(F<b\) 的根有
\(\mu>N\log(1-bd)\ge-4bdT\ge-\gamma dT\)，可用 E2。辅助零谱在 \(F=1/d\)。

## 2　近零块的 Schur 补在复内盘仍小

令 \(P=P_0,\ R={\bf1}_{[b,\infty)}(F_0),\ J=I-P-R\)，以下用 \(P\) 表示投影。先压去 \(J\)，写 \(D=P+R,\ G(z)=D F(z)D|_{D\mathscr H}\)。三块由中心谱分割，\(R G_0 R\ge bR\)，\(\operatorname{rank}J\le h\varepsilon\)。由 E3 存在固定 \(0<\rho<1\)，使 \(|z|\le\rho\) 上 \(\|F(z)-F_0\|\le b/8\)，可先统一于小 \(d\)。令
\[
 C_R(z)=R G(z)R|_{R\mathscr H},\quad
 L(z)=P G(z)P-P G(z)R C_R(z)^{-1}R G(z)P .
\]
\(\|C_R^{-1}\|\le 2/b\)，且 \(\|L(z)\|\le C_b\)，因为 \(\|P F_0 P\|\le\varepsilon,\ R F_0 P=0\)。

在实直径上，取 \(u=f+g\in\operatorname{Ran}P_z\cap\ker J,\ f=Pu,\ g=Ru\)。由 \(\|G(z)u\|\le\varepsilon\|u\|\) 的 \(R\) 分量，
\[
 g=-C_R(z)^{-1}R G(z)P f+O_b(\varepsilon\|u\|),\qquad
 \|u\|\le 2\|f\|.
\]
代回 \(P\) 分量得 \(\|L(z)f\|\le C_b\varepsilon\|f\|\)。这些 \(f\) 在 \(P\mathscr H\) 的余维至多 \(3h\varepsilon\)，故
\[
       h^{-1/2}\|L(z)\|_{\rm HS}\le C_b\sqrt\varepsilon
                    \qquad (z\text{ 实},\ |z|\le\rho).
\]
整个复盘上左边至多 \(2 C_b\)。在半宽和高均为 \(\rho/2\) 的上下矩形对任一 Hilbert–Schmidt 单位泛函用 [R3 的两常数估计](../../2026-12-12/physical-thermal85/ROOTS.md)，再取上确界。在 \(|z|\le r=\rho/4\) 上，实底边调和测度有统一正下端，故存在 \(\beta>0\) 使
\[
       h^{-1/2}\|L(z)\|_{\rm HS}\le e^{-\beta dT}.
\]
写 \(L(z)=\sum L_j z^j\)。Cauchy 给 \(\sum_{j\ge0}(r/2)^{2j}\|L_j\|_{\rm HS}^2\le2h e^{-2\beta dT}\)。对 \(\sum (r/2)^{2j}L_j^* L_j\) 去掉大于 \(e^{-\beta dT}\) 的谱，所余 \(E\subset P\mathscr H\) 的余维至多 \(2h e^{-\beta dT}\)，且
\[
    \|L_j f\|\le e^{-\beta dT/2} C_1^j\|f\|,\quad f\in E,\quad C_1=2/r .
                                                                  \tag{E5}
\]
这个步骤只取同一实表上的标量延拓。实点的少数异常方向可以随 \(z\) 完全改变。

## 3　把局部消元的 Taylor 多项式带出小盘

对单位 \(f\in E\)，在小盘内写
\[
       Y(z)=f-C_R(z)^{-1} R G(z)P f=\sum_{i\ge0}y_i z^i .
\]
则 \(y_0=f,\ y_i\in R\mathscr H\ (i>0),\ G(z)Y(z)=L(z) f\)。关键恒等式是
\[
 \langle y_k,G_0 y_k\rangle
   =\sum_{0\le i,j<k}\langle y_i,G_{2k-i-j}y_j\rangle
                   -\langle f,L_{2k}f\rangle,\qquad k\ge1 .        \tag{E6}
\]
确实，在小实段将 \(Y_{<k}=Y-Y_{\ge k}\) 代入二次型，因 \(Y_{\ge k}\) 属于 \(R\) 块，得到
\[
 \langle Y_{<k},G Y_{<k}\rangle
       =\langle f,L f\rangle+\langle Y_{\ge k},G Y_{\ge k}\rangle.
\]
两边比较 \(z^{2k}\) 系数即得 E6。这里 \(G_j=D F_jD|_{D\mathscr H}\)。

取 \(\alpha=1/8\)。现在将 \(d\) 固定得充分小，使 E3 的展开覆盖 \(|z|\le3\)，且
\[
       Cd/\alpha\le 1/2,\qquad 4 C^2 d/\alpha^2\le b/2 .
\]
再取固定 \(\eta>0\) 充分小，令 \(K=\lfloor\eta dT\rfloor\)。由 E5 可令 \(e^{-\beta dT/2}(C_1/\alpha)^{2k}\le b/2\) 于所有 \(1\le k\le K\)。对 E6 归纳得到
\[
                   \|y_k\|\le\alpha^k,\qquad 0\le k\le K.         \tag{E7}
\]
事实上左边至少为 \(b\|y_k\|^2\)，右边双和的绝对值至多
\[
 \alpha^{2k}d^{-1}\left(\sum_{s\ge1}(Cd/\alpha)^s\right)^2
               \le (b/2)\alpha^{2k},
\]
另一项用 E5。双和只用二阶及以上的 \(G_j\)，没有付出 \(G_0\) 的大范数。

目标 \(z_*=(S/T-1+2d)/d\in[1,3]\) 可以在消元盘之外。仅代入多项式 \(Y_{\le K}(z_*)\)，其范数至少一。\(G(z)Y_{\le K}(z)\) 的前 \(K+1\) 个系数恰是 \(L_jf\)。余项由 E3 和 E7 直接求和，故
\[
 \begin{split}
 \|G(z_*)Y_{\le K}(z_*)\|
 &\le e^{-\beta dT/2}\sum_{j=0}^{K}(3C_1)^j
    +d^{-1}\sum_{i=0}^K(3\alpha)^i\sum_{s\ge K+1-i}(3Cd)^s\\
 &\le e^{-\beta dT/4}+C'(3\alpha)^K .
 \end{split}                                                       \tag{E8}
\]
按需再缩小 \(\eta\)。以上没有在大盘上求 \(C_R^{-1}\)。

最后在 \(E\) 中取 \(J F(z_*)Y_{\le K}(z_*)=0\) 的核，这只是对 \(f\) 的线性条件，至多再损失 \(\operatorname{rank}J\)。由于 \(P Y_{\le K}=f\)，此映射不降维。对所得整块子空间，E8 已是未压缩 \(F(z_*)\) 的范数上端。以 \(F(z_*)^2\) 的谱投影即得至少 \(h(1-e^{-cT})\) 份 \(|F(z_*)|\le e^{-cT}\)，可缩小 \(c>0\)。乘回 \(d\) 及 \(N\) 取对数后仍为指数小。当前结论为 \(P_i\equiv0\bmod Q\)。各常数与 \(Q\) 无关，而目标实表 \(|\mu|\le1\) 的根数有限，故最后取一个不混叠的 \(Q\) 即证 E1。

**限序和反查。** 每个物理前缀先固定层、目标和有限群，原相容整步加细、再扩盒，以上解析算子只在同一极限表上使用。对每个 \(S\) 成立不表示能追踪同一组本征向量。若在原峰上对任意固定 \(\sigma>0\) 均有任意晚层违反 E1，即否证所列同史前件的合取。有限复算和三点反例见 [核查记录](Cross.md)。
