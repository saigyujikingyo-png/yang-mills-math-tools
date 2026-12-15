# 一层时间面的正积分

在[原作用和时钟](../../2026-12-12/physical-rg83/INPUT.md)上工作。固定有限周期空间 \(L^3\)，写 \(V=L^3\)，空间正边集 \(\mathcal E\) 大小 \(3V\)。时间 \(n\ge3\) 格，长圆 \(kn\) 格，\(k\ge2\) 为任意整数。记 \(Z_j=\operatorname{Tr}T^j\) 是未归一的普通时间 \(j\) 格配分，\(T\) 是含 Gauss 平均的 Wilson 转移。在本页
\[
 D_k(n,L)=\log Z_n-\frac1k\log Z_{kn},\qquad
 \frac{D_k}{nV}=P_{n,L}(\beta)-P_{kn,L}(\beta).                    \tag{1}
\]
每一项的裸参数均为同一 \(\beta\)。可取 \(kn=L\)，也可只取 \(k=2\)。前者的长圆就是四向等长盒。可减去任一共同体积项，不改变 \(D_k\)。

## 1　选中一步，保留其余的原作用

紧矩阵群 \(G\subset U(r)\) 可不连通。将一个矩阵按实部、虚部排成实向量并除以 \(\sqrt r\)，记 \(v(g)\)。于是
\[
 |v(g)|=1,\qquad s(gh^{-1})=1-v(g)\cdot v(h).
\]
在两片空间边 \(x,y\) 之间，先把该步的时间边放到单位元，写
\[
 W_e=v(x_e)+v(y_e),\qquad |W_e|^2=4-2s(x_ey_e^{-1}).
\]
记 \(M(x)=\exp[-\frac\beta2\sum_{f\ {\rm spatial}}s(U_f(x))]\)，\(\Pi\) 为整片顶点 Haar 规变平均。原单步等于 \(T=\Pi R_0\Pi\)，\(R_0(x,y)=M(x)M(y)\prod_{e}e^{-\beta s(x_e y_e^{-1})}\)。由同步规变不变性，重复的投影只用一次，正是原时间边积分。核为非负实数，算子也正半定，后者由实内积指数的张量幂展开。全程保留所有允许扇区。

给每根边一个实外场 \(\xi_e\)，令 \(0\le u\le\beta\)，将选中的一步改为
\[
 \begin{split}
 R_{u,\xi}(x,y)&=R_0(x,y)
       \exp\{\xi\cdot W-u|W|^2/2\}\\
  &=M(x)M(y)\exp\{-2u|\mathcal E|+
       \xi\cdot W-(\beta-u)\sum_{e}s(x_e y_e^{-1})\},\\
 A(u,\xi)&=T^{(n-1)/2}\Pi R_{u,\xi}\Pi T^{(n-1)/2},\\
 Z&=\operatorname{Tr} A,\qquad H=\operatorname{Tr} A^k,\qquad
 g=H^{1/k}.
 \end{split}                                                       \tag{2}
\]
这是仅在所选层各向异性的正积分。若原位保留时间边，可以先用该步的时间边把后一片平移到前一片的标架再加外场。两侧投影和相邻完整转移等价地实现这一积分，不能将整个时间圆上的时间边同时置一。

\(R_{u,\xi}\) 为实对称正半定，原因是 \(\beta-u\ge0\)，其余乘子在两端分开。\(A\) 是正迹类，\(u=\beta\) 时 \(A\) 秩一。即使 \(n\) 偶，所有标记配分也只使用整步，按迹循环性 \(H\) 是长圆上每隔 \(n\) 格在一张时间层放相同 \((u,\xi)\) 的积分。对各步编号 \(0,\ldots,k-1\)，用 \(W^{(a)}_e\) 表示各自外场耦合的读数。\(Z\) 是短圆上只有一份该层的配分。两者都严格正，物理端点 \(Z(0,0)=Z_n,\ H(0,0)=Z_{kn}\)。

## 2　每一根边和每一种间隔分别非负

在上述长圆条件律下记
\[
 \begin{split}
  m_e&=\langle W_e^{(0)}\rangle_H=\partial_{\xi_e}\log g,\qquad
  z_e=\langle W_e\rangle_Z=\partial_{\xi_e}\log Z,\\
  C_{e,\ell}
     &=\langle W_e^{(0)}\cdot W_e^{(\ell)}\rangle_H-|m_e|^2,
                          \qquad 1\le \ell<k,\\
  C&=\sum_e\sum_{\ell=1}^{k-1} C_{e,\ell}.
 \end{split}
\]
若 \(B_i=\partial_{\xi_i} A\) 是一根边的一个实分量引出的导数，\(\widetilde B_i=B_i-m_i A\)，则这一分量对 \(C_{e,\ell}\) 的贡献为
\[
 \frac{\operatorname{Tr}(\widetilde B_i A^{\ell-1}
                    \widetilde B_i A^{k-1-\ell})}{H}
 =\frac{\|A^{(\ell-1)/2}\widetilde B_i
                  A^{(k-1-\ell)/2}\|_{\rm HS}^{\,2}}{H}\ge0.       \tag{3}
\]
零次幂取恒等。每一项还以对应分量的方差为上端，故 \(0\le C_{e,\ell}\le4\)。谱展开中一对本征值 \(\lambda,\mu\) 的对称系数为
\(\lambda^{\ell-1}\mu^{k-1-\ell}+\mu^{\ell-1}\lambda^{k-1-\ell}\)。它从 \(\ell=1\) 到 \(\lfloor k/2\rfloor\) 非增，在中心反射对称。零本征值按连续性处理。因此 \(C_{e,\ell}\) 也有上述性质。没有对不同边的交叉协方差作符号要求。

令 \(\gamma_u\) 为方差 \(u\) 的独立标准坐标中心高斯律，\(\gamma_0=\delta_0\)。对每个 \(u\) 定义概率
\[
 F_k(u)=\int g(u,\xi)\,d\gamma_u(\xi),\qquad
 d\nu_u=\frac{g}{F_k(u)}\,d\gamma_u .
\]
有精确正公式
\[
 \boxed{\qquad
        D_k(n,L)=\frac12\int_0^\beta\mathbb E_{\nu_u} C\,du .
       \qquad}                                                     \tag{4}
\]
证明只须对有限维高斯积分分部。写 \(\mathcal L=\partial_u+\Delta_\xi/2\)，则 \(\mathcal L A=0\)。任意足够光滑、至多指数增长的函数有 \(\partial_u\int f\,d\gamma_u=\int\mathcal L f\,d\gamma_u\)。在 \(H\) 上二次导数落到同一份的项由 \(\mathcal L A\) 消去，落到不同份给
\[
 \mathcal L H/H=\frac k2(C+(k-1)|m|^2),\qquad
 \mathcal L g/g=C/2 .                                             \tag{5}
\]
第二式恰由开 \(k\) 次根产生的负项抵消全部均值。故 \((\log F_k)'=\mathbb E_{\nu_u}C/2\)。首端 \(F_k(0)=Z_{kn}^{1/k}\)，末端因秩一有 \(g=Z\)，高斯积分去掉 (2) 的附加因子，\(F_k(\beta)=Z_n\)。导数可换序，因为在每个固定有限盒上 \(W\) 有界，配分和其倒数以 \(c_1e^{c_2|\xi|}\) 为上端，导数也有这种界。\(u=0\) 处可取右极限。

特别地，(4) 已把两只普通盒子的压强差换成**重复某一时间层、同一根边、两个周期位置**的正测量。不同位置的源必须相同，\(k\) 次根必须在外场积分内。若把这 \(k\) 个场独立抽样，或先积场再开根，(5) 的消去就不成立。

## 3　只用一张标记层的面价和场响应

与 (4) 同一概率下，\(u>0\) 时有
\[
 \mathbb E_{\nu_u}\sum_{\ell=1}^{k-1} C_{e,\ell}
    =\mathbb E_{\nu_u}
       \left[\frac{\xi_e\cdot m_e}{u}-4+
                    2\langle s(x_e y_e^{-1})\rangle_H\right].
                                                                    \tag{6}
\]
确实 \(\Delta_{\xi_e}\log g\) 是本次读数的方差加 \(\sum_\ell C_{e,\ell}\)，再加 \(|m_e|^2\) 得 \(\Delta_{\xi_e}g/g\)。高斯分部得 (6)。式中裸面价不乘 \(\beta\)。也可将第一项换成 \(|\xi_e|^2/u^2-2r^2/u\)，这里使用整个实化空间 \(\mathbb R^{2r^2}\)。靠近零强度的复算优先用 (3)，可免相消。

## 4　以普通短圆抽取外场

再定义概率 \(d\mu_u=(Z/Z_n)d\gamma_u\)。它有直接的抽法。先抽未改动的真短圆，按第 1 节的一个时间步取 \(W\)，再置
\[
                  \xi=uW+\sqrt u\,G,\qquad G\sim\gamma_1
                                                                    \tag{7}
\]
且独立。因 \(\mathcal L Z=0\) 且 \(\int Z\,d\gamma_u=Z_n\)，把 \(h=\log Z-\log g\) 乘回 \(Z\) 分部，有
\[
 \mathcal L(Zh)=\tfrac12 Z\big[|z-m|^2-C\big],\qquad
 \boxed{\quad
  D_k=\tfrac12\int_0^\beta\mathbb E_{\mu_u}\big[C-|z-m|^2\big]\,du
      \le \tfrac12\int_0^\beta\mathbb E_{\mu_u} C\,du .
 \quad}                                                           \tag{8}
\]
这里 \(h(\beta,\xi)=0\)。因此**只为上端**可用真实普通短圆和独立高斯噪声生成所有源，随后在同一个标记长圆上读协方差。没有未知的分母 \(F_k\)。条件长圆的期望仍须按该场的真实配分归一。把 \(\mu_u\) 直接代入 (4) 会多算右侧的平方差。

若只用单层的平均面作用和平均读数，则 (8) 的有符号被积量还可写成下式对 \(\mu_u\) 的均值，
\[
 \sum_e\left[
      (\xi_e/u+z_e)\cdot(m_e-z_e)
       +2\{\langle s(x_e y_e^{-1})\rangle_H
                         -\langle s(x_e y_e^{-1})\rangle_Z\}\right].
                                                                    \tag{9}
\]
这是在 \(\mu_u\) 下对 \(m_e-z_e\) 高斯分部。式 (9) 仍需源响应，不能只取面价项。

## 5　逐层或逐边选择

给每根边独立的 \(u_e\in[0,\beta]\)，其源坐标用方差 \(u_e\)。从全零沿任意坐标非减的分段光滑路径走到全 \(\beta\)，上述各式逐边成立，将 \(C\,du\) 换成 \(\sum_{e,\ell} C_{e,\ell}\,du_e\)，\(|z-m|^2du\) 换成 \(\sum_e|z_e-m_e|^2du_e\)。理由是每根边各有一条后向热方程，且沿任意这类路径 \(A\) 都正半定。路径可以先按空间块拆，再按边拆。没有假设不同路径上分给每个块的质量相同。

同一论证允许任意非负、时间平移不变的裸方向耦合 \(b_{ij}\)。第 \(j\) 个空间方向的 \(0j\) 面改取 \(u_e\le b_{0j}\)，其余原面价保持各自系数。这是有限格命题。回到十月历史只对各向同性的原端点取极限。
