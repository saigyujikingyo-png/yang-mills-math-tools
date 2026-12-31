# 按两横整数逐行付费，及最低非平凡根上方的计数

2026-12-31，条件推导。沿 [#325 One](../physical-twoarc325/One.md)、[#326 Twist](../physical-diaglaw326/Twist.md) 的四维各向同性基本表示 \(SU(2)\) Wilson 普通 S1 同史、峰反设、完整 Gauss 迹、真实时间键、通量、指定支撑相、整数重数、真平移和原正核。各形状用实际四体积乘同一密度减法，保留层常数 \(h\)。有限菜单先固定相容有理几何、平移分母、整步及所需斜切偶步，沿原史加细扩盒取得同一实表后再升物理层。固定充分大的峰参数 \(m\)，\(Y/T\) 在正紧段，\(a=A(1)\to1/m>0\)，所有对数均为自然对数。对斜空间保留 [Skew](../physical-secondlog327/Skew.md) 的列角色和实缝补全约定。

## 1　结论

在普通长空间 \((Y,1,1)\) 的一时表记
\[
 d_i=aY-\mu_i,\quad p_i=e^{-d_i},\quad W=Y\sqrt{\log Y},\qquad
 I_L=\{i:\ell_i=L,\ (k_i,\ell_i)\ne0\}\quad(L\in\mathbb Z^2).
\]
令 \(G_L(s)=\sum_{I_L}p_i^s,\ P_L=\max_{I_L}p_i=e^{-d_L}\)，空行取零权。特别 \(G_0\) 只数 \(k\ne0\)，没有平台或任何全零根。按 [#322 Review (R1)](../physical-hardzero322/Review.md) 和 One §1，有 \(\sum_L G_L(1)\ll1\)。

**逐行和窄窗。** 固定任意 \(A>1\)。一致于 \(1\le s\le\sqrt Y,\ P_L\ge Y^{-A}\)，有
\[
 \boxed{\quad G_L(s)\ \ge\ c_A\,\frac{W}{\sqrt s}\,P_L^s .\quad}       \tag{1}
\]
若再有 \(W P_L\ge\exp(-A\sqrt{s\log Y})\)，则
\[
 \boxed{\quad
 \#\{i\in I_L:d_i\le d_L+(\log16)/s\}\ \ge\ c_A W/\sqrt{s}.
 \quad}                                                            \tag{2}
\]
因此每个 \(d_L\le A\log Y\) 的横行，在最低非平凡根以上 \((\log16)/\log Y\) 内至少有 \(c_A Y\) 份，取 \(s=\log Y\) 即可。若 \(d_L\le\log W+O(1)\)，则从 \(s=1\) 到 \(\sqrt Y\) 全段可用 (2)。均按真重数计。

更细地，取 §2 一批 \(q\asymp_A Y/s\) 的模数，(1)、(2) 对其中**每模每个可用余类**分别成立，只须在右边把 \(W/\sqrt s\) 换成 \(\sqrt{s\log Y}\)。横标非零时所有纵余类都可用，横标零时略去零余类。因此 (2) 的窄窗内至少有 \(c_A Y/s\) 个不同真纵整数。特别 \(s=\log Y\) 时有 \(c_A Y/\log Y\) 个不同整数，每个可用余类至少含 \(c_A\log Y\) 份。

在 \(s=1\)，(1) 给每个 \(i\in I_L\)
\[
 d_i\ge\min\{A\log Y,\ \log W+\log(1/G_L(1))-O_A(1)\},
 \qquad \sum_L P_L\ll W^{-1}.                                      \tag{3}
\]
末式在 \(|L|_\infty\le Y\) 用 \(A=5\) 合计，外部用 [#308 Thermal (I6)](../physical-rootmarks308/Thermal.md) 的四阶矩。因此 \(d_L\le\log W+\rho\) 的横行至多 \(C e^\rho\) 条。若横边缘最大值 \(\ll(\log Y)^{-\alpha}\) 则双对数系数可取 \(1/2+\alpha\)。一时边缘还可换成较冷热时的两套有限首谱读数，见 §4。

**把最低纵根传到全零标记。** 记 \(d_*=\inf_{k_i\ne0}d_i\)，空集为正无穷。双横空间缝 \(\psi\) 的长列为 \((Y,\psi)\)，另两根为单位横列，\(d_i^\psi=aY-\nu_i^\psi\) 升序计重。存在与 \(A\) 无关的固定 \(K\)，使
\[
 \boxed{\quad d_i^\psi\ge\min\{d_*,A\log Y\}-C_A(\log Y)/Y
     \qquad(i>K\ {\rm 或}\ \chi_i^\psi\ne1).\quad}                  \tag{4}
\]
包括普通表。故 (3) 用最大边缘得到的改进同步传给这些位置。若某张表的这些位置有一份 \(d_i^\psi=O(\log Y)\)，普通表必有一个横行在该能量以下或其上 \(O(1/\log Y)\) 内合计至少 \(cY\) 份，直接用 (4)、(2)。改用真归首能量需扣掉 \(d_1^\psi\)。在 \(Y\Delta=O(1)\) 时此项有界，见 Skew §5。热时 \(1+O(1/T)\) 在这些对数窗内只使权变动 \(1+O((\log Y)/Y)\)。

§5.1 另给两张普通表各前 \(K\) 份确定 \(\min(d_*,A\log Y)\) 的公式，绝对误差 \(O_A((\log Y)^2/Y)\)。若次根与首根分开，公式进一步化为单个余压强的对数。它需要指数精度的同层读数。

## 2　让模数随热时缩小

本节增强 [Density §§1–2](../physical-secondlog327/Density.md) 的矩菜单。给定精度 \(E>0\)，取充分大的固定整数 \(D\ge5\)，\(R=D!\)。用
\[
 Q=Y/(D^2s),\qquad \mathcal Q=\{q\in[Q/2,Q]:q\equiv1\bmod R\}.
\]
设 \(s\le t\le2s\)，记
\[
 F_t(\theta,\omega)=\sum_i p_i^t e(\theta k_i+\omega\cdot\ell_i)-h e^{-atY},
 \quad C_t=H_Z(Dt,Y/D),\qquad e(u)=\exp(2\pi i u).
\]
对 \(q\in\mathcal Q,\ 0<j<q\)，一致于全部实横角，
\[
                     F_t(j/q,\omega)=C_t+O(Y^{-Es}).              \tag{5}
\]
把分数约成 \(p/d\)。由 #326 Twist §6 的普通换基，先在 \((Y/d,dt)\) 去两缝。再从热时 \(dt\)、空间 \(Y/d\) 插 \(1/D\) 周，和从热时 \(Dt\)、空间 \(Y/D\) 插 \(1/d\) 周，都到 \((Y/(dD),dDt)\)。每条边至少 \(Ds\)，因 \(d>D\)，且 \(Y/d\ge D^2s\)。每个矩形中较大边至少 \(\sqrt Y\)，故 \(\min(U\log V,V\log U)\ge(Ds/2)\log Y\)。只用 Twist (16) 的普通 \(F=Z\) 版，常数先于 \(D\) 固定。该式不限制面积，因而允许 \(t\) 发散。没有把 #325 Quant 的 \(P\asymp T\) 条件扩到此处。普通表实角由绝对可和，实长由有限角色实径连续性及稍宽边界逼近，见 Twist §6。

令 \(D_L(t)\) 为 \(F_t(0,\cdot)-C_t\) 的第 \(L\) 个 Fourier 系数。对 \(L\ne0\) 取全部 \(r\bmod q\)，对 \(L=0\) 只取 \(r\ne0\bmod q\)。记相应表 \(\mathcal E_{q,r}=\{i\in I_L:k_i\equiv r\bmod q\}\)。先取横系数，再有限反演，得
\[
             \sum_{\mathcal E_{q,r}}p_i^t=q^{-1}D_L(t)+O(Y^{-Es}).
                                                                    \tag{6}
\]
在 \(L=0\) 时非零余类正好消去 \(h\)，\(D_0(t)\) 本身不先假定有符号。由同模的全部可用表求和，每张表的总权至多 \(2G_L(t)/q+O(Y^{-Es})\)。全程只用 (5) 的同一个实值。

## 3　最低根附近的局部计数

固定 \(L\) 和 \(P=P_L\ge Y^{-A}\)。定义
\[
 \xi_i=(p_i/P)^s\in(0,1],\quad
 n=2\lfloor C_*s\log Y/2\rfloor .
\]
先按下文选大 \(C_*\)，再取 \(E>2A+C_*\log 3+20\)，最后固定 \(D\)。对两表 \(\mathcal E,\mathcal E_0\) 的模数 \(q,q_0\)，(6) 在 \(t=s(1+j/n)\) 给
\[
 \left|\sum_{\mathcal E} \xi_i^{1+j/n}
       -(q_0/q)\sum_{\mathcal E_0}\xi_i^{1+j/n}\right|
                  \ll Y^{-(E-2A)s},\qquad 0\le j\le n .            \tag{7}
\]
有一张可用表 \(\mathcal E_0\) 含 \(\xi=1\)。若 \(L=0\)，由 [#320 Full (F1)](../physical-subarc320/Full.md) 可设该根 \(0<|k_i|\le Y^2\)。任意相邻五个所选模两两互素，因公因子只能来自 \(1,\ldots,4\) 或 \(R\) 的素因子，且其积至少 \((Q/2)^5>Y^2\)。

**卷积核。** 写 \(D_m(z)=m^{-1}\sum_{j=0}^{m-1}\exp(ijz)\)，下文临时用 \(m\) 作核阶数。
\[
 m=\lfloor n/8\rfloor,\quad d=\lceil512\sqrt n\rceil,\quad
 l=\lfloor n/(4d)\rfloor,\qquad
 K(z)=c_n^{-1}|D_m(z)|^4|D_d(z)|^{2l}.
\]
用归一圆测度使 \(\int K=1\)。次数不超过 \(n\)，有
\[
 \int |z|K(z)\ll 1/n,\qquad
 \int_{|z|>1/(32\sqrt n)}K(z)\ll e^{-c\sqrt n},\quad |z|\le\pi.  \tag{8}
\]
确实 \(|D_m|\le\min(1,\pi/(m|z|))\) 且 \(c_n\asymp1/n\)。下端在 \(|z|\le1/n\) 上用 \(|D_b|^2\ge1-(bz)^2/2\)，其中 \(l(d/n)^2\to0\)。在尾段 \(|D_d|\le32\pi/512<1/2\)，而 \(l\gg\sqrt n\)。

令 \(v(\theta)=\cos^n\theta,\ f_b(\theta)=\mathbf1_{v(\theta)\ge b}/v(\theta)\)，分母为零时置零，\(1/8\le b\le1\)。则 \((K*f_b)(\theta)=P_b(\cos\theta)\)，实偶性及 Chebyshev 递推给 \(\deg P_b\le n,\ \|P_b\|_1\ll3^n\)，范数为幂基系数绝对和。于是
\[
 T_{\mathcal E}(b)=\sum_{\mathcal E}\xi_i P_b(\xi_i^{1/n})
 \quad\text{满足}\quad
 |T_{\mathcal E}(b)-(q_0/q)T_{\mathcal E_0}(b)|=o(1)              \tag{9}
\]
一致于表和阈值。这里只组合有限阶矩。

设 \(N_{\mathcal E}(b)=\#\{\xi_i\ge b:i\in\mathcal E\}\)。
由 \(\|v'\|_\infty\le\sqrt n\)，以及 \(a\mapsto\mathbf1_{a\ge b}/a\) 在 \(L^1([1/2,1],db)\) 中 4-Lipschitz（分公共支撑和新增支撑），得到
\[
  \int_{1/2}^1 |N_{\mathcal E}-T_{\mathcal E}|\,db
       \ll n^{-1/2}M_{\mathcal E}+o(1).                            \tag{10}
\]
第一种取法 \(M_{\mathcal E}=\sum_{\mathcal E}\xi_i\)，直接用 (8) 的一阶矩，且不需 \(o(1)\)。在 (2) 的附加条件下，第二种取法为 \(M_{\mathcal E}=N_{\mathcal E}(1/4)\)。确实 \(\xi_i<1/4\) 时只有 (8) 尾段能使 \(v\ge1/2\)，故其总费用至多
\[
 C e^{-c\sqrt n}\sum_{\mathcal E}\xi_i
    \ \ll\ e^{-c\sqrt n}\big(s\sqrt{\log Y}/(WP)+1\big)=o(1).
\]
用到 \(\xi_i\le p_i/P\) 和 (6) 的一时行上端。后者可直接在原模数取 \(t=1\) 作 (5) 的证明，此时最短边至少 \(D\)，误差为 \(O(Y^{-E})\)，足以除 \(P\)。取 \(C_*\) 使 \(c\sqrt{C_*/2}>A+3\)。同理在第二种情形
\[
       \tfrac18 N_{\mathcal E}(1/4)
          \ \le\ T_{\mathcal E}(1/8)\
          \le 8 N_{\mathcal E}(1/16)+o(1).                         \tag{11}
\]
左端由 \(v\ge1/4\) 时主段卷积的 \(v\) 仍大于 \(1/8\)，右端由 \(v<1/16\) 时主段处处为零。

**整数平均。** 第一种情形用 \(\widetilde M=M\)，第二种用 \(\widetilde M=N(1/16)\)。若参考表 \(M_{\mathcal E_0}\ge c_0\sqrt n\)，第一种由 (7) 的 \(j=0\)，第二种由 (9)、(11)，得每张表均有 \(\widetilde M\gg c_0\sqrt n\)。固定一个模求和即可。

否则 \(1\le a_b=N_{\mathcal E_0}(b)\le2c_0\sqrt n\) 于 \(1/2\le b\le1\)。在 \([\lambda,2\lambda]\) 均匀取 \(r\)，其中 \(\lambda=q_0/Q\in[1/2,1]\)。取最接近 \(q_0/r\) 的所选模 \(q\)，在该模的可用表中均匀取一张。因
\[
 |r-q_0/q|\ll_D 1/Q,\qquad \sqrt n/Q\ll_D Y^{-1/4}\sqrt{\log Y}=o(1),
\]
有
\[
 \mathbb E|N_{\mathcal E}(b)-(q_0/q)a_b|
       \ge\mathbb E\operatorname{dist}(r a_b,\mathbb Z)-o(1)
       \ge1/16-o(1).
\]
最后一步因任意长至少 \(1/2\) 的区间上距整数的平均至少 \(1/16\)，见 Density §1。对 \(b\) 积分并用 (9)、(10)，先取 \(c_0>0\) 充分小，得 \(\mathbb E M_{\mathcal E}\gg\sqrt n\)。故有一张表 \(M_{\mathcal E}\gg\sqrt n\)。把它改作参考表，重复上段的 (7) 或 (9)、(11) 即得每张表 \(\widetilde M\gg\sqrt n\)，这一步不要求新参考表含最大节点。每模可用表至少 \(q-1\) 张且两两不交，故原行的相应总量至少 \(cQ\sqrt n\asymp W/\sqrt s\)。这分别给 (1)、(2) 和逐余类结论。平均只对有限菜单赋权。

## 4　转轴后用紧截面首谱检验

以下固定 \(s>1\)，可取 \(s=2\)。给定 \(A>1\)，允许选择一个充分大的固定整数 \(D\)，常数可依赖 \(s,A\)。对有理横角 \(\omega\)，用 \(Y\) 作时间，紧截面长列为 \((s,\omega)\)，设其实际热指数为 \(\lambda_j(s,\omega)\)。令
\[
 U_s(y,\omega)=\sum_{\lambda_j(s,\omega)\ge as/2}
                     e^{y(\lambda_j(s,\omega)-as)}.
\]
每个紧截面只取有界多份，由紧盒正二差得到。换轴再截断给
\[
 F_s(0,\omega)-C_s
      = U_s(Y,\omega)-U_{Ds}(Y/D,0)+O(e^{-cY}).                   \tag{12}
\]
确实 \(\lambda_j(s,\omega)\le A(s)\le as\)，由无时间缝换轴和长热时取谱顶。在 \(y=1\) 的固定邻域，扣平台值由普通表紧盒上端与非零角色热权控制，割线和正二差给一、二阶导的界。删去切线上方的指数后，余项二阶导至多乘 \(e^{(y-1)as/2}\)，积分两次即可。这里 \(Ds\) 也固定。

为避免要求截断时的角连续性，可只取网格 \(\omega\in(n^{-1}\mathbb Z/\mathbb Z)^2\)，\(n=\lceil Y^2\rceil\)。用 (12) 右端两有限和之差的归一离散 Fourier 系数，记为 \(V_L(s)\)，取最小绝对代表，代表外置零。取任意精度 \(J\)，由 (I6) 的 \(2r\) 阶矩及 \(p_i^s\le p_i\)，网外总绝对量 \(\ll Y^r n^{-2r}=O(Y^{-J})\) 只须取足够大固定 \(r\)。每个外项只污染一个内项，故一致于全部 \(L\)，
\[
                     V_L(s)=D_L(s)+O_J(Y^{-J}).                  \tag{13}
\]
整个检验只读有理缝的有界多份紧截面首谱，每个横网点分别计重。

当 \(L\ne0\) 时 \(D_L(s)=G_L(s)\)。当 \(L=0\) 时，令 §2 的 \(E>J+3\) 并相应固定 \(D\)，由 (6) 对每模全部非零余类求和再平均，有
\[
           D_0(s)=G_0(s)+O_\epsilon(Y^{-1+\epsilon}G_0(s)+Y^{-J}).
                                                                    \tag{14}
\]
事实上左边原有平均因子 \(1-1/q=1+O(1/Y)\)。右边少的是 \(k\ne0,\ q\mid k\) 的各份。对 \(0<|k|\le Y^2\)，每个 \(k\) 只有 \(O_\epsilon(Y^\epsilon)\) 个约数，而共有 \(\gg_D Y\) 个模。约数估计由大素数的 \(j+1\le 2^j\le p^{j\epsilon/2}\) 和有限个小素数另付常数得到。更大的 \(k\) 用 Full (F1)。此处 \(s\) 固定。特别全零标记在 (14) 中由两张不同形状的有限谱读数抵消到指定精度，未指定极限主项的收敛速度。

令 \(\theta=W\sup_L P_L,\ \mathcal V_s=W^{s-1}\sup_L|V_L(s)|\)。取 \(J>As+s+3\)，(1)、(13)–(14) 和 \(G_L(s)\le P_L^{s-1}G_L(1)\) 给
\[
 \boxed{\quad
 c_{s,A}\theta^s-O_{s,A}((W Y^{-A})^s)
     \ \le\ \mathcal V_s\
     \le C_{s,A}\theta^{s-1}+O_{s,A}((W Y^{-A})^s).\quad}           \tag{15}
\]
例如 \(\mathcal V_2=O((\log Y)^{-2\alpha})\) 即得
\(d_i^\psi\ge\log Y+(1/2+\alpha)\log\log Y-O(1)\) 于 (4) 的全部位置。若只求系数 \(1/2\) 后再加发散量，则 \(\mathcal V_s\to0\) 是充要条件，因为普通非平凡行也在 (4) 中。这个判据容许有限谱碰撞，且同时检验大横标记和零横标记。并未证明实际 Wilson 表满足该小量。

## 5　大幂比较保持最低纵根的阈值

证明 (4)。沿用 [Skew §§2–4](../physical-secondlog327/Skew.md) 的角色连续性办法，以 [OneAudit §5](../physical-secondlog327/Audit.md) 的平方插值把阈值贴到最低纵根。令
\[
 N=\exp(\min(d_*,A\log Y)),\quad z_i^\psi=N e^{-d_i^\psi},
 \quad J^\psi=\{i:\nu_i^\psi\ge aY/2\}.
\]
取 Twist (16) 普通版的固定 \(K,c\)，与 \(A\) 无关。选固定整数 \(B\) 足够大，再取充分小的固定 \(\lambda>0\)，例如缩小 \(c\) 后取 \(cB>8(A+1)\)、\(8(A+1)B\lambda<c\)。置 \(l=\lfloor\lambda Y\rfloor\)，比较节点
\[
                   b_i=N\exp(-B d_i^0(Y/B)),\qquad 1\le i\le K .
\]
缺位补零。对每个 \(l\le j\le l+4K\) 有
\[
  \left|\sum_{J^\psi}(z_i^\psi)^j-\sum_{i\le K}b_i^j\right|\ll N,
 \qquad
  \sup_{L\ne0}\sum_{k_i=0,\ \ell_i=L}(z_i^0)^j\ll N .             \tag{16}
\]

逐项核对。无时间缝的斜空间读数 \(H_Z^\psi(j,Y;0)\) 换轴回普通值的费用至多 \(2M_Z^0(Y,j)\ll e^{-cY\log j}\)。按 Twist (8)，它与 \(J^\psi\) 的和相差 \(O(e^{-cY(j-v)})\)，其中 \(v>1\) 固定。普通表加入 \(1/B\) 周只需
\[
                     2\sum_{k_i\ne0}p_i^j\ll N^{1-j}
\]
由一时总权及 \(N\) 的定义。再用 (5) 的第一次换基，保留任意两横角，
\[
 F_j(1/B,\omega)
   = H_Z(Bj,Y/B)
       +O\big(e^{-c(Y/B)\log(Bj)}+e^{-cBj\log(Y/B)}\big).
\]
右端截到 \(K\) 份的误差由 Twist (16) 给后一项。所有这些指数误差乘 \(N^j\le Y^{Aj}\) 后仍为 \(o(1)\)。取 \(\omega=0\) 即得 (16) 第一式。在最后的带缝式上取任一非零横 Fourier 系数，右边常数消掉，左边 \(k_i\ne0\) 的总费用乘 \(N^j\) 至多 \(CN\)，即得第二式。这里的大面积只用了 Twist 不限面积的估计。

取 \(h_0=H_0\log Y/Y\)，其中 \(H_0\) 是充分大的固定数。任一 \(z_i^\psi\ge1+h_0\) 都属于 \(J^\psi\)。按 \(\prod_{i\le K}(z-b_i)^2\) 合并 (16) 的各矩，非负性给这些点
\[
          \prod_{i\le K}(z_i^\psi-b_i)^2
          \le C N(1+N)^{2K}(1+h_0)^{-l}.
\]
取 \(H_0\) 足够大，每点距某一比较节点小于 \(\rho=h_0/(20K+20)\)。在 \([1+2h_0,1+3h_0]\) 选 \(b\) 距全部比较节点至少 \(3\rho\)，则两表及所有 \(\psi\) 共用空隙 \((b-\rho,b+\rho)\)。

若一张斜表有 \(K+1\) 份 \(z>b\)，取这几份和全部 \(b_i>b\)，在不同位置上插值 \(z^{-l/2}\)，得多项式 \(P\)。在 \([b+\rho,N]\) 上的前 \(2K\) 阶导和 Newton 差商给
\[
         \deg P\le2K,\qquad
         \|P\|_1\ll_K (1+l)^{2K}(1+N)^{2K}(b+\rho)^{-l/2}.
\]
用 \(z^lP(z)^2\) 比较 (16)，两表差至多 \(CN\|P\|_1^2\)，小比较点的总贡献至多
\(K(b-\rho)^l(2+b)^{4K}\|P\|_1^2\)。均为 \(o(1)\)，因两项中的几何因子分别至多 \((1+2h_0)^{-l}\)、\(\exp(-c_K l h_0)\)，前面的幂次不依赖 \(H_0\)。故 \(K+1\le K+o(1)\)，矛盾。

普通表的 \(z>b\) 必有 \(k=0\)，由 (16) 第二式及 \((1+h_0)^l\gg N\)，还必有 \(L=0\)。任一斜表在阈值上的真实角色用 Skew (8) 核验。取连续 \(f\) 在空隙上从零升到一，空隙外分别取零和一。在 \([0,N]\) 上一致多项式逼近 \(f(z)/z\)，在零处定义为零。按 \(\sum_i z_i^\psi\le N e^{-aY}Z^0(1,Y;0)\) 得各插入的 \(\sum_i f(z_i^\psi)\chi_i^\psi(\beta)\) 是一致极限，上端此处只需固定层有限。用 \(\beta=0,(1/q,v/q)\)，\(v=0,e_1,e_2\)。Skew (3)、(8) 把每个多项式读数变成普通表的连续横角级数，随 \(\psi\) 沿线段连续。极限在有理点只取至多 \(K\) 个 \(q\) 次单位根之和，连续性使之恒定。三个生成元在普通表上全给一，故在每张斜表上逐份也给一。任取 \(q\) 即得全部角色平凡，实缝补全同理。由 \(b\le1+3h_0\) 得 (4)。

### 5.1　只读两张普通首谱

给定 \(A>1\)，固定 \(E>2A+4\)，按 §2 取足够大的固定整数 \(D\)。令
\[
 t=\lambda Y/\log Y,\qquad 0<\lambda<1/(12D^2)
\]
其中 \(\lambda\) 先固定。记普通空间长 \(v\) 的 \(d_i^0(v)=av-\mu_i(v)\)。取 Twist (16) 的同一固定 \(K\)，设
\[
 R_t(Y)=\sum_{i\le K} e^{-Yd_i^0(t)}
              -\sum_{i\le K}e^{-(Y/D)d_i^0(Dt)}.
\]
则
\[
 \boxed{\quad \min(d_*,A\log Y)
     =-\frac1t\log\max\{R_t(Y),Y^{-At}\}
           +O_{A,\lambda}((\log Y)^2/Y).\quad}                    \tag{16a}
\]
确实对 \(Q=\lceil4\log Y\rceil,\ Q\le q<2Q\) 只取最简分数 \(1/q\)。§2 换基的所有边至少为 \(Dt\)，因为 \(Y/(qD)\ge Dt\)，无需模数的其他约数。故 (5) 的证明在 \(s=t\) 仍给误差 \(O(Y^{-Et})\)。把 \(F_t(0,0)\) 和 \(C_t\) 分别换轴为热时 \(Y,Y/D\)，再由 Twist (16) 截到 \(K\) 份，费用均为 \(o(Y^{-Et})\)。取实部得
\[
 R_t(Y)=\sum_{k_i\ne0}p_i^t(1-\cos(2\pi k_i/q))+O(Y^{-Et}).
\]
右边正和至多 \(C e^{-(t-1)d_*}\)。若 \(d_*\le A\log Y\)，取得该值的根满足 \(0<|k|\le Y^2\)。该段诸模的最小公倍数至少
\(\prod_{q=Q}^{2Q-1}q/(Q-1)!\ge 2^{Q-1}>Y^2\)，因任一素数幂至多整除 \(1+\lfloor(Q-1)/p^j\rfloor\) 个。取不整除 \(k\) 的模，正和至少为 \(8e^{-td_*}/q^2\)。两侧多项式因子取对数后除以 \(t\) 即给 (16a)。若 \(d_*>A\log Y\)，只用上端及所列截点即可。这里 \(Y^{-At}=\exp(-A\lambda Y)\)，不能拿仅有幂精度的两套近似首谱相减。

**次根分开时。** 令 \(b=P_{\rm unit}(\infty,\infty,1,1)\)，\(B(v)=A(v)-bv,\ \Delta=B(1)\)，\(w_j(v)=A(v)-\mu_j(v)\)，\(w_*=\inf_{k_i\ne0} w_i(Y)\)。给定 \(\rho>0\)，再取 \(\lambda<\rho/[8D^2(A+2)]\)。若 \(Y\Delta\le A\log Y\) 且 \(w_2(t)\ge\rho\)，则
\[
 \boxed{\quad \min(w_*,A\log Y)
       =-\frac1t\log\max\{Y B(t),Y^{-At}\}
          +O_{A,\lambda,\rho}((\log Y)^2/Y).\quad}               \tag{16b}
\]
由 [#85 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md) 在 \(\tau=1\) 比较 \(w_2(v)+\Delta-B(v)\)，得 \(w_2(Dt)\ge\rho/(3D)\) 于晚层。由 P3，\(0\le Y B(t)\le Y\Delta/t=o(1)\)，且 \(B(Dt)\le B(t)/D\)。因此
\[
 e^{\Delta Yt} R_t(Y)=e^{Y B(t)}-e^{(Y/D)B(Dt)}
                           +O_K(e^{-\rho Y/(3D^2)}).
\]
右边前两项之差夹在 \((1-D^{-2})YB(t)\) 与 \(2YB(t)\) 之间，误差为 \(o(Y^{-(A+1)t})\)。另一方面，前一段带余弦的正和乘上同一因子，逐根成为 \(e^{t B(Y)} e^{-tw_i(Y)}\) 乘余弦亏量，且 \(tB(Y)\le t\Delta/Y=o(1)\)。误差变为 \(O(Y^{-(E-A)t})\)。若 \(w_*\le A\log Y\)，因 \(d_*\le2A\log Y\) 仍能选出不整除的模，正和下端为 \(8e^{-tw_*}/q^2\)。上端一直可用 \(C e^{Y\Delta+t B(Y)} e^{-(t-1) w_*}\)，由一时总权得到。于是取同样的截点和对数给 (16b)。没有把次根分开的附加条件用于 (16a)。

## 6　双向转轴、双横角色及全部玻色计数仍可达到半个双对数

以下为解析对照。它保留两轴平面的精确换基与转轴，两个额外横角色来自一个内部环面，热谱有正整数重数和全部多粒子热权。它没有构造把这两个内部方向也逐一变成热时间的同一四维谱。故检验范围比 [Density §5](../physical-secondlog327/Density.md) 的单表余类矩宽，但没有否定四维物理前件可给更强结论。

对质量 \(M>0\)，设 \(E_M(p)=\sqrt{M^2+p^2}\)，
\[
 B_M(S,\eta)=\frac1{2\pi}\int_{\mathbb R}
   \sum_{n\ge1}\frac{\cos(2\pi n\eta)}{n}e^{-nS E_M(p)}\,dp,
 \qquad B_M(S)=B_M(S,0).
\]
取有限重标签集 \(\mathcal L=-\mathcal L\subset\mathbb Z^2\)。在两轴的几何列 \((u,\theta S),(0,S)\) 上把横向位移分别写成 \(\xi+\theta\psi,\psi\)。定义
\[
 \mathcal Z_{M,\mathcal L}=
 \exp\!\left(u\sum_{L\in\mathcal L} B_M(S,L\cdot\psi)\right)
 \prod_{L\in\mathcal L,\ k\in\mathbb Z}
 \left[1-e^{-u E_M(2\pi(k-L\cdot\psi)/S)} e(\theta k+L\cdot\xi)\right]^{-1}.
                                                                    \tag{17}
\]
在任一固定空间上，各模取占据数 \(0,1,\ldots\)，能量和列标记逐粒子相加，重合副本照数。改热时在同一张表上逐根取幂，时间缝只插一次。计重与三个列角色都是真整数。对数实值，整张迹正，含全部多粒子项。

**检验换基。** 用
\[
 e^{-rE}=\frac{r}{2\sqrt\pi}\int_0^\infty
     v^{-3/2}\exp(-vE^2-r^2/(4v))\,dv
\]
及一维高斯 Fourier 级数得
\[
 \log\mathcal Z_{M,\mathcal L}
 =\frac{uS}{8\pi}\sum_{L\in\mathcal L}
  \sum_{(n,j)\in\mathbb Z^2\setminus\{0\}}
  e\big(L\cdot[n(\xi+\theta\psi)+j\psi]\big)
  \int_0^\infty
      \frac{\exp(-M^2v-[(nu)^2+S^2(j+n\theta)^2]/(4v))}{v^2}\,dv . \tag{18}
\]
第一恒等式可用 \(z=r/(2\sqrt v)\) 后对 \(\int_0^\infty e^{-z^2-b^2/z^2}dz\) 求导并代 \(z\mapsto b/z\) 验证。展开 (17) 对数，第 \(n>0\) 次的 \(k\) 和在 \(k-L\cdot\psi\) 上周期化，Fourier 变换给 \(S/(2\sqrt{\pi v})\) 及 \(j+n\theta\)，相位为式中所写。补 \(n<0\) 并除二，\(n=0\) 项恰为真空因子。正质量和固定非退化格使上述展开绝对收敛。

右边只依赖格中每个非零向量的长度和它携带的横位移，以及实际面积。故普通整换基、逆元网、两横缝的整数补偿、两轴互换和欧氏斜切同时相容。斜坐标两长度取 \(U/\sqrt2,V/\sqrt2\)。旋转后仍有 (17) 的正整数热谱。特别，只有单粒子高斯尾而缺多粒子项时容易遗漏的 \(q\) 重绕行，在这里由 (18) 精确计入。

**加平台及另一热支。** 令 \(a=1/m<1/2\)，\(T\to\infty\)，
\[
 M=\log T+\tfrac12\log\log T,\quad
 \mathcal L=\{0,e_1,-e_1,e_2,-e_2\},\quad
 b=a-5B_M(1),\quad b'=a-rB_1(1),
\]
其中 \(r\) 为固定正整数，取 \(rB_1(1)>4a\)。取 \(h\) 为最接近 \(2e^{aT}\) 的整数，定义
\[
 Z=h+ e^{b uS}\mathcal Z_{M,\mathcal L}
          + e^{b'uS}\mathcal Z_{1,\{0\}}^{\,r}.                   \tag{19}
\]
两项面积因子为各直和块的真空能。平台是 \(h\) 份全零、指数零。普通紧盒上 \(Z-h\) 与非零热权、指数矩一致有界，因模级数在正紧段一致收敛。两种真空在单位空间的首指数均为 \(a\)。普通
\[
 A(S)=\max(0,bS+5B_M(S),b'S+rB_1(S)).
\]
对充分大的 \(T\)，\(b>0>b'\)，两向无限值为 \(b\)。\(S B_M(S)\) 非增，由积分中代换 \(p\mapsto p/S\) 即得，故 \(S[A(S)-bS]\) 非增。非平凡角色的正幂也有相应根，只需把占据数同时乘该幂，归首费用至多线性增长。沿长热时 \(T\) 读单位空间，两块各自非真空的相对费用为 \(O(e^{-T})\)，故
\[
 Z(T,1)=2h+O(1),\qquad
 \frac{\partial_x Z(T,x)|_{x=1}}{T e^{aT}}
       = b+5B_M'(1)+b'+r B_1'(1)+o(1)\le-2a+o(1).
\]
微分余项由模和多付至多 \(CT(1+|k|)\) 后仍指数小得到，\(B_M',B_1'<0\)。所以只加入一时负均值也不能排除该例。

代 \(p=\sqrt{M/S}\,z\)，在 \(MS\to\infty\) 有
\[
 B_M(S)\sim\sqrt{M/(2\pi S)}\,e^{-MS}.
\]
首项用 \(\sqrt{(MS)^2+MSz^2}-MS\ge c\min(z^2,|z|)\) 支配收敛，其余项多付 \(O(e^{-MS})\) 相对费用。因此 \(T(a-b)\to5/\sqrt{2\pi}\)。取 \(Y=T\)，第一块任一固定 \(L\in\mathcal L\) 的单粒子根满足
\[
      d(k,L)=Y(a-b)-5 B_M(Y)+ E_M(2\pi k/Y).
\]
特别 \(k=1\) 时 \(d=\log W+5/\sqrt{2\pi}+o(1)\)。两条横轴都有非零标签达此值，横零且纵非零也同样。任一固定 \(K\) 后仍有这样的根。对 \(1\le s\le\sqrt Y\)，这几行从各自最低非平凡根起 \((\log16)/s\) 的窗内恰有 \(\asymp W/\sqrt s\) 份。确实第二块在该处的费用为线性量，第一块两粒子以上至少再付 \(M-O(1)\)，而单粒子取平方解得 \(|k|\lesssim Y\sqrt{M/s}\)，反向取足够小固定倍数即可。这样 (2) 的尺度也不能由这些资料再提高。

缺口在于同一四维史的另外两次转轴、局域作用和原核约束。这里的横角是对内部荷的平移，未给出两个真实横向空间的换时谱，也未给出 Wilson 原格、同史全尾或完整峰构造。不能把这一例当作该物理模型的反例。

## 7　范围与复算

紧 \(U(1)\) 要保留平坦 holonomy 和通量。三色 Maxwell 纵模 \(2\pi/Y\) 在同比方盒中给 \(YE=2\pi\)，固定短边再送长边趋于无穷另有尺度。Banks–Zaks 或热边界 \(\mathcal N=4\) 若固定形状同比热表有界，缺少发散平台前件，物质与边界的正核还须另核。固定 \(Z_c=1/T_c\) 后伸其余各轴的三维 Ising 临界路径离开原正紧同比形状。本文未验证普通 S1、未排除全零平台堆积、未证明任何指定相或全相质量隙。

从本目录运行 `python3 -IB omnicheck.py`。标准库脚本合计 12,947 项。模数与面积 6,720 项、局部核 341 项、矩与阈值 971 项、大幂插值 140 项、玻色计数系数 3,657 项、转轴与空间缝补偿 612 项、压力与窄窗 43 项、谱读数 463 项。前五组用整数和有理数。双荷热谱的转轴、空间缝补偿、斜切、压力常数、窄窗及部分谱读数用浮点数，换基前后的对数迹最大差约 \(1.03\times10^{-14}\)。有限检查不能替代无穷谱、解析估计或同史前件。
