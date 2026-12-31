# 对阈值和模数分别平均，得到精确的半个双对数项

2026-12-31。采用 [#325 One](../physical-twoarc325/One.md) 的同史条件、正热表、真平移、整数重数、实际面积归一与有限菜单限序。每层固定相容有理数据和分母，沿原史取得同一实表，再升物理层。下文所有对数均为自然对数。用 One 的
\(Y\asymp T,\ x=1+O(1/T),\ d_i=aY-\mu_i(Y),\ p_i=e^{-xd_i}\) 和 \(C=H(\sqrt{xY},\sqrt{xY})\)。按 \(d_i\) 升序计重，缺位权为零。令 \(W=Y\sqrt{\log Y}\)。

存在固定整数 \(K\) 和常数 \(B\) 使
\[
 \boxed{\quad p_{K+1}+\sup_{(k_i,\ell_i)\ne0}p_i\le B/W,
    \qquad C=\sum_{i\le K} p_i+O(W^{-1}).\quad}                    \tag{1}
\]
特别在这两处有 \(d_i\ge\log Y+\frac12\log\log Y-O(1)\)，当 \(Y\Delta=O(1)\) 时真归首能量也同样。公式 (1) 对单份热权成立，一时刻的非零整行总权仍仅用 One 的 \(O(1/Y)\)。第 4 节说明如何接入 [Contour](Contour.md) 的无长宽比例版本。第 5 节给出在余类矩数据上达到该指数的例子。

## 1　只读一段热时的计数引理

固定 \(D>1\)，取 \([Y/(2D),Y/D]\) 内一批模数，要求区间每点距某个所选模数至多固定常数。每模至少一张表，允许每模有限多张。各表均为正节点的计重多重集 \(Z_q\)，满足 \(\sum_{Z_q}z\le1\)。设 \(n=2\lfloor(\log Y)/2\rfloor\)，任意两表在 \(t=1+j/n,\ 0\le j\le n\) 满足
\[
 \left|\sum_{Z_q} z^t-\frac{q_0}{q}\sum_{Z_{q_0}} z^t\right|
      \le C_0 Y^{-10}.                                              \tag{2}
\]
则全部表的最大节点 \(U\ll(\log Y)^{-1/2}\)。若均为空结论显然。否则取命中最大值的表为 \(Z_{q_0}\)，可设 \(U\ge n^{-1/2}\)。

**阈值平均。** 对 \(s\in[1/2,1]\) 令
\[
 N_q(s)=\#\{z\in Z_q:z\ge Us\},\qquad
 f_s(\theta)=\frac{\mathbf1_{\{v(\theta)\ge s\}}}{v(\theta)},
 \qquad v(\theta)=\cos^n\theta
\]
在分母为零时取零。作为 \(v\in[0,1]\) 的函数，右边在 \(L^1(ds)\) 中是 4-Lipschitz 的。确实 \(a\ge b>0\) 时，公共支撑贡献至多 \((b-1/2)_+(a-b)/(ab)\)，新支撑贡献至多 \((a-b)/a\)，仅 \(a\ge1/2\) 时需算。又 \(\|v'\|_\infty\le\sqrt n\)，由最大化 \(n^2(1-r)r^{n-1}\) 即得。

置 \(m=n/2\)，以归一圆测度作卷积。令
\[
 K_m(h)=\frac{|\sum_{r=0}^{m-1}e^{irh}|^4}{(2m^3+m)/3},
 \qquad P_s(\cos\theta)=(K_m*f_s)(\theta).
\]
分子为三角系数 \((m-|r|)_+\) 的卷积所给的多项式，零阶系数为 \((2m^3+m)/3\)，比一阶大 \(m\)。故 \(K_m\) 积分为一，
\[
 \int_{-\pi}^{\pi}|h|K_m(h)\frac{dh}{2\pi}
 \le\frac{\pi}{\sqrt2}\sqrt{\frac{3}{2m^2+1}}\le\frac{\pi\sqrt3}{n}.
\]
卷积为实偶三角多项式，次数至多 \(n-2\)，余弦系数模至多 4。由 \(T_{j+1}=2zT_j-T_{j-1}\) 递推，Chebyshev 多项式的幂基系数绝对和至多 \(3^j\)。所以
\[
 \|P_s\|_1\le 6\cdot3^n,\qquad
 \sup_{\theta}\int_{1/2}^1 |P_s(\cos\theta)-f_s(\theta)|\,ds
      \le 4\pi\sqrt3/\sqrt n .                                    \tag{3}
\]
对每个节点令 \(\xi=z/U,\ \cos\theta=\xi^{1/n}\)，则 \(\xi f_s(\theta)\) 精确计数。用 \(\xi P_s(\xi^{1/n})\) 代替，在单表上的积分误差至多 \(4\pi\sqrt3/(U\sqrt n)\)。用 (2) 逐项比较，得到
\[
 \int_{1/2}^1\left|N_q(s)-\frac{q_0}{q} N_{q_0}(s)\right|ds
 \ll \frac{1}{U\sqrt n}+3^nY^{-10}U^{-2}.                          \tag{4}
\]
这一步既不截尾，也不需要相邻节点的间距。

**模数平均。** 写 \(\lambda=q_0D/Y\in[1/2,1]\)。在 \(r\in[\lambda,2\lambda]\) 取均匀平均，令 \(q(r)\) 为距 \(q_0/r\) 最近的所选模数，每模任选一表。则 \(q_0/q(r)=r+O_D(Y^{-1})\)，常数也依赖网格步长。固定 \(s\)，有整数 \(1\le l=N_{q_0}(s)\le 2/U\le 2\sqrt n\)。函数 \(\operatorname{dist}(y,\mathbb Z)\) 在任意半单位长区间的积分至少 \(1/16\)。因此在任意长度 \(L\ge1/2\) 的区间上，其平均至少 \(1/16\)，可取 \(\lfloor 2L\rfloor\ge L\) 个半单位长区间。于是
\[
 \mathbb E_r\left|N_{q(r)}(s)-(q_0/q(r))l\right|
 \ge \mathbb E_r\operatorname{dist}(rl,\mathbb Z)-O_D(\sqrt n/Y)
 \ge 1/16-o(1).
\]
对 \(s\) 积分再用 (4)，且 \(3^nY^{-10}U^{-2}=o(1)\)，给 \(U\ll1/\sqrt n\)。这里只对有限张表作加权平均，无需增加连续的物理读数。

## 2　从 One 的输入得到 (2)

先在 [#325 Quant (Q3)](../physical-twoarc325/Quant.md) **固定一次** \(A=14\)，把面积紧段取到覆盖全部 \(txY\)，\(1\le t\le2\)。然后固定整数 \(D>2D_{14}+4\)，\(R=D!\)，用全部
\[
         q\equiv1\pmod R,\qquad Y/(2D)\le q\le Y/D.                \tag{5}
\]
网格步长 \(R\) 固定。任一非零频率 \(j/q\) 约分为 \(p/d\) 后 \(d>D\)。按 [#325 Three §2](../physical-twoarc325/Three.md) 的双横角换基，两长为 \(Y/d,dtx\)，都满足 (Q3) 的要求。故原表上
\[
 F_t(j/q,\omega)
 =\sum_i p_i^t e(j k_i/q+\omega\cdot\ell_i)-h e^{-atxY}
 = C_t+O(Y^{-14}),\quad
 C_t=H(\sqrt{txY},\sqrt{txY}) .
\]
这里 \(e(z)=\exp(2\pi i z)\)。实角在原表用绝对可和逼近。没有在热时 \(tx\) 误用仅写给 \(1+O(1/T)\) 的 (Q7)，也未用极限主项替换 \(C_t\)。

对 \(r\ne0\bmod q\)，令 \(\omega=0\) 作有限 Fourier 反演。对另一张表则先将 \(F_t(\theta,0)\) 减去 \(F_t(\theta,\omega)\) 的横角平均，再取纵余类零。分别得到
\[
 \begin{aligned}
  \sum_{k_i\equiv r(q)}p_i^t
    &= q^{-1}(H(tx,Y)-C_t)+O(Y^{-14}),\\
  \sum_{k_i\equiv0(q),\ \ell_i\ne0}p_i^t
    &= q^{-1}\sum_{\ell_i\ne0}p_i^t+O(Y^{-14}).
 \end{aligned}                                                    \tag{6}
\]
平台在两式均消去。两族分开用引理。由 One §1 的 \(m=O(1)\) 和 (Q1) 或 (L3)，各表在 \(t=1\) 的总权至多 \(B_1/Y\)，其中 \(B_1\ge1\) 固定。令 \(z_i=Yp_i/B_1\)，每族内 (6) 消去公共项即为 (2)。实际只用 \(n+1\) 个热时，\(D,R\) 均不依赖 \(n\)。

第二族覆盖 \(k_i=0,\ell_i\ne0\)。第一族覆盖 \(0<|k_i|\le Y^2\)，因为 (5) 中连续三模两两互素且积超过 \(Y^2\)，相距 \(2R\) 的一对也均为奇数并与 \(R\) 互素。其余用 [#320 Full (F1)](../physical-subarc320/Full.md) 的指数尾。这证明 (1) 的全部非平凡单根界。

## 3　把同一因子传到第 K+1 份

若 \(\Delta T>\log^2 T\)，由 P3 的 \(d_i\ge\Delta(Y-1/Y)\) 和 (Q1) 直接得到 (1)。其余层照 One §§2–3，先定 \(K,c_0\) 再定比较表的放大因子，沿用其中的 \(b_i\) 及 \(J=\{i:\mu_i\ge aY/2\}\)。改置 \(z_i=Wp_i,\ z'_i=Wb_i\)。在热时 \(jx\) 的第一次去缝由第 2 节付
\[
  2\sum_{k_i\ne0}p_i^j\ll(B/W)^{j-1}.
\]
One (L4)–(L5) 的其它误差未变，故对任意预定 \(C_5\) 有
\[
 \left|\sum_{i\in J}z_i^j-\sum_{i\le K}(z'_i)^j\right|
      \le W C_6^j\qquad(2\le j\le C_5\log Y).                     \tag{7}
\]
这里 \(C_6\) 可在 \(C_5\) 前固定，因为 \(W^j(Y^{-5j}+e^{-cY})=o(1)\) 一致成立。大幂只用于这一步，未对 \(j\asymp\log Y\) 的面积调用 (Q3)。

现在两表在 \([0,W]\)，一次和为 \(O(W)\)。为明确 (7) 的用法，取 \(G>4(C_6+1)\)，在 \([2G,4G]\) 选 \(b\) 距所有比较节点至少 \(2\rho\)，其中 \(\rho=G/(4K+4)\)。取偶数 \(l\sim H\log W\)，\(H\) 固定充分大，最后取 \(C_5\) 覆盖 \(l+4K\)。以 \(z^l\prod_{i\le K}(z-z'_i)^2\) 组合 (7)，可知所有原节点 \(z\ge G\) 皆距某一比较节点小于 \(\rho\)，否则单项除以 \(G^l\) 至少为 \(\rho^{2K}\)，而上界为 \(W(C_6/G)^l(W+C_6)^{2K}=o(1)\)。故两表有共同空隙 \((b-\rho,b+\rho)\)。

若原表在 \(b\) 以上至少有 \(K+1\) 份，选其中 \(K+1\) 份及比较表所有大点，在它们的不同位置上插值 \(z^{(r-l)/2}\)，先用 \(r=0\)。Newton 差商及 \([b+\rho,W]\) 上至 \(2K\) 阶导数给插值多项式
\[
 \deg P\le2K,\qquad \|P\|_1\ll_K W^{O_K(1)}(b+\rho)^{-l/2},
 \qquad r\in\{0,1\}.
\]
以 \(z^lP(z)^2\) 检验 (7)，两表差和两表在 \(b\) 以下的贡献之和的绝对值均为 \(o(1)\)，分别由
\[
 W^{O_K(1)}(C_6/(b+\rho))^l,\qquad
 W^{O_K(1)}((b-\rho)/(b+\rho))^l
\]
控制。这里第二项用了 \(\sum z=O(W)\)，两比值统一小于一。由非负性得 \(K+1\le K+o(1)\)，矛盾。于是把两表全部大点一起取来，改用 \(r=1\)，得大点和相差 \(o(1)\)。两表各自前 \(K\) 份中的其余小点仅贡献 \(O(1)\)，原表切线外每份至多 \(We^{-xaY/2}\)。除回 \(W\)，配合 One (L4)，得到 (1)。这里的平方插值也可参看 [OneAudit §5](Audit.md)。

## 4　不限制长边与原峰之比

若采用 [Contour §§1–3](Contour.md) 的前件和记号，用其 (5) 中位于 \([S/(2D),S/D]\) 的所有模数，步长 \(P\,P!\) 固定。其 (7) 已给本页 (2)。因此把该稿的
\(E_S\) 换成 \((\log S)^{-1/2}\) 即可，且不需竖线延拓。为写清检测范围，逐个把纵标记换成 \(k,k+\ell_1,k+\ell_2\)。在最简 \(p/d\) 上相当于附加横角 \(p\beta/d\)，其中 \(\beta=0,e_1,e_2\)。换轴后空间横移为整数 \(p\beta\)，消去时留下的时间缝仍由 Contour (4) 支付。于是对每一标记分别有该稿 (6)–(7)，在 \(r\equiv1\pmod P\) 合并的确是同一事件。

只须检测 \(p_i\ge1/(S\sqrt{\log S})\) 的根。此时 \(w_i\le d_i=O(\log S)\)，由 [#310 Axis (A2)](../physical-longangle310/Axis.md) 和 [#308 Thermal (I6)](../physical-rootmarks308/Thermal.md) 得 \(\log(2+|k_i|)=o(S)\) 及 \(|\ell_i|\ll S(\log S)^{1/4}\)。写 \(q=P m\)，连续的 \(m\equiv1\pmod{P!}\) 可取 \(N\asymp S\) 只，最小者至少 \(2N\)。任一素数幂 \(p^a\) 至多整除其中 \(1+\lfloor(N-1)/p^a\rfloor\) 只，故
\(\operatorname{lcm}(m)\ge\prod m/(N-1)!\ge2^N\)。
三标记中任一非零者必被某模检出。Contour (3) 首次去缝改用新单根上界，其余误差乘 \((S\sqrt{\log S})^{O(\log S)}\) 仍趋零。第 3 节的同一插值证明其 (A)，在 \(S B(u)=O(1)\) 上得到
\[
   u w_i\ge \log S+\tfrac12\log\log S-O(1)
   \qquad(i>K\ \text{或真标记非零}).
\]
此处额外沿用 (A2) 的短时前件。第 2 节的原峰证明仅需 (F1)。

## 5　仅凭余类矩不能把 1/2 再提高

令 \(L=\sqrt{\log Y}\)，每个整数 \(k\) 放一个节点
\[
 u_k=L^{-1}e^{-\pi(k/(YL))^2},\qquad p_k=u_k/Y,\qquad \ell_k=0.
\]
对高斯函数作周期化，逐项积分求 Fourier 系数，即有
\[
 \sum_{k\equiv r(q)} u_k^t
 = \frac{Y}{q}\frac{L^{1-t}}{\sqrt t}
 \sum_{h\in\mathbb Z}
  e^{-\pi h^2(YL/q)^2/t}e(hr/q).                                    \tag{8}
\]
任一固定 \(A>0\) 和固定热时上端 \(t_*\ge2\)，先取 \(D_A>1\) 使 \(\pi D_A^2/t_*>A+2\)。在 \(1\le t\le t_*\)、\(Y/(2D_A)\le q\le Y/D_A\) 上，非零 \(h\) 总误差为 \(O_{A,t_*}(Y^{-A})\)，对所有模数和所有余类成立。主项中 \(L^{1-t}/\sqrt t\) 也可换为 \(Y^{-1}\sum_k u_k^t\)，由 \(q=1\) 仅差指数小量。各表一次和一致有界，\(u_1\sim1/\sqrt{\log Y}\)。所以仅用上述余类矩与整数重数，不能推出更大的双对数系数。该对照表仅检验这些数据，没有赋予它 Wilson 同史、完整换基或物理谱的其他条件。

## 6　有限复算

在本目录运行 `python3 -IB densitycheck.py`。标准库检查 384 组卷积核与 Chebyshev 系数、5,329 组阈值积分、150 组含重复节点的矩组合、1,524 组连续三模、288 组精确模数平均、480 组高斯双向求和。最后一项用浮点数，其余用整数和有理数。有限复算不验证原史条件或无穷限序。
