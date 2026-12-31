# 两条预定原路的跨步时钟

## 结论

取 [Single S1、S4](../physical-order293/Single.md) 的四维纯基本表示 \(SU(2)\) Wilson 周期场。正边概率 Haar，\(S=\sum_p(1-\Re U_p)\)，正面计一次，四元数实部为半迹，密度正比于 \(e^{-\beta S}\)。\(\beta\to\infty\)，纵周期 \(N\) 偶，最短周期 \(N_*\ge16(\lfloor\beta^{1/12}\rfloor+2)\)。固定整数 \(h,h'\ge1\)。在连续 \(k\le N\) 步，每步使用分别借道 \(-h,0,h'\) 的三条原路 \(X_1,X_2,X_3\)，
\[
 A=X_1X_2^{-1},\quad B=X_3 X_2^{-1},\quad Y_+=ABX_2,\quad Y_-=BAX_2 .
\]
两张表 \(\sigma,\tau\in\{-1,1\}^k\) 在看场前定好，\(G_\sigma,G_\tau\) 为沿轴相接的真实有序积。记
\[
 s_a=(\sigma_a-\tau_a)/2,\quad d=\sum_a s_a^2,\quad c_i=i(i+2),\qquad
 q_i=\frac{E\chi_i(G_\sigma G_\tau^{-1})}{i+1}.
\]
\(i\) 是不可约表示最高权。用 [Alternating §1](../physical-alternating304/Alternating.md) 的无限格量
\[
 C_r(j,l)=\langle J_{0,j},G_4 J_{r,l}\rangle,\quad
 \delta_r=\det C_r,\quad
 \mathcal D_k(s)=\sum_{0\le a,b<k}s_as_b\delta_{|a-b|}.
\]
\(J_{a,1},J_{a,2}\) 是 \(A_a,B_a\) 的有向边流，\(G_4=(8I-\operatorname{Adj}_{\mathbb Z^4})^{-1}\) 按边方向作用。\(\delta_r>0\) 且 \(\sum (1+r)\delta_r<\infty\)。

**定理。** 设 \(k/\beta^2\) 有界。下列任一条件下，对每个固定 \(i\ge1\)，
\[
 \boxed{\qquad q_i=\exp[-4c_i\mathcal D_k(s)/\beta^2]+o(1).\qquad}       \tag{1}
\]
* 若 \(N_*/\beta^{1/10}\to\infty\)，对所有两张预定表一致。全正对全负的系数是 \(4D_{\rm const}\)，其中 \(D_{\rm const}=\delta_0+2\sum_{r\ge1}\delta_r\)。
* 在上述原周期下，若 \(s=\Delta^2 u\)，\(\Delta u_a=u_{a+1}-u_a\)，\(\sup_a|u_a|\le C\)，对固定 \(C\) 一致。只须在所用段有这样的原函数。特别包括所有固定周期、一个周期中两种异号情形出现次数相同的表对。共同号位可任意插在该周期的零位置，两张表都不必各自均衡。
* [中点谱矩](Spectral.md) 进一步将第二项放宽为 \(\left|\sum_{a\in J}s_a\right|=o(|J|^{11/12})\)，对所有长连续子段 \(J\) 一致。特别地，仅要求一次原函数一致有界也足够。

若 \(s\) 是固定 \(p\) 周期且 \(k/\beta^2\to v\)，在对应条件下时钟收敛到
\[
 t_s=4v\left(\delta_0\,\overline{s_a^2}
           +2\sum_{r\ge1}\delta_r\,\overline{s_a s_{a+r}}\right),       \tag{2}
\]
横线表示一周期平均。对均值为零的周期表，先取周期原函数再减均值，第二次仍有周期原函数。无需镜面对称或反回文。若 \(\liminf d/\beta^2>0\)，相对密度与 \(k_{4\mathcal D_k(s)/\beta^2}(x)\) 的一致差趋于零，联合密度与 \(k_{4\mathcal D_k(s)/\beta^2}(xy^{-1})\) 的一致差也趋于零，含满周。热核规范是 [TW8](../physical-order293/TwoWords.md) 的 \(e^{-c_i t}\)。

该结果不要求私键以外的外场恰好平坦。证明先在 \(O(\beta)\) 步上用两次原场分部给出向量和的方差，再通过每个切口 \(O(1/\beta)\) 的错差拼段。物理原路里没有投影。

## 1　需要控制的非中心项

用 [Visible VO1](../physical-order293/Visible.md) 的中点
\[
 M_a=(Y_{a,+}+Y_{a,-})/2,\quad W_a=M_a/|M_a|,\quad
 v_a=(Y_{a,+}-Y_{a,-})W_a^{-1}/2,\quad
 f_a=\operatorname{Ad}W_{[0,a)}\,\beta v_a .
\]
\(v_a\) 为纯虚四元数。分母为零处任取等变定义。记 \(\varepsilon=\beta^{-1/2}\)。由 [Joint A4、A13](../physical-tube288/Joint.md) 和 S1，\(\|f_a\|_p\le C_p\)，以下 \(p\) 可取任意固定有限阶。固定滞后 \(r\) 有
\[
             E[f_a\cdot f_{a+r}]\to 6\delta_r .                    \tag{3}
\]
确实共同前缀严格消去，余下有限段在轴树规下的中点趋一，两个缩放虚部趋联合三色高斯，叉积的内积由两种 Wick 配对给出行列式乘六。

取整数半径 \(R\to\infty\)，\(64R\le N_*\)，\(R\le\beta^{1/7}\)。在以步 \(a\) 为中心的局部提升中，用先 \(x\) 后 \(y\) 再另两轴的坐标树。\(T_z\) 为从步首到 \(z\) 的树运输。令
\[
 V_e=T_z U_e T_{z'}^{-1},\qquad \xi_e=\varepsilon^{-1}\Im V_e.
\]
取带符号 \(xy\) 面带 \(\rho_0,\rho_B\) 填 \(A,B\)，再取 \(\rho_1=\rho_B+(h'/h)\rho_0\)，使 \(\sum\rho_1=0\)。设
\[
 v^{(j)}=\chi(\cdot/R)(G_4*\rho_j),\quad
 u_j=d^*v^{(j)},\quad \psi_j=\rho_j-\Delta_4 v^{(j)},\qquad
 b_{a,j}=\xi(d^*\psi_j),\quad j=0,1,                              \tag{4}
\]
\(d\) 在格胞公式中为外差，\(\Delta_4=d^*d+dd^*\)，\(\chi\) 为固定光滑截断，在单位方盒内为一，二倍盒外为零。所有面链均仅含 \(xy\) 方向。写 \(w_a=b_{a,0}\times b_{a,1}\)。

用 \(\mathcal E_a\) 表示时间距离大于 \(3R\) 的原边所给的外部，支撑以步首计。令 \(H_a=\operatorname{Ad}W_{[a-4R,a)}\)。关键局部估计为
\[
 \begin{split}
 \|b_{a,j}\|_p&\le C_p R^{-2-j},\\
 \left\| E[H_a(\beta v_a-w_a)\mid\mathcal E_a]\right\|_p
                       &=o(\varepsilon).                          \tag{5}
 \end{split}
\]
第二式保留了真实前缀。只用零阶高斯近似无法在本尺度下直接去掉第一阶偏差。详细证明在 [Projection](Projection.md)，其中还证明把 \(\psi_j\) 换为沿 \(x\) 作 \(l=1,2\) 次差分时，第一行再得因子 \(R^{-l}\)。对所有充分大的固定半径至 \(\beta^{1/7}\)，第二行的粗上端为 \(C_p\varepsilon\)。

## 2　短段的二阶和全部固定阶矩

先设 \(N/\beta\to\infty\)。固定 \(A_0>0\)，取任意长 \(m\le A_0\beta\) 的预定子段，重编号从零起。若可选 \(R\) 使 \(\sqrt\beta R^{-5}\to0\)，例如
\(R=\lfloor\min(N_*/64,\beta^{1/7})\rfloor\)
且 \(N_*/\beta^{1/10}\to\infty\)，本节无号序限制。第二种情形用同一选择，故 \(R\gtrsim\beta^{1/12}\)。

把共同前缀临时从 \(-10R\) 开始，它只使整组向量同转。记
\[
 F_a=\operatorname{Ad}W_{[-10R,a)}\,\beta v_a,\quad
 B_a'=\operatorname{Ad}W_{[-10R,a)} w_a .
\]
\(\mathcal P_t\) 读从 \(-10R\) 起到片 \(t\) 的全部原边，只计这段内的边。临时前缀也使用 S1 规则。上述段与缓冲没有重复时间片。\(F_a\) 在 \(\mathcal P_{a+1}\) 可测，\(B'_a\) 在 \(\mathcal P_{a+3R}\) 可测。由 (5) 和塔性质，
\[
 \begin{split}
 \|E[F_a-B'_a\mid\mathcal P_{a-4R}]\|_p&=o(\varepsilon),\\
 \|E[F_a\mid\mathcal P_{a-j}]\|_p&\le C_p((1+j)^{-5}+\varepsilon)
                                        \quad(0\le j\le4R).
                                                                    \tag{6}
 \end{split}
\]
后式取半径 \(\lfloor j/4\rfloor\)，更远前缀在相应的历史内可取出，再投影到 \(\mathcal P_{a-j}\)。小 \(j\) 直接用单步矩。

**平滑项的和。** 写 \(T^\mathrm{ax}_{a,b}\) 为轴路。在步 \(a\) 框架将 \(b_{a+1,j}\) 用轴键搬回，(4) 中所有树路与从 \(a\) 出发的相应树路相同，回退部分相消。因此每次协变差分只移 \(\psi_j\) 的系数。由 (5) 的差分版和乘积公式，\(w_a\) 的 \(l\) 次轴向协变差分有 \(p\) 范 \(O_p(R^{-5-l})\)，\(l=0,1,2\)。换成中点搬运时，至多两步的搬运误差在固定阶范数为 \(O_p(\varepsilon)\)，因 \(W_a X_{2,a}^{-1}\) 距一有此界。故
\[
     \|\Delta^l B'_a\|_p\le C_p(R^{-5-l}+\varepsilon R^{-5}),
                                      \qquad 0\le l\le2 .          \tag{7}
\]
这里和下文 \(O_p\) 代表 \(L^p\) 范数界。若 \(s=\Delta^2 u\)，两次求和分部，端部至多常数项，则
\[
 \left\|\sum_{a<m}s_aB'_a\right\|_p\le
 C_p\{R^{-5}+m(R^{-7}+\varepsilon R^{-5})\}=o(\sqrt m).
\]
若 \(\sqrt\beta R^{-5}\to0\)，直接用 \(C_pmR^{-5}\) 即可。两式对所有 \(1\le m\le A_0\beta\) 一致。

**正交差。** 记
\[
 D_a=F_a-B'_a-E[F_a-B'_a\mid\mathcal P_{a-4R}] .
\]
相隔至少 \(8R\) 的两项正交。较近的配对可把 \(D\) 换为 \(F\)，每对费用至多 \(C(R^{-5}+\varepsilon)\)。对 \(2\le r<8R\) 用 (6) 取 \(j=\min(r-1,4R)\) 得
\[
             |E[F_a\cdot F_{a+r}]|\le C(r^{-5}+\varepsilon).
\]
因此先截断滞后，再用 (3) 和 \(R\varepsilon\to0\)，有
\[
 E\left|\sum_{a<m}s_aD_a\right|^2=6\mathcal D_m(s)+o(m).
\]
由 (6)、(7)，加回两组删项的二范为 \(o(\sqrt m)\)。这证明
\[
       E\left|\sum_{a<m}s_a f_a\right|^2=6\mathcal D_m(s)+o(m).    \tag{8}
\]

还需要
\[
          \left\|\sum_{a<m}s_a f_a\right\|_p\le C_{p,A_0}\sqrt m . \tag{9}
\]
若 \(Z_a\) 在 \(\mathcal P_{a+l}\) 可测且给 \(\mathcal P_{a-r}\) 后均值零，按 \(r+l+1\) 列分开，则和的 \(p\ge2\) 范至多 \(C_p\sqrt{m(r+l+1)}\sup_a\|Z_a\|_p\)。每列是鞅差。为直接核对所用不等式，沿列把实分量部分和 \(U\) 加下一项 \(V\)，用
\(|U+V|^p\le |U|^p+p|U|^{p-2}UV+C_p(|U|^{p-2}|V|^2+|V|^p)\)，
取期望消线性项并用 Hölder。对最大部分和 \(p\) 范 \(M\) 即得 \(M^p\le C_p(M^{p-2}\sum\|V\|_p^2+\sum\|V\|_p^p)\)。各列再用 Cauchy。

从 \(F_a\) 依次投影到时间 \(a-j\)，取 \(j=-1,0,1,2,4,\dots,4R\)（末档截在 \(4R\)）。相邻投影之差逐档用上式及 (6)，总范至多
\[
 C_p\sqrt m\left(1+\sum_{2^j\le4R} 2^{j/2}(2^{-5j}+\varepsilon)\right)\le C'_p\sqrt m .
\]
末投影用 (6) 第一行，\(B'_a-E[B'_a\mid\mathcal P_{a-4R}]\) 用一次分列，费用 \(C_p\sqrt{mR}R^{-5}\)。加上平滑项之和即得 (9)。所有列可乘预定的 \(s_a\)。对任意单表、不论是否平衡，长度固定为 \(b\) 时，上极限亦有 \(C_p\sqrt b\) 界，因为平滑项只付 \(C_p bR^{-5}\)。

## 3　原有序积的短段损失

这里不能将两条路同时换为线性和。先写
\[
 L_{a,\sigma}=\sqrt{1-|v_a|^2}+\sigma_a f_a/\beta,\qquad
 U_\sigma=G_\sigma W_{[0,m)}^{-1}=\prod_{a<m}^{\rm ord} L_{a,\sigma}.
\]
精确有
\[
 U_\sigma-U_\tau=\frac2\beta\sum_{a<m}
          U_{\sigma,[0,a)}\,s_a f_a\, U_{\tau,(a,m)} ,           \tag{10}
\]
其中各段 \(U\) 使用同一个全段前缀确定的 \(L\)。我们证明对固定 \(A_0,p\) 有
\[
 \sup_{m\le A_0\beta}\left\|U_\sigma-U_\tau-
                    \frac2\beta\sum_{a<m}s_af_a\right\|_p
                                      =o(\beta^{-1/2}).           \tag{11}
\]
把 (10) 分为固定 \(b\) 步的小段，余段不足 \(b\) 步。两边酉因子都略去所在小段的部分，逐步三角与 Hölder 得总误差 \(O_p(mb/\beta^2)\)。固定 \(b\) 的任一小段 \(J\) 和任意单表，
\[
      \limsup_{\beta\to\infty}\beta\|U_{\sigma,J}-1\|_{2p}
                                                        \le C_p\sqrt b .
\]
确实只留一次插入的误差为 \(O_p(b^2/\beta^2)\)，一次插入用 (9) 末尾的固定长度版本。换小段首的共同框架只作共轭。

对小段赋线性算子 \(K_J(z)=U_{\sigma,<J} z U_{\tau,>J}\)。其连续两项的差由相邻两小段的单表偏差之和控制，末项与恒等之差由所有前面的小段偏差之和控制。将小段和乘 \(K_J-I\) 做一次求和分部，全部前缀用 (9) 的 \(2p\) 范。于是 (11) 左端乘 \(\sqrt\beta\) 的上极限至多 \(C_{p,A_0}/\sqrt b\)。再令 \(b\to\infty\)。这也说明只需 \(s\) 满足条件，两张表本身可有很大的均值。

令 \(r_J=\chi_i(G_{\sigma,J}G_{\tau,J}^{-1})/(i+1)\)，这里 \(J\) 表示任一不超过 \(A_0\beta\) 步的段。单位四元数的弦距 \(\ell=|G_{\sigma,J}-G_{\tau,J}|\) 满足
\[
       1-r_J=c_i\ell^2/6+O_i(\ell^4).
\]
这是归一角色在 \(\cos\theta=1-\ell^2/2\) 的多项式展开。由 (8) 至 (11)，
\[
 \begin{split}
 E(1-r_J)&=4c_i\mathcal D_J(s)/\beta^2+o_{A_0,i}(\beta^{-1}),\\
 \|\ell\|_p&=O_{p,A_0}(\beta^{-1/2}),\qquad
 E(1-r_J)^2=O_{A_0,i}(\beta^{-2}).                               \tag{12}
 \end{split}
\]
这些式子只使用原 Wilson 积分。

## 4　切口和整段下端

以下 \(i\) 固定。给出每步两根外侧纵键以外的全部原键，记为 \(\mathcal F\)。无论两表是否相同都放开这两键。给 \(\mathcal F\) 后各步独立。记
\[
 K_a=E[D_i(Y_{a,\sigma_a})\otimes\overline{D_i(Y_{a,\tau_a})}\mid\mathcal F],
 \quad K_J=\prod_{a\in J}^{\rm ord}K_a,\quad
 \Omega=\operatorname{vec}(I)/\sqrt{i+1},\quad P=\Omega\Omega^*,\quad Q=I-P .
\]
所有 \(K\) 均为收缩。向量化作用是 \(Z\mapsto D_i(g) Z D_i(h)^*\)。因此 \(P K_J P=E[r_J\mid\mathcal F]P\)。对任意短段 \(|J|\le\beta\)，
\[
 \|QK_JP\|_{L^4}+\|PK_JQ\|_{L^4}\le C_i/\sqrt\beta .
                                                                    \tag{13}
\]
确实未积分的酉矩阵在 \(\Omega\) 上与恒等的距离，及其伴随的相同距离，都至多 \(C_i\ell\)。用 (12) 和条件投影收缩即可。对单步右侧还可改为 \(C_i/\beta\)，由 S1。

**补空间。** 除概率为 \(O_{i,L}(\beta^{-L})\) 的记录外，在本段 \(O(\beta^2)\) 个位置同时有
\[
                      \|QK_aQ\|\le 1-c_i'/\beta,\qquad c_i'>0.    \tag{14}
\]
同号步用任一共同私键中心积分，\(Q\) 上最高的乘子为 \(r_2(6\beta)=1-4\alpha(6\beta)\)。异号步按 [TwoWords §1](../physical-order293/TwoWords.md) 先给 \(B_a\) 再积分 \(A_a\)。上文 \(Q\) 上单位输入，在共同右因子作用后仍在 \(Q\)。接着只在一槽乘 \(D_i(B_a)\) 或其共轭，落到 \(P\) 的范数至多 \(C_i|B_a-1|\)。下一因子 \(F\) 的 \(Q\) 范数至多 \(r=r_2(6\beta)\)，余下因子全酉。故
\[
       \|K_a Q\|^2\le r^2+(1-r^2)C_i^2 E[|B_a-1|^2\mid\mathcal F].
\]
最后的条件矩超过 \(1/(2C_i^2)\) 的概率为任意固定负幂，因 \(B_a\) 是固定闭词，逐步用 A4 的全部固定矩和条件 Jensen。对全段并界即得 (14)。

把长段开头 \(\lfloor\beta\rfloor\) 步记为 \(J\)。在 \(QK_JQ\) 中从右向左首次插 \(P\)，得
\[
 QK_JQ=\prod_{a\in J}^{\rm ord}(QK_aQ)
    +\sum_{a\in J} Q K_{J,<a}P K_a Q
                      \prod_{b\in J,\ b>a}^{\rm ord}(QK_bQ).
\]
和项由 (13) 的四范及单步四范得二范 \(O(\beta^{-1/2})\)。故存在固定 \(\rho<1\) 使
\[
              \|(\|QK_JQ\|-\rho)_+\|_{L^2}\le C_i/\sqrt\beta .
\]
对后续任意段 \(J'\) 在界面插 \(P+Q\)，利用收缩性即有
\[
       \|QK_{JJ'}P\|_{L^2}\le C_i/\sqrt\beta+\rho\|QK_{J'}P\|_{L^2}.
\]
由 (13) 迭代，反向从右端同理，得到对任意长子段 \(I\)
\[
           \|QK_IP\|_{L^2}+\|PK_IQ\|_{L^2}\le C_i/\sqrt\beta .     \tag{15}
\]
常数只用 (12) 的 \(A_0=1\)。这一步在 \(\mathcal F\) 后做乘法，在原概率下做范数估计。

固定 \(A_0\ge1\)，把全段分成 \(\lfloor A_0\beta\rfloor\) 步的段 \(J\) 及一个可能的短尾。依次从右端在每个切口插入 \(P\)，误差由 (15) 的 Cauchy 至多每次 \(C_i/\beta\)。若 \(k\le C_0\beta^2\)，
\[
       \left|q_i-E\prod_J t_J\right|
           \le C_{i,C_0}/A_0+O_i(1/\beta),\qquad
                   t_J=E[r_J\mid\mathcal F]\in[-1,1].
\]
对 \(x\in[-1,1]\)，\(|x-e^{-(1-x)}|\le(1-x)^2/2\)。逐因子相减，(12) 给总误差 \(o_{A_0}(1)\)。Jensen 给
\[
 q_i\ge \exp\left[-\frac{4c_i}{\beta^2}\sum_J\mathcal D_J(s)\right]
              -C_{i,C_0}/A_0-o_{A_0}(1).
\]
切口跨越项每处至多 \(2\sum r\delta_r\)。先过原极限，后令 \(A_0\to\infty\)，即得 (1) 下端。没有把各段的原场标量假定独立。

## 5　上端与密度

上端沿 [Alternating §3–4](../physical-alternating304/Alternating.md)。为说明零位的影响，逐项核对如下。固定 \(l\) 步的原盒，保留两端片横键，先沿外层树把开路闭合。其全部树外根圈由各自私边给满秩，Joint §6 给固定维联合总变差及矩收敛。设单盒条件矩阵为 \(M\)，\(m_\beta=\|M\|\)。对单态列放大 \(\beta\)，对其它列放大 \(\sqrt\beta\)。原矩阵与条件均值之差的列 Gram 在此放大下趋于高斯条件中心化 Gram，
\[
  Z=\frac{2\,\operatorname{vec}(dD_i(V))}{\sqrt{i+1}},\qquad
  V=\sum_{a<l}s_a X_{a,1}\times X_{a,2},
\]
是第一列未中心化的值。这里 \(X_{a,j}\) 为固定盒极限中的高斯圈，余列是共同一阶流的表示导数。无论 \(s_a=0\) 或 \(\pm1\)，共同一阶流每步仍各读一次两根外侧纵键，横片边界回路不读它们。因此给外层后共同流剩余方差至少 \(l/16\)，余列 Gram 下界 \(8l/16\)。而第一列的二次差只由 \(s_a\) 给出，因同号步恰无差。于是同一 Schur 补公式适用。

外层预测 \(P_{a,j}\) 仍有 \(\|P_{a,j}\|_2\le C(1+\min(a,l-1-a))^{-2}\)，由闭流的格林势在盒外的梯度平方和给出。将 \(X\) 中预测部分剥离后，纯剩余叉积和独立于外层，与所有剩余线性项正交，和混合、纯预测项也正交。剥去部分的二范至多 \(C\sum_a(1+\min(a,l-1-a))^{-2}\)，故纯剩余方差至少 \(6\mathcal D_l(s)-C\)。使用 \(|Z|^2=4c_i|V|^2/3\) 和 \(1-m_\beta=(1-m_\beta^2)/(1+m_\beta)\)，得到
\[
       E(4c_i\mathcal D_l(s)-C_*-\beta^2(1-m_\beta))_+\longrightarrow0 .
\]
每个 \(l\) 只有有限种表对。以两步留白隔开各盒，给其余原边后各盒独立，接头仍酉。用乘积望远镜得
\[
 |q_i|\le \exp[-4c_i\mathcal D_k(s)/\beta^2+
                       C_i(k/l+l)/\beta^2]+o_l(1).
\]
令 \(l\to\infty\)。此前假设 \(N/\beta\to\infty\)。若在子列上 \(N=O(\beta)\)，固定 \(b\) 步分段，(3) 与 (10) 的固定段展开给每段两路弦距均值至多 \((C\sqrt b+o_b(1))/\beta\)，余段逐步估。于是整段弦距上极限至多 \(C'/\sqrt b\)。令 \(b\to\infty\)，此时 (1) 两侧均趋一。子列原理补齐所有 \(N\)。

最后 \(\mathcal D_k(s)\ge dD_{\rm alt}\)，按 [Audit 第 4 节](Audit.md)，只在 \(r\ge1\) 取 Alternating 的 \(\delta_r=\int v^r d\nu(v)\)，另补对角 \((\delta_0-\int d\nu)d\)，再用矩阵 \(v^{|a-b|}\) 的 Fourier 乘子最小值 \((1-v)/(1+v)\) 得到。\(D_{\rm alt}\ge1/36\) 亦见该稿。若 \(d/\beta^2\) 有正下端，TW1、TW5、TW9 给两种密度的统一绝对可截尾性。相对元由根点规共轭不变。联合的异阶块由 TW1 消失，同阶块由 (15) 得 \(Q\) 与 \(P\) 间的两项消失。对 \(QK_{[0,k)}Q\) 取开头 \(\lfloor A_0\beta\rfloor\) 步，(14) 给连续留在 \(Q\) 的范数上极限 \(e^{-c_i' A_0}\)。首段中途插 \(P\) 的和用 (13) 的单步及 (15)，原一范至多 \(C_i A_0/\sqrt\beta\)，首段末插 \(P\) 则为 \(O_i(1/\sqrt\beta)\)。令 \(A_0\to\infty\) 即得联合块为 \(q_iP+o(1)\)，包含满周。由有限块反演和尾截断得到所述密度。

## 6　所有预定码本的原场下端

取 [Code CB1–6](../physical-order293/Code.md) 的 \(D_t=\|k_t*\mu_U-1\|_2^2\)。非负权和为一，表和权均须预定。若 \(N_*/\beta^{1/10}\to\infty\) 且 \(k/\beta^2\le C_0\)，则对全部码本一致有
\[
                   E D_t\ \ge\
       4e^{-6t}\{\exp(-6D_{\rm const} k/\beta^2)-o(1)\}.           \tag{16}
\]
这是原场下端，\(t>0\) 可变小。确实第 \(i\) 个 Fourier 块的期望贡献是
\((i+1)^2 e^{-2tc_i}\sum p_\sigma p_\tau q_i\)，每块非负。抽两张独立表，\(m=E_p\sigma\)，则
\[
 E_{p,p}\mathcal D_k((\sigma-\tau)/2)
       =\tfrac12(E_p\mathcal D_k(\sigma)-\mathcal D_k(m))
       \le kD_{\rm const}/2 .
\]
二次型非负由第 5 节的 Fourier 下界，高端因 \(\delta_r\ge0\)。用 (1) 的一致性，再对指数用 Jensen 即给 (16)。对所有表对满足第二种条件的码本，同一结论也成立。因而在第一种周期条件下，\(t\downarrow0\)、\(M\le2^k\)，存在至多 \(M\) 张的预定码本使原场 \(E D_t\to0\)，充要条件是
\[
                      M t^{3/2}\to\infty,\qquad k/\beta^2\to\infty .
\]
其余方向用 CB4、CB5。也可把 \(E D_t\to0\) 换为 \(D_t\to0\) 依概率，因 (16) 所用单块本身有界。

固定 \(t>0\)，若 \(k/\beta^2\to v>0\) 有限，\(M\to\infty\)，则在第一种周期条件下还可精确求最小值
\[
               \min E D_t\longrightarrow k_{2t+2vD_{\rm const}}(1)-1 .
\]
下端逐固定模用同一 Jensen 即得。上端将 \(k\) 步划为 \(b\to\infty\) 个近等长段，\(b=o(k)\)，且 \(2^b\le M\)。全取逐段常号的 \(2^b\) 张等权表。两张独立表的各段是否异号是独立公平位，故 \(d/k\to1/2\) 依概率。每个切口在 \(\mathcal D\) 上只损失有界量，每个常号段长 \(l\) 的 \(\mathcal D_l=lD_{\rm const}+O(1)\)，所以 \(\mathcal D_k(s)/k\to D_{\rm const}/2\)。固定 \(t\) 可直接按 \((i+1)^2e^{-2tc_i}\) 截尾。这里没有断言任意快 \(t\downarrow0\) 时同一有限热时最小值公式也成立。

不增加横周期时，[短周期码长下端](ShortPeriod.md) 另证所有预定码本必须有 \(k/\min(\beta^2,\beta N_*^{10})\to\infty\)，最窄周期至少需要超过 \(\beta^{11/6}\) 尺度。

## 7　还差什么，使用哪些公理

若只有最短周期 \(N_*\asymp\beta^{1/12}\)，常号时本证法留下 (7) 的 \(mR^{-5}\)，在 \(m\asymp\beta\) 不能给 \(o(\sqrt m)\)。缺口具体落在
\[
       \sum_{a<m}s_a\,\operatorname{Ad}W_{[-10R,a)}
                          (b_{a,0}\times b_{a,1})
\]
的长程累积。[中点谱矩 §4](Spectral.md) 将一个足够的补充输入等价化为单段 \(\lfloor\beta\rfloor\) 步常号的二阶读数 (29) 或非负奇滞后尾和 (30)。无条件地将该项逐场置零、把横向无限格回归误差用于能够绕横周的盒、或将交替 Jensen 用在常号上，均无本稿依据。各情形保留相同的原几何与 Wilson 律。第一种额外要求横向留出较宽的局部盒，没有改变三条路径或加外场钉扎。

* 对紧致 \(U(1)\) 的字符以及各自对易的三份 Maxwell，逐场有 \(Y_+=Y_-\)。非交换叉积和伴随表示是证明的必要输入。仅在固定滞后与固定盒中使用的高斯极限不替代原场。
* 含物质的 Banks–Zaks 与热边界 \(\mathcal N=4\) 必须重新验证一步核、作用导数和私键条件独立。此处没有作红外相判别。
* 两张表逐边有相同的有向使用总数，相对词看不到中心奇缝。这里的厚度条件与单位三球热核没有排除固定 \(Z_c=1/T_c\) 的临界模式，也没有给固定物理中性态反射平方或普通质量隙的结论。

所用概率和分析在通常经典数学下进行。原场输入仅为有限格纯 Wilson 作用、平移及点规换元、原时间核的高斯 Gram 表示和文中定位的 Joint、Twist、TwoWords 与 Alternating 估计。无需峰谱、连续极限、低温前件或额外独立性假设。未作全篇 Lean 形式化或新增公理声明。

从本目录运行

~~~sh
python3 -IB first.py
~~~

[脚本](first.py) 仅用标准库。以整数或有理数独核 768 条正逆插色的二阶式、1,722 条周期二阶原函数和段端恒等式、1,364 组有序四元数乘积、112 组加权二次型、6,552 条有限谱恒等式及各端点幂次。未作原场采样。以上有限核对不代替连续积分与渐近证明。
