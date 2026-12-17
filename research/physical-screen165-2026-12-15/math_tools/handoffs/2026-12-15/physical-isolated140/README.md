# 第 140 轮　整圈驻留的互斥片集、每集一根及奇动量路径

2026-12-16。沿用 [S1](../physical-spectra116/RECORDS.md)、[#107 (3)–(4)](../../2026-12-14/physical-mark107/README.md)、[#108 P1](../../2026-12-14/physical-windcheck108/PRESSURE.md)、[S133.3–4](../physical-spectral133/README.md)、[H1、H7](../physical-hodge136/README.md) 和[指定相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)。同一条四维基本表示 \(SU(2)\) Wilson 历史，完整 Gauss 空间、实正转移、整数重数、空间平移和共同四体积减法。假定全尾 \(X_nJ_n=O(1)\)，反设无严格有限初值。主结果用于 P1b，即有 \(X_n\to\infty,\ c_n\to0\) 的子列。没有从原作用验证 S1 或排除该列。

**与先前结果的关系。** [#118 C5–7](../physical-label118/CIRCLE.md) 在预定时刻读类号，[#119 W1](../physical-wide119/README.md) 允许用短带两端提高精度，[#139 SH41–44](../physical-shell139/README.md) 估计同圆的热窗及重抽。[#136 ST18、ST25–28](../physical-stay136/README.md) 则找一张保留奇动量热迹的稀有片集。下面从 #118 的投影分组出发，按**真正的一步**分别杀死离开各组的路径。可同时保留约 \(X\) 个互不相交的集合。每个受限转移都恰有一根在大窗内。普通路径以高概率从头至尾住在同一集合。另有一批真实路径，在任何达到指定短长度的弧上都做不到这一点。后者允许始终留在未分类部分。

## 1　物理层和结论

按 H1 取
\[
 \epsilon=c_n+X_n^{-1},\qquad
 R_n=\left\lfloor\frac{\log(1/\epsilon)}{2\log16}\right\rfloor,\qquad
 m=n+j,\quad R_n/2\le j\le R_n,\qquad h=h_m,\quad L=\log h .
\]
各量以 \(u_m=2^m u_0\) 为单位。空间 \(S\) 可在固定正紧盒内，亦可取 H1 的两长边、三长边盒。令 \(V=\max(1,\operatorname{vol} S)\)，因而 \(V\lesssim\epsilon^{-1/10^8}\)，各边有固定正下端。用
\[
 \begin{gathered}
 a=a_m(S),\quad w_i\ge0,\quad \min_i w_i=0,\quad
 \lambda_i=a-w_i,\quad Z(t)=\sum_i e^{t\lambda_i}=e^{ta}K(t),\\
 c=\log(K(1)/K(2)),\qquad X=K(1)^2/K(2),\\
 s=B\min\{2^{-j},(V/L)^{1/3}\},\qquad
 D=L/(1000s),\qquad \tau=\min\{a^{-1/2},\sqrt{ah/(D V^2)}\}.
 \end{gathered}                                                     \tag{IS1}
\]
\(B\) 为充分大的固定常数，\(s\to0\)。有 \(X=h+O(V^2),\ c=a+O(V^2/h)\sim a\to0\)。时间格步长写为 \(1/k\)，实际一步首根归零转移为 \(T\)。同一空间上周长 \(t\) 的普通圆律记作 \(\rho_t\)，使用 \(kt\) 个实际步。

**限序。** 每层所需的有限形状、时长、能窗精度、格步整除和标记先在物理前缀上指定。依原提取先加细、再扩外盒，最后才在同一实表上送层和长度。时长可取邻近整步。所有估计均指各层充分晚的有限原格，可先把固定前缀内的热迹和计数误差取到小于下述余量。若使用所有格平移，按 [#87 ALIAS](../../2026-12-13/physical-shift87/ALIAS.md)、[READOUT §3](../../2026-12-13/physical-shift87/READOUT.md) 和 [ST33](../physical-stay136/README.md) 续接窗内整数代表及联合重数。若只给已对齐的有限平移群，则以下不变性只对该群使用。片集及其低态均可随原格改变。

**互斥集合。** 有同一空间片上的有限族 \(E_i\)，两两不交、规不变、空间平移不变。三位电中心及所保留的有限几何对称可置换这些集合。记 \(S_i=1_{E_i}\) 为乘法算子，\(A_i=S_iTS_i\)。按降序取正根 \(\theta_{i,r}\)，置 \(e_{i,r}=-k\log\theta_{i,r}\)，缺根作无穷，\(e_i=e_{i,1}\)。则
\[
 \boxed{\begin{aligned}
 p:=\#\{E_i\}&=h+O(ah/D),\\
 e_i&\le(1+o(1))/\tau=o(1),\qquad e_{i,2}\ge D,\\
 (1-o(1))ah&\le\sum_i e_i\le(2+o(1))ah .
 \end{aligned}}                                                     \tag{IS2}
\]
第一根为单根。它的正单位向量记作 \(\phi_i\)。对同一批 \(E_i\)，在 \(s\le t\le T_0\) 上，\(T_0>0\) 任意固定，
\[
 \boxed{\begin{split}
 \rho_t\{\exists i:\ X_0,\ldots,X_{kt-1}\in E_i\}
       &=K(t)^{-1}\sum_i\operatorname{Tr}A_i^{kt}
           \ \ge\ 1-(1+o(1))ta,\\
 \rho_t\{X_0\notin\cup_i E_i\}&=O(a/D).
 \end{split}}                                                       \tag{IS3}
\]
\(X_j\) 在事件内指第 \(j\) 张片。第一式包含所有裸步，不损失因子 \(k\)。保留的 \(X(1-o(1))\) 个集合全部满足统一趋零的首能上端。由 IS4，在任意固定正时长，每个集合的驻留概率还分别为 \((1+o(1))/h\)，误差对集合一致。

**短时外出。** §5.3a 进一步证明，对任意 \(\omega\to\infty,\ \omega=o(D)\)，在普通单位圆上除去至多一段长 \(2\omega/D\) 的弧，就能以 \(1-O(a^2+a/\omega)\) 的概率让其余每个裸格时刻都在同一集合内。该段可由本条路径选择。

**同集内的热迹和路径。** 对任意 \(N>0\) 有固定 \(b_N\)，使 \(t\ge b_Ns\) 时所有集合上同时有
\[
    0\le e^{te_i}\operatorname{Tr}A_i^{kt}-1
          \le C h^2 e^{-tD/2}\le h^{-N}.                          \tag{IS4}
\]
给定整圈驻留在第 \(i\) 集，保留若干条带的全部原场。若各带间空弧至少长 \(b_Ns\)，带内联合律在总变差下距各自独立的 \(\phi_i\) 平稳路径律为 \(O(qh^{-N})\)，\(q\) 为带数。这里保持实际时间键和桥。固定正间距时误差比任一固定负幂都小。§4 说明平稳律和实际条件化的区别。

**必见的另一批路径。** 取周长一，第一轴半平移记为 \(U\)，\(P_-=(I-U)/2\)，\(M=\operatorname{Tr}P_-T^k\)。若一段闭弧的每张裸片都在同一个 \(E_i\) 内，就称它驻留。对任意固定 \(N>0\)，有
\[
 \boxed{\quad
 \frac{2M}{K(1)}-O_N(h^{-N})
 \ \le\
 \rho_1\{\text{每段长至少 }4b_Ns\text{ 的弧都不驻留}\}
 \ \le\ (4b_N+o(1))a s .
 \quad}                                                            \tag{IS5}
\]
§5.4 将右端改进为 \(O_N(a/D)\)。[ST19、§6.2](../physical-stay136/README.md) 给出相应几何中 \(M\asymp1\) 或 \(M\asymp V^2\)。§5.5 的 IS24a 在 \(M_{1/2}\asymp M\gtrsim1\) 时，更可把弧长降到 \(O((\log D)/D)\)，保留 \((2-o(1))M/K(1)\) 下端。§5 还给带正接受率的版本，与 ST26 的端点律相合，且接受后可以同时要求原 ST8 名单内的全步驻留。这里没有断言每条稀有路径都逐次换号。

## 2　从前向层段取得短时间的余量

由 S133.3–4、#108 P1 及压强逐轴非增，
\[
 h=X_n+O(1+R_n),\qquad \epsilon\gtrsim h^{-1/2},\qquad
 h^{-1/2}V^{-3}\lesssim a\lesssim 16^j\epsilon V\lesssim\epsilon^{1/2}V .
                                                                      \tag{IS6}
\]
下端取覆盖 \(S\) 的最小不小于一的二进立方，边长 \(2^r\lesssim V\)。于是 \(a\ge V_S 2^{-4r} b_{m+r}\)，其中 \(V_S=\operatorname{vol} S\asymp V\)，\(b_\ell=a_\ell(1,1,1)\)，且 \(h_{m+r}\asymp h\)。同一论证在起点标准盒给 \(\epsilon\) 的下端。固定 \(t\) 的 \(Z(t)=h+O_t(V^2)\) 和相应平方和用 H7，即得 IS1 后的 \(X,c\)。

需要的短时上端为
\[
       \sup_{s\le t\le T_0+3}|Z(t)-h|\lesssim h^{0.38},
 \qquad
       D\lesssim h^{1/16} L,\qquad ah/D\gg h^{0.41}.              \tag{IS7}
\]
最后一个符号在此表示比值趋无穷。说明第一个指数的余量。任一层 \(\ell\) 上，四边均不小于固定正常数，四体积为 \(Q\)。由 #107 (3) 在紧盒上的输入，逐轴伸长得到
\[
               |Z_\ell-h_\ell|\le C(1+Q)^2 e^{C A Q}.
                                                                      \tag{IS8}
\]
一般可取 \(A=1\)。若在起点层 \(n\) 且四边都至少为充分大的固定常数，可取 \(A=\epsilon\)。具体地，伸某一轴时将它读作时间，另三边为 \(S'\)。用压强单调性给 \(a_\ell(S')\le C A\operatorname{vol}(S')\)。在轴长的固定起始区间，由已伸各轴的上端对三个相邻时长作割线和中心二阶差，控制一阶导数和正二阶导数。向右延伸到 \(x\)，二阶导数至多放大 \(e^{xa_\ell(S')}\)。积分两次仅付 \(C(1+x)^2\)。最多四次，所用中间体积皆为 \(O(Q)\)。在 \(A=\epsilon\) 的读法选起始区间足够大，使所有旁观空间均逐坐标盖住标准盒 \(S_*=(4,8,32)\)。这也是 [PE6](../physical-pressure137/README.md) 的普通轴证明，保留了指数因子。

若 \(s=B2^{-j}\)，把全部四边在 \(n\) 层读，四体积 \(O_B(V2^{3j})\)。用 IS8 的 \(A=\epsilon\)，指数有界。加回 \(h_n-h=O(1+j)\)，有
\[
          |Z(s)-h|\lesssim_B V^2 2^{6j}+1+j
                         \lesssim h^{3/8+10^{-8}}+1+L.
\]
若 \(s=B(V/L)^{1/3}\)，改到 \(m-r\) 层使 \(2^rs\in[1,2)\)。四体积 \(O(V/s^3)=O(L/B^3)\)。用 IS8 的 \(A=1\)，先选 \(B\) 充分大，加回 \(O(1+r)\) 即可。此处 \(r=O(\log L)\ll m\)。对区间内的上端用凸性，下端用时间一的切线和 H7 的 \(O(V^2)\) 割线。后两式由 IS6 和 \(2^j\le\epsilon^{-1/8}\) 立得。特别 \(h^{0.38}=o(ah/D)\)。

取 \(\lambda_i\ge-1\) 的全部根，再限于零空间动量，实投影为 \(P\)，秩为 \(r_0\)。边界需要避根时可在 \([-2,-1]\) 中选取。由 H7 和 [C3](../physical-label118/CIRCLE.md) 的一阶扣除，
\[
 \begin{split}
 r_0&=h+O(V^2),\qquad
 \sum_{i\in P} w_i=ah+O(V^2),\qquad
 \sum_{i\in P} \lambda_i^2=O(V^2),\\
 \#\{i\notin P:\ w_i\le 8D\}&=O(h^{0.40}).
 \end{split}                                                        \tag{IS9}
\]
第一行先用 \(\sum(1-\lambda_i)e^{\lambda_i}=h+O(V^2)\)。在窗内各项与一相差 \(O(\lambda_i^2 e^{\lambda_i})\)，窗外全用平方和支付。改读 \(\sum\lambda_i\) 同理。删去的非零格平移根在此窗内只有 \(O(V^2)\) 个。最后一项在负尾用
\[
  \sum_i(e^{s\lambda_i}-e^{\lambda_i})^2
         =Z(2s)-2Z(1+s)+Z(2)=O(h^{0.38}).
\]
每个 \(\lambda_i\le-1,\ w_i\le8D\) 至少付固定常数乘 \(e^{-16sD}=h^{-0.016}\)。这一步不付 \(s^{-2}\)，因此仍够 IS7 的余量。全篇计数含正整数重数及首根。

## 3　取绝对值、分组和一次截断

以下都在有限格的概率 Haar 空间上作。用谱根归零的实际一步 \(0\preceq T\preceq I\)，其核实对称且逐点严格正。令
\[
      {\cal E}(f)=k\langle f,(I-T)f\rangle,\qquad
      {\cal E}(P)=\operatorname{Tr} k(I-T)P\le ah+O(V^2).
\]
各函数规不变。实向量函数的能量为各坐标之和。

### 3.1　只付中间根和总能量

令 \(l(x)=P(x,x)\)，\(t_{xy}=P(x,y)/\sqrt{l(x)l(y)}\)，忽略零行。用
\[
       {\cal T}=\iint l(x)l(y)t_{xy}^2(1-t_{xy})\,dx\,dy .
\]
按 [R14](../physical-rate118/README.md) 的中心化绝对值法，可以直接对一步写
\[
               {\cal T}\ \lesssim\ h^{0.40}+ah/D\ \lesssim\ ah/D .
                                                                      \tag{IS10}
\]
为便于核查，取 \(P\) 中的标准实高斯列 \(f\)，记 \(|f|\) 的协方差为 \(C\)。其核为 \(\sqrt{l(x)l(y)}\,\psi(t_{xy})\)，
\[
 \psi(u)=\tfrac2\pi(\sqrt{1-u^2}+u\arcsin u-1),\qquad
       0\le\psi(u)\le\psi(1)u^2 .
\]
公式及二阶上端见 R14 的二维极坐标计算。由 \(\int l(y)t_{xy}^2dy=1\) 得 \(\|C\|\le\psi(1)\)。又
\[
 \operatorname{Tr}(I-P)C
   =\iint l(x)l(y)[\psi(1)t_{xy}^2-t_{xy}\psi(t_{xy})]\,dx\,dy
       \ge\tfrac12\psi(1){\cal T}.
\]
非负内积用二阶上端，负内积用 \(1-t_{xy}\le2\)。在 \(P^\perp\) 内，IS9 的中间根每个至多付 \(\psi(1)\)，其余的 \(k(I-T)\) 至少为 \(4D\)，因每个物理前缀先取 \(k\gg D\)。一步核逐点非负给
\(\operatorname{Tr} k(I-T)C\le E{\cal E}(|f|)\le E{\cal E}(f)={\cal E}(P)\)，即 IS10。只由实表上的本征值无法作取绝对值这一步。

### 3.2　保留对称性的互斥单位列

写 \(d(x)=\int l(y)t_{xy}^2(1-t_{xy})\,dy\)。在 \(l>0,\ d\le1/2048\) 的好点中以 \(t_{xy}\ge7/8\) 分组。按 [R6–7](../physical-rate118/README.md)，其余两好点间 \(|t_{xy}|\le1/4\)。简述如下。每个好点的 \(t_{xy}>31/32\) 邻域外，行平方质量至多 \(32d(x)\)。两邻域相交给单位行向量距离至多 \(1/2\)。不相交则将投影再生公式在第一邻域内外分拆，Cauchy 给 \(1/4\) 上端。两步相近使首尾内积至少 \(1/2\)，故近关系传递。每个代表的邻域有 \(l\,dx\) 质量至少 \(63/64\)，异组代表的邻域互不交，故组数有限且组可测。

对各组 \(C_i\) 写 \(q_i=\int_{C_i}l\)。行平方和给 \(q_i\le64/49\)，坏点的 \(l\) 质量为 \(O({\cal T})\)，组间行平方质量亦为 \(O({\cal T})\)。在组内用 \(1-t^2\le(128/49)t^2(1-t)\)，将每点的 \(q_i-1\) 写成组内积分减组外行平方和，即得
\(\sum_i q_i |1-q_i|\lesssim{\cal T}\)。丢弃 \(q_i<1/2\) 的组。剩下的组数 \(r\) 及
\[
  f_i(x)=\mathbf1_{C_i}(x)\sqrt{l(x)/q_i},\qquad u_i=P f_i
\]
满足
\[
 \begin{split}
 |r-r_0|+\sum_i |1-q_i|&\lesssim{\cal T},\\
 \sum_i\|u_i-f_i\|^2
     &=\sum_i(1-q_i)+\sum_i q_i^{-1}\iint_{C_i^2}l(x)l(y)(1-t_{xy})dxdy
                       \lesssim{\cal T},\\
 \sum_i {\cal E}(u_i)&\le{\cal E}(P).
 \end{split}                                                        \tag{IS11}
\]
末式用 \(f_i\) 正交归一和 \(P\) 与 \(T\) 对易。这里不需重新分配坏点，保留了中心和几何对称对各组的严格置换。零动量截断使每个组分别平移不变。

### 3.3　用一步预解和压缩矩阵的首向量逐根截断

这里给出保留每个集合首能一致趋零的办法。写 \(H=k(I-T)\)，取
\[
    \tau=\min\{a^{-1/2},\sqrt{ah/(D V^2)}\},\qquad
    R=(I+\tau H)^{-1}
       =\frac1{1+\tau k}\sum_{b\ge0}
                     \left(\frac{\tau k}{1+\tau k}\right)^b T^b .
\]
\(\tau\to\infty,\ \tau a\to0\)，并且 \(\tau^2 V^2\le ah/D\)，由 IS6–7。与 [ST8](../physical-stay136/README.md) 一样，几何和只在原格上用，\(R\) 是保正收缩。它包含单位项，无需将整个预解视作连续核。取
\[
       y_i=R f_i,\qquad G_{ij}=\langle f_i,y_j\rangle,\qquad
       \delta_i=1-G_{ii}.
\]
\(G\) 为有限实对称收缩，因真实一步严格正而每个元素均严格正。取单位正首向量 \(\beta\)，有 \(G\beta\le\beta\) 逐坐标成立。它在对称群作用下不变，因为单位正首向量唯一。令
\[
       b_i=y_i-\sum_{j\ne i}\frac{\beta_j}{\beta_i}y_j,\qquad
       z_i=(b_i)_+,\qquad E_i=\{z_i>0\}.
\]
每一点上 \(z_i>0\) 恰要求 \(\beta_i y_i\) 大于其余项之和，故各集互斥。权比没有统一上端也无妨。对每个 \(i\) 分别有
\[
 \boxed{\begin{gathered}
       1-2\delta_i\le\langle f_i,z_i\rangle\le\|z_i\|\le1,\\
       \tau\,{\cal E}(z_i)\le\|z_i\|(1-\|z_i\|).
 \end{gathered}}                                                    \tag{IS12}
\]
确实第一行的下端由 \(\langle f_i,b_i\rangle=2G_{ii}-(G\beta)_i/\beta_i\) 给出，上端来自 \(0\le z_i\le y_i\) 及收缩性。第二行用
\(\langle z_i,H z_i\rangle\le\langle z_i,H b_i\rangle\)，因为 \(z_i\) 与 \(b_i\) 的负部不交且 \(T\) 逐点非负。再用
\((I+\tau H)b_i=f_i-\sum_{j\ne i}(\beta_j/\beta_i)f_j\le f_i\)，和 \(z_i b_i=z_i^2\) 即得。对 \(b_i\) 直接取能量会遇到这些权比的平方，先取正部再作测试避开了它们。

写 \(d_i^0=\|(I-P)f_i\|^2\) 和 \(h_i=\langle P f_i,H P f_i\rangle\)。因 \(0\preceq I-R\preceq I,\ I-R\preceq\tau H\)，并与 \(P\) 对易，
\[
 \begin{aligned}
  \delta_i&\le d_i^0+\tau h_i,\qquad
       \sum_i d_i^0\lesssim ah/D,\qquad \sum_i h_i\le ah+O(V^2),\\
  \sum_i(h_i-a)_+^2
       &\le \operatorname{Tr}P(H-a)^2\lesssim V^2,\\
  \sum_i(\delta_i-\tau a)_+^2
       &\lesssim ah/D+\tau^2 V^2\lesssim ah/D,\\
  \sum_i\delta_i^2&\lesssim ah/D+\tau^2(V^2+a^2h).
 \end{aligned}                                                      \tag{IS13}
\]
第二行用 \(h_i-a\le\langle f_i,P(H-a)P f_i\rangle\)，在正部上作 Cauchy，再用 Bessel 和 IS9。实际 \(H\) 的根 \(k(1-e^{-w/k})\) 在固定低窗内与 \(w\) 相差 \(O(1/k)\)，在每层可先使平方和附加量任意小。第三行还用 \(0\le d_i^0\le1\)。

删去 \(\delta_i>1/4\) 的组，因 \(\tau a=o(1)\)，IS13 说明只删 \(O(ah/D)\) 个。对余下各组用 \(z_i\) 作试函数，
\[
 \begin{split}
     k(1-\theta_{i,1})
            &\le\frac{{\cal E}(z_i)}{\|z_i\|^2}
              \le\frac{2\delta_i}{\tau(1-2\delta_i)}
              \le \frac1\tau,\\
     \sum_{\rm 留} k(1-\theta_{i,1})
            &\le\frac2\tau\sum_i\delta_i+\frac8\tau\sum_i\delta_i^2\\
            &\le 2ah+O\big(V^2+ah/(D\tau)+\tau V^2+\tau a^2h\big)
               =(2+o(1))ah .
 \end{split}                                                        \tag{IS13a}
\]
固定前缀先取 \(k\tau\gg1\)，得 \(e_i\le(1+o(1))/\tau=o(1)\)，总和上端只多 \(1+o(1)\) 倍。受限核在该集严格正，最大根的单位向量可取正。取绝对值和严格正性排除变号的最大根向量，再用正交性即知单根。由逐集平移不变及正向量唯一，\(\phi_i\) 的格动量严格为零。

**平方和。** 在这些集合及其任意子族中还有
\[
   \sum_i(e_i-2a)_+^2\lesssim V^2+a^2h(D^{-1}+a),\qquad
   \sum_i e_i^2\lesssim V^2+a^2h .                                  \tag{IS13b}
\]
确实 \(u\mapsto 2u/(1-2u)\) 在 \([0,1/4]\) 上 Lipschitz，代入 \(\tau a\) 后除以 \(\tau\) 给 \(2a+O(\tau a^2)\)。故 IS13a 和 IS13 给上端
\(O(ah/(D\tau^2)+h\tau^2a^4)\)。实际步长把 \(k(1-\theta)\) 换成 \(-k\log\theta\) 引入的平方和余项可在每个前缀内取到小于一。用本页 \(\tau\) 得 IS13b。若另有 \(a\sqrt h/V\to\infty\)，则对任意固定 \(\delta>0\)，首能超过 \((2+\delta)a\) 的集合只占 \(o(1)\)。

**系数二的另一条短证。** 若只求截断前的总能量，可在 IS11 的 \(u_i\) 上用
\(F_i(x)=(x_i-\max(0,\max_{j\ne i}x_j))_+\)。
此正一次齐次映射固定非负坐标半轴。每个线性区的导数至多有一行非零，是坐标向量或两个坐标向量之差，故 Lipschitz 常数为 \(\sqrt2\)。以 \(T\varphi=\varphi>0\) 表示原格首函数，则
\[
 {\cal E}(u)=\frac k2\iint T(x,y)\varphi(x)\varphi(y)
       \left|\frac{u(x)}{\varphi(x)}-\frac{u(y)}{\varphi(y)}\right|^2dxdy .
\]
因 \(F(u)/\varphi=F(u/\varphi)\)，有 \(\sum{\cal E}(F_i(u))\le2{\cal E}(P)\)。这一证明直接处理带符号的投影列。上文 IS12 另有归一后逐根的控制，后续均用 IS12 的集合。

### 3.4　不把杀死后的直和当作原转移的压缩序

设 \(f_i'\) 为支撑在不同 \(E_i\) 上的任意实函数。则
\[
              {\cal E}\left(\sum_i f_i'\right)
                          \le 2\sum_i {\cal E}(f_i').               \tag{IS14}
\]
确实交叉项绝对值之和至多 \(k\sum_{i\ne j}\langle |f_i'|,T|f_j'|\rangle\)，由 \({\cal E}(\sum|f_i'|)\ge0\) 至多为 \(\sum{\cal E}(|f_i'|)\)。再用正核。这里的二倍至关重要，异集之间仍有真实转移。

把保留的每集首向量和所有 \(e_{i,2}\le D\) 的第二向量一并放入直和。对整个子空间，IS14 使 \(k(I-T)\) 的 Rayleigh 商至多 \(2D\)，所以原转移在 \(w\le 3D\) 内至少有同样多根。由 IS9，具备这样第二向量的组数
\[
 O\big(V^2+h^{0.40}+ah/D\big)=O(ah/D).
\]
删掉这些组得到 IS2 的计数、隔离和总能量上端。所有删法均按相同标量阈值进行，故中心置换性仍成立。

单片覆盖率用受限首态本身核对。令 \(Q=\sum_i|\phi_i\rangle\langle\phi_i|\)。由 IS9 和 \({\cal E}(\phi_i)\le e_i\) 得
\[
 \operatorname{Tr}(I-P)Q\le C h^{0.40}+\frac1{4D}\sum_i e_i,\qquad
 \|P-Q\|_{\rm HS}^2=(r_0-p)+2\operatorname{Tr}(I-P)Q
                              \lesssim ah/D.
\]
在各集并的补集上 \(Q\) 的行均为零。因此
\[
       \int_{(\cup E_i)^c}l(x)\,dx\le \|P-Q\|_{\rm HS}^2=O(ah/D).
\]
在 \(s\le t\le T_0\) 上，\(P\) 内 \(T^{kt}\) 的对角线至多 \(l(x)\)。窗外热权 \(O(h^{0.38}+V^2)\) 由
\(Z(t)-\sum_{i\in P} e^{t\lambda_i}\) 给出，窗内和为 \(h+O_{T_0}(V^2)\)，用 IS9 的一次和及平方和展开即可。除以 \(K(t)\asymp h\) 即得 IS3 的第二式。

## 4　热迹、单集内的真桥和时间范围

### 4.1　整圈事件的确切权重

积分实际时间键后，每条裸步首尾都受 \(S_i\) 限制，故 IS3 的第一式等号成立。不同集合互斥，右边至多一。在周长一用 \(1-e^{-x}\le x\) 得
\[
       \sum_i e_i\ge p-\sum_i e^{-e_i}\ge p-K(1)=(1-o(1))ah .
\]
这里用 \(K(1)=e^{-a}(h+O(V^2))\)，故 IS2 完成。对 \(s\le t\le T_0\)，
\[
 \rho_t\{\text{整圈驻留}\}
 \ \ge\ \frac{p}{K(t)}
            \exp\left(-\frac{t}{p}\sum_i e_i\right)
 \ \ge\ \exp[-(1+o(1))ta].
                                                                      \tag{IS15}
\]
末步用 \(K(t)=e^{-ta}(h+O(h^{0.38}))\)，IS7 给 \(h^{0.38}/h=o(as)\)，计数相对损失也为 \(o(as)\)。这证明 IS3 的第一式。各集的未归一驻留热权与一的总绝对偏差至多
\[
  \sum_i|\operatorname{Tr}A_i^{kt}-1|
        \le 2t\sum_i e_i+K(t)-p=O(tah).
\]
此式将大于一的量通过总和反推，小于一的量用 \(1-e^{-te_i}\) 控制。给定驻留后，集号分布距均匀律的总变差因而为 \(O(ta)\)。

**更长时间。** 在固定紧空间，IS15 也给 \(t\to\infty,\ ta=o(1)\) 时的同一末式。由时间一的割线和二阶差，\(Z(t)=h+O(t^2 e^{ta})\)，且 \(a^2h\gtrsim1\)。故 \(t^2/h=o(ta)\)。在移动盒上只要再有 \(tV^2=o(ah)\) 也成立。对于任意 \(t\ge1\) 则可用 \(K(t)\le K(1)\)，得到 \((1-o(1))\exp[-(2+o(1))ta]\) 下端，后一式不需在很长时间上展开 \(Z\)。

**固定紧盒的另一支。** 若保留 S1、无严格初值和 \(h\to\infty\)，改为 \(c\) 有固定正下端，取 \(s=B L^{-1/3},\ \tau=L^{-1/4}\)。由 #107 (4) 或 IS8 的普通 \(A=1\) 界得到 IS7。此时仍有 \(\tau a\to0,\ D\tau\to\infty,\ \tau^2V^2=o(ah/D)\)。IS9–14 和 IS2 的计数、分离及总能量上端不变，逐集使用 \(e_i\le(1+o(1))L^{1/4}=o(D)\)，不使用 \(e_i=o(1)\)。总能量下端用 IS15 的第一步与驻留概率至多一，得
\(\sum_i e_i\ge p\log[p/K(1)]=(1-o(1))ah\)。固定正周长保留 IS15 的指数下端 \(e^{-ta-o(1)}\)。此时未主张整圈驻留概率趋一。IS4 与 §4.3 的核比较仍可用。若在此支需要逐集的常数上端，只保留
\(\delta_i\le\tau(a+L^{-1/12})\)。由 IS13 只另删 \(O(h L^{-2/3})\) 个，IS13a 给每个剩余集 \(e_i\le2a+O(L^{-1/12})\)，固定正周长的指数下端仍成立。没有把 P1b 的 \(a\to0\) 套到此支。

### 4.2　条件律在整个带上的读法

对 \(r/k=t\ge s\)，用 IS2 的 \(e_i\le D/3\) 及单集受限迹至多为普通迹，
\[
 \begin{split}
 R_i(r)&=e^{te_i}A_i^r-|\phi_i\rangle\langle\phi_i|\succeq0,\\
 \operatorname{Tr}R_i(r)
   &=\sum_{\ell\ge2}e^{-t(e_{i,\ell}-e_i)}
     \le e^{sD/3}K(s)e^{-(t-s)2D/3}
     \le C h^2 e^{-tD/2}.
 \end{split}                                                        \tag{IS16}
\]
取 \(b_N=10^4(N+6)\) 足够，时长格步舍入可吸收于余量。若 \(t\) 固定，\(D/L\to\infty\)，所以给任意 \(N\) 余量均成立。这证明 IS4。

在第 \(i\) 集内令 \(B_i=e^{e_i/k}A_i\)，则 \(B_i\phi_i=\phi_i\)，且 \(\|B_i\|=1\)。用 \(\phi_i(x)^2 dx\) 起步，转移概率密度为
\(B_i(x,y)\phi_i(y)/\phi_i(x)\)。给定相邻空间片后，时间键照原条件律抽取。该平稳路径的带权等于相应 \(B_i\) 核积在两端各乘 \(\phi_i\)。

整圈驻留条件律分母为 \(\operatorname{Tr}B_i^{kt}\)。将每段空弧的转移依次替成 \(|\phi_i\rangle\langle\phi_i|\)，最后的联合律恰为各带独立的平稳路径。对任意模至多一的联合检验，每次替换的未归一误差至多为 \(\operatorname{Tr}R_i(r)\)。确实 \(R_i(r)\) 为正半定，逐点模被对角根的外积支配，其余弧去掉检验后是逐点非负的压缩算子之积。对角根的平方范数就是该迹。这也处理只留一张片或一整条带的情形。除分母再付一次整圈的 IS16，得 §1 所述总变差上端。该估计只在给定**整圈**驻留后使用。若只给初片在 \(E_i\) 中，桥仍可能外出。

### 4.3　不条件化时，离开和换号的区别

用 §3.4 的受限首态投影 \(Q\)。由 IS9 在窗内作二阶估计，在窗外用 §3.4 的热尾，得到
\[
      \| e^{ta/2}T^{kt/2}-Q\|_{\rm HS}^2\lesssim ah/D
                              \qquad(s\le t\le T_0).
\]
在两端不属于同一保留集的地方 \(Q(x,y)=0\)，而实际对径片密度是 \(T^{kt/2}(x,y)^2/K(t)\)。对更近的两片，各个指示的相关不减。确实把
\(\operatorname{Tr}(S_i T^v S_i T^{kt-v})\) 展开，系数是 \(S_i\) 在原谱基上的矩阵元模方，配对两项后用算术几何平均。奇步总长的半次幂只在谱估计中使用。于是
\[
 \boxed{\quad
 \sup_{j,j'}\rho_t\{\nexists i:X_j,X_{j'}\in E_i\}
                   \lesssim a/D .
 \quad}                                                            \tag{IS17}
\]
这也可从热对角根的半核行理解。以 \(g_t^2=T^{kt}(x,x)/K(t)\)，令 \(v_x=T^{kt/2}(x,\cdot)/(\sqrt{K(t)}g_t(x))\)。对齐偶步时它是 [SH42](../physical-shell139/README.md) 在 Haar 表示里的单位行。在 \(E_i\) 上 \(Q(x,\cdot)=\phi_i(x)\phi_i\)。比较两行后取单位方向，得
\[
  \sum_i\int_{E_i} g_t^2\|v_x-\phi_i\|^2 dx
       \ \le\ \frac4{Z(t)}\| e^{ta/2}T^{kt/2}-Q\|_{\rm HS}^2
       \ \lesssim\ a/D .
\]
这里在投影空间作一次 IS12 的截断，使整圈的能量常数和这些单位行属于同一批集合。

令 \(f_i^{\rm occ}\) 为第 \(i\) 集在一圈中所占裸步比例。独立均匀抽两时刻得
\(E_{\rho_t}(1-\max_i f_i^{\rm occ})\le E_{\rho_t}(1-\sum_i (f_i^{\rm occ})^2)\lesssim a/D\)。
因此若整圈不驻留的概率有 \(ca\) 级下端（此处 \(c>0\) 为固定常数），在这些路径上离开其最常见集合的平均时间比例仍仅为 \(O(1/D)\)。不能据 IS17 把 IS3 的全步损失也换成同一小量。

## 5　不允许任何一段较长驻留的真实路径

### 5.1　将所有小段一同筛掉

仍在周长一，用 \(k=2\ell r\)，其中 \(\ell=\lfloor(2b_Ns)^{-1}\rfloor\)，\(t_0=r/k\in[b_Ns,2b_Ns]\)。这是每个固定前缀上的有限整除。记
\[
       J=T^r-\sum_i A_i^r,\qquad F=J^\ell,\qquad W=T^{k/2}.
\]
\(J\) 正是长度 \(r\) 的闭弧不驻留的路径核，逐点非负且被 \(T^r\) 支配，故 \(\|J\|\le1\)。它未必正半定。\(J\) 与全部格平移对易。因各个 \(\phi_i\) 在零动量，IS16 给
\[
 \begin{split}
 \|P_-(T^r-J)\|_1
       &=\sum_i\operatorname{Tr}P_- A_i^r
                      \le C h^3 e^{-t_0D/2},\\
 \|P_-(W-F)\|_1 &\le C\ell h^3 e^{-t_0D/2}=O_N(h^{-N-3}).
 \end{split}                                                        \tag{IS18}
\]
\(\|\cdot\|_1\) 在这里是迹范数。第一行用各项在奇空间正半定。第二行对幂作望远镜，\(P_-\) 可移到每个差项。\(b_N\) 如 IS16 后，\(\ell\lesssim1/s\lesssim h^{1/16}\)。相同论证适用于整个非零动量投影。

设 \({\cal F}\) 表示上述 \(2\ell\) 段全部不驻留。由于任意长 \(2t_0\) 的弧包含一个完整网格段，\({\cal F}\) 蕴含 IS5 的事件。闭圆积分给
\[
 \begin{split}
 K(1)\rho_1({\cal F})
  &=\operatorname{Tr}F^2
    =2\operatorname{Tr}P_-F^2+\operatorname{Tr}UF^2\\
  &\ge 2M-O_N(h^{-N-3}).
 \end{split}                                                        \tag{IS19}
\]
末项非负用 \(F^2\) 的逐点非负核和真实平移。奇动量热迹之差用 IS18 与 \(\|F\|,\|W\|\le1\)。另一向由下节 IS22 对任取一段长 \(4b_Ns\) 的弧给出。这样不需对带号的谱迹逐条路径解释，也不把一个网格段的漏率乘格步总数。

### 5.2　同 ST26 的实际两端接受位对齐

在原圆上读 \(x=X_0,\ y=X_{k/2}\)。先查 \({\cal F}\)，通过时再按
\[
       \sigma_F(x,y)=\left(1-\frac{F(x,Uy)}{F(x,y)}\right)_+^2
\]
留样，零分母报告零。其余样本全部拒绝。实际对径权在 \({\cal F}\) 下未归一为 \(F(x,y)^2/K(1)\)。记 \(D_F=P_-F,\ D_W=P_-W\)。保 Haar 的半平移使 \(D_F(x,y)\) 翻号，于是
\[
 K(1)E_{\rho_1}[\mathbf1_{\cal F}\sigma_F]
          =\iint(2D_F)_+^2=2\|D_F\|_{\rm HS}^2
          =2M+O_N(h^{-N-3}).                                      \tag{IS20}
\]
由 IS18 及 \(\|W\|_{\rm HS}=\sqrt{K(1)}\)，两份正部平方 \((2D_F)_+^2,(2D_W)_+^2\) 的积分绝对差为 \(O_N(h^{-N-2})\)。故 \(M\gtrsim1\) 时，接受后的**端点律**与 ST26 的端点律只差 \(O_N(h^{-N})\) 总变差。两条弧内现在还要满足 \({\cal F}\)，没有称整条路径与 ST26 的路径同律。

取 [ST8、ST19–28](../physical-stay136/README.md) 的同一张名单 \(H=H_\zeta\)，阈值为 \(\zeta\in(0,1)\)，即该页 \(\lambda^2=\zeta\)。在 ST19 的条件下，设 \(\kappa=1\) 或 \(V^2\)，半移奇热权在所需固定正时间均为 \(\asymp\kappa\)。令 \(J_H\) 为长半圈中曾离开 \(H\) 的未筛路径核，则
\[
 \begin{split}
 K(1)E_{\rho_1}[\mathbf1_{\cal F}\sigma_F;\ \exists j:X_j\notin H]
   &\le 2\iint J_H\, (2D_F)_+^2/F
     \le 4\iint J_H |D_F|\\
   &\le 4\iint J_H |D_W|+O_N(h^{-N-2})
     \ \lesssim\ \zeta M+O_N(h^{-N-2}).
 \end{split}                                                        \tag{IS21}
\]
首步在出界的那半弧去掉 \({\cal F}\) 约束，另一半弧仍给 \(F\)。用 \((2D_F)_+\le F\)，换核误差由 \(\|J_H\|_{\rm HS}\le\sqrt{K(1)}\) 及 IS18 支付。末步正是 ST27 证明中 ST14 允许插入逐点符号的那一界。于是原场内有概率至少
\[
     (2-C\zeta)\frac{M}{K(1)}-O_N(h^{-N})
\]
的路径，既在每个长至少 \(4b_Ns\) 的弧上都不驻留，又从未走出 \(H\)。同时普通圆曾碰 \(H\) 的概率至多 \(C(a+\kappa/h)/\zeta\)。取 \(\zeta=\sqrt{a+\kappa/h}\) 两端误差均趋零。两种片集都只读同一空间片，\(H\) 允许和 \(E_i\) 相交。

**可选的严格分离。** 若需要片集与名单完全不交，改成 \(E_i'=E_i\setminus H\)。对每集杀死后的第二能量仍至少为 \(D\)，这是一步压缩的极小极大。令 \(b=a+(a+\kappa/h)/\zeta=o(1)\)。普通圆上在某 \(E_i'\) 整圈驻留的概率至少 \(1-C b\)。每集第二根及其后热迹合计至多 \(K(s)e^{-(1-s)D}\)，空集同理。故以 \(e_i'\) 记新第一能量（空集作无穷），有 \(\sum_i(1-e^{-e_i'})\lesssim b h\)。再删 \(e_i'>\sqrt b\)，得 \(h(1-O(\sqrt b))\) 个互斥集，每个首能 \(\le\sqrt b\)，第二能 \(\ge D\)，整圈驻留总概率 \(1-O(\sqrt b)\)。原 ST26 接受后，由 ST28，以 \(1-O(\zeta)\) 概率路径连一次也不进入这些新集合。这个版本牺牲了 IS3 的一阶上端。

### 5.3　固定弧的损失按长度支付

在普通单位圆中任选一个事先指定的闭弧，长 \(u=r/k\)，记 \(J_u=T^r-\sum_i A_i^r\)。则
\[
         \boxed{\quad
          \rho_1\{\text{这段弧不驻留}\}\le(1+o(1))ua
                            \qquad(s\le u\le1/2).
         \quad}                                                     \tag{IS22}
\]
先看周长 \(2u\) 的圆，在两半弧都要求不驻留，由 IS3 得
\[
       \|J_u\|_{\rm HS}^2=\operatorname{Tr}J_u^2
                   \le(2+o(1))u a\,h .                             \tag{IS23}
\]
因 \(1-u\ge1/2\)，H7 及 IS9 给
\(\|T^{k-r}-e^{-(1-u)a}P\|_{\rm HS}=O(V)\)。与 \(J_u\) 配对的误差至多 \(O(V\sqrt{uah})=o(uah)\)。保留受限首根即得
\[
 \begin{split}
 \operatorname{Tr}P J_u
   &\le e^{-ua}(h+O(V^2))-\sum_i e^{-u e_i}
                            +\operatorname{Tr}(I-P)Q\\
   &\le (1+o(1))uah .
 \end{split}
\]
后一行用 IS2、§4.3 及 \(h-p=o(ahs)\)。将 \(\operatorname{Tr}T^{k-r}J_u\) 除以 \(K(1)\) 即得 IS22。在任一预定分割上，各段长在 \([s,1/2]\) 时，失败段个数的期望至多 \((1+o(1))a\)。没有对相邻段作独立性假设。

### 5.3a　除去一段极短弧后，所有裸步仍可同号

还可以去掉 IS22 的最短长度限制，且不把整圈的主项估掉。记
\[
             d=h^{-1}\sum_i e_i-a .
\]
此处 \(d=O(a)\)，允许有小的负部。下列误差均与弧位置和裸格步数无关。在 P1b 支上有
\[
 \boxed{\begin{aligned}
 \rho_1\{\text{整圈不驻留}\}
        &= d+O(a^2+a/D),\\
 \rho_1\{\text{预定的长 }u\text{ 弧不驻留}\}
        &\le ud+C(ua^2+a/D)\qquad(0<u\le1/2).
 \end{aligned}}                                                     \tag{IS23a}
\]
第一行用 IS4、IS13b 在周长一展开 \(\sum e^{-e_i}\)，再除以 \(K(1)\)。这里 \(V^2/h=o(a/D)\)。第二行在 \(u<s\) 时不能直接对 \(J_u\) 用 IS23。改用
\[
 \begin{split}
 \operatorname{Tr}P(I-C_u)
    &\le r_0-p+u\sum_i e_i+\operatorname{Tr}(I-P)Q
                          \lesssim ah(u+1/D),\\
 \operatorname{Tr}P(I-T^r)&\le u\sum_{i\in P} w_i\lesssim uah,\qquad
 \|J_u P\|_{\rm HS}^2\lesssim ah(u+1/D),\qquad
 C_u=\sum_i A_i^r .
 \end{split}
\]
确实 \(0\preceq C_u\preceq I\) 由支撑不交，故 \((I-C_u)^2\preceq I-C_u\)，\(T^r\) 同理。把 \(T^{k-r}\) 在 \(P\) 内、外拆开。内窗余项按 Hilbert–Schmidt 付 \(O(V)\|J_uP\|_{\rm HS}\)，外窗直接按正迹和 \(\|J_u\|\le1\) 付 \(O(V^2)\)。由 IS6–7，\(V\sqrt{ah}=o(ah/D)\)，所以
\[
 \operatorname{Tr} T^{k-r}J_u
       =e^{-(1-u)a}\operatorname{Tr}P J_u+O(ah/D).
\]
沿用 IS22 的迹比较，保留
\(\operatorname{Tr}P J_u\le uhd+O(u^2a^2h+ah/D)\)。除 \(K(1)\) 后得到 IS23a。这里只有长补弧 \(1-u\) 的普通热尾输入。

对任意有限整数分割，把一圈分成 \(q\ge2\) 段，每段不超过半圈。以 \(N_{\rm fail}\) 计不驻留的闭段数。因相邻段共用一个端点且各集不交，\(N_{\rm fail}\ge1\) 恰为整圈不驻留。因此
\[
 \boxed{\quad
       E_{\rho_1}(N_{\rm fail}-1)_+\ \lesssim\ a^2+q a/D .
 \quad}                                                            \tag{IS23b}
\]
若只有一段失败，沿余下相接的所有闭段，必有同一个 \(E_i\) 容纳每一步。取任意 \(\omega\to\infty,\ \omega=o(D)\)，令 \(q=\lfloor D/\omega\rfloor\)，在每层先作等分。以至少 \(1-O(a^2+a/\omega)\) 的普通概率，**只需去掉一段长至多 \(2\omega/D\) 的弧，就能让其余所有裸片同属一个保留集**。失败概率是 \(o(a)\)，故在整圈漏率达到 \(a\) 级时，漏掉的路径也以趋一的条件概率有此性质。这个结论控制所有外出时刻所在的弧长，不限制该弧内部的来回次数。

### 5.4　反复失败还要再小一阶

IS5 上端可加强为
\[
 \boxed{\quad
 \rho_1\{\text{每段长至少 }4b_Ns\text{ 的弧都不驻留}\}
       \lesssim_N a/D
       =o(a s).
 \quad}                                                            \tag{IS24}
\]
另取等分使 \(u=(2\ell)^{-1}\in[4b_Ns,8b_Ns]\)，在同一前缀内对齐两次分割。该事件迫使这 \(2\ell\) 段也全部失败。写 \(C_u=\sum A_i^r\)，\(J_u=T^r-C_u\)。每个单位向量 \(v\) 有
\[
 \langle v,J_uv\rangle\ge-\langle v,C_uv\rangle,\qquad
 \langle v,J_uv\rangle\ge-\langle|v|,J_u|v|\rangle
                         \ge -1+\langle v,C_uv\rangle .
\]
前者用 \(T^r\succeq0\)，后者用两个核逐点非负及 \(T^r\preceq I\)。故 \(J_u\succeq-I/2\)。

令 \(U_*\) 为 \(J_u\ge1-\sqrt u\) 的谱投影，\(r_*=\operatorname{rank} U_*\)。由
\(I-J_u=(I-T^r)+C_u\) 的两项正性，
\[
 \operatorname{Tr}U_*(I-T^r)+\operatorname{Tr}U_*C_u\le\sqrt u\,r_*.
\]
在 \(w>8D\) 上 \(I-T^r\) 至少为 \(1/2\)。其余非 \(P\) 方向用 IS9。于是
\[
  (1-2\sqrt u)r_*\le\operatorname{Tr}U_*P+O(h^{0.40})
     \le 2\operatorname{Tr}U_* Q+2\|P-Q\|_{\rm HS}^2+O(h^{0.40}).
\]
在 \(Q\) 上，所有 \(e^{-u e_i}\ge1/2\)，故 \(C_u\succeq Q/2\)，\(\operatorname{Tr}U_*Q\le2\sqrt u\,r_*\)。由 IS7 及 §3.4，吸收后得
\[
          r_*\lesssim ah/D.
\]
最后 \(K(1)\) 乘所求概率至多
\[
        \operatorname{Tr}J_u^{2\ell}
               \le r_*+(1-\sqrt u)^{2\ell-2}\operatorname{Tr}J_u^2 .
\]
补项由 IS23 至多 \(C e^{-1/(2\sqrt u)}uah\)。由 H1 的体积范围和 \(j\ge R_n/2\)，有 \(V\lesssim 2^j\lesssim1/s\)。由 \(s\le B(V/L)^{1/3}\) 再得 \(L\lesssim s^{-4}\)。所以 \(e^{-1/(2\sqrt u)}uD\lesssim_N e^{-1/(2\sqrt u)} L\to0\)，即证 IS24。此处没有在无穷多个时刻对单片错分率求和。以上的稀有集可以占满相应路径的一整圈，故 IS19–24 也不强迫发生真实换号。
### 5.5　只为奇动量筛选，弧长还能降到 \((\log D)/D\)

当 \(M\asymp M_{1/2}\asymp\kappa\gtrsim1\)，其中 \(M_{1/2}=\operatorname{Tr}P_-W\)，可以把 IS5 两端中的尺度进一步缩短。取任意 \(N\ge1\)，令
\[
       v=(2N+6)\log D/D,\qquad
       \ell=\lfloor(2v)^{-1}\rfloor,\qquad u=(2\ell)^{-1}\in[v,2v].
\]
在一个共同物理前缀内另作这个等分。用 \(r=ku,\ J_u=T^r-C_u,\ F=J_u^\ell\)，则
\[
 \boxed{\quad
  (2-O_N(D^{-N}))\frac{M}{K(1)}
  \le \rho_1\{\text{每段长至少 }4v\text{ 的弧都不驻留}\}
  \lesssim_N a/D .
 \quad}                                                             \tag{IS24a}
\]
右端因 \(v\le b_N s\) 而由 IS24 得到，这只用 \(D\lesssim h^{1/16}L\)。左端避免在短时间上支付全部 \(h\) 份热迹。首先在半移奇空间用 IS2 得
\[
        \|P_- C_u\|\le e^{-uD},\qquad
        \|P_-(F-W)\|\le \ell e^{-uD}\le D^{-2N-5}.
\]
于是 \(\operatorname{Tr}P_- F W\ge M-D^{-2N-5}M_{1/2}\)。由平方范数非负，
\(\operatorname{Tr}P_- F^2\ge 2\operatorname{Tr}P_- F W-M\)，再按 IS19 即得左端。这里没有在 \(u<s\) 时调用短时真迹上端。

接受后还可以同时套用原名单。为此先作反向估计。在奇空间分别对
\(J_u\preceq T^r,\ -J_u\preceq C_u\)
的正根用极小极大，再取 \(2\ell\) 次幂求和。由 IS16 在周长一的结论，
\[
 \begin{split}
   \operatorname{Tr}P_-F^2
       &\le M+\operatorname{Tr}P_- C_u^{2\ell}
        = M+\sum_i\operatorname{Tr}P_- A_i^k
        \le M+O_N(h^{-2N-6}),\\
   \|D_F-D_W\|_{\rm HS}^2 &\lesssim_N M D^{-2N-4}.
 \end{split}
\]
第二行展开内积即可。故 IS20 的新接受率为
\((2+O_N(D^{-2N}))M/K(1)\)，其对径端点律与 ST26 的端点律相差 \(O_N(D^{-N})\) 总变差。

在 IS21 第一行保留出界半弧也满足新网格拒绝条件的核 \(J_H'\le\min(J_H,F)\)。在 \(0<D_F\le2|D_W|\) 处，
\(J_H'(2D_F)_+^2/F\le4J_H|D_W|\)。在 \(D_F>2|D_W|\) 处，左端至多 \(16|D_F-D_W|^2\)。分别用 ST27 和刚证平方和，接受后曾离开 \(H_\zeta\) 的概率至多 \(C\zeta+O_N(D^{-2N})\)。此处先按端点分区，不把 \(\sqrt{K(1)}\) 乘入误差。因而 IS24a 的下端加上全步驻留在 \(H_\zeta\) 的额外要求时，只需再减 \(C\zeta M/K(1)\)。

## 6　两组正半群反查

以下模型只检验同一空间上的正核推论，均没有共同四维换轴、Wilson 作用或相接口。先固定状态数，按真实正步取细极限，再让状态数增长。

### 6.1　总能量的二倍和整圈漏率的一倍都可以逼近

取偶数 \(m_0\to\infty\)，写 \(b=m_0^{-1/2}\)。放 \(m_0/2\) 条独立路径，每条有奇数 \(n_0\sim m_0^{1/16}\) 根边，两端各赋质量一，每个内点质量 \(\mu=m_0^{-8}\)。取加权 \(\ell^2\) 空间，能量为
\[
  {\cal D}(f)=n_0 b\sum_{\text{各边 }xy}|f(x)-f(y)|^2
                +m_0^{-4}\|f-P_{\rm const}f\|^2 .
                                                                    \tag{IS25}
\]
\(P_{\rm const}\) 是全部状态的常数投影。以 \(H\) 表此非负型的生成元。每个 \(e^{-tH}\) 在 \(t>0\) 逐点严格正，因非对角跃迁均非负，末项给共同重抽且与第一项对易。首根单。改为概率基底或共轭到普通欧氏空间不影响谱和路径事件。

先略去末项。一条路径的低根为 \(0\) 和 \(2b(1+O(n_0\mu))\)，余根至少 \(b/(C n_0\mu)\)。确实连接端值的线性函数给第二根上端 \(2b\)，取两端为零的余维二子空间给第三根下端。为查第二根下端，逐条有
\[
   \mu\sum_{\rm 内}|f|^2
      \le 2 n_0\mu |f(0)|^2+2(n_0\mu/b){\cal D}(f).              \tag{IS26}
\]
在两端取值之和为零的余维一空间，端值平方和乘 \(2b\) 至多为梯度能量，因此 IS26 给所需下端。加回末项每根最多加 \(m_0^{-4}\)。固定正时间下
\[
 K(t)=\tfrac{m_0}2(1+e^{-2tb})+o(1),\qquad
      X=m_0+O(1),\quad c=b+O(b^2).
\]
三时热弦费用有界，低窗的中心平方和有界且不消失。高端在 \(m_0^{-1}\) 以上的时长已经可忽略，更短时长由总维数给 \(Ce^{C/t^3}\) 型上端。

考察满足下述条件的任意互斥片集族。假定至少有 \(m_0-o(m_0 b)\) 集具备第一 Dirichlet 能量 \(\le m_0\)。固定 \(m_0\) 时，有限状态上 \(S e^{-H/k}S=I_S-SHS/k+O_{m_0}(k^{-2})\) 在支撑内成立，故实际杀死一步所得能量趋于 \(SHS\) 的本征值。所有可能子集只有有限个，此极限可一致使用。阈值碰撞可放宽到 \(2m_0\)。

由 IS26，每个这样的集合至少占一个端点。因一共只有 \(m_0\) 个端点，除 \(o(m_0 b)\) 个端点外，其余所在集合均只含一个端点且有上述低根。略去涉及例外端点的路径后，固定一条路径的两端分属两个这样的集。从各端走到本集首个缺点的边数记 \(d_1,d_2\)。这两个距离至多为 \(n_0\)，且 \(d_1+d_2\le n_0+1\)。归一首向量由 IS26 在唯一端点的平方质量为 \(1-o(1)\)，故 Cauchy 给
\[
  e_1+e_2\ \ge\ (1-o(1)) n_0 b(1/d_1+1/d_2)
                    \ \ge\ (1-o(1))\frac{4n_0 b}{n_0+1}.         \tag{IS27}
\]
所以全部首能至少 \((2-o(1))m_0 b\)。对应的 \(1-e^{-e_i}\) 也有同样的合计下端，因为可在各下端 \(n_0 b/d_i=o(1)\) 处单独展开。通过端点全取零的子空间，所有集合合计至多有 \(m_0\) 个根低于 \(b/(C n_0\mu)\)，其余对单位时间的热迹可忽略。故整圈不驻留概率至少 \((1-o(1))b\)。把每条路径从中边切开，左右各取一集，线性降到第一个缺点的试函数给相同首能上端至 \(1+o(1)\)。这验证了仅靠此类正半群和单空间热谱，IS2、IS3 的两个主常数都不能统一降低。

### 6.2　稀有路径可以整圈没有一次可见换号

给 \(m_0\) 个普通孤点，一半对角能量零，一半为 \(2b\)。另加两个由半平移 \(U\) 互换的点，在它们的反对称一维投影上赋能 \(\gamma>0\)，对称方向能量零。最后给全部状态加 \(m_0^{-4}(I-P_{\rm const})\)，减去新首能。该首能在 \(0,m_0^{-4}\) 之间，严格正热核的论证仍成立。由极小极大，
\[
 K(t)=\tfrac{m_0}2(1+e^{-2tb})+1+e^{-t\gamma}+o(1),\qquad
 M=e^{-\gamma}+o(1).
\]
普通孤点分别给 \(E_i\)，特殊两点不编号。整圈从未离开某普通孤点的未归一权为 \(\tfrac{m_0}2(1+e^{-2b})+o(1)\)。一直留在特殊两点的权为 \(1+e^{-\gamma}+o(1)\)。故 IS5 中的稀有事件概率为 \((1+e^{-\gamma}+o(1))/K(1)\)，几乎全由未编号处支付。取固定很小的正 \(\gamma\)，它与 \(2M/K(1)\) 的比例可任意接近一。此例也区分了 IS3 的一阶上端和 IS5 下端所用的两种量级。

## 7　三项物理对照和适用限度

沿用 [真紧圆对照](../../2026-12-14/physical-neutral106/CONTROLS.md)、[#118 C36–39](../physical-cross118/README.md) 及 [H §11](../physical-hodge136/README.md) 的模型与单位。记 \(K_1,K_2,K_3\) 为基准时长及其二、三倍的归零迹。

1. **圆群与三色 Maxwell。** 真紧 \(U(1)\) Wilson 的对数轨道取裸耦合 \(B_0\log(1/a_{\rm lat})\)，\(B_0>8\)。每次先在固定物理盒内连续化。平坦角令 \(X\to\infty\)，而标准盒保留四个实磁分量，令 \(v_t=\coth(\pi t/32)\)，一份或三份独立副本 \(d=1,3\) 给
   \[
    \limsup K_2/\sqrt{K_1K_3}
      \le(2\sqrt{v_1v_3}/(v_1+v_3))^{2d}<1 .
   \]
   S1 已失败。三色自由 Maxwell 另取固定 \(g>0\)，原封保留整数电磁通量。基准时长 \(\rho x\)，固定 \(Z\) 后令 \(x=Y\to\infty\)，通量因子为 \((x/(\rho Z))^3(1+o(1))\)，三迹比 \(K_1K_3/K_2^2\) 的通量因子趋 \(64/27\)，再乘严格大于一的振子因子。若先固定 \(Y,Z\) 只拉长 \(x\)，热迹和 \(X\) 有有限极限。单光子始终有 \(xE=2\pi\)，在这两个次序下 \(YE\) 分别为 \(2\pi\) 与趋零。若固定物理时长再伸空间，\(\log X\) 和三迹比对数分别同阶于增长面积或长度。同比放大四边时两者不随尺度变化。此处从未将实光子谱当作紧 Wilson 的完整谱。
2. **四维共形窗口。** 若四边按固定形状同比放大后给有限的真空归一前三热迹，且有真空与至少一份正能级，严格 Cauchy 给 \(K_1K_3>K_2^2\) 的极限，\(X\) 有界。它缺少本稿的高秩入口。只对这种热迹假设作检验，未假定任何特定非微扰共形谱。
3. **三维 Ising 临界和固定热短边。** 最近邻铁磁 Ising 取 \(2s_0\times R\times R\) 盒，先固定 \(s_0\ge6\) 和 \(0<\beta<\infty\) 再送 \(R\to\infty\)。C39 的两片亲和度至多 \(e^{-c_{\beta,s_0}^2 R^2/72}\)，也包括临界值。常数依赖 \(s_0,\beta\)，不给 \(s_0\to\infty\) 的一致结论。四维解禁闭问题若先固定热临界物理长度 \(Z_c\)，随 \(u_m\to\infty\) 则 \(Z_c/u_m\to0\)，所用空间正下端失效。不能用固定短边的热临界现象检验这里同比放大的真空隙。

**数量级是否矛盾。** 在上述几何，IS7 给 \(ah/D\gg h^{0.41}\)，而 \(\kappa\lesssim V^2\lesssim h^{10^{-8}}\)。所以 IS24a 的上下端仍有余量。IS23b 对重复离开的费用也允许这批稀有路径存在。

**仍缺的物理估计。** IS2 的大谱隙只属于逐片杀死离开各集的真实受限转移。原转移可以有许多近零方向。IS5、IS21 和 IS24 给出同一只普通圆上必须同时存在的驻留、稀有和拒绝驻留事件，尚未由真实 \(SU(2)\) 原作用给出反向界。未建立跨不同空间形状的一一对应，也未证明存在具有这些性质的 Wilson 坏史。

## 8　标准库复算

在项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-isolated140/check.py
~~~

[check.py](check.py) 只用标准库，不联网、不写文件。通过 274,421 项有限检查，最大归一浮点误差约 \(4.88\times10^{-13}\)。

* 逐组核对 IS11 中 \(q_i\ne1\) 的修正项。对扰动投影复核中心化绝对值、行分组、一次齐次截断和 IS14。在非恒首函数的有理正核上核对加权预解、正首向量、互斥性和 IS12–13a。
* 穷举 \(4^8+6^6=112192\) 条闭路，以整数原权检查整圈与分段筛选、单弧、全部失败及仅一段失败时的补弧。另在两态受限桥上精确核对两带总变差，在含负根和不对易的例子中核对 IS24a 的幂迹和接受分区。
* 用一维差分递推核查 IS25–27 的反对称根和从端点到各切点的根。中切 63 边时，略去微小重抽的单集首能与整圈漏率除以 \(b\)，分别约 \(1.96875,0.96875\)。再检查特殊两点的比例及三项物理对照中的有限标量。

这些复算只验证有限恒等式、系数和例子，不证明上游物理输入、无限层渐近式或四维质量隙。
