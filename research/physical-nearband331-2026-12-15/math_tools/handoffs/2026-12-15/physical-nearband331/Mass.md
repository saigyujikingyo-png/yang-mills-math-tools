# 固定表第二簇的窄窗计数、纵余类和真空压强

2026-12-31，条件稿。沿 [Pressure477](../physical-propagate329/Pressure.md) 及 [Mass (34)–(41)](../physical-propagate329/Mass.md) 的同一 Wilson 普通 S1 实表，取其 \(B>0\) 分支。先把有限菜单、分母、整步及所需偶步放到同一原史，按实际四体积共同减法，保留真实时间键、Gauss 迹、通量、指定支撑相、平移、正谱及整数重数。加细扩盒取表之后，**固定该表**再令长边发散。两根旁观边为一。下文全部常数、起效长度、能量窗的宽度及误差次数都允许依赖该表。无需更换任何峰点。

以 \(s\) 为空间长，\(t\) 为热时，写
\[
 b=P_{\rm unit}(\infty,\infty,1,1),\qquad
 d_i^\psi(s)=bs-\nu_i^\psi(s),\qquad F^\psi(t,s)=e^{-bts}Z^\psi(t,s).
\]
\(F\) 含原平台，未作平台相减。普通表 \(\psi=0\) 时省略上标，\(B(s)=-d_1(s)>0\)，\(J\) 为长端指数靠近零偏差的重数，\(g(s)=d_{J+1}(s)\to M>0\)。空间长列 \((s,\psi)\) 的角色按实际列系数读，\(\psi\in\mathbb Q^2\)。在普通表 \(s\) 可取正实值，纵、横标记分别是真整数 \(k_i\in\mathbb Z,\ell_i\in\mathbb Z^2\)，纵动量为 \(2\pi k_i/s\)。斜表只断言原已给出的有理数据。以下 \(j'\in\mathbb Z^2\) 任取，\(r\bmod q\) 任取，记
\[
 \mathcal I_{s,q,r}^{\psi}=
 \{i>J:\chi_i^\psi((1,j')/q)=e^{2\pi i r/q}\}.
\]
\(q=1\) 时是首簇外全谱。普通表条件就是 \(k_i+j'\cdot\ell_i\equiv r\pmod q\)。

## 1　结论

存在固定 \(c,C,C_0,\delta_0>0\)。在充分大的 \(S\) 上，对所有 \(1\le q\le S/(C_0\log S)\)，有
\[
 \boxed{\quad
 M-C\frac{\log^2 S}{S^2}
  \ \le\ \min_{i\in\mathcal I_{S,q,r}^\psi} d_i^\psi(S)
  \ \le\ M+C\frac{q^2\log^2 S}{S^2}.
 \quad}                                                           \tag{1}
\]
在整个区间 \(C(q\log S/S)^2\le\delta\le\delta_0\)，同时有
\[
 \boxed{\quad
 \#\{i\in\mathcal I_{S,q,r}^\psi:|d_i^\psi(S)-M|\le\delta\}
             \ \ge\ c\,\frac{S\sqrt\delta}{q}.
 \quad}                                                           \tag{2}
\]
按份计重。特别每个固定 \(a>0\)，在 \(M\pm a/S\) 内至少 \(c_a\sqrt S\) 份。取 \(j'=0\)，再取 \(q=\max(1,\lfloor c_0 S\sqrt\delta/\log S\rfloor)\)，\(c_0>0\) 足够小，普通表给至少 \(c S\sqrt\delta/\log S\) 个不同的真纵整数。每个这样的余类内至少 \(c\log S\) 份。所有固定 \(k\ge1\) 都有 \(d_{J+k}^\psi(S)=M+O(\log^2 S/S^2)\)，对大 \(S\) 同一估计还包括 \(k\le c\log S\)。这些结论对真归首能量也成立，因首份偏差指数小。

第 6 节 (23) 在一组按指数计下密度为正的二幂长度上，把 \(M\pm a/S\) 内的不同真纵整数下端提高到 \(c_a\sqrt S\)。若另知 \(B(t)=O(t^{-1/2}e^{-Mt})\)，这一加强覆盖全部充分大的实长。

对普通表的真空压强成立
\[
 \boxed{\qquad
 c S^{-1/2}e^{-MS}\le B(S)\le
 \begin{cases}
 C e^{-MS},&J=1,\\
 C e^{-MS/2},&J\ge2 .
 \end{cases}
 \qquad}                                                         \tag{3}
\]
下端无需首份单重。第 5 节还给固定光滑计数的体积展开，及 \(J=1\) 时一个刻画 \(S^{-1/2}\) 上端的正测度判据。[两轴对照](Models.md) 的四次最低点给 \(B(S)\asymp S^{-1/4}e^{-MS}\)，另一例最低点在两个非零真动量的极限处。二者都有两轴正整数全热谱、纵缝的整换基和压强单调性。故把 (3) 下端当成普适等价式、或把 (1) 当成每个固定真整数都有低根，都需要进一步输入。该页第 4 节还构造了任意偶数阶最低点，(3) 的两个上端均不能仅从这些两轴资料再省一个统一的正幂。

## 2　统一的热矩比较

设 \(X\) 大，\(X/2\le s\le4X\)，\(1\le q\le X/(C_0\log X)\)，
\[
 H=X/q,\qquad m=\lfloor\theta H\rfloor,\qquad
 a_t=-\sum_{i\le J}d_i(t),\qquad b_t=\tfrac12\sum_{i\le J}d_i(t)^2 .
\]
\(b_t\) 与体积斜率 \(b\) 含义不同。先固定充分小的正数 \(\theta\)，再取 \(C_0\) 充分大。对 \(m\le t\le2m\) 及 \(|u-M|\le C_1\log X/X\)，一致有
\[
 q\sum_{i\in\mathcal I_{s,q,r}^\psi}e^{t(u-d_i^\psi(s))}
       =e^{ut}(s a_t+s^2 b_t)+O(e^{-c_0 m}).                     \tag{4}
\]
这里 \(C_1\) 是覆盖 Mass (35)–(36) 下端和普通首个尾根所需的固定常数。多项式检验只用整数 \(t\)。对换基先取有理几何，普通表按原有限角色的连续性读实长。对固定空间的实热时，正热迹在任一正紧段由更短热时支配，(4) 可由有理热时取限。

逐项核对。Mass (35)、(39) 给 \(v=\lceil C_2\log X\rceil\) 时
\[
 F^\psi(v,s)\le F(v,s)\le C,\qquad
 \inf_{i>J,\psi}d_i^\psi(s)\ge M-C_1\log X/X .
\]
因 \(m\ge v\)，对 \(z_i=\exp(u-d_i^\psi(s))\) 有
\[
      \sum_{i>J}z_i^v+\sum_{i>J}z_i^m\le X^{C_3}.                \tag{5}
\]
第二项从第一项延长，允许 \(z_i\) 略大于一。普通尾和 \(Q_s(t)=\sum_{i>J} e^{-t d_i(s)}\) 换轴得
\[
 Q_s(t)=s a_t+s^2 b_t+
     O(X^{C_4}e^{-3Mt/2})+O(e^{-c_4 X}).
\]
确实 Mass (35) 使前 \(J\) 份的三阶余项至多 \(C s^3 b_t\max_{i\le J}|d_i(t)|\)，而反向尾和从 \(v\) 延至 \(s\) 后指数小，空间 \(s\) 自己的首簇用 (34)。对 \(\psi\) 的无时间缝读数，换回普通空间 \(t\) 添加横移的差至多 \(2Q_t(s)\)，仍指数小。原斜表首簇平凡且相对 \(J\) 的误差为 \(O(e^{-c_4 X})\)，可再缩小 \(c_4\)。

若 \(q\ge2\)，每个非零 Fourier 插入约分为 \(p(1,j')/d\)，\(2\le d\le q\)。按 [Pressure §4.3](../physical-propagate329/Pressure.md) 换基，普通空间为 \(dt\)，热时为 \(s/d\)，余下任意时间缝。两边均在 \([2t,4X]\)，因 \(s/q\ge H/2\) 且 \(t\le2\theta H\)。[Mass (40)](../physical-propagate329/Mass.md) 的证明逐字适用，读数为 \(J+O(X^{C_5}e^{-2Mt})\)。减去原首簇并有限反演。固定 \(\theta\) 使 \(2\theta(M+1)<c_4/2\)，再增大 \(C_0\) 使所有 \(X\) 的固定幂包括 \(q\) 都被余量吸收，即得 (4)。只在 \(q=1\) 的普通表使用 (4) 时，以上证明仅用两轴和 Mass (34)–(35)。

**多项式检验。** 对任意实多项式 \(P(z)=\sum p_j z^j\)，若 \(\deg P\le m\)、\(\sum|p_j|\le e^{c_0m/2}\)，则
\[
 q\sum_{i\in\mathcal I_{s,q,r}^\psi} z_i^m P(z_i)
       =L_P(s/X)+O(e^{-c_0m/2}),\qquad L_P(y)=\alpha_P y+\beta_P y^2 . \tag{6}
\]
系数由 (4) 对 \(t=m+j\) 线性组合给出，与 \(s,r,\psi,j'\) 无关。若左侧非负，写误差上端为 \(\varepsilon\)，则在 \(1\le y,y'\le2\) 两处的非负左端 \(U(y),U(y')\) 满足
\[
                     U(y)\le C U(y')+C\varepsilon .              \tag{7}
\]
证明是 \(L_P(y)/y+2\varepsilon\) 为仿射函数，在 \(1/2,4\) 非负，在内段是两端值的凸组合，两权都有固定正下端。端点可只取普通表。任意斜表也用同一多项式。若 \(J=1\)，由 \(b_t=B(t)^2/2\) 和 Mass (35) 单份上端，(4) 可去掉二次项，必要时统一缩小 \(c_0\)。

## 3　端点分辨率

取 \(q=1\) 及 \(u=\min_{X\le s\le2X}g(s)\)，普通有序根按 [#85 R2](../../2026-12-12/physical-thermal85/ROOTS.md) 连续。设 \(n=\lfloor\kappa m\rfloor\)，\(\kappa>0\) 固定充分小。对 \(0<\Delta\le1\) 用
\[
 P(z)=\left(\frac{T_n(2e^\Delta z-1)}{T_n(2e^\Delta-1)}\right)^2 .
\]
由 \(T_{j+1}=2z T_j-T_{j-1}\)，系数绝对和至多 \(C^n\)，满足 (6)。\(P\) 在实轴非负，\(P(1)=1\)，在 \(0\le z\le e^{-\Delta}\) 上至多 \(4e^{-c n\sqrt\Delta}\)，因为 \(T_n(1+x)=\cosh(n\operatorname{arcosh}(1+x))\)。在取得 \(u\) 的空间，左端至少一，由 (7) 在整个内段均有固定正下端。若某处 \(g(s)\ge u+\Delta\)，由 (5) 该处左端至多 \(4X^{C_3}e^{-cn\sqrt\Delta}\)。取 \(\Delta=C(\log X/X)^2\)，\(C\) 足够大即矛盾。故 \(g\) 在 \([X,2X]\) 的振幅至多该量。沿翻倍段相加，以已知 \(g\to M\) 收尾得
\[
                         |g(S)-M|\le C(\log S/S)^2 .              \tag{8}
\]

转到同一 \(X=S\) 的全部斜表。令 \(u=g(S)\)，\(q=1\)，用 \(P=T_n(2z-1)^2\)。普通表 (6) 的左端至多 \(S^{C_3}\)，而任一斜表有 \(d_i^\psi(S)\le u-\Delta\) 的一份就贡献至少 \(\frac14 e^{c n\sqrt\Delta}\)。取同一量级的 \(\Delta\) 排除。这给 (1) 左端。再对一般 \(q\) 取 \(u=g(S)\)，用上面的归一平方多项式，\(n\asymp S/q\)。在 (6) 对普通表各余类平均得到普通全尾的左端，至少一。故每张斜表每个余类的左端也至少 \(1/2\)。若该类没有 \(d_i^\psi(S)<u+\Delta\)，由 (5) 仍有上端 \(4q S^{C_3}e^{-cn\sqrt\Delta}\)。取 \(\Delta=C(q\log S/S)^2\) 给 (1) 右端。可以先增大 \(C\)，再增大 \(C_0\) 使 \(\Delta\le1\)。

## 4　从一份到按平方根增长的计数

取 \(X=S\) 和 \(u=M-C_6(\log X/X)^2\)，令 \(C_6\) 使外段 \([X/2,4X]\) 全部 \(i>J\) 都有 \(d_i^\psi(s)\ge u\)。于是 \(0<z_i\le1\)，写 \(\omega_i=\arccos z_i\in[0,\pi/2)\)。取
\[
 n=\lfloor\kappa m\rfloor,\qquad
 R_n(z)=\sum_{l=0}^n {m+l-1\choose l}(1-z)^l,\qquad
 D(z)=z^m R_n(z).
\]
\(\kappa\) 是充分小的固定数。\(D\in[0,1]\) 由负二项式级数得到。对于 \(z\ge1-\kappa/8\) 有 \(1-D(z)\le C e^{-c n}\)，因为第 \(n+1\) 项起的比至多 \(1/3\)，首个遗漏项至多 \([e(m+n)(1-z)/(n+1)]^{n+1}\)。另有
\[
 \|R_n\|_1\le(n+1)2^n{m+n\choose n}
       \le \exp(C\kappa\log(1/\kappa)m),\qquad
              \sum_{i>J} D(z_i)\le X^{C_7}.                       \tag{9}
\]
这里及下文多项式范数均为幂基系数绝对和。末式在 \(z_i\ge1/2\) 用 (5) 的 \(v\) 次和计数，在 \(z_i<1/2\) 用 \(z_i^m\le2^{-(m-v)}z_i^v\)，缩小 \(\kappa\) 即可。

按 [#327 Density §1](../physical-secondlog327/Density.md) 和 [Omni §3](../physical-omni328/Omni.md) 的阈值平滑法，在角变量上取宽度 \(\rho=\sqrt\delta/4\)。先固定小的 \(\delta_0\) 使 \(\cos(2\rho)\ge1-\kappa/8\) 且 \(-\log\cos(2\rho)\le\delta/2\)。再增大 (2) 的下端常数，使 \(n\rho\ge C_8\log X\)，\(C_8\) 可取任意充分大的固定常数。由 (1)，在 \(X\le s\le2X\) 的每个目标余类均有一份 \(\omega_i\le\rho/8\)，因为 \(\arccos(e^{-x})\asymp\sqrt x\) 于小正 \(x\)。这里若在 \(s\) 略小于 \(X\) 处应用 (1)，可预先放大 \(C_0\) 留出倍率。

**平滑核。** 在圆上取非负偶三角多项式 \(K\)，次数至多 \(n\)，归一 Haar 积分为一，使
\[
 \int |h|K(h)\,\frac{dh}{2\pi}\le C/n,\qquad
 \int_{|h|>\rho/16}K(h)\,\frac{dh}{2\pi}\le C e^{-c n\rho}
                    \qquad(-\pi\le h\le\pi).                       \tag{10}
\]
为核对两个尺度，令 \(D_b^*(h)=b^{-1}\sum_{j=0}^{b-1}e^{ijh}\)，
\(a=\lfloor n/8\rfloor\)，\(d=\lceil128/\rho\rceil\)，\(l=\lfloor n/(4d)\rfloor\)。把 \(|D_a^*|^4|D_d^*|^{2l}\) 除以其积分。次数 \(2(a-1)+l(d-1)\le n\)，积分 \(\asymp1/n\)。下端在 \(|h|\le1/n\) 用 \(|D_b^*|^2\ge1-(bh)^2/2\) 及 \(ld^2/n^2=O((n\rho)^{-1})\)。上端及一阶矩用 \(|D_a^*|\le\min(1,\pi/(a|h|))\)，尾部再用 \(|D_d^*|\le16\pi/128<1/2\) 及 \(l\gtrsim n\rho\)。

对 \(0<r_0<2\rho\)，写
\[
 P_{r_0}(\cos\omega)=(K*\mathbf{1}_{[-r_0,r_0]})(\omega),\qquad
 T_s(r_0)=\sum_{\mathcal I_{s,q,r}^{\psi}}D(z_i)P_{r_0}(z_i),\qquad
 N_s(r_0)=\#\{i\in\mathcal I_{s,q,r}^{\psi}:\omega_i\le r_0\}.
\]
\(T_s,N_s\) 可来自任意一张投影表。\(P_{r_0}\) 在 \([-1,1]\) 上值域在 \([0,1]\)，用余弦级数和 Chebyshev 递推有 \(\|P_{r_0}\|_1\le C3^n\)。由 (9) 和 \(2n\le m\)，先固定足够小的 \(\kappa\) 后，\(R_n P_{r_0}\) 满足 (6)。因此
\[
 T_s(r_0)=f_{r_0}(s/X)+O(e^{-c m}),\qquad
 f_{r_0}(y)=\alpha(r_0)y+\beta(r_0)y^2,                           \tag{11}
\]
其中已经除去 \(q\)。系数连续依赖阈值。固定 \(q\) 后各投影表共享 (11)。

对 \(X\le s\le2X\)，在 \(I=[\rho/4,\rho/2]\) 上 \(T_s(r_0)\ge 3/4\)，因为至少一份 \(\omega_i\le\rho/8\)。由 (9)–(10)，一致有
\[
 \begin{split}
 \int_I|N_s(r_0)-T_s(r_0)|\,dr_0
     &\le (C/n)N_s(\rho)+o(\rho),\\
 \tfrac12 N_s(\rho)&\le T_s(3\rho/2)\le N_s(2\rho)+o(1).
 \end{split}                                                       \tag{12}
\]
第一行对 \(\omega_i\le\rho\) 用移位 \(h\) 改变其到圆上零点距离至多 \(|h|\)，故阈值积分误差至多 \(\int|h|K\) 加 \(C\rho e^{-cn}\)。其余项须由 \(|h|>\rho/16\) 卷入，费用至多 \(C\rho X^{C_7} e^{-c n\rho}\)。第二行按角间隔直接用同一尾估计。增大一次 \(C_8\) 即可。固定所求表在 \(s=X\)，写 \(N_*=N_X(2\rho)\)。将第二行和 (7) 合用得到
\[
             N_s(\rho)\le C N_*+o(1)\qquad(X\le s\le2X).       \tag{13}
\]
这里可只让普通表随 \(s\) 变化。目标表可带斜缝。

**整数重数。** 对任意 \(f(y)=\alpha y+\beta y^2\) 在 \([1,2]\) 有 \(f\ge1/2\)，存在绝对常数 \(c_*>0\) 使
\[
               \int_1^2 \operatorname{dist}(f(y),\mathbb Z)\,dy
                      \ge c_* .                                    \tag{14}
\]
写 \(D_*=|\alpha|+|\beta|\ge1/2\)。两个端点的导数模至少有一个不小于 \(D_*/4\)，从该端向内长 \(1/16\) 段上导数模介于 \(D_*/8\) 和 \(5D_*\)。像段长 \(L\ge D_*/128\ge1/256\)。每个长度不小于 \(1/256\) 的区间上距整数的平均有绝对正下端，例如分成等长的 \(\lceil L\rceil\) 段，各长在 \([1/256,1]\)，每段去掉离任一整数小于该段长 \(1/8\) 的部分最多去掉一半。换变量即得 (14)。这里关键是 \(f\) 的常数项为零，包括一次、二次两项符号未知时。

现在 (11) 使每个 \(r_0\in I\) 的 \(f_{r_0}\ge1/2\) 于内段。按 (14) 对 \(I\) 积分，另一方面在每个 \(s\) 用 (11)–(13) 及 \(N_s\in\mathbb Z\)，得到
\[
        c_*\rho/4\le\int_I\!\int_1^2
           \operatorname{dist}(f_{r_0}(y),\mathbb Z)\,dy\,dr_0
          \le (C/n)N_*+o(\rho).
\]
只对连续的多项式检验值取双积分。\(N_*\gtrsim n\rho\)，其中每份都在所求能窗，证明 (2)。这一步把原来对模数的平均换成了对实长边的平均，故在 \(q=1\) 也能用整数性。

## 5　光滑计数和压强

缩小 \(\delta_0\)，令 \(U=(M-2\delta_0,M+2\delta_0)\)。对每个 \(f\in C_c^\infty(U)\) 定义
\[
 \mathcal N_{s,q,r}^\psi(f)=\sum_{i\in\mathcal I_{s,q,r}^\psi} f(d_i^\psi(s)).
\]
存在支撑在 \(U\cap[M,\infty)\) 的分布 \(\mathcal A,\mathcal B\)，使每个固定 \(0<\epsilon<1\) 和任意 \(N\ge1\) 都有
\[
 \boxed{\quad
 q\mathcal N_{S,q,r}^\psi(f)=S\mathcal A(f)+S^2\mathcal B(f)
                  +O_{f,\epsilon,N}(S^{-N})\quad(1\le q\le S^{1-\epsilon}).
 \quad}                                                           \tag{15}
\]
\(\mathcal B\) 是非负局部有限测度。若 \(J=1\)，则 \(\mathcal B=0\)，\(\mathcal A\) 是非负局部有限测度。一般时未给 \(\mathcal A\) 正性。特别，固定小窗 \(M\pm\delta_0\) 总份数是 \(O(S^p)\)，其中 \(p=1\) 于 \(J=1\)，其余用 \(p=2\)。

**证明。** 用第 4 节的 \(u,D\)。对 \(\cos\omega>0\) 取 \(f(u-\log\cos\omega)\)，其余处取零，得到光滑偶周期函数，支撑处 \(\cos\omega\ge1-\kappa/8\)。截到第 \(n\) 个余弦频率，写为 \(P_f(\cos\omega)\)。系数绝对和至多 \(C3^n\|f\|_\infty\)，一致误差由分部积分 \(l\ge2\) 次至多 \(C_l n^{1-l}\|f\|_{C^l}\)。用 \(D P_f\) 检验，(9) 的总量只损失固定幂，原函数支撑上 \(D=1+O(e^{-cn})\)。将 \(f\) 先按范数归一，由 (6) 得
\[
 q\mathcal N_{s,q,r}^\psi(f)=s A_X(f)+s^2 B_X(f)
                 +O_{N,\epsilon}(X^{-N}\|f\|_{C^l})
                   \quad(X/2\le s\le4X),                            \tag{16}
\]
其中 \(q\le X^{1-\epsilon}\)，可取 \(l=l(N,\epsilon)\)，两系数是线性泛函，暂随 \(q\) 变。先令 \(q=1\)。在相邻二幂段 \(X,2X\) 的重叠上取普通表 \(s=X,2X\)。解两元一次方程给
\[
 X|(A_X-A_{2X})(f)|+X^2|(B_X-B_{2X})(f)|
                \le C_N X^{-N}\|f\|_{C^l}.
\]
沿 \(X=2^j\) 求和得到极限分布和同阶误差，覆盖全部晚端实长。对其余 \(q\) 在同一 \(S=X\) 直接把 (16) 和它对普通表全部余类的平均比较，即得 (15)。系数支撑来自 (1)，主次项分别先除 \(S^2\)、再减主项后除 \(S\)。非负检验的最高次系数非负，正泛函在每个紧段由一只覆盖该段的非负光滑函数和上确界范数控制，故为局部有限测度。\(J=1\) 时 (6) 只需一次项，得到所称加强。取一只在固定小窗上等于一的非负光滑函数即得计数上端。

**压强上下界。** 令 \(t\) 大，\(X=2t/(3\theta)\)，取 \(q=1\)，则 \(t\in[m,2m]\)。(4) 在 \(u=M\) 的左端对普通表 \(s=X,2X\) 都满足
\[
             c\sqrt t\le e^{Mt}Q_s(t)\le Ct^p .                    \tag{17}
\]
下端用 (2) 的 \(\delta=1/t\)。上端由刚证的计数及 (1) 使小窗内每项至多二。小窗外用 (5) 从 \(v\) 延长，多付 \(e^{-(t-v)\delta_0}\)。两长度解 (4)，得
\[
        |a_t|\le Ct^{p-1}e^{-Mt},\qquad b_t\le Ct^{p-2}e^{-Mt}.
\]
单份 \(B(t)=a_t\)，一般 \(B(t)\le\sqrt{2b_t}\)，给 (3) 上端。下端将 (17) 直接换轴，
\[
 c\sqrt t\, e^{-Mt}
       \le\sum_{i\le J}(e^{-s d_i(t)}-1)+O(e^{-c_4 X})
       \le J(e^{s B(t)}-1)+O(e^{-c_4 X}).
\]
由 \(s B(t)\to0\)，\(\theta\) 已充分小，得 (3)。此处没有用有符号的 \(a_t\) 单独控制下端。

**首簇的两项是哪些分布的热变换。** 取 \(0\le\chi\le1\) 光滑紧支在 \(U\)，在 \(M\pm\delta_0\) 为一。对任意 \(N\ge1\) 有
\[
 \begin{split}
 e^{Mt}a_t&=\mathcal A\big(\chi(x)e^{-t(x-M)}\big)+O_N(t^{-N}),\\
 e^{Mt}b_t&=\mathcal B\big(\chi(x)e^{-t(x-M)}\big)+O_N(t^{-N}).
 \end{split}                                                        \tag{18}
\]
要在 (15) 用这只移动检验，需另核误差。固定大的 \(t\)，对全部二幂段 \(Y\ge X/2\) 在 (16) 用 \(q=1\)、第 4 节的 \(u_Y=M-C_6(\log Y/Y)^2\)。角变量上 \(w=u_Y-\log\cos\omega\)，\(\chi(w)e^{-t(w-M)}\) 的第 \(l\) 阶导一致上端为 \(C_l(1+t)^{l/2}\)。确实在支撑上 \(t(M-u_Y)=o(1)\)，指数至多 \(2 e^{-ct\omega^2}\)，取 \(|\omega|\le\pi\)。\(w'=O(|\omega|)\)，其余正阶导有界。每个一阶因子 \(t|\omega|\) 用高斯付到 \(O(\sqrt t)\)，每个至少二阶的因子只付 \(O(t)\)。余弦截断误差至多 \(C_l n^{1-l}(1+t)^{l/2}\)，系数范数仍为 \(O(3^n)\)，支撑上函数值有界。因此 \(n\asymp Y\gtrsim t\) 时仍能按任意负幂支付 (16) 的误差。沿这些段求和时 \(t\) 固定，所得极限是同一 \(\mathcal A,\mathcal B\)。在 \(s=X,2X\) 代入，(17) 外窗估计去掉 \(\chi\)，与 (4) 相减解系数，得 (18)。

特别 \(J=1\) 时，令 \(\mu\) 为 \(\chi\,\mathcal A\) 沿 \(x\mapsto x-M\) 推得的有限正测度。则
\[
 \begin{split}
 &e^{Mt} B(t)=\int_{[0,\infty)} e^{-t y}\,d\mu(y)+O_N(t^{-N}),\qquad
               \mu([0,\delta])\ge c\sqrt\delta\quad(0<\delta\le\delta_0),\\
 &B(t)=O(t^{-1/2}e^{-Mt})\quad\Longleftrightarrow\quad
              \mu([0,\delta])=O(\sqrt\delta)\quad(\delta\downarrow0).
 \end{split}                                                        \tag{19}
\]
测度下端在 (2) 固定小 \(\delta/2\)，取值域 \([0,1]\)、在 \(M\pm\delta/2\) 等于一、支于 \(M\pm\delta\) 的光滑检验，(15) 除 \(S\) 后取限。等价式一向用 \(t=1/\delta\)，另一向把测度分成 \([j/t,(j+1)/t]\) 上控求和。若 \(\mu([0,\delta])\sim A\sqrt\delta\)，则 \(B(t)\sim (\sqrt\pi/2)A\,t^{-1/2}e^{-Mt}\)，由 \(\int e^{-t y}d\mu=\int_0^\infty e^{-v}\mu([0,v/t])\,dv\) 支配收敛。此处没有假设极限测度有密度。

以上结论都在一张已得到 Mass (34)–(35) 的表上。没有控制起效长度与原峰 \(T\) 的关系，没有由真纵整数的个数推出其物理位置，也没有排除首簇多重、全零堆积或推出四维指定相质量隙。

## 6　真纵整数达到平方根个数的长度

这里用另一组阈值，得到不同真纵整数的加强。在 \(S=2^k\) 上按指数 \(k\) 计自然密度。对每个固定 \(a>0\)，存在下密度严格正的一组 \(k\)，使所有这些充分大的 \(S\) 都有
\[
 \boxed{\quad
  1\le q\le c_a\sqrt S\quad\Longrightarrow\quad
  \#\{i\in\mathcal I_{S,q,r}^\psi:|d_i^\psi(S)-M|\le a/S\}
                           \ge c'_a\sqrt S/q .
 \quad}                                                           \tag{23}
\]
常数和这组指数可依赖 \(a\)。因此普通表在该窗至少有 \(c''_a\sqrt S\) 个**不同**纵整数。若另有
\[
                   B(t)\le C t^{-1/2}e^{-Mt}\qquad(t\gg1),         \tag{24}
\]
则 (23) 对所有充分大的实长 \(S\) 成立，斜表仍按可用几何读。单份时可用 (19) 检验 (24)。

**先找计数增长受控的长度。** 选光滑偶函数 \(0\le f\le1\)，在正半轴非增，\(|y|\le a/2048\) 等于一，\(|y|\ge a/1024\) 等于零。令
\[
             f_s(x)=f(s(x-M)),\qquad W_s=\mathcal N_{s,1,0}^0(f_s).
\]
有 \(c_a\sqrt s\le W_s\le Cs^2\)，由 (2)、(15) 得到。对 \(Y\ge s/2\) 用 (15) 的普通表有
\[
 \mathcal N_{Y,1,0}^0(f_s)
     = Y\mathcal A(f_s)+Y^2\mathcal B(f_s)+O_N(Y^{-N}),             \tag{25}
\]
误差一致。确实在 (18) 的移动检验证明中，把指数改成 \(f(s(w-M))\) 即可，因支撑上 \(|\omega|\le C_a/\sqrt s\)，角上 \(l\) 阶导仍至多 \(C_l s^{l/2}\)。在 \([s/2,4s]\) 上左端非负，按 (7) 的仿射比较，\(Y=2s\) 的读数至多 \(C W_s\)。在 \(s,2s\) 解系数得
\[
 s|\mathcal A(f_s)|+s^2|\mathcal B(f_s)|\le C W_s,\qquad
 \mathcal N_{Y,1,0}^0(f_s)\le C(Y/s)^2 W_s\quad(Y\ge s).          \tag{26}
\]
特别 \(W_{2s}\le C W_s\)，因为 \(f_{2s}\le f_s\)。

从固定大 \(k_0\) 起，在 \(h_k=k+\log_2 W_{2^k}\) 达到前缀最大值时选入 \(k\)。因 \(h_k\ge3k/2-O(1)\) 且 \(h_{k+1}-h_k\le C\)，前缀最大值要增长到此高度，需要至少 \(c k\) 个选入点。因此下密度严格正。在这些 \(S=2^k\) 上
\[
       W_{S/2^j}\le 2^j W_S\qquad(0\le j\le k-k_0).                \tag{27}
\]
若有 (24)，则实际 \(W_s\le C_a\sqrt s\)。取 (17) 的 \(t=3\theta s/2\)，换轴得
\(e^{Mt}Q_s(t)\le e^{Mt} J(e^{sB(t)}-1)+o(1)\le C\sqrt s\)，而 \(W_s\le C_a e^{Mt}Q_s(t)\)。于是任意大实长 \(S\) 和 \(S/2^j\ge2^{k_0}\) 都满足 (27)，只多一个固定系数。

**普通表的角计数。** 固定满足 (27) 的 \(S\)，用第 4 节的 \(u,\omega_i\)，取 \(\rho=\sqrt{a/S}/2\)。若 \(f_S(d_i(S))>0\)，则 \(\omega_i\le\rho/4\) 于晚端，因为 \(-\log\cos\omega\ge\omega^2/2\) 且 \(M-u=o(1/S)\)。反之 \(\omega_i\le\rho\) 蕴含 \(|d_i^\psi(S)-M|\le a/S\)，后句对斜表也成立。存在充分小的固定 \(h_0>0\)，对 \(\rho\le v\le 8h_0\)，普通全尾满足
\[
     \#\{i>J:\omega_i\le v\}\le C(v/\rho)^6 W_S.                   \tag{28}
\]
确实此处 \(|d_i(S)-M|\le2v^2\)，选使 \(2(S/2^j)v^2\le a/2048\) 的最小非负整数 \(j\)，则 \(2^j\le C(v/\rho)^2\)。先缩小 \(h_0\) 保证 \(s=S/2^j\ge2^{k_0}\)，再按 (26)–(27) 用 \(\mathcal N_{S,1,0}^0(f_s)\le C2^{3j}W_S\) 覆盖即可。

**投影时只付多项式尾。** 对所求 \(q\)，取 \(m,n\) 如第 4 节，\(n\rho\gtrsim_a\sqrt S/q\)，可令下端为任意充分大的固定数。改用归一核 \(K\propto |D_{\lfloor n/6\rfloor}^*|^{12}\)，次数至多 \(n\)，按 (10) 的证明有
\(\int_{|h|\ge v}K(h)\,dh/(2\pi)\le C(nv)^{-11}\)。
写 \(P_v(\cos\omega)=(K*\mathbf{1}_{[-v,v]})(\omega)\)，令
\[
 U(v)=\sum_{i>J,\,\psi=0} z_i^mP_v(z_i),\qquad
 U_{q,r}^\psi(v)=\sum_{\mathcal I_{S,q,r}^\psi} z_i^mP_v(z_i).
\]
此处不加 \(R_n\)。由 (6) 与普通表各余类平均，\(q U_{q,r}^\psi(v)=U(v)+O(e^{-cm})\)。在 \(\omega_i\le\rho/4\) 时 \(P_{\rho/2}(z_i)\ge1/2\)，\(z_i^m\ge c_a\)，因为 \(m\le S\)。故
\[
 U(\rho/2)\ge c_a W_S,\qquad
 U(2v)\le C(v/\rho)^6 W_S\quad(\rho\le v\le2h_0).                \tag{29}
\]
第二式在 \(\omega_i\le4v\) 用 (28)。余部按角 \(2^jv<\omega_i\le2^{j+1}v\)，\(j\ge2\) 分段，到下端超过 \(4h_0\) 为止。每段按 (28) 再乘 \(C(n2^jv)^{-11}\)，可求和。\(\omega_i>4h_0\) 的总权为 \(O(S^C e^{-cm})\)，由 (5) 从 \(\lceil C_2\log S\rceil\) 延至 \(m\gtrsim\sqrt S\)，所有空间都适用。

对任一投影表，因 \(P_{2v}(z_i)\ge1/2\) 于 \(\omega_i\le v\)，(29) 给
\[
        \sum_{\mathcal I_{S,q,r}^\psi,\,\omega_i\le v}z_i^m
                        \le C(v/\rho)^6 W_S/q\quad(\rho\le v\le2h_0).
\]
再分段 \(2^j\rho<\omega_i\le2^{j+1}\rho\)，\(j\ge0\)，下端不超过 \(h_0\)，估计 \(U_{q,r}^\psi(\rho/2)\) 的窗外部分。各段另乘 \(C(n2^j\rho)^{-11}\)，故总计至多 \(C(n\rho)^{-11}W_S/q+O(S^C e^{-cm})\)，最后的固定角余尾直接延长。选 \(c_a\) 充分小使该量不到 (29) 给出的投影下端一半，得窗内至少 \(c W_S/q\) 份。由 \(W_S\gtrsim_a\sqrt S\) 即得 (23)。

(23) 在未加 (24) 时只保证一组二幂长度。计数下端不能把任意固定 \(k\) 指定成低根，也不提供这些整数在物理动量空间中的上界。

## 7　复算范围

在本目录运行 `python3 -IB masscheck.py`，仅用 Python 标准库。共 11,337 组有限检查。热矩与阻尼 471 组，端点多项式 440 组，平滑核尺度和导数下端 1,792 组，二幂记录选取 4,275 组，分母及换基 1,640 组，两支多项式 1,800 组，任意偶数阶构造在 \(N=2,\ldots,14\) 的有理符号检查 546 组。以上用整数或有理数。对照渐近量 148 组、热谱换轴及纵缝 225 组用浮点数，后者对数迹的最大实测差约为 \(5.11\times10^{-15}\)。这些测试不验证无穷取限、原史前件或连续估计。
