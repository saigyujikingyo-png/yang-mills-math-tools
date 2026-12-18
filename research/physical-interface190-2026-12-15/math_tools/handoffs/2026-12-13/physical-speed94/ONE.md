# 一张真正的原圆，一次公平换序

不用短圆、加长圆、热力学积分或任何条件似然比的上确界。
下文的**读数**是同一 \(R\) 圆的三片联合概率与一个公平位。
证明中仍用原转移的正实谱幂求导，并用稍短热时的存在性上端控制导数。
不要求分数步上的条目为正。本页给 [FORCE (73)](FORCE.md) 的一个加强和另证。

## 1　读数

给定 \(0<l<l+\delta<R\)，其中 \(\delta\) 和 \(l\) 为正格长。
先抽真圆上的 \((X_0,X_l,X_{l+\delta})\)，独立投公平位 \(J=\pm1\)，
为负就交换后两张**整片**。记交换后的三元组为 \(Y\)。
相应的原律和交换律为 \(\omega_l,\omega_l^\top\)。
\[
 T(l,\delta)=E\left|E[J\mid Y]\right|^2
   ={1\over2}\int{(\omega_l-\omega_l^\top)^2\over\omega_l+\omega_l^\top}
   \in[0,1].
\]
在 \(s>0,\ D>0,\ s+D\le R/2\) 上沿等步长 \(\delta\) 走
\(n\) 次，\(H=n\delta\to D\)，记
\[
       \mathcal T_R(s,H;\delta)=\sum_{j=0}^{n-1}T(s+j\delta,\delta).
                                                                    \tag{84}
\]
\(D\) 在下文是固定物理长度，和带读数不同。步长可以取 \(a,2a\) 或随细化趋零
的任意正整数倍格长。不用把这 \(n\) 个试验假设成相互独立。

**格上导数。** 固定两条完整可分辨的带，两个空弧为 \(b,d\)，
\(b,d\ge s+H\)。给定任意实带读数 \(U\)，增大 \(b\)、等量缩短 \(d\)，
在实际格时处以谱幂求导，记 \(\partial_b E_R U\)。
在每固定物理盒的稍短热迹上端下，
\[
 \boxed{
  |\partial_b E_R U|^2\le
  {1+\mathbf1_{\{d<R/2\}}\over H^2}\,
           \mathcal T_R(s,H;\delta)\ \mathrm{Var}_R(U)
             +o_R(1)\|U\|_\infty^2.}                               \tag{85}
\]
可先交换两空弧使 \(b\le d\)。下文严格要求 \(s\) 与零有固定距离，
\(H\) 与零有固定距离，且 \(s+H\le R/2\)。不足一步即停止。
误差在 \(U\)、带宽及满足上述要求的空弧上一致。导数是证明工具；
(84) 没有要求做非整步的试验。下标 \(R\) 的误差均指固定盒使 \(\delta\to0\)。

## 2　只在前面一处截断

沿用 \(K_u=e^{-u\mathsf H}\) 的首根归一，\(Z=\operatorname{Tr}K_R\)，
\(V=\operatorname{Tr}(\mathsf H^2 K_R)/Z\)。
取较早的格长 \(r\)，如 \(s/2\) 向下对齐；\(r,s-r\) 与零相隔固定宽度。
在 \(r\) 的固定邻域取共同包络
\[
       |K_v|+|K'_v|+|K''_v|\le G,\quad \|G\|_{\rm HS}\le C_R .
\]
这里 \(\|\cdot\|_{\rm HS}\) 对核表示两片 Haar 测度下的二范数。
直接用各导数在一端的绝对值加下一导数绝对值的时间积分；
各阶 Hilbert–Schmidt 范数由固定正热时迹上端控制。
沿使核下降的时间方向用格上非负性作 Taylor，即
\[
       |K'_r|\le C_R(\sqrt{K_rG}+aG).                              \tag{86}
\]
证明见 [FISHER (F8)–(F9)](../../2026-12-12/innovations62/FISHER.md)。
当 \(G=0\) 时按零计。

以 \([x]_M=\max(-M,\min(x,M))\) 记截断。
存在**一把** \(M\to\infty,\ M\sqrt\delta\to0\)，使
\[
 H_r^0=K_r[K'_r/K_r]_M,\qquad
 e=\|H_r^0-K'_r\|_{\rm HS},\qquad M e=o_R(1).                       \tag{87}
\]
这里 \(H_r^0\) 是核，符号上与总区间长度 \(H\) 区分。
为证 (87)，在 \(G>0\) 处写 \(u=K_r/G\in[0,1]\)。
对每个二幂 \(1\le m\le\delta^{-1/4}\)，
\[
 {m\over G}|K'_r-K_r[K'_r/K_r]_m|
     \le m(C_R\sqrt u-mu)_++C_R ma.
\]
首项按 \(m\) 的平方和有界，因为仅 \(m\sqrt u<C_R\) 时非零，
第二项的平方和为 \(O_R(a^2/\sqrt\delta)\)。乘回 \(G^2\) 积掉两片后，
在 \([\delta^{-1/8},\delta^{-1/4}]\) 的二幂内选最小误差乘积。
这给 \(Me=O_R(|\log\delta|^{-1/2})\)。没有把直接除 \(K_r\)
所得的二次量当作先验有界。

对所有格时 \(l\ge s\) 置
\[
 H_l^0=H_r^0 K_{l-r},\quad f_l=H_l^0/K_l,\quad
 p_l=K_l K_{R-l}/Z,\quad A_l=E_{p_l} f_l^2 .
\]
第一处乘法为核复合，\(p_l\) 的乘法和 \(f_l\) 的除法为逐点。
于是 \(|f_l|\le M,\ \|H_l^0-K_l'\|_{\rm HS}\le e\)。
将 \(z=X_0,y=X_l,y'=X_{l+\delta}\)，则
\[
 E_{\omega_l}[f_l(z,y)\mid z,y']= f_{l+\delta}(z,y'),
 \qquad
 E_{\omega_l}|f_l(z,y)-f_{l+\delta}(z,y')|^2=A_l-A_{l+\delta}.       \tag{88}
\]
这是将真实桥中的 \(K_l\) 约去后得到的精确投影，不因截断而破坏。
\(H_l^0\) 一般不再对称。使用时须从实际所选的方向传播。

## 3　把换序位与截断导数配对

对于 \(s\le l<l+\delta\le s+H\) 有
\[
 \begin{split}
 \|f_l-f_{l+\delta}\|_{L^2(p_{l+\delta})}&\le C_R M\delta,\\
 \delta^{-1}\int f_l(p_{l+\delta}-p_l)
                  &= A_l-V+O_R(Me+M\delta+e).
 \end{split}                                                       \tag{89}
\]
第一式在相同的 \((z,y')\) 处比较。具体地，对两个正格核
\(K_l\pm H_l^0/M=(K_r\pm H_r^0/M)K_{l-r}\)
分别用 (86) 的证明。前一因子的 HS 范数一致有界。
对后者取谱导数，\(l-r\) 有固定余量。
若用对应的共同包络 \(G_1\)，则任一个正格核 \(B_l\) 都有
\[
 |\sqrt{B_{l+\delta}}-\sqrt{B_l}|^2\le C_R\delta^2 G_1.
\]
这由 \(|B_{l+\delta}-B_l|\le C_R(\delta\sqrt{B_lG_1}+\delta^2G_1)\)
分 \(B_l\le\delta^2 G_1\) 与否两种情形得出。
两个平方根组成向量，除以自身长度后的坐标平方作差就是 \(f_l/M\)。
用 \(|v'|\,|v'/|v'|-v/|v||\le2|v'-v|\)，乘余臂核积分，证明第一式。

第二式先用 \(p_l'\) 替换差商，误差 \(O_R(M\delta)\)。
在正项 \(\int f_l K_l' K_{R-l}/Z\) 以 \(H_l^0\) 替换 \(K_l'\)
给 \(A_l\)，代价 \(O_R(Me)\)。负项 \(-\int H_l^0 K_{R-l}'/Z\)
以 \(K_l'\) 换回，得 \(-V+O_R(e)\)。这些误差是按共同 \(Z\) 计的。

令 \(\Delta=f_l(z,y')-f_l(z,y)\)，在后两片交换时反号。由 (88)–(89)
\[
 \begin{split}
 |\int f_l(p_{l+\delta}-p_l)|
 &= |E[J\Delta(Y)]|\\
 &\le\sqrt{T(l,\delta)}
      \big(\sqrt{A_l-A_{l+\delta}}+C_R M\delta\big).                \tag{90}
 \end{split}
\]
取 \(u_l=A_l-V-C_R(Me+M\delta+e)\)，常数取得足够大。
若 \(u_{s+H}>0\)，将 (90) 除以 \(u_l\) 沿步累加，用
\((u_l-u_{l+\delta})/u_l^2\le1/u_{l+\delta}-1/u_l\)，得
\[
 H\le\sqrt{\mathcal T_R}\left[u_{s+H}^{-1/2}+
                     {C_R M\sqrt{\delta H}\over u_{s+H}}\right].
\]
乘 \(u_{s+H}\) 并用 \(2\sqrt{xy}\le x+y\)，在 \(\mathcal T_R\)
有界时即得
\[
                    A_{s+H}-V\le\mathcal T_R/H^2+o_R(1).           \tag{91}
\]
为使加性误差不受大 \(\mathcal T_R\) 影响，可直接用统一的
\(A_{s+H}\le A_r\le C_R\)。在 \(K_r\ge a^2G\) 时，(86) 给
\((H_r^0)^2/K_r\le C_R G\)。另一部分由截断给
\((H_r^0)^2/K_r\le M^2 a^2G\)。乘余臂核积分得到所需上端。
当 \(\mathcal T_R\ge H^2 A_r\) 时 (91) 已经成立。

## 4　另一个方向的控制

交换位的平方不超过交换平方根距离
\(\int(\sqrt{\omega_l}-\sqrt{\omega_l^\top})^2\)。
若 \(\delta=2a\)，直接用 [STEPS (80)](STEPS.md) 累加，
则 \(\mathcal T_R\le2G_R(s)\)。要把系数收紧并覆盖奇数步，
可用 [ARC §3](../../2026-12-12/arc-pressure62/ARC.md)
对同一真圆的 \(\delta\) 格逐段作截断，等价于在子格取步长 \(\delta\)。
该证明只用对每个 \(l\) 的实格正性、\(\delta\) 处正转移、\(l+\delta\) 处正核，
以及稍短热时导数包络。\(R\) 不必是 \(\delta\) 的倍数。
在 \(l\in[s,s+H]\) 或补臂的 \(\delta\) 邻域，谱幂有共同正时下限。
故该截断的总误差为 \(O_R(\delta(1+|\log\delta|))\)，并有
\[
            \mathcal T_R\le
              [G_R(s)-G_R(s+H)]/2+o_R(1).                         \tag{92}
\]
若始终取 \(\delta=2a\)，只用 (80) 已能给 (91) 需要的有界性。
(92) 的较好系数需单独应用截断。

## 5　同一真实分母消去两端的共同项

在两道空弧上取 \(f_b,f_d\)。导数读数各用上述从第一端传播的方向。
\(E_R(f_b f_d)=V+O_R(e)\)，因为两个弧权约掉后可换回
\(K_b',K_d'\)，中间只留两条带的普通传播核。
每个差的绝对值由 HS Cauchy 控制，两条带内部的转移范数至多一。
同理将 \(\partial_b E_R U\) 中的核导数换成 \(H^0\)，误差
\(O_R(e)\|U\|_\infty\)。
固定总长的导数对常数为零，可先减均值。因此
\[
 |\partial_b E_R U|
 \le\sqrt{\mathrm{Var}_R(U)}\sqrt{A_b+A_d-2V+O_R(e)}
           +O_R(e)\|U\|_\infty .
\]
(88) 给 \(A_b,A_d\le A_{s+H}\)，按 (91) 计。
当 \(d\ge R/2\) 时还可用
\(A_d\le A_{R/2}=\|H^0_{R/2}\|_{\rm HS}^2/Z=V+O_R(e)\)。
这证明 (85)。全过程中只有一张原圆的概率律。

## 6　低窗留下的必要信号

若有一个原支撑相在 \((0,g)\) 有正谱，沿与 [FORCE (73)](FORCE.md)
相同的提取对每个充分大的 \(R\)，在各自的所有充分细格上有
\[
 \boxed{\quad
   \mathcal T_R(s,H;\delta)\ge c_g R^3 e^{-2gs},
       \qquad 3\le s\le R/2-C_g,\quad s\in\mathbb Z .\quad}         \tag{93}
\]
这里 \(H=\delta\lfloor1/\delta\rfloor\)，\(\delta\to0\)，
例如 \(a,2a\) 或一个趋零的物理步向上格对齐。常数 \(C_g\) 如 (83)
可加大。对每个 \(R\) 先细化，不把固定盒误差当作任意盒上的统一误差。

在 [WINDOW §2–4](../../2026-12-12/physical-audit84/WINDOW.md)
取真实 \(Q_x\)，同一指数窗有
\[
    -Q'_x+Q'_{x+1}=\int\omega(1-e^{-\omega})e^{-x\omega}d\eta(\omega)
                   \ge c e^{-g_1x},\quad 0<g_1<g .
\]
只用 \(x=s+1,s+2\) 两个布局之一即可。
\(s\le K\log R\) 用 [DOUBLE (D6)–(D7)](../../2026-12-12/innovations62/DOUBLE.md)
的两个负带副本，初始方差 \(O(R^3(1+s)^3)\)，导数为所选导数乘
\(M=(R/2)^3\)。两副本都在负带内，故导数为零。
更大 \(s\) 只用一对有界词，远弧满足 \(d\ge s+H\) 即可。
按 (83) 取 \(2(g-g_1)K>3\)。在每固定盒，各布局有限且信号有共同正下端，
因此 (85) 的幅度误差可以在该盒上吸收。这给 (93)。

(93) 的物理用途是可以直接上控一串**有界**的后验平方。
(92) 是另一方向，不能单凭 \(\mathcal T_R\) 小就把 \(G_R\) 判小。
对一张粗报告测出的条件均值平方只能下控完整 \(T(l,\delta)\)。
没有额外相对余量时，不可用这种粗读数排除正谱。
