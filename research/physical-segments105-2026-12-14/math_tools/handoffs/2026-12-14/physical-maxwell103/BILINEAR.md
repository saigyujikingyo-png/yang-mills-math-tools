# 两次分部积分降低乘积误差

本页的 \(B_p^v=\langle F_{p^-}v,\xi_p\rangle\)，
\(\xi_p=\epsilon^{-1}\pi U_p\)，\(F\) 取 [FRAME](FRAME.md) 的四维盒标架。
\(d\) 为自由格点的余边界，\(d^*\) 为计数内积的伴随。
\(D_f\) 对每条正边以李向量 \(f_e\) 左乘。对原 Wilson 概率记带权散度为 \(D_f^*1\)，
即 \(E gD_f^*1=E D_f g\)。所有分部积分在有限原格完成。

## 1　单个面用局部得分替代

在无限整数格上令 \(G=G_4\)，正 Laplace 是 \(\Delta=dd^*+d^*d\)，逐坐标作用。
取 \(g_s(u)=\chi(u/s)G(u)\)，\(\chi\) 光滑，半径 \(1/2\) 内一、半径一外零。
\(s\ge8\)，\(s\le C_* R\)。记 \(r_s=\delta_0-\Delta g_s\)，由
[STATIC §1](STATIC.md)
\[
 \|\nabla^j r_s\|_\infty\le C_j s^{-4-j},\quad
 \|\nabla^j r_s\|_1\le C_j s^{-j},\quad
 |\nabla^j g_s(u)|\le C_j(1+|u|)^{-2-j}.                          \tag{27}
\]
本式的 \(\nabla\) 为格点差分。实际支撑向外多固定格数。
给面 \(p\) 取根 \(x=p^-\)，令
\[
 \alpha^p=d^*(g_s*\delta_p),\quad b^p=d(g_s*\delta_p),\quad
 Y_{p,a}^{s}=D_{\epsilon \alpha^p F^{x,s}E_a}^*1 .
\]
标架取在受动边起点。因 [FRAME (23)](FRAME.md)，得分没有 Haar 散度余项。
写 \(Y_p^s\) 为全部颜色表。下文先证明粗界，再把它代回一次，得到
\[
 \begin{split}
 \|\xi_p-Y_p^s\|_q&\le C_q(s^{-2}+\epsilon s),\qquad 2\le q<\infty,\\
 \|\xi_p-Y_p^s\|_2&\le C(s^{-2}+\epsilon\log(2s)).                 \tag{28}
 \end{split}
\]
因而对任意 \(\delta>0\)，存在固定 \(q>2\)，使
\[
                  \|\xi_p-Y_p^s\|_q
                      \le C_\delta(s^{-2}+\epsilon s^\delta).      \tag{29}
\]
这里 \(R\le C_*\beta^{1/3}\)。不声称得分等于独立高斯。

**两个局部恒等式。** 给实一形式 \(\alpha\)，取
\(Y=D_{\epsilon \alpha Fv}^*1\)。局部标架或大盒标架均可。
分部积分只微分原作用，沿面把受动边的速度送回面起点，得到
\[
 Y-\langle d\alpha,B^v\rangle
       =\epsilon\sum_{p,e\subset p}\pm\alpha_e\langle A_{p,e},\xi_p\rangle .
                                                                    \tag{30}
\]
\(A_{p,e}\) 恰为 [FRAME §3](FRAME.md) 第一类，来自面前缀搬运
\(F_{e^-}v\) 与 \(F_{p^-}v\) 的差除以 \(\epsilon\)。
用原作用的实迹微分，\(\pi U_p\) 已经是精确的左导数坐标。

对每个单位三胞 \(c\)，同样有
\[
 (dB^v)_c
  =\epsilon\sum_{p\subset c}\langle A_{c,p},\xi_p\rangle
                                  +O_{L^q}(\epsilon^2).            \tag{31}
\]
这里及以下允许每一位置有界个第一类项，\(q<\infty\) 固定。
证明把三胞六面的带向积按 Bianchi 次序搬到一个角。可以将五张面铺成
与第六张面同边界的盘，逐张拼入，共边逆走相消，给出所需的短路共轭。
把积恒一投影到李代数，以 \(\epsilon\) 相除。
一次项正是六个带符号面，换成各自的标架产生 (30) 所述的差。
二次项用
\[
        \pi(AB)=[A,B]/2\qquad (A,B\in\mathfrak g)
\]
及 \(|U-I-\pi U|\le C|U-I|^2\)。
把一个括号输入移到测试向量上，成为 [FRAME §3](FRAME.md) 第二种第一类。
其余项由单面高矩给 \(O_{L^q}(\epsilon^2)\)。这里没有丢掉非交换二次项。

现在用
\[
 \delta_p=d\alpha^p+d^* b^p + r_s*\delta_p .                       \tag{32}
\]
对根取在 \(p^-\) 的局部标架配对，左侧是 \(\langle E_a,\xi_p\rangle\)。
两项 (30)–(31) 逐项取绝对值，系数一范数 \(O(s)\)，
\(L^q\) 费用至多 \(C_q\epsilon s\)。
最后一项用 [FOREST (5)](FOREST.md)、\(\|r_s\|_2\le Cs^{-2}\)
和 \(\|r_s\|_1\le C\)，费用至多 \(C_q(s^{-2}+\epsilon\sqrt s)\)。
从该页指定的坐标路改成局部标架，各面用 (22) 和 Hölder 至多
\(C_q\epsilon s\)，系数一范数有界。这证明 (28) 第一行。

## 2　随场测试的散度

以下 \(\|c\|_j\) 为确定面系数的 \(\ell^j\) 范数。
选择 \(1/p_0+1/q=1/2\)，\(p_0,q>2\)，写
\(\delta_q(s)=\sup_p\|\xi_p-Y_p^s\|_q\)。
对 [FRAME (25)](FRAME.md) 第一类，证明
\[
 \left\|\sum_p c_p\langle A_p,\xi_p\rangle\right\|_2
 \le C\sqrt{s}\,\|c\|_2+
     C_{p_0}\{\delta_q(s)+\epsilon\log(2H)\}\|c\|_1.                \tag{33}
\]
对 [FRAME (26)](FRAME.md) 第二类，令
\(k_s(u)=(1+|u|)^{-3}1_{|u|\le2s+4}\)，绝对值表按起点合并，则
\[
 \left\|\sum_p c_p\langle A_p,\xi_p\rangle\right\|_2
 \le C\sqrt H\,\|k_s*|c|\|_2+
 C_{p_0}\{H^{1-\theta_{p_0}}\delta_q(s)
                 +\epsilon\sqrt H\log(2H)\}\|c\|_1.                \tag{34}
\]
原点不必相同，所有测试都可读同一个场。每个起点的面取向和重复项数有界。

确实把 \(\xi_p\) 换成 \(Y_p^s\)，误差用 Hölder。求乘积的带权散度，有
\[
 \sum_p c_p\langle A_p,Y_p^s\rangle
       =D_V^*1+\sum_p c_p\mathcal T_{p^-}A_p,\quad
 V_e=\epsilon\sum_p c_p\alpha^p_e F^{p^-,s}_{e^-} A_p .
\]
收缩导数在 (25)–(26) 已估。以下只需散度二矩。
由 [第 102 轮散度恒等式](../physical-stiff102/WORK.md) 的原场版，
在积群的双不变度量上有
\[
 E(D_V^*1)^2=E\{\operatorname{tr}((\nabla^{\rm LC} V)^2)
     +\operatorname{Ric}(V,V)+\beta\operatorname{Hess} S[V,V]\},  \tag{35}
\]
\(S=\sum_p(1-\Phi(U_p))\)，\(\nabla^{\rm LC}\) 为 Levi-Civita 导数。
这是对 \(-\operatorname{div}V+\beta V S\) 分部一次，交换协变导数再分部。
用左乘坐标的普通导数上控时多 \(C\sum |V|^2\) 即可。

第二类中 \(\operatorname{Hess} S\le CI\)，
\(\epsilon^{-1}\|V\|_{L^2(\ell^2)}\le C\sqrt H\|k_s*|c|\|_2\)。
微分标架的 HS 范数至多 \(C\sqrt s\)，微分 \(A_p\) 用 (26)，
故 \(\|\nabla V\|_{L^2(\ell^2)}\) 也由同一右侧控制。
用到了 \(\epsilon\sqrt s\le C\)。这证明 (34)。

**第一类的梯度节省。** 写 \(f=V/\epsilon\)。
在一张面上把四个左乘方向连取向送到该面起点为 \(u_i\)，有
\[
 \operatorname{Hess} S_p[f,f]
     \le \left|\sum u_i\right|^2+C|U_p-I|\sum|u_i|^2 .
\]
沿固定速度的乘积群测地线求二导，二次项是和的平方与有序括号。
括号在单位元实迹为零，得此上端。一次旋度中，
\(\alpha^p\) 的格点一次差由 \(C(1+|e^--p^-|)^{-4}\) 在截断支撑上控制。
标架的邻差在各固定 \(L^q\) 为 \(O(\epsilon)\)，乘 \(A_p\) 仍然成立。
由 Young 卷积，全部面上的 \(\sum u_i\) 的 \(L^2(\ell^2)\) 范数至多
\(C(\log(2s)+\epsilon s)\|c\|_2\)。
二导上端第二项求和取期望至多 \(C\epsilon s^2\|c\|_2^2\)，
这里用 \(\|f_e\|_4\le C(k_s*|c|)(e^-)\)。
合计至多 \(Cs\|c\|_2^2\)，因为 \(\epsilon s\le C\)。

微分 \(V\) 时，打在局部标架和 (25) 的 \(N_x\) 上合计的
\(L^2(\ell^2)\) 范数至多 \(C\epsilon(\sqrt s+\sqrt H)s\|c\|_2\)，
不超过 \(C\sqrt s\|c\|_2\)。固定尺度 \(r\) 的 \(L_{x,r}\) 贡献另算。
平方后两个起点 \(x,y\) 必须相距 \(\le Cr\)，因为它们被求导的边号要相同。
每对用 Cauchy 付 \(C/r\)，而
\[
 \sum_e |\alpha_e^p \alpha_e^{p'}|
 \le C(1+|x-y|)^{-2}1_{|x-y|\le Cs},\qquad x=p^-,\quad y=(p')^- .
\]
在两端半距以内分别求和，外部按二进壳求和即得。
限制到 \(Cr\) 后，对 \(y\) 的和至多 \(C\min(r,s)^2\)。
因此该层在开平方后至多 \(C r^{-1/2}\min(r,s)\|c\|_2\)。
逐二幂层相加得 \(C\sqrt s\|c\|_2\)。
(35) 中其余零阶费用更小，证明 (33)。

## 3　代回单面

在 (32) 中用局部标架，即此时 \(H\asymp s\)。
(30)–(31) 的系数分成以 \(p\) 为心的二进壳 \(r\lesssim s\)，
每壳 \(\|c\|_1\le Cr,\ \|c\|_2\le C/r\)。
把 (33) 中的替代半径改取 \(s'=\max(8,\lceil\sqrt r\rceil)\)，
\(p_0=q=4\)，只用 (28) 第一行。每壳在乘回 \(\epsilon\) 以前费用至多
\[
 C\{ r^{-3/4}+1+\epsilon r^{3/2}+\epsilon r\log(2s)\}\le C.
\]
(31) 自带的二阶余量合计至多 \(C\epsilon^2 s\)。

最后的 \(r_s*\delta_p\) 用 [SHARP (47)](SHARP.md) 的单面版本，
得 \(C(s^{-2}+\epsilon)\)。该式只依赖本页 (28) 第一行和 (34)。
从其坐标路换回本页标架，换路差是 \(\epsilon\) 乘 (34) 的第二类，
其中 \(U=I\)，\(\|c\|_1\le C,\ \|c\|_2\le Cs^{-2}\)。
同样取 \(s'\asymp\sqrt s\)，并用 \(\|k_{s'}\|_1\le Cs'\)，
\(H^{1-\theta_{p_0}}\le CH\)，费用在乘 \(\epsilon\) 前至多
\(C(s^{-1/2}+1+\epsilon s^{3/2}+\epsilon\sqrt s\log(2s))\)。
这证明 (28) 第二行。两行插值给 (29)。
改进只代入一次，未假设任何跨格混合速度。

