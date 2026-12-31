# 在最低根处缩放计数阈值

2026-12-31。沿 [Omni](Omni.md)、[Difference](Difference.md) 的同一四维原史、峰列、横行和热时。在本页 \(s\) 是辅助热幂，\(H=\log Y\)，\(W=Y\sqrt H\)。计重和不同整数分别给出。只需 \(d_L\le A H\)，其中 \(A>1\) 任意固定。

## 1　结果

存在常数 \(c,C>0\) 只依固定前件和 \(A\)，一致于上述所有横行、所有
\[
             C H^3/Y^2\le \delta\le 1/H
\]
有
\[
 \boxed{\begin{split}
 \#\{i\in I_L: d_i-d_L\le\delta\}&\ \ge c\,Y\sqrt{H\delta},\\
 \#\{k_i:i\in I_L,\ d_i-d_L\le\delta\}&\ \ge c\,Y\sqrt{\delta/H}.
 \end{split}}                                                       \tag{E8}
\]
常数 \(C\) 可能很大。特别地，窗宽 \(1/Y\) 内计重至少 \(c\sqrt{YH}\)，至少 \(c\sqrt{Y/H}\) 个纵整数。下端窗宽 \(C H^3/Y^2\) 时计重至少 \(c' H^2\)，至少 \(c'H\) 个纵整数。每个指定模数的每个可用余类都至少 \(cH\) 份。

在 \(H\le v\le Y^2/(C H^3)\) 取 \(\delta=1/v\)，立即有
\[
           G_L(v)\ge c e^{-1}\,(W/\sqrt v)\,P_L^v .                \tag{E9}
\]
配合 Omni (1)，从 \(v=1\) 到此上端均成立。即使 \(v\) 大于 \(Y\)，也不需要把热时 \(v\) 本身放进余类矩菜单。结合 [Omni (4)](Omni.md)，若一张双横缝表第 \(K+1\) 份或非平凡角色中有根位于 \(d\le A H\)，则**普通表**在能量 \(d+O_A(H/Y)\) 以下至少有 \(c_A\sqrt Y\,H\) 份同一横行的非平凡根，且其纵整数至少有 \(c_A\sqrt Y\) 个。确实在 (4) 先用 \(A+1\)，再以含 \(d_*\) 的横行用 \(\delta=H/Y\)。不主张这些根在给定斜表内。

## 2　统一的矩菜单

取 \(s=\sqrt{H/\delta}\in[H,Y/(\sqrt C H)]\)，置 \(a=s\delta=H/s\in(0,1]\)。仍取
\[
 n=2\lfloor C_*sH/2\rfloor,\qquad
 \xi_i=e^{-s(d_i-d_L)},\qquad
              c_*\!H\le \sqrt{na}\le \sqrt{C_*}H
\]
其中 \(c_*=\sqrt{C_*/2}\)。按下节先定 \(C_*\)，再取 \(E>2A+C_*\log3+30\)，再取 \(D,R=D!\)，最后放大 \(C\)。用 [Difference 第 3 节](Difference.md) 的同一 \(\mathcal Q\)，\(Q=Y/(D^2s)\ge C_D H\)。在各模按 Omni 约定略去不可用余类。全部表有 (7)，有一张含 \(\xi=1\)，且对任意表 \(\mathcal E\)
\[
               \sum_\mathcal E \xi_i\le C'Y^A .                   \tag{E10}
\]
因 \(s\ge1\)，逐份 \(\xi_i\le p_i/P_L\)，再用 \(\sum_L G_L(1)=O(1)\)。此处的 \(C'\) 与 \(s,C_*\) 无关。

用在一附近的阈值 \(b\in[1/8,1/4]\)。写
\[
 N_\mathcal E(b)=\#\{i\in\mathcal E:\xi_i\ge e^{-ab}\},
 \quad f_b(\theta)=
 \frac{\mathbf1_{\{\cos^n\theta\ge e^{-ab}\}}}{\cos^n\theta}.
\]
分母为零时置零。下文也用 \(b=3/4\)。统一有 \(0\le f_b\le e\)。

## 3　只在顶点附近计算导数

令 \(\theta_i=\arccos(\xi_i^{1/n})\in[0,\pi/2]\)，\(R_0=\sqrt{a/n}\)，\(\zeta=1/128\)。在 \(|z|\le\zeta R_0\) 上，若 \(r(\theta_i)\) 或 \(r(\theta_i-z)\) 至多 \(1\)，其中
\(r(\theta)=-(n/a)\log|\cos\theta|\)，则
\[
        |r(\theta_i)-r(\theta_i-z)|\le 4|z|/R_0.                  \tag{E11}
\]
这是因为 \(-\log\cos t\ge t^2/2\) 于 \(|t|<\pi/2\)，两点及线段都在 \(|t|\le(\sqrt2+\zeta)R_0\)，晚层上 \(|\tan t|\le2|t|\)。另一半周不相交。因 \(r\mapsto e^{ar}\mathbf1_{r\le b}\) 在 \(b\in[1/8,1/4]\) 的一范数下具有一致 Lipschitz 常数，差的阈值积分至多 \(C_1|z|/R_0\)。若 \(r(\theta_i)>1/2\)，主段的两项在这一阈值段均为零。这里使用了端点处的一阶导数为零。

取 Omni (8) 的卷积核，将其 \(d\) 改成 \(d=\lceil 8\pi/(\zeta R_0)\rceil\)，仍取 \(m=\lfloor n/8\rfloor,\ l=\lfloor n/(4d)\rfloor\)。有 \(d/n=O((na)^{-1/2})=o(1)\)，\(l\gg\sqrt{na}\)，故次数至多 \(n\)。归一因子 \(c_n\asymp1/n\)，因为 \(l(d/n)^2=O(d/n)\)，在 \(|z|\le1/n\) 的下端保留。主段用一阶矩 \(O(1/n)\)，尾段利用 \(|D_d(z)|\le1/8\)，将 \(|D_m|^4\) 积分后得
\[
          \int_{|z|>\zeta R_0}K(z)\,\frac{dz}{2\pi}
                    \le C_2 e^{-c_2\sqrt{na}} .
\]
选 \(C_*\) 使 \(c_2\sqrt{C_*/2}>A+5\)，由 (E10) 付掉所有尾段。

令 \(T_\mathcal E(b)=\sum_\mathcal E\xi_i(K*f_b)(\theta_i)\)。按 (E11) 先对阈值再对核积分，得到
\[
 \int_{1/8}^{1/4}|N_\mathcal E(b)-T_\mathcal E(b)|\,db
 \le \frac{C_3}{\sqrt{na}}N_\mathcal E(1/2)+O(Y^{-4}).             \tag{E12}
\]
又有
\[
        \tfrac1{2e}N_\mathcal E(1/2)
        \le T_\mathcal E(3/4)
        \le e N_\mathcal E(1)+O(Y^{-4}).                            \tag{E13}
\]
因为 \(r\le1/2\) 时主段始终命中，且 \(\xi_i\ge e^{-1}\)，而 \(r>1\) 时主段不命中。对所有这些 \(b\)，卷积为次数至多 \(n\) 的实偶多项式，幂基系数绝对和 \(O(3^n)\)。所以由 (7)
\[
       |T_\mathcal E(b)-(q_0/q)T_{\mathcal E_0}(b)|=O(Y^{-4}).      \tag{E14}
\]

## 4　从计重到实际整数

若某张表 \(N(1/2)\ge c_3\sqrt{na}\)，由 (E13)–(E14) 给所有表 \(N(1)\gg c_3\sqrt{na}\)。否则用含 \(\xi=1\) 的参考表，\(l_b=N_{\mathcal E_0}(b)\in[1,c_3\sqrt{na}]\)。取 \(C_D\ge64R(1+\sqrt{C_*})\)，再取 \(C\ge (D^2 C_D)^2\)。[Difference (D5)](Difference.md) 只须 \(j=1\) 即得在全部模数上平均
\[
          \mathbb E_{\mathcal E}|N_\mathcal E(b)-(q_0/q)l_b|
                       \ge 1/(512e).
\]
用 (E12)、(E14) 对 \(b\in[1/8,1/4]\) 积分，与 \(c_3\) 固定充分小矛盾。因此各表都有 \(N(1)\gg H\)。固定一个模数 \(q\asymp Y/s\) 后，至少 \(q-1\) 个可用余类的集合互不相交，而且给不同整数。由 \(s=\sqrt{H/\delta}\) 即得 (E8)。

**边界。** [Omni (17)–(19)](Omni.md) 的第一块满足最低附近单粒子 \(E_M(p)-M=p^2/(E_M(p)+M)\)，\(M\sim H\)。在 (E8) 所列窗内其单粒子数恰为 \(\asymp Y\sqrt{H\delta}\)，故计重下端在那组两轴资料下已取到阶。该例中每粒子的纵整数各异，本页对不同整数的下端仍差一因子 \(H\)。若只缩窄 \(\delta\) 而保持现有 \(s\)，(E10) 的尾需与 \(e^{-c\sqrt{na}}\) 同付，不能直接把 \(H\) 替换成一。没有控制平台内的零根分裂。
