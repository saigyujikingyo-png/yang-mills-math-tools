# 横向交区的宽度与逐号反查

2026-12-17，EW27–36。沿 [EW1–13](ENDPOINT.md)、[EW14–26](MASK.md)。本页给出同一批号上的全称量词，并把检验改成对径片上一位读数。

## 1　壁宽可以到哪里

在时间 \(L/2\) 的对径片，选 \(k\) 张横向片 \(x_{\mu_l}=z_l,\ \mu_l\in\{1,2,3\}\)，允许重复、相交和非均匀间距。令
\[
 \mathcal B=\bigcup_{l=1}^k
 \{|t-L/2|_{\rm tor}\le w,\ |x_{\mu_l}-z_l|_{\rm tor}\le w\},
 \quad W=\max(1,w),\quad R=\lfloor L/64\rfloor .
 \tag{EW27}
\]
记录 \(C\) 可用两端都在此并集的原边。对每张片与每个 \(t_{h+7}\) 取两坐标到交区中心的最大环距 \(d'\)，在全部 \(14k\) 份函数中取最大
\[
 a_l(d')=\min\left(1,\frac{\log_+(R/\max(W,d'))}{\log(R/W)}\right).
\]
\(w\le b/2\)，故 \(2W\le R\) 于充分细格成立。支撑不碰 EW14 中的切口。两坐标半径 \(a'\ge1\) 的一圈有 \(8a'\) 个点，另两坐标只重数 \(L^2\)。相邻差至多 \(1/(a'\log(R/W))\)，在内圈恒零。最大值的差平方不超过各份差平方和，故
\[
                  D(a)\le Kk/\log(R/W).
 \tag{EW28}
\]
固定数目横壁也可取 \(x_i\pm x_j=z\) 的整格斜片。每个值有 \(L^2\) 个空间点，相邻步改值至多一，沿同一计数即得 EW28。这里没有为斜片另设正传递或把斜片上的标签与 \(A\) 对齐。

例如依原限序可先取充分细的格使
\[
          w/L\le X^{-2},\qquad k X^2\ell\le\log(R/W).
 \tag{EW29}
\]
当 \(k=0\) 时横向记录固定。对每个固定 \(\epsilon>0\)，任意预给有限条 \(w\le L^{1-\epsilon}\) 的交区均可使用。\(k\) 也可随格增大到 EW29 允许的数目。同一规则允许 \(k\) 为任意预给的物理前缀函数，随后才选格距。EW26 取 \(r\) 充分大且固定，得
\[
 \boxed{\quad m_A\ge
 \frac{c XL^2\ell}{
  X^{-1}+\min\{X\mathcal R,\sqrt{\mathcal I_C}
                +X\mathcal I_C/\log(2+X^2\mathcal I_C)\}} .
 \quad}\tag{EW30}
\]
若用 \(\mathcal R\)，可以在同一原圆给 \(B,C_B\) 后独立补两份对径片 \(V,V'\)，取两次 \(\psi_B\) 之差平方的均值除二，零号取零。此法不要求先求 \(f_j\)。给定 \(B,C_B\) 补场一般需要整圆积分。只要一个 \(C\) 令 \(\mathcal R=o(1/X)\) 或 \(\mathcal I_C=o(\ell/X)\)，就有 \(m_A/(XL^2\ell)\to\infty\)。

更厚的壁也可检验。固定 \(0<\alpha<1\) 及 \(k\)，取 \(W\le R\exp(-X^\alpha\ell)\) 与 \(r=X^{1-\alpha/2}\)。EW26 中前三项为 \(O(X^{-\alpha/2})\)。若 \(\mathcal I_C=O(1/X)\)，则分母仍为 \(O(1/\ell)\)，因为平方根项 \(O(X^{-\alpha/4})\)，对数项可用该函数关于 \(\mathcal I_C\) 单增。没有对新壁宽取新的热迹或把裸格宽当成热时间。

## 2　同一批号不能由任何一份交区预测

以下假设
\[
                   m_A\le C_0 XL^2\ell
 \tag{EW31}
\]
沿一列成立，\(C_0\) 固定。在 EW6 预取 \(p(J_*^c)\le 1/16\)。因 \(\sum p_j p_j(m_A)\ge1/4\)，存在至少 \(cX\) 个号组成的 \(S\subseteq J_*\)，各有 \(p_j(m_A)\ge1/8\)。确实这些号质量至少 \(1/4-1/16-1/8=1/16\)。以下先选这批号，再选 \(C\)。对每个 \(j\in S\) 及**每一份**满足 EW29 的报告，存在共同常数 \(c,K>0\) 使
\[
 \boxed{\quad
 \frac cX\le u_j(C),\ R_j(C),\ \operatorname{Var}_j\psi_j(V),\
          c_j,\ q_j\le\frac KX,\qquad
       c\frac\ell X\le\mathfrak i_j(C)\le K\frac\ell X .
 \quad}\tag{EW32}
\]
中间逗号表示每个量分别有上下界。先在 EW16 固定 \(r\) 足够大，得到 \(u_j(C)\ge c/X\)，再由 EW17 第一式得 \(R_j(C)\) 下端。上代总方差及 EW8 得其余下端。上端由 EW6，互信息下端由 EW25 的 \(b_j\le Kr/X^2\)，上端用二元熵 \(H_2(q_j)\)。同一 \(j\) 也满足 EC46 的 \(v_j\asymp1/X\)，EC57–61 的两种根型都要经受以下检验。这里 \(v_j\) 指 EW4 的短胞几何，EC46 误差按 EC67 改为 \(O(X^{-2}+L^{-2})\)。

若与 [EC34](../physical-echo174/ECHO.md) 的大几何同时使用，先删掉 EC16 几何的 \(o(X)\) 个坏号和任意预给有界名单 \(\mathcal H\)。记 \(B_*=1+|\mathcal H|\)。对其余 \(S\) 的任意固定正比例子集 \(J\)，按 EC27 另删 \(O(R')\) 个号得 \(J'\)。用这些号的 \(p_j(m_A)\ge1/8\) 及大几何 EC15、27，
\[
 p(J')/8\le K/X+KC_0
 \left[\sqrt{R'C(J,\mathcal H)}
            +B_*^Q(R')^{1-Q}+X^{-D}\right].
\]
先取固定 \(R'\) 足够大，便知 \(C(J,\mathcal H)\) 有正下端。取逐号值 \(C(\{j\},\mathcal H)\) 最小的一半为 \(J\)，另一半各有 \(c/X\) 下端。再按有界总和删去大于 \(K/X\) 的值及大几何 \(v_j>K/X\) 的号，取 \(K\) 足够大。由 EC34，仍留 \(c'X\) 个号在两种几何同时有 \(v_j\asymp1/X\)，并满足原 EW32 的全称量词。此处未把两张各有正比例的名单直接取交。

令
\[
 G_j={\bf1}_{\{\psi_j(V)\ge c_1\}},\qquad c_1>0\ \text{充分小且固定}.
\]
这一位只读对径片及预选号 \(j\)，不读 \(C\)。由 EW11 和
\(\pi_-^w\pi_+^w\le[(\pi_-^w+\pi_+^w)/2]^2\)，
\(E_j[M\psi_j(V)^2]\ge c'/X\)。在 \(\psi_j<c_1\) 处至多贡献 \(c_1q_j\)，故可同时保证
\[
 \begin{split}
 c/X&\le P^{(j)}\{G_j=M=1\}\le P^{(j)}\{G_j=1\}\le K/X,\\
                 M=1&\ \Longrightarrow\quad
 P^{(j)}(G_j=1\mid C)\le r/(c_1 X).
 \end{split}\tag{EW33}
\]
第一行上端由 \(E_j\psi_j=q_j\)，第二行用 EW15 的 \(e(C)\)。所以 \(H_{P^{(j)}}(G_j\mid C)\asymp\ell/X\)。在同一原圆给 \(B=j,C\) 后独立补两份末片，\(G_j\) 的错率至少 \(c/X\)。原圆无条件地另要求 \(B=j\)，此错率乘 \(T_j\) 后才是 \(1/X^2\) 阶。

有固定更大宽度时，EW32 的下端还能保留多少可以直接由 EW16 分辨。对固定 \(k\)，若 \(W\le R X^{-D}\)，先取 \(r=\epsilon_0 X\) 且 \(\epsilon_0>0\) 固定充分小，再取 \(D\) 充分大。此时 \((X\ell/r)D(a)\le Kk/(\epsilon_0 D)\)。EW16–17 给 \(R_j(C)\gtrsim 1/X\)，EW25 只给 \(\mathfrak i_j(C)\gtrsim1/X\)。若宽度满足 §1 的 \(R\exp(-X^\alpha\ell)\) 界，则 EW25 恢复 \(\mathfrak i_j(C)\gtrsim_\alpha\ell/X\)。这两种较厚壁不套用 EW33 中固定 \(r\) 的结论。

普通各向同性 Wilson 律对带符号坐标置换不变，\(H_0\) 与之对易。因此同一组 \(S\) 中的每个 \(j\)，把所有原读数随任一这样的置换搬运，EW32–33 都成立。可在一个方盒上把三根正交轴各自的 CF1 两片、对面两片和 EC70 读片与本轴对径带的交区全部给出。没有断言各轴在同一场同时报 \(j\)，也没有假设跨轴的重编号。

## 3　只分对径片时的两半检验

只在本节令 \(C\) 为对径片上两条平行横壁的全部切向边，横壁可按 EW29 加宽后与该片取交。其余原边分成两个区域 \(V_1,V_2\)。可以取穿过 \(x=L/8,5L/8\) 的对径壁，或者穿过 CF1 一对片的 \(x=-L/8,L/8\)。相接的跨边按其未给定端归入相应区域。若零宽只给切向边，跨出的两条相反法向边属于不同区域。对每个 \(j\in S\)，在 \(P^{(j)}\) 内令
\[
 a_i=E_j(G_j\mid V_i,C),\qquad
        d_i=E_j[a_i(1-a_i)],\quad i=1,2 .
 \tag{EW34}
\]
\(2d_i\) 是给定 \(C,V_i\) 后独立重抽余场的两次错率。假如 \(d_1+d_2<c_2/X\)，其中 \(c_2\) 充分小，以 \(a_i\ge1/2\) 各报一位 \(D_i\)，则
\[
       I_{P^{(j)}}(D_1;D_2\mid C)\ge c\ell/X .
 \tag{EW35}
\]
确实每位与 \(G_j\) 的错率至多 \(2d_i\)。在 EW33 的 \(M=1\) 内联合报一的概率至少 \(c'/X\)。这份掩码只读 \(C\)，各位给 \(C\) 的报一率至多 \(2E_j(G_j\mid C)\)。独立边缘积对保留事件的概率至多 \(K/X^2\)，再按 EW25 即得。

若沿一列 \(d_1+d_2=o(1/X)\)，取给 \(C\) 后两个区域之间条件期望的去常数算子范数 \(\sigma(C)\)。每条有正权的条件律上有
\[
 \boxed{\quad
 E_j\big[(1-\sigma(C))\operatorname{Var}_j(G_j\mid C)\big]
                             \le d_1+d_2 .
 \quad}\tag{EW36}
\]
在相同条件空间中，两去均值投影之和不超过 \((1+\sigma)I\)。把 \(G_j\) 去掉条件均值后应用即可，见 [NW21](../physical-network129/README.md)。由 EW33，
\(E_j[M\operatorname{Var}_j(G_j\mid C)]\ge c/X\)，且 \(M\operatorname{Var}_j(G_j\mid C)\le K/X\) 逐点。故对某个 \(\eta_X\downarrow0\)，有 \(P^{(j)}(\sigma(C)>1-\eta_X)\ge c'>0\)。这一结论给正比例的条件记录，未宣称该记录上有 \(X\) 个近一方向。EW34 给定的是整片中固定的一半。下一页将改成四维原场中真正局域的重抽。
