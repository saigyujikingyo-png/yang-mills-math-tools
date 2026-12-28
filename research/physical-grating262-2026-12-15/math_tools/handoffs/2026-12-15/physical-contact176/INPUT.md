# 两个候选号由物理圆给出，第三个号的代价

2026-12-17。沿 [EC1–9](../physical-echo174/SETUP.md) 与 [PC1–2](../physical-count175/COUNT.md)。这一页给几何、计数与三角形估计。各页的号都指同一份原始两片号，后验只用于试函数。

## 1　输入与目标

基本 \(SU(2)\) 取单位三球，正向边概率 Haar，每个正向面一次，
\[
 \rho=e^{-\beta S}dU/Z,\quad S=\sum_p(1-\Re P_p),\quad
 {\cal D}=\beta^{-1/2}d,\quad H_0={\cal D}^*_\rho{\cal D}.
\]
普通 S1 无界支，\(u_n=2^nu_0\)，在空间 \(u_n(4,8,32)\) 上读
\[
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X[K_n(1)K_n(3)/K_n(2)^2-1]=O(1).
 \tag{CT1}
\]
原圆四边长 \(La_{\rm lat}=16u_n,\ 8\mid L\)。保持同一历史、指定支撑相、原完整 Gauss 迹及先后限序。各个有限的物理前缀、几何和精度先固定，给定充分晚的参考外盒后取相容充分细格，再按原顺序去极限。以下可取 \(L\ge X^4\)。所有长度为实际整步。物理周长记一，\(T_t\) 为首根归零传递，取
\[
 W_t=e^{ct}T_t,\quad c=\log(\operatorname{Tr}T_1/\operatorname{Tr}T_2),
 \quad X_c=\operatorname{Tr} W_1=X+O(1),\quad
 \ell=\log X,\quad v_0=XL^2\ell.
 \tag{CT2}
\]
\(v_0\) 是辅助扩散时标。原号
\(A=a(U_{-L/8},U_{L/8})\)，\(I_j={\bf1}_{A=j}\)，
\(p_j=E I_j\in[3/(4M),5/(4M)]\)，\(M=X+O(1)\)。
本轮先加
\[
        0\le c\le C X^{-\alpha},\qquad 0<\alpha\le1/2
 \tag{CT3}
\]
其中 \(\alpha\) 任意固定。检验 [PC77](../physical-count175/WALLS.md) 能否不付去向表大小。结论容许 \(1+Xc^2\) 是 \(X\) 的任意固定小于一次的幂。其余条件和证明见 [TEST](TEST.md)、[READ](READ.md)、[PAIR](PAIR.md)。

## 2　选定不动的几何

令 \(\gamma=\alpha/2,\ n=\lceil 12/\alpha\rceil+2\)。用 \(N=2\) 的 EC5–8。取 \(m=128n\)，将 \(m\) 个等距组按时间排成 16 段，每段 \(8n\) 组。段的前后两半各 \(4n\) 组，正中两个组之间留一处读数区。可将该空隙的中间三分之一用于读数。每段在其中布任意固定个 \(r\) 的等距平移小窗，离两侧及彼此均有固定正隙。先定 \(n,m\)，后定 \(r\)。第 \(h\) 组中心在 \(\lfloor hL/m\rfloor\)。取
\[
 b=\lfloor L/(128m)\rfloor,\qquad
 \sigma=b/L,\quad d=4\sigma,\quad s=4d,\qquad
 i=\lceil L/(6m)\rceil,\quad o=\lfloor L/(4m)\rfloor .
 \tag{CT4}
\]
四个连续胞以本组中心对称。每胞长 \(4b\) 步，在第 \(b,3b\) 步读与 EC4 相同的对称号，按空间平移取众数，同票取小。四胞全报 \(j\) 时记 \(B_h=j\)，否则报零。置 \(J_{hj}={\bf1}_{B_h=j}\)。EC12 的 \(w_{hj}\) 使用第 \(i\) 至 \(o-1\) 层切口，取上述 \(\gamma\)，一组 \(w\) 只读其最外壁内。写
\[
 z_{hj}=[5w_{hj}-3]_0^1,\quad
 t_j=\left[\sum_h z_{hj}-n\right]_0^1 .
 \tag{CT5}
\]
其中方括号截至 \([0,1]\)。每组至多一个正 \(z\)。一张满票指 \(z=1\)。

令 \(H_j\) 为单胞同号插入核，\(M_j=H_j^4\)，\(D_j=W_s-M_j\)。沿 [PC62–67](../physical-count175/WALK.md) 的记号
\[
 M_j=\theta_j f_jf_j^*+R_j,\qquad
 Z=(W_s-I)\Phi,\quad \Phi=(f_j),\qquad
       f_j\ge0,\quad\|f_j\|=1 .
 \tag{CT6}
\]
先于 EC8 总分中加
\(\|(W_{1/2}-I) f_j\|^2\)（限有主根的好行）及
\(\sum_h b_{2o/L}({\bf1}_{B_h\ne j,\,w_{hj}>3/5})\)。
后项总分有界，因为每组事件互斥。允许再加 [READ](READ.md) 中的逐行校验，合计至多固定 \(C_r\)。总分记 \(b_j\)，取
\[
 R=1+Xc^2,\quad R\le T\le T_{\zeta,r}R,\qquad
 J=\{j:b_j\le T/X\},\quad H=M-|J|,\quad
        HT/X\le\zeta,\quad a_*=\sqrt{T/X}.
 \tag{CT7}
\]
这里 \(0<\zeta<1\) 固定，\(T_{\zeta,r}\) 由 PC63 对数平均选，\(a_*=O_{\zeta,r}(X^{-\alpha})\)。尤其 \(H/X\le\zeta\)。以下 \(o(1)\) 可依赖 \(r,\zeta\)。写 \(C\) 的主项不依赖二者，只可依赖原历史、\(\alpha\) 和已固定的 \(m\)。若某处需要 \(C_r\) 另行标出。PC62–67 的证明到 PC67 只用了 \(c\le a_*\)、\(a_*\to0\)、\(H a_*^2\le\zeta\) 和固定正隙。PC61 证明在 \(R>\sqrt X\) 时早停。本篇在该段也照用 PC62–67，以下重验会随阈值变化的项。

所有求和限 \(j\in J\) 时，
\[
 \sum (\theta_j-1)^2+\|Z\|_{\rm HS}^2\le C,\qquad
 \sum \operatorname{Tr}R_j\le C a_*^2,\quad
 \|\Phi\|\le C,\quad
 \|\Phi^*(e^{sc}I-W_s)\Phi\|\le C a_* .
 \tag{CT8}
\]
前三式用原 EC8 与 PC62 总分，其次根四次和由每行余根平方和 \(O(b_j^{(0)})\) 再乘 \(O(a_*^2)\) 得，\(b_j^{(0)}\) 指未增加校验时的分。末式在非负系数上用 \(D_j f_j\ge0\) 及 \(\max_j|\theta_j-1|\le C a_*\)，再于正算子平方根下拆系数正负部。推得 \(\|Z\|=O(\sqrt{a_*})\)，且
\(\|(W_s-I)Z\|_{\rm HS}=o(1)\)；后式可直接用 [PC45](../physical-count175/RUNS.md) 下方的几何平均。

## 3　三处真插入

对任一用到的固定正空隙 \(g\)，令
\[
 F=\Phi^*\Phi,\quad C_g=\Phi^*W_g\Phi,\quad
 C_g^\circ=C_g-\operatorname{diag} C_g .
\]
有
\[
 \boxed{\quad \|C_g^\circ\|\le C_g' a_*,\qquad
               \|C_g^\circ\|_{\rm HS}\le C_g'.\quad}
 \tag{CT9}
\]
这里 \(C_g'\) 表示可依赖空隙的常数。事实上 CT8 和
\(0\preceq e^{gc}I-W_g\preceq C_g'(e^{sc}I-W_s)\) 给
\(\|\Phi^*(W_g-I)\Phi\|\le C_g'a_*\)。
对 \(j\ne k\)，由 \(W_s\) 逐点支配 \(M_j+M_k\)，
\[
      (\theta_j+\theta_k-1)F_{jk}
           \le[\Phi^*(W_s-I)\Phi]_{jk}.
\]
故 \(F-I\) 逐元非负，算子范数至多 \(C a_*\)，因为删对角至多倍增算子范数，右端的非对角也逐元非负。平方和用同式、CT8、正时长的 EC18 差商，\(\|(W_g-I)\Phi\|_{\rm HS}\le C_g'\)。两项相加去对角得 CT9。

对三个给定的不同组 \(h,l,b'\)，有
\[
 \boxed{\quad X_c\Pr\{B_h,B_l,B_{b'}\in J\text{ 两两不同}\}
                          \le C a_* .\quad}
 \tag{CT10}
\]
证明须对不同号求和后仍保留一阶。按容斥把任意两号相等的三种事件及三号全等分开。对每一种约束，将 \(M_j\) 依次换成 \(\theta_j f_jf_j^*\)。某一位置取余项时先固定该号。若另两处没有相等约束，各自独立求和或用给定号。其总算子范数有界，因为真核之和逐元受 \(W_s\) 控制，换过的核之和由 CT8 的 Bessel 界控制。若另两处只须彼此相同，所得和形如 \(\sum_k A_k W_g B_k\)。因两族均为正半定，\(\|\sum A_k^2\|+\|\sum B_k^2\|\le C\)，由 Cauchy 仍有界。故总替换误差 \(O(a_*^2)\)。主项和由三个 \(C_{g_i}^\circ\) 的环迹上控，常数吸收 \(\theta\)。各项非负，取一个算子范数和两个 HS 范数即得 CT10。
 
用到的第二个推论对同号、异号和插入有界测试均适用。对一个先固定的 \(k\)，另一个位置的 \(j\) 取 \(J\setminus\{k\}\) 时，未作替换的 \(M_j\) 可带任意随 \(j,k\) 而变的有界权。若权还读其他空弧中的记录，固定 \(k\) 后，**在逐元绝对值下**汇总原 \(j\) 事件，各空弧先对记录全积分，仍由原正传递核支配。于是两个给定的 \(k\) 插入可连续换为主项，总误差 \(O(a_*^2)\)。具体地，对一个 \(R_k\) 取核的逐点绝对值，未必保持迹范数，故此处另用
\[
                  \||R_k|\|_{\rm HS}=\|R_k\|_{\rm HS}
                          \le \operatorname{Tr} R_k .
 \tag{CT11}
\]
另一处 \(k\) 插入仍为逐点非负、HS 范数有界，其他因子以算子范数支付。无须对带权的事件先分解成矩形。
