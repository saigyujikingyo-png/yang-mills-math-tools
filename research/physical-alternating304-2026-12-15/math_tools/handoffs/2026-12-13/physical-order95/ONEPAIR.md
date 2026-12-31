# 只需一个距离的两栏联合律，按概率收费

本页是只用一次主圆路径的初步版本。更强的幂次见 [TWOARMS (45)](TWOARMS.md)。

这里不比较两个相邻距离。固定 \(C>0\)，取整数物理距离
\(b=C\log R+O(1)\)，\(P_b\) 为一只普通 \(R^4\) 原方体在 \(0,b\)
的两栏联合律，\(\rho\) 为共同边缘，\(S=\rho\otimes\rho\)。
读数可以是真实空间片、[COARSE3](../physical-poweraudit94/COARSE3.md) 的完整粗带，
或 [NOISE (23)](NOISE.md) 的有限字母，均可独立隐藏固定有限中心。
各栏来自同一提取，粗带版本沿用 (B9) 的真实输入。

取 \(0<\alpha<3/2\)。若
\[
 \boxed{\qquad
 \liminf_R\liminf_N
 \ E_{P_b}\min\{1,R^{-\alpha}(\log(P_b/S))_+\}=0,
 \quad\text{则}\quad\Delta_\xi\ge(3/2-\alpha)/C
                         \quad\text{对每个指定支撑相。}\qquad}    \tag{40}
\]
这里 \(\log(P_b/S)\) 是同一真实观察在真配对与独立配对下的对数密度比。
等价地，在实现下极限的一列上，对每个 \(\epsilon>0\)，
\(\int(P_b-e^{\epsilon R^\alpha}S)_+\to0\)，也等价于
\(1-\int P_b^{1-R^{-\alpha}}S^{R^{-\alpha}}\to0\)。
按 [BOUNDED §3](../physical-pair95/BOUNDED.md) 的有界积分比较，
或直接把 \(D>\tau\) 与 \(D>2\tau\) 夹住即可。
允许有总概率趋零的例外事件，不收这些事件的平均对数费用。

更方便的边界表述为，若任何一个指定支撑相在 \((0,g)\) 有谱，
则对每个 \(0<\alpha<3/2-Cg\) 存在 \(c>0\)，使
\[
         P_b\{\log(P_b/S)> c R^\alpha\}\ge c                     \tag{41}
\]
在所有充分大的原盒及每盒充分深的指定细化成立。
若信息密度正部按概率仅为 \(R^{o(1)}\)，取遍固定 \(\alpha>0\)
即可得 \(3/(2C)\) 的共同下端。对 \(b\to\infty,\ b=o(\log R)\)
同理，任一固定支撑相中只要有有限正窗，(41) 对全部
\(0<\alpha<3/2\) 成立。这里仍用 [LOCAL (L2)](../physical-poweraudit94/LOCAL.md)
的全部空间镜对、低窗与限序前提。
没有在真实四维原作用上证明 (40) 的假设。

## 1　无需熵期望的有限步估计

先取普通或零电荷投影圆，迹归一同 [PATH](PATH.md)，
\(U_t\) 为归一核。取正格长 \(h\) 使 \(a=b/h,\ n=1/h\)
为正整数，\(j=a+n\)，且 \(jh<R/2\)。
先沿一条真实弧读出 \(x=X_0,\ y_i=X_{ih}\)，\(a\le i\le j\)。
记 \(A=U_h,\ a_i(y)=U_{ih}(x,y)\)。
给 \(x,y_i\) 后，走向 \(x\) 的下一步真条件密度为
\[
       p_i(y_i,z)=A(y_i,z)a_{i-1}(z)/a_i(y_i).
\]
在投影版，所有这些离散空臂使用同一半群，并未在整带内部重抽中心。
取 \(g=\sqrt{\rho_X}\) 为普通真空间片边缘密度的平方根，
构造不读取 \(x\) 的共同参考核
\[
       H=\sum_{q\ge0}e^{-q/n} A^q g,\qquad
       Q(y,z)=\frac{A(y,z)H(z)}{(AH)(y)} .
\]
只用 \(\|A\|\le1,\ \|g\|_2=1\)，有
\(H\ge g,\ AH\le e^{1/n}H,\ \|H\|_2\le n+1\)。
记
\[
       L_i=\int(\sqrt{p_i(y_i,z)}-\sqrt{Q(y_i,z)})^2 dz,\quad
       L_*=\sum_{i=a+1}^j L_i,\quad
       Z_i=\log\frac{a_i(y_i)}{H(x)H(y_i)} .
\]
逐步给定已走过的反向弧及 \(x\)，有
\[
        E\big[\sqrt{Q/p_i}\mid x,y_i,\ldots,y_j\big]=1-L_i/2
                              \le e^{-L_i/2}.
\]
每个 \(Q/p_i\) 在真实 \(z=y_{i-1}\) 上至少
\(e^{-1/n}\exp(Z_i-Z_{i-1})\)。
按路径相乘再条件积分，精确给
\[
              E\exp[(L_*+Z_j-Z_a)/2]\le e^{1/2}.                  \tag{42}
\]
这不是把期望单步费用相加后再作尾估计。

令 \(D_a=\log(dP_b^0/dS_X)\)，其中 \(P_b^0\) 是本节所取的真片双栏律，
\(S_X=\rho_X\otimes\rho_X\)。与 (37) 一样，
\[
 E e^{-Z_j}=\langle H,U_{R-jh}H\rangle\le(n+1)^2,\quad
 E e^{Z_a-D_a}=\langle \rho_X/H,U_b(\rho_X/H)\rangle\le1 .
\]
Hölder 取指数 \(2,4,4\)，得
\[
     E\exp[(L_*-D_a)/4]\le e^{1/4}\sqrt{n+1},\qquad
     \Pr(L_*>t)\le\Pr(D_a>t/2)+e^{1/4}\sqrt{n+1}\,e^{-t/8}.          \tag{43}
\]
每个温度上从有限格证明。这里 \(H\) 为辅助函数，不作已知的真空波函数使用。

## 2　逐步费用必须经常出现

给定原圆中点 \(X_0\) 和远弧 \(E_{(i-1)h}=[ih,R-ih]\)。
从 \(X_0\) 向哪一侧走一步 \(h\) 由公平符号指定。
给定这两类额外信息时，公平符号仍均匀。
两张票的条件律恰为向两侧远端走的 \(p_i\)，都从 \(X_0\) 出发。
按平移和反射，每一侧距同一个 \(Q\) 的平方 Hellinger 距离的期望
都等于 \(E L_i\)。条件后验平方至多两张票之间的平方 Hellinger 距离，
再用平方三角不等式。忘却 \(X_0\) 后正是
[INCREMENT (N1)–(N2)](../physical-poweraudit94/INCREMENT.md) 的远片试验。
远弧可以只读两端，相邻的短侧时间依次为 \((i-1)h,(i+1)h\)。
由 \(E_{b+1}\subset E_{(i-1)h}\) 有
\[
      T_f(b+1,2h)\le4 E L_i,\qquad
      n T_f(b+1,2h)\le4 E L_* .                                    \tag{44}
\]
在此 \(T_f(l,\delta)\) 的第二个参数为不对称量 \(\delta\)，
对应 [SQUARE](SQUARE.md) 的 \(T(l,R-2l-\delta)\)。
单次费用 \(L_i\le2\)，故若 \(T_f\ge c_0>0\) 则
\(\Pr(L_*>nc_0/8)\ge c_0/16\)。由 (43)，
\(D_a>nc_0/16\) 的真概率也至少为 \(c_0/32\)，只要 \(n\) 充分大。

## 3　选取实际格点

最后才令 \(n\asymp R^\alpha\)。如 \(d_N\) 无所需因子，不要求 \(n\) 整除
\(d_N\)。具体取 \(h=\lceil d_N/R^\alpha\rceil/d_N\)，
从 \(b\) 起走 \(n=\lfloor1/h\rfloor\) 步。此时第 \(i\) 片改标为
\(b+ih\)，在 (42)–(43) 用 \(i=0,\ldots,n\) 和 \(U_{b+ih}\)，
首根仍用 \(U_b\)。末端时距改为 \(\ell=b+nh\)，(44) 也用该 \(\ell\)。
每个 \(R\) 先取 \(N\) 深使 \(n\asymp R^\alpha\)。真实不对称量
\(\delta=2h\asymp R^{-\alpha}\)，近端和远端无须是粗层格点。
此处只把时距 **\(b\)** 的两栏交回粗层。

若有更低正窗，按 [LOCAL §4–5](../physical-poweraudit94/LOCAL.md) 的原格证明
得到 \(T_f(\ell,2h)\ge c_0\)。如需整物理平移用于布局，
可直接在 (44) 末项用 \(b+1\)，因 \(b+nh\le b+1\)。
中心版本按 [NEUTRAL §2](NEUTRAL.md) 同样成立，
该页两带事件的证明对 [LOCAL (L4)–(L7)](../physical-poweraudit94/LOCAL.md)
中满足 \(2\alpha+2Cg_1<3\) 的实际格步不变。
(43) 的结论先给投影双栏律。
在普通真片上施加独立中心翻转后，由 (39) 回到同一普通实验，
高尾事件仍有正概率下端。
再由 [BOUNDED (B4)–(B5)](../physical-pair95/BOUNDED.md) 的
单栏反向核转到粗带，独立配对项精确还原，前一项只损失 \(o(1)\)。
故 (41) 对每种所列报告分别成立。

**对照。** (44) 也可只用单步 KL 及普通互信息差。
那样得到的是未截断的熵期望下端，无法排除全部贡献来自概率趋零的尾部。
(43) 的作用正是排除这类尾部。
