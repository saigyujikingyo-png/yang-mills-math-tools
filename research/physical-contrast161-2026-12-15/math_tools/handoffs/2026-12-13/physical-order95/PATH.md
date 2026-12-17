# 真桥的逐步换向，给两栏判据再多一个对数

沿用 [BOUNDED](../physical-pair95/BOUNDED.md) 的同一提取、原相窗口、
带宽和近两栏读法。取整数 \(\ell=C\log R+O(1)\)，\(C>0\)。
除了 \(\ell,\ell+1\) 两个时距，再取 \(b\) 为整数，\(1\le b<\ell\)。
同一时距 \(s\) 的两栏联合律记为 \(P_s\)，各栏边缘为 \(\rho\)，
\(S=\rho\otimes\rho,\ v=\operatorname{TV}(P_\ell,P_{\ell+1})\)。
可按 [MASK](../physical-pair95/MASK.md) 逐栏隐藏固定有限中心群，
也可使用未隐藏的普通两栏。记
\[
       n=2(\ell-b),\qquad \theta=v/(n\log R),\qquad
       B=v+1-\int P_b^{1-\theta} S^\theta .
\]
取 \(v=0\) 时积分为一。则
\[
 \boxed{\quad
     \liminf_R\liminf_N B=0\quad\Longrightarrow\quad
                     \inf_\xi\Delta_\xi\ge3/(2C) .\quad}            \tag{35}
\]
例 \(b=\lfloor\ell/2\rfloor\) 使分母为 \(\asymp(\log R)^2\)。
不免费把 \(P_b\) 换成 \(P_\ell\)，较短时距本身也可能信息更多。
只用 \(b\) 处的独立配对上证，不必评估板间真核或知道热压力。

## 1　时间反向矩的逐路形式

在普通或中心投影圆，按整圆的迹归一化
\(U_t=T_t/Z_R^{t/R}\)，故 \(U_u U_t=U_{u+t},\ \operatorname{Tr}U_R=1\)。
在投影版这里从始至终用投影核和投影迹。
所有 \(U_t,t>0\) 的算子范数至多一，且
\(\operatorname{Tr} U_t\le1\) 对 \(t\ge R\) 成立。
令 \(h=1/2,\ a=2b,\ j=2\ell,\ n=j-a\)，均用实际半单位格。
从真圆读 \(x=X_0,\ y_i=X_{ih}\)。
写
\[
  A=U_h,\quad a_i(y)=U_{ih}(x,y),\quad c_i(y)=U_{R-ih}(x,y),\quad
  w_i=\log(a_i/a_{i+2})(y_i),\quad z_i=\log(a_i/c_i)(y_i).
\]
本节一切期望均在此整圆。对 \(a\le i<j\) 有
\[
 E e^{w_j-w_i}=1,\qquad
 E\exp\left(\sum_{i=a}^{j-1}w_i-z_a+z_j\right)=1 .                 \tag{36}
\]
第一式用 [BACKTRACK (30)](BACKTRACK.md) 中的调和平均，
逆向逐步取 \(e^{-w_i}\) 的条件期望即 \(e^{-w_{i+1}}\)。
第二式中每一步原正向条件密度
\(A(y_i,y_{i+1})c_{i+1}(y_{i+1})/c_i(y_i)\)
乘 \(e^{w_i-z_i+z_{i+1}}\) 后恰为
\(A(y_i,y_{i+1})a_{i+1}(y_{i+1})/a_{i+2}(y_i)\)，仍积分为一。
不需要条件密度的逐点上界，也没有把两个不同圆的期望相乘。

令 \(D_a\) 为在 \(x,y_a\) 上的 \(\log[(a_a c_a)/S_X]\)，
这里 \(S_X\) 是**普通**真实单片边缘的乘积，允许在投影版中沿用。
则
\[
 E e^{(z_a-D_a)/2}=\int U_b\sqrt{S_X}\le1,\quad
 E e^{-z_j}=\operatorname{Tr}U_{2(R-\ell)}\le1,\quad
 E e^{-w_j}=\operatorname{Tr}U_{R+1}\le1 .
\]
首项的平方根是一个单位向量的外积。
合并 (36) 的 \(n+1\) 项与前两项，按权 \(1,\ldots,1,2,1\)
取 Hölder，得到
\[
 \boxed{\qquad E\exp[(n w_j-D_a)/(n+4)]\le1 .\qquad}              \tag{37}
\]
特别对 \(M>0\)，
\[
  \Pr\{w_j>M\}\le\Pr\{D_a>nM/2\}+e^{-nM/(2n+8)},\qquad
  \Pr\{w_j<-M\}\le e^{-M}.                                        \tag{38}
\]
取完真圆后再把 \(w_j\) 的函数用于另一个试验。
**不要求**远票中的两张片与较短试验中的第三张片实际一起抽。

## 2　换回普通报告

用 \(P_{s,X}\) 表示普通圆相应两张真片按约定隐藏后的律。
若做中心投影，记 \(k\) 为翻转群阶。由 [NEUTRAL (7)](NEUTRAL.md)
和 [MASK (M2)](../physical-pair95/MASK.md)，在 \(\ell\) 处
\(P_{\ell,X}\) 相对投影两片律的密度上端为 \(k\)。
在 \(b\) 处反向用 (7)，对投影律记为 \(P_b^0\)，
在对数截断 \(H>0\) 有
\[
 \begin{split}
 P_b^0\{D_a>H\}&\le\sqrt{k\,P_{b,X}\{D_a>H\}},\\
 P_{b,X}\{D_a>H\}
   &\le e^{-H/2}
       +\frac{\int(P_{b,X}-e^{H/4}S_X)_+}{1-e^{-H/4}} .
 \end{split}                                                      \tag{39}
\]
第二式把对数密度拆成
\(\log(P_b^0/P_{b,X})+\log(P_{b,X}/S_X)\)，
前项用一阶密度比。无翻转时直接用 \(k=1\)。
据 (38)–(39)，若 \(M\to\infty\) 且
\(\int(P_{b,X}-e^{nM/8}S_X)_+\to0\)，则
\(P_{\ell,X}\{|w_j|>M\}\to0\)。

粗带版按 [BOUNDED (B4)–(B5)](../physical-pair95/BOUNDED.md)
在三个距离都作相同的单栏反向恢复。恢复的各栏边缘精确，
所以独立配对的指数不放大恢复误差。
可预先独立隐藏时间反射，亦可用 [NOISE (23)](NOISE.md) 的有限标签。
溢出时按单栏溢出的真实条件分布再生，恢复误差只多加两倍溢出率。
对总变差的误差记为 \(\epsilon_R=o(R^{-p})\)，任意固定 \(p>0\)。

## 3　低窗矛盾

反设某一支撑相在 \((0,3/(2C))\) 内有谱。
按 [BOUNDED (B6)](../physical-pair95/BOUNDED.md)，
在普通远票上 \(w_j(x,y)-w_j(x,y')\) 有一侧方向的
\(\sigma\log R\) 正尾概率下端 \(c>0\)，其负部均值至多 \(1+\log k\)。
这里两个端的边缘分别为 \(P_{\ell,X},P_{\ell+1,X}\)，
取第一端为短臂，\(w_j\) 为短核比长核的对数，归一常数在差中消去。
且 \(v\ge c'\log R/R\)，故 \(\epsilon_R=o(v)\)。
在实现 (35) 的一列上，
[BOUNDED §3](../physical-pair95/BOUNDED.md) 等价地给
\[
       v\to0,\qquad
       \frac{v}{n\log R}\big(\log(P_b/S)\big)_+\to0
                           \quad\text{按 }P_b\text{ 的概率}.
\]
取充分慢的 \(\alpha_R\downarrow0\)，使得
\(M=\alpha_R\log R/v\to\infty\)，同时
\(P_b\{\log(P_b/S)>nM/8\}\to0\)。
于是 (39) 所需的正部积分趋零。按 (38)，第一端的 \(|w_j|>M\)
概率趋零，另一端由总变差也趋零。
把两端的 \(w_j\) 各截在 \([-M,M]\)，差的负部总费用不增，
正部均值仍至少 \((c-o(1))\sigma\log R\)。
而截后两端均值差至多 \(2M(v+\epsilon_R)=o(\log R)\)，矛盾。

所以 (35) 成立。比如 \(v\to0\) 时，若在任一固定比例的更短距离
\((\log(P_b/S))_+/(\log R)^2\) 紧，便已足够。
本页没有在原场上证明这两个真实上端。
