# 固定物理时间差，只测同一圆的三张片

本页不需要让两张相邻观测片的距离趋零。
在 [ONE (84)](ONE.md) 的后验中，固定一次交换的两片相隔 \(\delta\)，
原样保留第三张片。下文前三节都是**有限格**不等式。

## 1　一阶差与正桥

取同一普通正转移 \(K_t\)；可乘 \(e^{\alpha t}\)，\(\alpha\) 为任意实数。
写 \(Z=\operatorname{Tr}K_R,\ c=R-l-\delta\)，
\[
 L_u=K_u+K_{u+\delta},\quad H_u=K_{u+\delta}-K_u,\quad f_u=H_u/L_u.
\]
\(f_u\) 为逐点比，范围在 \([-1,1]\)。令
\[
 A_l=Z^{-1}\int L_l L_c f_l^2,\qquad B=Z^{-1}\int H_lH_c,\qquad
 V_l=(A_l-B)/2 .
\]
两片核按同一双变量逐点相乘后积分。\(B\) 与 \(l\) 无关。
记 \(p_j=K_jK_{R-j}/Z\)。直接展开
\[
 \boxed{\qquad V_l=\int f_l(p_{l+\delta}-p_l),
   \qquad V_l\ge0\ (l\le c),\quad V_l\le0\ (l\ge c).\qquad}          \tag{94}
\]
当 \(l\le c\)，对每个起点 \(z\) 取 \(X=L_l(z,\cdot)\)，
\(P=K_{c-l},\ D=\operatorname{diag}(PX/X)\)，则
\(0\preceq P\preceq D\) 及 \(PD^{-1}P\preceq P\)。
在 \(H_l(z,\cdot)\) 上使用，积分 \(z\)，得 \(A_l\ge B\ge A_c\)。
在 \(l=c\) 时为等号。

用 \(x=X_l,\ y=X_{l+\delta}\)，设
\[
 \omega(z,x,y)=K_l(z,x)K_\delta(x,y)K_c(y,z)/Z,\quad
 \widehat\omega(z,x,y)=L_l(z,x)K_\delta(x,y)L_{c-\delta}(y,z)/Z .
\]
这里 \(c>\delta\)。**不归一**的 \(\widehat\omega\) 逐点支配真实 \(\omega\)，
因为 \(L_{c-\delta}\) 含 \(K_c\)。在 \(\widehat\omega\) 的桥上，
\(f_l(z,x)\) 给定 \(z,y\) 的条件均值是 \(f_{l+\delta}(z,y)\)。故
\[
 E_\omega|f_l(z,x)-f_{l+\delta}(z,y)|^2
  \le A_l-A_{l+\delta}=2(V_l-V_{l+\delta}).                         \tag{95}
\]
这是恰好移动一次所产生的正损失。虽然 \(\widehat\omega\) 的总质量
可能很大，(94) 已经保证每个 \(V_l\) 的绝对值至多二。

## 2　调和平均保留半正定性

仍写 \(m=(\omega+\omega^\top)/2,\ r=(\omega-\omega^\top)/(2m)\)，
则 \(T(l,\delta)=\int m r^2\)。以下选择至关重要。
\[
    G=m(1-r^2)={2\omega\omega^\top\over\omega+\omega^\top}.
\]
固定 \(z\) 时，\(G\) 作为 \((x,y)\) 的核半正定。
事实上取 \(a_x=K_l(z,x),\,b_x=K_c(z,x)\)，则
\[
 G(z,x,y)={K_\delta(x,y)\over Z}
           {2a_xa_y\over a_x/b_x+a_y/b_y}.
\]
后一因子由 \(\int_0^\infty 2a_xe^{-t a_x/b_x}a_ye^{-t a_y/b_y}\,dt\)
表示。逐个 \(t\) 只是对正算子作两边相同的对角相乘。
此处需要转移的**算子**正性。

对任意实函数 \(f(z,x),g(z,x)\) 有
\[
  \int G(f_x-f_y)^2\le2\int G(f_x-g_y)^2.
\]
用行和归一时，这是正自伴收缩 \(P_G\) 的
\(1-P_G\preceq 1-P_G^2\)，最优 \(g=P_G f\)。
现在令 \(f=f_l,\ g=f_{l+\delta}\)。
由 \(G\le2\omega,\ \int(m-G)=T,\ |f|\le1\)，(95) 给
\[
 \int m(f_x-f_y)^2\le 8(V_l-V_{l+\delta})+4T.
\]
而 (94) 恰给 \(V_l=\int m r(f_y-f_x)\)。由 Cauchy，
\[
 V_l^2\le T(l,\delta)[8(V_l-V_{l+\delta})+4T(l,\delta)] .
\]
只要 \(2l+3\delta\le R\)，即 \(V_{l+\delta}\ge0\)，就有
\[
        \boxed{\quad 0\le V_l\le (4+2\sqrt5)\,T(l,\delta).\quad}      \tag{96}
\]
右边只有**原 \(R\) 圆**，不依赖 \(\alpha\)，故同一后验对全部倾斜同时生效。

## 3　覆盖两带位移，控制同时偏向同一端的部分

两带总宽 \(w\)，旧空弧为 \(l,d+\delta\)，新空弧为 \(l+\delta,d\)，
\(l+d+\delta+w=R,\ 2d+\delta\ge R,\ 2l+3\delta\le R\)。
以 \(\mu,\mu'\) 为带内联合律，写
\[
 T_{\rm move}={1\over2}\int{(\mu-\mu')^2\over\mu+\mu'},
 \qquad J=S(R-\delta)+S(R+\delta)-2S(R).
\]
则对任意 \(k>0\)
\[
 \boxed{\quad T_{\rm move}\le
       (4+2\sqrt5)(2+J/2+k)\,T(l,\delta)+2e^{-k}.\quad}             \tag{97}
\]
较长的新空弧 \(d\) 满足条件等价于 \(l+w\le(R-\delta)/2\)。
两带可含任意原词，所有带内路径都可保留。

用 \(A=K_l,\,B_1=K_{l+\delta},\,C=K_d,\,D_1=K_{d+\delta}\)
记两对端片上的核，保留两条带内部共有的路径权，简写为 \(d\lambda\)，其中包括 \(1/Z\)。
于是 \(\mu=AD_1\,d\lambda,\ \mu'=B_1 C\,d\lambda\)。
先选倾斜使 \(\int AC\,d\lambda=\int B_1D_1\,d\lambda=e^{J/2}\)，
这是对两个侧热时的相反倍乘。再把两比 \(B_1/A,\ D_1/C\) 同乘
\(e^\theta\)，对应把单步倾斜再加 \(\theta/\delta\)。
两种真实布局不变，写 \(f_l^\theta,f_d^\theta,V_l^\theta,V_d^\theta\)
为按新倾斜形成的量。展开平方得
\[
\begin{split}
 V_l^\theta+V_d^\theta
 &= 2\!\int {(B_1 C-AD_1)^2\over
       e^{-\theta}AC+AD_1+B_1C+e^\theta B_1D_1}\,d\lambda\\
 &=2\!\int (1-f_l^\theta f_d^\theta)\,dT_{\rm move}.
\end{split}                                                        \tag{98}
\]
第一式也可由
\(\frac12\int L_l L_d(f_l-f_d)^2d\lambda\)
及 \(H_lH_d\) 穿过两带后的迹等于 \(B\) 得到。
\(dT_{\rm move}\) 表示定义中的非负被积测度。
左边依次用 \(V_d^\theta\le0\) 与 (96) 上控。

取 \(M=J/2+k\)。如果两个比都大于 \(e^M\)，则
\(AD_1+B_1C\le2e^{-M}B_1D_1\)；同小于 \(e^{-M}\) 时改用 \(AC\)。
两种事件的 \(T_{\rm move}\) 质量之和至多 \(2e^{-k}\)。
其余各点，\([-M,M]\) 与两个负对数之间的闭区间有交点。
用 \(N=\lceil M\rceil\) 个中心等距覆盖 \([-M,M]\)，总有一个中心 \(\theta\)
距交点至多一。此处 \(f_l^\theta f_d^\theta\le\tanh(1/2)<1/2\)，因为
若两项同号，必有一项的相应对数距离不超过一。
将 (98) 在这些固定中心求和，得 (97)，其中 \(2+M\) 可改成 \(1+M\)。
这一覆盖只在证明中用，不要求知道真实倾斜或任何一张额外热圆的采样。

## 4　每盒只需三张片

沿用 [第 84 轮 WINDOW](../../2026-12-12/physical-audit84/WINDOW.md)
对同一十月 Wilson 提取的低窗接口和实带逼近。
若某个原支撑相在 \((0,g)\) 上有正谱，则对每个固定物理格长差
\(\delta=1\)，每个固定 \(\epsilon\in(0,1/2)\)，
对充分大的 \(R\) 及每盒充分细的原格，同时有
\[
 \boxed{
         T(l,1)\ \ge\ c_{g,\epsilon}e^{-2gl},
        \qquad \epsilon R\le l\le R/2-C_g .}                        \tag{99}
\]
\(l\) 可为任意对齐的物理时距。特别可取 \(l=R/4\)，在
\((0,R/4,R/4+1)\) 三张完整原片中只交换后两张。若 \(B_R\) 是沿同提取的
这个位置上细化下极限的上端，则
\[
             \Delta_\xi\ \ge\
       2\limsup_{R\to\infty}{\log(1/B_R)\over R}
       \quad\text{对所有指定支撑相。}                               \tag{100}
\]

证明按 [BANDS (83)](BANDS.md) 取有界低窗带词 \(U\) 和
\(0<g_1<g\)，乘子为 \((1-e^{-\omega})^2\)。在近侧空弧为 \(l\) 时，
或在一条带内多留一单位空白，两个布局之一的乘积读数均值之差至少
\(c e^{-g_1 l}\)。两种都用同一个 \(T(l,1)\)。只要 \(C_g\) 大于两条带的
总宽加二，所有布局均合法。对幅界一的读数有
\[
        |E_\mu U_1U_2-E_{\mu'}U_1U_2|^2\le4 T_{\rm move}.
\]
在 (97) 取 \(k=2g_1l+C\) 且 \(C\) 固定充分大。第 85 轮的同盒热时上端
给 \(J\le S(R-1)\le O(R^2)\)，因为 \(S\) 取首根归一且递减。
故利用 \(l\ge\epsilon R\) 吸收多项式得到 (99)。
固定 \(\delta>0\) 换用逼近格步也成立，取 \(\delta=1\) 可避免取整。

这是**固定物理间隔**的必要信号；(93) 是**累积短步**的另一条必要信号。
(99) 未假设低窗向量有有界的单片代表。
它将完整的局域带交给三张片的一次排序试验，但尚未证明原 Wilson
提取中 \(T(l,1)\) 的严格正指数上端。
