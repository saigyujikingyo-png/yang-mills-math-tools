# 真实三片沿弧对调，只付配分函数的弯曲

本节采用工具侧提出的截断对数法，并在同一个原裸作用上同时处理三个邻近周期。全程保留正格点转移，不需要分数步的核有逐点正性。

## 1　消去截距和切线

设 \(T\) 为固定格距 \(a\) 上的含 Gauss 投影的正自伴一步转移，按最大本征值归一。正整步有逐点正的实核。令
\[
 K_l=T^{l/a},\quad S(l)=\log\operatorname{Tr}K_l,\qquad
             J_R(t)=S(t)+S(2R-t)-2S(R).
\]
在 \(t\le r\le 2R-t\) 内另取时间周期 \(r\)，不改变空间、耦合或步长。令
\[
 m_r=-S'(r),\quad C_u=e^{m_ru}K_u,\quad
 Z_r=\operatorname{Tr} C_r,\quad D_u=C_u/\sqrt{Z_r},\quad
 L_r(u)=S(u)-S(r)+m_r(u-r).
\]
由谱凸性 \(L_r(u)\ge0\)，且
\[
   \|D_u\|_{\rm HS}^2=e^{L_r(2u)},\qquad
   \log[\operatorname{Tr} C_u/Z_r]=L_r(u).                         \tag{1}
\]
\(S(r)\) 和 \(m_r\) 可随细化发散。在任何 \(J_R(t)\le J_*\) 的细格子列上，\(L_R\) 在 \([t,2R-t]\) 均介于 0 与 \(J_*\)。若 \(|r-R|\le1/4,\ t+10<R\)，则在同一区间 \(L_r\le 4 J_*\)。这由 \(L_r\) 是将 \(L_R\) 在 \(r\) 减去切线及 \(|L_R'(r)|\le J_* /(R-t-1/4)\) 得到。

令 \(u,v\) 是格步对齐的弧长，\(u<v\le r/2\)。要求 \([2u,2v]\) 及其关于 \(r\) 的反射均与 \([t,2R-t]\) 的两端有固定余量。在 \(l=u,u+a,\dots,v-a\) 设
\[
 \begin{split}
 \omega_l(x,x',y)&=D_l(y,x)\,C_a(x,x')\,D_{r-l-a}(x',y),\\
 \omega_l^\top(x,x',y)&=\omega_l(x',x,y),\\
 H_l^2&=\int(\sqrt{\omega_l}-\sqrt{\omega_l^\top})^2 .
 \end{split}                                                       \tag{2}
\]
\(\omega_l\) 是原热圆三个完整空间片的真实概率，指数倾斜因三段总长为 \(r\) 自动消掉。积分按三张空间片的乘积 Haar 计。

**结论。** 对上述任一固定盒上的任一 \(J_*\) 及余量，有
\[
 \boxed{\quad
  \sum_{l=u}^{v-a} H_l^2
       \le \tfrac12\big[L_r(2u)+L_r(2r-2v)\big]
                         +O_{R,J_*}\big(a(1+|\log a|)\big)
       \le \tfrac12 J_r(2u)+o_R(1).
       \quad}                                                      \tag{3}
\]
求和步长总为 \(a\)。最后一步因 \(v\le r/2\) 及 \(L_r\) 在 \(r\) 右侧递增。\(O_{R,J_*}\) 还可依赖余量。下证的常数不依赖 \(\|C_a\|\) 的单独上端。

## 2　小分母只花二阶余量

对固定的 \(l\)，记
\[
 F=D_l,\quad G=D_{r-l-a},\qquad
 F_+=D_{l+a},\quad G_+=D_{r-l},\qquad
 p=F G_+,\quad p'=F_+ G.
\]
这里用点态乘法。\(p,p'\) 分别为 \((x,y),(x',y)\) 的边缘。两个实格点在固定有余量的区间内时，存在同一非负包络 \(B(x,y)\)，\(\|B\|_2\le C_{R,J_*}\)，使
\[
 \begin{gathered}
   0\le F,G,F_+,G_+\le B,\qquad
   |F_+-F|\le C(a\sqrt{FB}+a^2 B),\\
   |G_+-G|\le C(a\sqrt{GB}+a^2 B).                                \tag{4}
 \end{gathered}
\]
由 (1)，实部有余量的谱幂在 Hilbert–Schmidt 空间解析有界，虚幂范数至多一。对核及其前两阶导数，用各实区间左端值的模加上下一阶导数模的实积分构造共同包络。对实格点值 \(F\)，在导数下降方向取邻点距离 \(h\)，用该点非负得 \(|F'|\le F/h+hB/2\)。\(h\) 取 \(\sqrt{F/B}\) 向上格点取整，截在固定余量内，最小取 \(a\)。超余量时直接用一阶包络。一步 Taylor 即得 (4)。核的代表元可按每个有限格的有限多个时间点取共同满测集。

令
\[
    \phi=\operatorname{clip}(\log(F/G),-2|\log a|,2|\log a|).
\]
取坏集 \(\mathcal N=\{\min(F,G)\le a^2 B\}\)。由 (4)，在此集上 \(p+p'\le C a^2 B^2\)。外部的对数不需截断。由于
\(\log(\omega_l/\omega_l^\top)=\log(F/G)(x,y)-\log(F/G)(x',y)\)，
截断后两因子
\[
      (\omega_l-\omega_l^\top)\big(\phi(x,y)-\phi(x',y)\big)
\]
的乘积仍处处非负。两个坐标均在好集时，乘积至少为 \(4(\sqrt{\omega_l}-\sqrt{\omega_l^\top})^2\)，用
\((p-q)\log(p/q)\ge4(\sqrt p-\sqrt q)^2\)。若任一在坏集，遗漏的平方和积分至多 \(2\int_{\mathcal N}(p+p')\)。由交换对称，
\[
           H_l^2\le\tfrac12\int(p-p')\phi+O_{R,J_*}(a^2).          \tag{5}
\]

## 3　精确线性项与两个非负熵

用
\[
  g_l=\int D_l D_{r-l}\log(D_l/D_{r-l}).
\]
在好集，
\[
 \begin{split}
  p\log(F/G_+)-p'\log(F_+/G)
    &=(p-p')\phi + F G_+\log(G/G_+)+G F_+\log(F/F_+)\\
    &=(p-p')\phi+F(G-G_+)+G(F-F_+)+O(a^2 B^2).
 \end{split}
\]
第二步可用全区间 \(0\le z\log z-z+1\le (z-1)^2\)，取 \(z=G_+/G\) 或 \(F_+/F\)，再用 (4)。在坏集，以上第二行与左端各项的绝对值总和为 \(O(a^2(1+|\log a|)B^2)\)。这是因为 \(0\le p,p'\le Ca^2 B^2\) 且分子分母各自不超过 \(B\)，有 \(|p\log(F/G_+)|\le p|\log(p/B^2)|\)，另一项相同。不能直接给未截的孤立对数设下界。

积分时两个线性项各自恰为
\[
       \int F(G-G_+)=\int G(F-F_+)
                    =\operatorname{Tr} C_{r-a}/Z_r-1
                    =e^{L_r(r-a)}-1\ge0.                           \tag{6}
\]
若不用倾斜，就必须保留 (6) 扣除原真空归一热迹的线性斜率。现在 (5) 给
\[
 H_l^2\le (g_l-g_{l+a})/2+O_{R,J_*}(a^2(1+|\log a|)).
\]
对 \(p_j=D_jD_{r-j}\) 与两平方密度的相对熵为
\[
 \begin{split}
 D_{\rm KL}(p_j\,\Vert\,D_j^2 e^{-L_r(2j)})&=L_r(2j)-g_j,\\
 D_{\rm KL}(p_j\,\Vert\,D_{r-j}^2 e^{-L_r(2r-2j)})&=L_r(2r-2j)+g_j .
 \end{split}
\]
沿格点望远镜后，上控首项 \(g_u\) 与末项 \(-g_v\) 即得 (3)。标量 \(g_l\) 这里使用了 \(m_r\) 斜率，与[第 61 轮](../relative-pressure61/PRESSURE.md)差一个显式的仿射项。

## 4　三圈混合

在[同一混合得分 (F1)–(F4)](../innovations62/FISHER.md) 中，取 \(s=2+a\lceil t/(2a)\rceil\)，\(t\le K\log R\)，\(0<\sigma\le1/4\) 为整数格步。四个分支 \(i,j=0,1\) 对应
\[
  r=R+(i+j-1)\sigma,\qquad u=s+i\sigma,\qquad v=u+1.
\]
原混合中用 \(m_R\) 作共同倾斜。给定分支后是真正的一张 \(r\) 圆，故可在 (2) 对每一支单独用 \(m_r\)。每个分支的 \(2u\) 在 \([t,R]\)，\(2r-2u\) 在 \([R,2R-t]\)。由 \(L_R\) 在两侧的单调性，
\[
 J_r(2u)=L_R(2u)+L_R(2r-2u)-2L_R(r)\le J_R(t).
\]
分支权与 \(l\) 无关，平方 Hellinger 距离联合凸。故 (F4) 可取 \(C_0=1/2\)，误差在该 \(\sigma\) 的范围内一致。**长圆的绝对熵和线性斜率均没有出现在 (3) 的账上。** 这里只证明三片的交换费用；任意贴有标签的多片条件熵不随之成立。
