# 固定一根周期，把热压指数夹在 \(m/2\) 与 \(m\) 之间

本页补全[同轮整数平台 (C3)](../physical-angle85/CROWD.md)的另一面。固定[P2](PRESSURE.md)中的形状表 \(P\)，\(P(\infty^4)=0\)。写
\(F({\bf l})=(\prod l_i)P({\bf l})\)，\(Z=\exp F\)。本页的前提为某个正整数 \(k\) 满足
\[
           \sup_{{\bf x}\in[1,2]^4}|Z(T{\bf x})-k|
                    \longrightarrow0\qquad(T\to\infty).
\]
[FINITE](FINITE.md) 的充分条件可以保证这一前提。尚未对十月所有实际原参数证明此前提。

能量 \(E_i({\bf L})\) 从零开始，按重数排，空位取无穷。令 \(m=\liminf_{r\to\infty}E_{k+1}(r,r,r)\)。由[同轮 (C4)](../physical-angle85/CROWD.md) 有 \(m>0\)，允许 \(+\infty\)。用[同轮刚性 (R1)](../physical-angle85/RIGID.md) 可把下极限换成极限。令 \(\gamma(t)=-t^{-1}\log e_P(t)\)，取 \(-\log 0=+\infty\)。则
\[
 \boxed{\quad
 \begin{array}{ll}
 k=1:&\lim_{t\to\infty}\gamma(t)=m,\\
 k\ge2:&m/2\le\displaystyle\liminf_{t\to\infty}\gamma(t)
             \le\displaystyle\limsup_{t\to\infty}\gamma(t)\le m .
 \end{array}\quad}                                                 \tag{B1}
\]
左侧来自 (C3)。本页证明上端。若暂不使用刚性，仍有 \(\liminf \gamma\le m\)，故单态时的下极限仍精确。第 4 节给 \(k=8\) 下任意 \(\gamma\in[m/2,m]\) 的共同四轴正谱例子。不能据这些结论将指定物理相的谱底认作热压指数。

## 1　固定一根空间轴的外幂递推

取 \(h=k+1\)，\(D,C_k\) 如 [THREE §5](THREE.md)。以 \(\delta(v;{\bf L})\) 表示时长 \(v\) 的热谱概率的 \(h\) 阶初等对称和。固定一个充分大的 \(t\)，在整个加倍过程中让一根空间周期保持为 \(t\)。取
\[
 M_t(v)=\max_{1\le i,j\le 2D}\delta(v;t,iv,jv).
\]
\(i,j\) 为整数。存在 \(\sigma>0,t_0\) 对全部 \(v\ge t\ge t_0\) 满足
\[
                    C_k M_t(v)\le e^{-\sigma v}.                    \tag{B2}
\]
为证，先在 \(v\in[t,2t]\) 用 (C4)。所有形状按 \(t\) 缩放后都在一个固定紧区间内，在 \(t\) 时且每个相应空间上，第 \(k\) 项之后的总真空归一权至多 \(Ce^{-c t}\)。在 \(v\ge t\) 时同一上端仍成立。抽 \(h\) 个编号且全部互异必抽到一次尾，\(\delta\) 至多 \(h Ce^{-ct}\)。这给统一的初始 \(\sigma\)。

由[外幂 (47)–(51)](../physical-cooling85/EXTERIOR.md)及[矩估计 (57)](../physical-cooling85/MOMENTS.md)，只须在时长加倍后沿两根空间轴各做一次有限扩张，
\[
                C_k M_t(2v)\le (C_k M_t(v))^2 .
\]
确实，时长加倍后 \(1,\ldots,D\) 号周期间已有平方上端。每次换轴和作 (49) 时，周期 \(t\) 与另一根空间轴都原样保留。所需 \(n\le h\le D\) 的那列出现在正在扩张的轴上，不要求第四根固定周期也是当前热时长的整数倍。使用原三轴常数 \(C_k\) 足够。任取 \(v\ge t\)，先以 \(v/2^a\in[t,2t]\) 为起点再迭代即可，证明 (B2)。

设 \(\rho_i\) 是对应的概率。由[外幂尾界 (46)](../physical-cooling85/EXTERIOR.md)
\[
 q=\sum_{i>k}\rho_i\le(h!\delta)^{1/k},\qquad
 \rho_1\ge(1-q)/k,\qquad
 S_{t,v,v}(v)\le\log k+C e^{-\sigma v/k}.                         \tag{B3}
\]
最后一式用了 \(S=-\log\rho_1\)。这里保留准确的 \(\log k\) 很重要。

## 2　把同一根周期留到热力学极限

在 \(v\ge t\ge t_0,\ Y\in\{v,2v\}\) 上，选整数
\[
               l=\left\lfloor e^{\sigma v/(2D)}\right\rfloor .
\]
按[矩估计 (57)](../physical-cooling85/MOMENTS.md)和 (B2)，
\(\delta(v;t,lv,Y)\le C (1+l)^D e^{-\sigma v}\le C'e^{-\sigma v/2}\)。
故 \(S_{t,lv,Y}(v)\le\log(2k)\)。同样 \(S_{t,2v,Y}(lv)\le S_{t,2v,Y}(v)\le\log(2k)\)。

令 \(V=l v^2 tY\)。由于 \(F\) 是同一矩形的对数迹，以下三项有共同的压强减法，
\[
 \begin{split}
      F(v;t,lv,Y)&\ge V P(v,t,\infty,Y),\\
      F(2v;t,lv,Y)&\le 2V P(2v,t,\infty,Y)+\log(2k),\\
      F(v;t,lv,Y)-\tfrac12 F(2v;t,lv,Y)&\le\log(2k).
 \end{split}
\]
前两行都按 \(lv\) 作热时长，末行按 \(v,2v\) 作热时长消去仿射项。故
\[
 0\le P(v,t,\infty,Y)-P(2v,t,\infty,Y)
                 \le \tfrac32\log(2k)/V.
\]
依次把 \(P(t,\infty,v,v)\) 中两个 \(v\) 加倍，再沿 \(v,2v,4v,\ldots\) 求和。令 \(v=r\) 得
\[
 \boxed{\qquad
  0\le t r^3\big[P(t,\infty,r,r)-P(t,\infty,\infty,\infty)\big]
                  \le C e^{-\sigma r/(2D)}\qquad(r\ge t\ge t_0).
   \qquad}                                                       \tag{B4}
\]
这里先固定 \(t\)，送长空间轴到无穷。费用的指数在空间长边 \(r\) 上，常数对 \(t\ge t_0\) 一致。

## 3　真低谱向无限空间热压提供下端

交换热时长 \(t\) 和一根空间边 \(r\)，
\[
   F(t;r,r,r)=t r^3P(t,\infty,r,r)+S_{t,r,r}(r).
\]
以 (B3)、(B4) 夹住右边，得到对所有 \(r\ge t\ge t_0\)
\[
 \boxed{\qquad 0\le F(t;r,r,r)-r^3 e_P(t)
                             \le \log k+C e^{-c r} .\qquad}        \tag{B5}
\]
左端只用压强单调。若改用 \(S_{r,r,r}(t)\) 取代 \(F\)，右端照用，左端改为 \(-C e^{-c r}\)。这由 (C4) 在空间等边盒的第一项给
\(0\le t r^3P(\infty,r,r,r)\le C e^{-c r}\)。因此单态时有限空间误差在整个 \(r\ge t\ge t_0\) 区域都可按 \(r\) 指数估计。

仍用 (C4)，在原时长 \(t\le r\) 上头 \(k\) 项各自贡献至少 \(1-C e^{-c r}\)。首指数非负，第 \(k+1\) 项贡献至少 \(e^{-t E_{k+1}(r,r,r)}\)。所以
\[
 F(t;r,r,r)\ge\log k+\frac{e^{-t E_{k+1}(r,r,r)}}{2k}-C'e^{-c'r}.
\]
这里用 \(0\le z\le1\) 时 \(\log(k+z)\ge\log k+z/(2k)\)。与 (B5) 相减，把常数适当放大和指数适当缩小，即得
\[
 \boxed{\quad
     r^3 e_P(t)\ \ge\
       \frac{1}{2k}e^{-t E_{k+1}(r,r,r)}-C e^{-c r}
                 \qquad(r\ge t\ge t_0).\quad}                     \tag{B6}
\]
没有将按重数计的 \(k\) 个项当成精确简并，也没有把 \(\log k\) 直接除以空间体积当作低温上端。

若 \(m<\infty\)，取固定 \(A>1\) 使 \(c A>m\)。按刚性令 \(r=A t\)，则 \(E_{k+1}(r,r,r)\to m\)。第二项在第一项前指数可忽略。先取 \(t\to\infty\) 即得 \(\limsup\gamma\le m\)。若只知下极限，取 \(r_i\to\infty\) 达到下极限，令 \(t_i=r_i/A\)，同样得 \(\liminf\gamma\le m\)。若 \(m=\infty\)，由 (C3) 已有所有固定指数。以上证明 (B1)。

## 4　整个区间都能取到

给定 \(0<m<\infty\) 和 \(m/2\le\mu\le m\)。取[同轮偶投影例](../physical-angle85/PARITY.md)的 \(Z^{(\mu)}\)，另取该页 (P1) 中质量为 \(m\)、四个符号都为零的一项 \(Z_0^{(m)}\)，不乘 \(1/2\)。取两张表的乘积
\[
                        Z=Z^{(\mu)} Z_0^{(m)}.
\]
后者在任意时间方向都是无投影普通玻色迹，首级单重，真空以上能量从 \(m\) 起，有动量零单占据项精确达到 \(m\)。余下每一项是按非负整数占据相加的通常能量。两张表都满足该页第 3 节的联合短时次数，乘积的熵上端相加。等边大盒上第二因子趋于 1，第一因子趋于 8，故整数为 8。

乘积谱按两个独立编号求和。最前八个为偶投影的八个空占据态和第二因子真空，分裂指数小。其余能量至少 \(\min(2\mu,m)=m\)，且第二因子在首个空占据态上加一个零动量量子即可达到。因此大等边盒 \(E_9=m\)。无限空间热压是两种质量的普通玻色热压之和，由该页积分式可知指数为 \(\min(\mu,m)=\mu\)。于是同一 \(k=8\) 可以连续实现 (B1) 的全部区间。若 \(k=1\)，单取第二因子就给两端相等的例子。这些是形状表反例，没有构造相应的十月 Wilson 场。
