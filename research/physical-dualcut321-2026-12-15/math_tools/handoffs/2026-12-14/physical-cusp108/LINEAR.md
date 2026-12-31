# 热秩乘立方首指数有界时，改读三个无穷方向的压强

沿用[本轮记号](README.md)和[原相接口](../physical-roofaudit100/BRIDGE.md)，定义
\[
      p_n=u_n^4P(\infty,\infty,\infty,u_n),\qquad
      b_n=u_n^4P(\infty,u_n,u_n,u_n).
\]
两者均从同一全无限密度起算，\(0\le p_n\le b_n\)。下述判据只在一个子列上加首指数条件，其他层不需 \(b_n\to0\)。

**判据。** 假设 \(\sup_n X_nJ_n<\infty\)。若有一列 \(n\to\infty\) 满足
\[
          b_n\to0,\qquad X_n b_n=O(1),\qquad X_n p_n\to0,            \tag{19}
\]
则有严格有限初值，所有指定支撑相共用正隙。即使沿这列 \(X_n b_n\) 远离零也适用。等价地，若无严格初值，则对每个固定 \(K<\infty\)，所有充分大的 \(n\) 满足
\[
       X_n b_n\le K\quad\Longrightarrow\quad b_n+X_n p_n\ge c_K>0.
                                                                    \tag{20}
\]
这里只使用同一表上已有的[逐尺度奇标记结论 (1)、(32)](../physical-mark107/README.md)。没有证明实际历史的 (19)。

## 1　只用长度大于一的形状

反设无严格初值。在 (19) 的子列内共同提取 \(G\) 及所需标记热权。只在空间所有轴大于一时有
\[
            0\le a_n(t,x,z)\le txz b_n\to0
                    \qquad(t,x,z>1\text{ 固定}).                    \tag{21}
\]
因此在这些截面上保留[本轮 §2](README.md) 的正谱和标记极限。对于更短的固定边，此时只用[面积审计 §1](../physical-areaaudit106/README.md) 的有界性。

取 \(t,x,z>1\)。此处和下文 \(\rho_n(t,x,z)=u_n^4P(\infty,u_nt,u_nx,u_nz)\)。有
\[
 \begin{split}
 \alpha(t,x,z)&=\lim_{L\to\infty}G(L,t,x,z)/L,\\
 0&\le\alpha(t,x,z)
       \le txz\liminf_n h_n\rho_n(t,x,z)\le K_0\,txz.               \tag{22}
 \end{split}
\]
先固定两个时长 \(L'>L\)，由 \(K_n\) 非增，
\[
 Z_n(L';t,x,z)-Z_n(L;t,x,z)
   \le (e^{(L'-L) a_n(t,x,z)}-1) Z_n(L;t,x,z).
\]
每个固定形状上 \(Z_n=h_n+O(1)\)，\(\sup h_n b_n=K_0<\infty\)（可删有限前缀）。取限后所有割线斜率给 (22) 上界。凸性给无穷处斜率存在。沿 \(L\) 作半移并换轴，除以 \(L\)，令 \(L\to\infty\)。由 (21) 及固定空间非零标记间隙，另一项指数衰减，故
\(\alpha(t,x,z)\ge\tfrac12\alpha(2t,x,z)\)。
三轴各自加倍，迭代给 \(\alpha(t,x,z)\ge 2^{-3k}\alpha(2^kt,2^kx,2^kz)\)。末项的 \(\alpha\) 由时长 \(2^k,2^{k+1}\) 的割线给下端 \(-O(2^{-k})\)，因在 \(n+k\) 层读两份普通迹时公共常数相消。每个 \(k\) 先固定。送 \(k\to\infty\) 即得非负性。

定义另两层一次系数
\[
 \beta(t,z)=\lim_{x\to\infty}\alpha(t,x,z)/x,\qquad
 \gamma(t)=\lim_{z\to\infty}\beta(t,z)/z .
\]
由逐轴凸性和线性上端可取，均非负。按[P3](../../2026-12-12/physical-thermal85/PRESSURE.md)，先放开 \(x\) 再放开 \(z\)，得
\[
  \rho_n(t,x,z)\le p_n+b_n(x^{-2}+z^{-2}),\qquad (t,x,z\ge1).
\]
故 (19) 给 \(\gamma(t)=0\) 对 \(t>1\) 成立。这里的两根长轴在 \(n\) 极限以后逐一送到无穷。没有互换压强的原先后极限。

## 2　一次系数也有收缩

以下只用 \(t,x,z>1\) 的极限形状。固定 \(z\)，令
\[
 d_1(t,x)=\alpha(t,x,z)-t\beta(x,z),\quad
 m_q(t,x)=\lim_{L\to\infty} H_x^{1/q}(t;x,L,z)/L .
\]
照[本轮 §2](README.md)将长轴平方改成一次，有
\[
 \lim_{L\to\infty}M(t;x,L,z)/L=d_1(t,x),\qquad
       t d_1,\quad t m_q,\quad t(2d_1-m_q)\quad\text{非负非增}.    \tag{23}
\]
这里列出必要变化。由 (22) 和凸性，在余下紧盒有 \(|G(L,t,x,z)|=O(L)\)。下端可统一用时间 \(L=1,2\) 两条割线外推，上端直接沿正轴用 (22)。三角比较在 \(L\) 一次归一后仍给有界性。[本轮 (9)](README.md) 在此只需沿长轴的渐近式。在长度 \(L\) 与 \(rL\) 之间用 R2 的短端 1，先送 \(n\to\infty\)，得到
\(T(rt;x,rL,z)\le T(rt(L-1)/(rL-1);x,L,z)\)。
再送 \(L\to\infty\)，右边的时间趋于 \(t\)。在 \(t>1\) 的紧段上 \(T/L\) 是一致有界的非负完全单调函数族，故可替换时间。以固定的 \(t_0>1\) 为起点比较，即给任何聚点 \(m(t)=O_{x,z}(1/t)\)。有理缝给 \(\alpha(t,x,z)-q^{-1}\alpha(qt,x,z)\)，因为短空间 \(qt\) 的非零标记热权在时间 \(L/q\) 指数衰减。取素数分母平均得 \(0\le d_1\le m\)。余项 \(d_1-m\) 凸，因为沿 \(t\) 二阶导数所减的 \(t\beta\) 为零，而原谱扣除标记后仍有非负二阶项。故 \(d_1=m\)。在倾斜空间中，\(G-H_x^{1/q}\) 凸且为 \(O(L)\)，于是 \(m_q\) 的极限存在。其余由上述长轴比较同时应用于两种非负权。这里无须倾斜截面的 \(h_n\) 乘独有首指数有界。

置
\[
 F_z(t)=t\beta(t,z),\qquad D_z(t)=d_1(t,t),\qquad
 P(t,x)=(t/x)d_1(t,x),\qquad Q_q(t,x)=(t/x)m_q(t,x).
\]
本页用 \(\gamma=0\)。\(F_z\) 非增由 \(td_1/x\) 令 \(x\to\infty\) 得到，且 \(P,Q_q,2P-Q_q\) 非负非增。省略 \(z\)，[本轮 (14)–(16)](README.md) 的同一代数给
\[
 \begin{split}
 P(t,x)&=F(t)-(t/x)^2 F(x)+(t/x)^2P(x,t),\\
 D(rt)&\le F(t)+r^{-2}D(t)\qquad(r\ge1),\\
 |Q_q(t,x)-F(t)+q^{-2}F(qt)|
     &\le (t/x)^2[D(t)+q^2D(qt)]\quad(q=2,4,\ x\ge q^2 t),\\
 Q_4(s,4s)&\le Q_2(s,4s).
 \end{split}
\]
换轴只在 \(x/q>1\) 使用。取 \(R\ge4,\ s=Rt,\ x=4s\)，由
\(Q_4(t,x)-Q_2(t,x)\le 2[P(t,x)-P(s,x)]\) 得
\[
 \tfrac{33}{16}F(s)
   \le 2F(t)+(4R)^{-2}[4D(t)+16D(4t)+4D(2t)] .
\]
因此
\[
 \begin{split}
 33F(Rt)&\le(32+20/R^2)F(t)+(6/R^2)D(t),\\
 F_z(8t)+D_z(8t)/100&\le(99/100)[F_z(t)+D_z(t)/100].                \tag{24}
 \end{split}
\]

## 3　在未来尺度上与奇标记冲突

固定 \(r>1\)，取 \(R=8^j r\) 逐次令 \(j\to\infty\)，均已在聚点表上。由 (24)，
\[
                 R\beta(R,r)\to0,\qquad D_r(R)\to0 .
\]
由 \(\beta\) 对称以及 \(F\) 单调，\(R^2\beta(R,R)\le rR\beta(R,r)\to0\)。再用 (23) 及 \(\alpha\) 的三轴对称性，
\[
 \begin{split}
 R\alpha(R,R,R)
  &\le R^2\beta(R,R)+r\alpha(r,R,R)\\
  &=R^2\beta(R,R)+rR\beta(R,r)+rD_r(R)\longrightarrow0 .
 \end{split}                                                        \tag{25}
\]

**只在子列上用首指数。** 令 \(r=2\)。若全尾 \(b_n\to0\)，可直接用[等面积 (19)](../physical-dilate106/AREA.md) 得
\[
  G(4R,R,R,R)-G(2R,2R,R,R)
     \le4R[\alpha(R,R,R)-\tfrac12\alpha(2R,R,R)]
     \le4R\alpha(R,R,R).
\]
与[逐尺度 (32)](../physical-mark107/README.md) 在 \(n+3j\) 层的统一正下端冲突。

只给 (19) 时再作一次对角选择。令 \(s_j=8^j\)，取选定子列中足够大的 \(n(j)\)，使 \(s_j^4 b_{n(j)}\le1/j\)，且对整数 \(2\le L\le j\)，
\[
 \begin{split}
 &Z_{n(j)}(s_j L;R,R,R)-Z_{n(j)}(s_j;r s_j,r s_j,r s_j)\\
 &\qquad \le G(s_jL,R,R,R)-G(s_j,R,R,R)+1/j\\
 &\qquad \le s_j(L-1)\alpha(R,R,R)+1/j .
 \end{split}
\]
这是有限个固定形状和 (22) 的凸割线。两项的 \(R=r s_j\) 相同。令 \(m_j=n(j)+3j\)，则每个固定正空间 \(S\) 最终有
\(a_{m_j}(S)\le s_j^4\operatorname{vol}(S)b_{n(j)}\to0\)。
因此 \(m_j\) 的任一共同聚点 \(\widetilde G\) 可用等面积式的全部正实短端，由 (25) 得
\(\widetilde G(L,r,r,r)\le\widetilde G(1,r,r,r)\) 于每个正整数 \(L\) 成立，凸性给全部 \(L\ge1\)。

另一方面，对任一固定空间 \(\widetilde G(L,S)\ge-O_S(1+\log L)\)。确实由等面积式，每次把最长边减半、最短边加倍，若两者比大于二，普通迹剩余不增。四根边的二进对数小数部分不变，最大最小差非增，平方和严格下降，因此有限步后四边可比。末盒减去对应层的 \(h\) 后有界，各层 \(h\) 的差为 \(O(1+\log L)\)。这里每次先固定 \(L\)，然后才用层移。

于是等面积式中
\[
 \frac{\widetilde G(L,r,r,r)-\widetilde G(L/2,2r,r,r)}{L}
\]
在 \(L\to\infty\) 的上极限至多为零，却非减且在 \(L=2r\) 为零。这和逐尺度 (32) 在 \(L=4r\) 的正下端冲突，证明 (19)–(20)。本轮主情形 \(b_n\to0\) 下，(20) 右侧可只保留 \(X_n p_n\)，把常数缩小一半。
