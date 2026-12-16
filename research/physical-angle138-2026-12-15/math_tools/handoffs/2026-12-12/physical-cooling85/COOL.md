# 热压的零温极限和一阶衰减

## 1　单轴伸缩

取 [ANGLE](ANGLE.md) 的任一形状表 \(p\)，\(W=yz\)。沿一根真实空间轴由 \(x\) 增到 \(X\)。由 (2) 左式，令 \(a_*=(x-r)/(X-r)\)，有
\[
 E_j(X)\ge a_* E_j(x)-[g(r)-g(X)]+a_*[g(r)-g(x)] .
\]
所有项使用同一序号，求迹得
\[
       S_{X,y,z}(t)
           \le S_{x,y,z}(a_*t)+t[g(r)-g(X)] .                     \tag{7}
\]
写 \(s(t;y,z)=\lim_{X\to\infty} S_{X,y,z}(t)/(XW)\)，它就是
\[
             t[p(t,\infty,y,z)-p(\infty,\infty,y,z)] .
\]
固定 \(r>0\) 及 \(0<\theta<1\)，取 \(x=r+\theta(X-r)\)。在 (7) 除以 \(XW\)，令 \(X\to\infty\)。对固定 \(y,z\) 右端末项趋零，无需任何低温渐近假设。由此
\[
 \boxed{\qquad t\,s(t;y,z)\le u\,s(u;y,z),\qquad 0<u<t.\qquad}    \tag{8}
\]
即使 \(y,z\) 极小为正，单调性本身也成立。\(y,z\ge1\) 时，只用第 84 轮在 \(u=1\) 的共同常数，得到 \(s(t;y,z)\le C/t\)。放开一条或两条余轴，同一结论继续成立。故
\[
        0\le e_p(t)=t\,p(t,\infty,\infty,\infty)\le C/t
                        \qquad(t\ge1).                           \tag{9}
\]
这一步先在真实热熵紧性给出的连续形状表内扩大横截面，未在未细化的单一格距上假设 (8)。此处的 \(p\) 已减去同格四维无限体积压强。

## 2　四边同时长，最后一根也不收对数

有至少一个无限周期、其余周期至少为 \(T\ge1\) 时，将其余有限周期依次放开。每放开一根长度 \(x\)，由 (8) 付 \(C/x^2\)。故
\[
               p(\infty,T,T,T)\le3C/T^2 .
\]
令 \(G(T)=p(T,T,T,T)\)。保持另外三根周期不变，其中每根均在 \([T/2,T]\)。把长为 \(T\) 的一根改成 \(T/2\)。此时
\[
     T p(T,\mathbf L)
     \le (T/2)p(T/2,\mathbf L)+(T/2)p(\infty,\mathbf L),
\]
因为 \(S_{\bf L}(T)\le S_{\bf L}(T/2)\)。对 \(T\ge2\)，每次的最后一项只涉及三个有限周期，\(p(\infty,\mathbf L)\le12 C/T^2\)。四根一起做完，
\[
 G(T)\le 2^{-4}G(T/2)+(1-2^{-4})12 C/T^2 .
\]
初始 \([1,2]\) 由第 84 轮上端控制。将两边乘 \(T^2\) 后前项系数为 \(1/4\)，迭代并用各轴单调性即得
\[
   0\le p(l_1,l_2,l_3,l_4)\le C'(\min l_i)^{-2}
                            \quad(\min l_i\ge1).                 \tag{10}
\]
从而对 \(t\ge1,\ L_{\min}=\min_i L_i\ge1\)，
\[
 \boxed{\ \frac{S_{\mathbf L}(t)}{V}
       \le\frac{C'}{\min(t,L_{\min})},\qquad
          \frac{H_{\mathbf L}(t)}{V}
       \le\frac{C''}{\min(t,L_{\min})}.\ }                       \tag{11}
\]
先取 \(t\le L_{\min}\) 用 (10)，更长用单调性。在 \(t\ge2\) 时熵用 \(H(t)\le2S(t/2)\)，在 \([1,2]\) 用第 84 轮。空间周期的下限可改成任意固定正数。这里的熵只由这一形状族的固定盒能量多重集定义。

## 3　指定物理盒和两次提取

对原构造固定 \(R\)，先取任一细化子列。由[矩形上端](../physical-density84/RECTANGLE.md)、[形状紧性](../physical-audit84/PROFILE.md)，减去每个同格的 \(p_\infty\) 后，能再取一列使全部正实形状收敛到上述 \(p\)，包括任意子集的周期取 \(+\infty\) 的端点。[SCALES (A44)](../physical-audit84/SCALES.md) 的逐轴导数上端使这些端点一致可近似。沿给定实时间，指数谱和与导数先按同页和 [COUNT](../physical-density84/COUNT.md) 收敛，故 (8)–(11) 对每个此类聚点同时有效。常数不依赖 \(R\)、子列或 \(p\)。极限形状表无需唯一。于是
\[
 \limsup_N\sup_{t\ge1}
  \frac{\min(t,R)}{R^3}H_{R,N}(t)\le C'',\qquad
 \limsup_N J_{R,N}(t)\le C' R^3/t\quad(1\le t\le R).
                                                                    \tag{12}
\]
第一式 \(H_{R,N}\) 取同一 \(R^3\) 盒。要在细化极限内取上确界，只需在 \([1,R]\) 上控制，因 \(H\) 在其后非增。该紧区间内每个子列都可再取谱和及一阶导数一致收敛的子列。由相同理由，第二式可对 \(t\) 一致。**没有给出使误差达到指定精度的最小 \(N(R)\)。**

在物理团簇尺度 \(\Xi_{R,N}(\mathbf u)=R[p_N(R\mathbf u)-p_{\infty,R,N}]\) 上，(10) 给出同序列全部极限 \(Q=0\)，因为在 \(\min u_i\ge\alpha>0\) 上先细化后其绝对值至多 \(C'/(\alpha^2 R)\)。因此 [A49](../physical-audit84/SCALES.md) 中的 \(a_Q\) 及 \(\rho_P\) 均为零。尤其
\[
 \begin{split}
    j_*(t)&=\min_{(P,Q)\in\mathcal K}e_P(t)
               =\liminf_R\liminf_N e_{R,N}(t)
                      \le C/t,\\
    \frac{J_{R,N}(t)}{R^3}&=e_{R,N}(t)+O(1/R)
                \quad\hbox{先细化，且 }1\le t\le R.              \tag{13}
 \end{split}
\]
第二行指固定 \(R\) 对误差绝对值先取 \(\limsup_N\)，并可对整格 \(t\) 取上确界。证明中 \(S_R(2R-t),S_R(R)\) 都为 \(O(R^2)\)。对于短项，从 \(p(t,R,R,R)\) 沿空间轴放开到 \(p(t,\infty,\infty,\infty)\) 时，每项代价是把 \(R\) 作时间的 \(S(R)/(RV_\perp)\)，其横截面中有长度 \(t\)，用 (11) 得 \(O(1/(Rt))\)，乘回 \(t\)。真空项只需 (10) 的 \(O(1/R^2)\)。对趋向非格点的实数 \(t\) 可用第 84 轮的谱插值。

## 4　低能计数和剩余问题

对固定形状族，其能量密度不超过 \(u\) 的态数有
\[
    \frac1V\log\#\{E_j\le uV\}
       \le \inf_{1\le t\le L_{\min}} (C'/t+t u)
       \le C_1(\sqrt u+1/L_{\min}),\quad 0\le u\le1.              \tag{14}
\]
取 \(t=\min(L_{\min},u^{-1/2})\)，\(u=0\) 时取 \(L_{\min}\)。在原 \(R^3\) 上，第一式的上端也直接对固定 \(R\) 的 \(\limsup_N\) 成立，包含所有扇区，无需排除阈值原子。在体积极限低能熵密度趋于零，比仅知有界更强。[第 84 轮低能计数公式](../physical-audit84/COUNT.md)中欲付正指数，仍应把 \(\sqrt u\) 加强到 \(O(u\log(1/u))\)，或沿适合的时距列直接给 \(e_P(t)\) 的正指数上端。四轴正热迹和 (11) 允许无隙，见[四轴例](../physical-density84/FOUR.md)。
