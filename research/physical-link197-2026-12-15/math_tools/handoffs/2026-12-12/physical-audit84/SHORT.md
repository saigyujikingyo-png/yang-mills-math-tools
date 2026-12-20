# 同一裸作用在可比矩形上的短时热迹

本页使用同轮 [BRIDGE](../physical-axis84/BRIDGE.md)、[RECURSION](../physical-axis84/RECURSION.md)、[AXIS](../physical-codim84/AXIS.md) 和本稿 [TILT](TILT.md)。先固定十月原 \(G.\mathrm{Simple}\) 并假设紧、连通、单连通。[ALL](ALL.md) 用 (A25) 替换本页的 (A16)，将结论推广至十月全部群。

## 1　结论

在十月原方体的物理边长 \(R=\mathrm{period}(p)\)、格距 \(d_N^{-1}\) 和裸耦合 \(\beta_N=A.\beta(N,p,N)\) 不变时，给三个横截面周期 \(\mathbf L\) 满足
\[
          \alpha R\le L_i\le A R,\quad L_i d_N\in\mathbb N,
                       \qquad 0<\alpha\le1\le A .
\]
时间方向任选。记 \(T\) 为横截面上的原 Gauss 转移，令
\[
 S_{\bf L}(t)=\log\operatorname{Tr}(T/\|T\|)^{t d_N},\quad
 \rho_t=e^{-S_{\bf L}(t)}(T/\|T\|)^{t d_N},\quad
 H_{\bf L}(t)=-\operatorname{Tr}\rho_t\log\rho_t.
\]
下文可略去下标。存在 \(C,a_*<\infty\)，只依赖群、时钟、核、\(\alpha,A\)，使得对所有 \(N,p\) 以及全部实数 \(t>0\)，写 \(h=1+t^{-1}\)，有
\[
 \boxed{\quad 0\le S_{\bf L}(t)\le H_{\bf L}(t)
          \le C R^3 h^3(1+\log h)^{a_*}.\quad}                     \tag{A13}
\]
对任意两个四边均在同样范围内、各自原格对齐的盒，有
\[
 \boxed{\quad |p_N({\bf l})-p_N({\bf l}')|\le C/R,\qquad
 V({\bf l})=V({\bf l}')\ \Longrightarrow\
 |F_N({\bf l})-F_N({\bf l}')|\le C R^3.\quad}                     \tag{A14}
\]
这里 \(p_N,F_N,V\) 的定义见 [RECT](RECT.md)。没有把不同 \(p\) 所定的裸作用相互比较。分数步只对转移正谱取幂。格上时间圈配分仍限于真实整数格步。常数允许依赖长宽比范围，不包括任意一个横向周期与 \(R\) 的比值趋零的断言。

## 2　很粗的格和小于一步的时间

先对任意允许的紧群给出无需换带的一致式
\[
 H_{\bf L}(t)\le 2S_{\bf L}(t/2)
       \le C (R d_N)^3[1+b_N+\log^+(1/(t d_N))].                 \tag{A15}
\]
把单边电核写为 \(e^{-\beta}e^{\beta\langle v(g),v(g')\rangle}\)，\(v(g)\) 是原酉嵌入实化后归一化的单位向量，维数 \(D\) 固定。截到 \(m\) 次的正项和秩至多 \(\binom{D+m}{D}\)，因为只用次数不超过 \(m\) 的实单项式。尾项算子范数不超过其对角迹
\(e^{-\beta}\sum_{r>m}\beta^r/r!\le 2^{-m}\)（\(m\ge2e\beta+1\)）。全部本征值不超过一。按这些秩分层求和，\(0<u\le1\) 时单边核的 \(u\) 次幂迹至多
\[
     C(1+\beta)^{D+1}+C\sum_{m\ge1}(m+1)^D2^{-u m}
      \le C[(1+\beta)^{D+1}+u^{-(D+1)}].
\]
完整转移在电核张量积两侧乘磁权和 Gauss，都是收缩，逐个奇异值只降。归一前取常数试函数给 \(\|T\|\ge e^{-C\beta(R d_N)^3}\)。以 \(u=\min(1,t d_N/2)\)，原 \(S\) 单调，得到 (A15) 第二个上端。对正时刻谱指数尾足以求导，\(S''\) 为能量方差，\(H=S-tS'\) 非增。用 \(t\) 的切线在 \(t/2\) 处给 \(H(t)\le2S(t/2)-S(t)\)，即第一式。

## 3　从条件熵返回短时间，切口尺度随时钟移动

先处理同一参考盒上的一条时间轴，周期记 \(B\in[\alpha R,A R]\)。四周期先取 \(4/d_v\) 的整倍数，\(v\) 为与 \(R,N,t\) 无关的充分大常数，使 \(4/d_v\le\alpha/8\)。假定该盒有 [TILT 第二行 (T)](TILT.md)，即任意顶层倾斜律和任意布局有
\[
                {\cal T}_j(\nu)\le C_T b_j^a(D_\nu+R^4).          \tag{A16}
\]
这里只用 (A16) 于足够大的 \(j\)，门槛与 \(R,N\) 无关。

先找最小 \(w\ge v\) 使 \(t_*=4/d_w\le t\)。这给 \(t_*\le B\)，且
\[
               t_*^{-1}\le C h(1+\log h).
\]
若 \(w>v\)，用 \(d_{w-1}<4/t\) 及 \(L_{w-1}=d_w/d_{w-1}\le \log b_{w-1}\) 即得。以下时钟中的 \(L_j\) 与横截面 \({\bf L}\) 的分量分开使用。

**切口。** 取固定 \(P=320\)，在足够深的层定义
\[
 f(j)=\max\{i:d_i\le d_j/b_j^P\},\qquad \lambda_j=d_{f(j)}^{-1},
 \qquad
 r_j=\begin{cases}
 \lambda_j/5& f(j)=f(j-1),\\
 \lambda_j& f(j)>f(j-1).
 \end{cases}                                                      \tag{A17}
\]
十月 [Fits](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L97-L119) 的 sameFactor、monotoneL、mono 给 \(L_j\) 单调，logCost 和 deep 给 \(L_j\to\infty\)。又 \(b_{j+1}/b_j\to1\)。故 \(f(j)<j\) 单调趋于无穷，并且
\[
 \frac{d_{j+2}/b_{j+2}^P}{d_j/b_j^P}\ \ge\ L_{f(j)}
\]
在尾层成立，从而 \(f(j+2)\ge f(j)+1\)。在平台只能停一次，跳跃时 \(L_{f(j)}\ge25\)，故 \(r_{j+1}\le r_j/5\)。最大性给
\[
 \frac{b_j^P}{d_j}\le\lambda_j\le
      \frac{b_j^P\log b_j}{d_j},\qquad
 \frac{b_j^{301}}{d_{j-1}}=o(r_j),\qquad
 \sum_{j>m}3^{j-m-1}b_j^a\lambda_j
          \le C_a b_m^{P+a+1}/d_m .                               \tag{A18}
\]
最后一式用 \(3b_{j+1}^{P+a+1}/(L_j b_j^{P+a+1})\le1/2\) 对上界求和。这样不必把 \(d_m\) 提到 \(t^{-2}\) 附近。

取 \(m\) 为超过全部固定门槛且满足
\[
                  d_m\ge C_* h(1+\log h)^{P+a+4}                  \tag{A19}
\]
的首层。可向上取整 \(a\ge1\)。在 \(C_*\) 尚未确定时，首层越界量至多来自一步的 \(\log b_{m-1}\)，故 \(b_m\le C(1+\log C_*+\log h)\)。先取足够大的 \(C_*\)，(A18) 于是同时保证
\[
 \lambda_m\le t_*/100,\qquad f(m)\ge w,\qquad
    \frac{4 C_T}{t_*}\sum_{j>m}3^{j-m-1}b_j^a\lambda_j\le1/2,
 \qquad d_m\le C h(1+\log h)^{P+a+5}.                             \tag{A20}
\]
常数再加大只依赖 (A16) 的常数。若 \(N<m\)，(A15) 和此 \(d_m\) 上端已给 (A13)。下文只用 \(N\ge m\)。

**每层的许多弧。** 在长 \(B\) 和短 \(t_*\) 上各按 [RECURSION (B6)](../physical-axis84/RECURSION.md) 取 \(x_j=b_j\)，同一裸层抽样后用相同参数、相同局部规则的生成核。记 \(D_N(c)\) 为时刻 \(c\) 的原空间片，\(D_j(c)\) 为第 \(j<N\) 层距 \(c\) 不超过
\(\sum_{k>j}^N\lceil b_k^{300}\rceil/d_{k-1}\)
的所有正边。每个 \(j>m\) 把长圆分成 \(p=B/(2\lambda_j)\) 弧。短圆可分 \(q=t_* /(2\lambda_j)\) 弧。两者均为偶整数，因为 \(v\le w\le f(j)\)。各弧中心 \(c_i\) 可按第 \(j-1\) 层根任意平移，所有重复平移与本层及更细的嵌入格对齐。取第 \(j\) 层格步的整倍数 \(a_j\in[.49 r_j,.51 r_j]\)，记
\[
  U_i'=D_j(c_i),\qquad X_i'=D_{j-1}(c_i),\qquad
  Y_i'=(D_j(c_i-a_j),D_j(c_i+a_j)).
\]
每一组三个量连同所有核读取都在本弧。因为带和其共同顶层读锥半宽为 \(O(b_j^{301}/d_{j-1})=o(r_j)\)。

在 (T) 取 \(A_i\) 为还原 \(U_i'\) 所需的整胞及一层邻胞，\(P_i=\varnothing\)。所有 \(X_i\) 在 \(X_i'\) 内，因换带增加了至少 \(b_j^{300}\) 个粗层。\(Y_i'\) 读所有 \(I_h\) 外的胞，\(X_i'\) 读全输出的一部分。这两项皆含于 \({\cal E}\)。所以
\[
    \sum_i I_\nu(U_i':Y_i'\mid X_i')
         \le {\cal T}_j(\nu)\le C_T b_j^a(D_\nu+R^4).
\]
用 [BRIDGE (B1)](../physical-axis84/BRIDGE.md) 在长 \(B\) 圆给全部 \(p\) 条弧同时指定短 \(t_*\) 的边缘，其散度至多 \(B H(t_*)/t_*\)。这里只需每个 \(j\) 分别存在这样的律。同一弧内部的随机种子和噪声照抽即保持短圆律。于是短圆同样三个量的一次信息至多
\[
              e_j=2 C_T b_j^a\lambda_j
                   [H(t_*)/t_*+R^4/B].                            \tag{A21}
\]

**换回真实端片。** 对第 \(j-1\) 层所有合格中心，记 \(\eta_j\) 为短圆上 \(I(D_j(c):\text{距中心至少 }r_j\text{ 的全部原场}\mid D_{j-1}(c))\) 的上确界。给定 \(c\pm a_j\) 的两张原片，内外独立，包括中心带的随机输入。故上确界至多是对应的两片条件信息上确界。依次在两端插入各层 \(D_k(c\pm a_j)\)。链式法则在第 \(k>j\) 步对每端只保留本端的 \(D_{k-1}\) 为条件，把另一端和原中心的变量移到和本端比较的一侧。它们全部读距本端大于 \(r_k\) 的原场和不交的随机输入，因为 \(r_k\le r_j/5\) 且读锥半宽为 \(o(r_j)\)。该端是第 \(j\) 层格点，因此也是第 \(k-1\) 层格点。按 [RECURSION (B9)](../physical-axis84/RECURSION.md)，有
\[
            \eta_j\le e_j+2\sum_{k>j}\eta_k,\qquad
            \sum_{j>m}\eta_j\le\sum_{j>m}3^{j-m-1}e_j.
\]
最终一次对时间 0 的带逐层插入，另一张片保持在 \(t_*/4\)，得
\[
 I(D_N(0):D_N(t_*/4))\le
    C(R d_m)^3 b_{m+1}^{300}\log(2+b_m)+\sum_{j>m}\eta_j .
\]
首项来自剩余带的边数和给定输入、标签后单边密度的上界。若 \(N=m\) 则用原单边上界。由[原圈四分之一时距 (2)](../physical-cone83/ENTROPY.md) 得 \(H(t_*)\le2 I(D_N(0):D_N(t_*/4))-S(t_*)\)。用 (A20) 吸收 (A21) 中的 \(H\)，其余一项按 \(B\ge\alpha R\) 只付 \(C R^3\)。再用 \(H(t)\le H(t_*)\)，得到 (A13)。以上使用原层的真实时间切口，只在长参考盒调用 (T)，没有要求短圆的推前场 Markov。

## 4　可变更所有横向周期

由 [TILT §1](TILT.md)，原方体满足 (A16)。因此原方体任选时间方向已有 (A13)。设当前参考盒有 (A16)，现沿一条轴把 \(B\) 改为 \(L\ge3B/4\)，并保持四周期在规定范围内、为 \(4/d_v\) 的整倍数。选该轴为时间，由刚证的 (A13) 和热迹单调性，
\[
 0\le G=F(B)+F(2L-B)-2F(L)
       \le S(\min\{B,2L-B\})\le C R^3.
\]
下端是凸性。因 \(\min\{B,2L-B\}\ge\alpha R/2\)，上端常数与 \(N,p\) 无关。这给 [TILT (T3)](TILT.md)。由 (T4)–(T9) 新几何仍满足 (A16)，故可以再换轴。放长到目标只需一步。缩短时取目标和向上取整至 \(4/d_v\) 网格的 \(3B/4\) 中较大者。除最后一步外，新值至多 \(7B/8\)。所需步数由 \(\alpha,A\) 单独控制，可统一选各步常数。因而在全部对齐几何获得 (A13)。

对任一固定的横截面，若在原格改变一根时间周期 \(u\le u'\)，则
\[
       0\le p_N(u,\mathbf L)-p_N(u',\mathbf L)
              \le S_{\bf L}(u)/(u V_{\bf L}),
               \qquad V_{\bf L}=\prod_i L_i .
\]
将两个对齐盒逐条换轴即得 (A14)。对全部原格对齐的四周期，用 \(4/d_v\) 网格向上、向下取整夹住，应用同一压强单调性。需要时预先将范围增至 \([\alpha R/2,2A R]\)，并按增大后的范围选择 \(v\)。若 \(N<v\)，整盒 Wilson 面价在 0 与 2 之间单独只给压强 \(O(1)\)，这里仍要用 (A15) 和逐轴单调性给 \(O(1/R)\)。

## 5　横截面不与粗层对齐

仍需 (A13)，因为 (A14) 在 \(t\ll R\) 时不直接适用。以 \(\mathbf L^\pm\) 记三个横周期取上下整，令
\(p_{\infty,N}(\mathbf L)=\lim_{u\to\infty}p_N(u,\mathbf L)\)，仅在时间方向取极限。它仍在横周期上单调，且
\[
 S_{\bf L}(u)=u V_{\bf L}[p_N(u,\mathbf L)-p_{\infty,N}(\mathbf L)]
\]
对正整格步成立。取 \(t_*=4/d_w\) 同上。若 \(N<w\)，则 \(d_N\le d_w\le C h(1+\log h)\)，用 (A15)。其余情形由两次空间单调性得
\[
 \begin{split}
 \frac{S_{\bf L}(t_*)}{t_*V_{\bf L}}
 &\le p_N(t_*,\mathbf L^-)-p_{\infty,N}(\mathbf L^+)\\
 &\le\frac{S_{\bf L^-}(t_*)}{t_*V_{\bf L^-}}
   +[p_N(R,\mathbf L^-)-p_N(R,\mathbf L^+)]
   +\frac{S_{\bf L^+}(R)}{R V_{\bf L^+}} .
 \end{split}
\]
第二行舍掉了 \(-S_{\bf L^-}(R)/(R V_{\bf L^-})\)。中项由 (A14) 为 \(O(1/R)\)。由第一项的对齐结论和 \(t_*^{-1}\le C h(1+\log h)\) 得 \(S_{\bf L}(t)\le S_{\bf L}(t_*)\) 的同型界，至多增加对数幂。最后用 \(H(t)\le2S(t/2)\) 即证 (A13)。

## 6　低能计数

令 \({\cal N}_{\bf L}(E)\) 为正规化能量 \(-d_N\log(\lambda(T)/\|T\|)\le E\) 的非零本征值数，含重数。对 \(z=E/R^3\ge0\)，取 \(t=[(1+\log(1+z))^{a_*}/(1+z)]^{1/4}\)，从 \(\log{\cal N}_{\bf L}(E)\le tE+S_{\bf L}(t)\) 得
\[
 \boxed{\ \log{\cal N}_{\bf L}(E)
       \le C\{R^3+(R E)^{3/4}
                  [1+\log(1+E/R^3)]^{a_*/4}\}.\ }                \tag{A22}
\]
\(z\le1\) 只用 \(t=1\) 亦可。对 \(z\ge1\)，\(t\ge1\) 时 \(h^3(1+\log h)^{a_*}=O(1)\)，\(t<1\) 时 \(h\le2/t\) 且 \(1+\log h\le C(1+\log(1+z))\)。

在固定 \(R\) 上 (A13) 还给任何正物理时间的热能一致指数矩。\(E_{\rho_t}e^{tE/2}=e^{S(t/2)-S(t)}\)。结论允许正面积级的低能简并。单凭以上上端还不能令 \(\log{\cal N}(O(1))/R^3\to0\)，也没有推出谱隙。
