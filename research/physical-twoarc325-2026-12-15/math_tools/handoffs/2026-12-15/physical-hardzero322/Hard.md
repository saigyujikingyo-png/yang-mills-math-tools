# 任意正倍长上同一批三整数全零根的热权

2026-12-31。条件推导。沿 [#277 A277.1–9](../physical-peakrelay277/README.md) 的普通同史、真实平移、完整正热谱、整数重数和共同四体积减法。固定充分大 \(m\)，再取晚层。采用 [#313 U3](../physical-plateau313/Return.md)、[E3–8](../physical-plateau313/Exponential.md) 的共同算子与消元恒等式，[#314 B6](../physical-farangle314/Angle.md) 的有限压缩插值，以及 [#318 CenterAudit (5)–(9)](../physical-peaklaw318/CenterAudit.md)、[Window (1)–(3)](../physical-peaklaw318/Window.md)。不要求下穿导数、单重性、压强差下界或有效热斜率同号。

写
\[
 Z(S,x)=\sum_i e^{x\mu_i(S)}=\sum_j e^{S\lambda_j(x)},\qquad
 a=A(1)\to a_*=1/m,\quad a_0=a_*/2,\quad
 \log h=aT+O_m(1),\quad Y/T\in[\tau_0,M]\Subset(0,\infty).
\]
取 \(Y\) 的空间为 \((Y,1,1)\)。存在固定 \(c>0\)，可在该空间的真实谱中选同一批副本 \(I\)，满足
\[
 \boxed{\begin{gathered}
  \mathbf k_i=0,\quad |\mu_i|\le e^{-cY}\quad(i\in I),\qquad
  0\le h-|I|\le e^{(a-c)Y},\\
  \left|\sum_{i\in I}\mu_i\right|+\sum_{i\in I}\mu_i^2
                   \le e^{(a-c)Y},\\
  \sup_{|x|\le M_1}\left|\sum_{i\in I} e^{x\mu_i}-h\right|
                   \le C_{M_1} e^{(a-c)Y}
                   \qquad(M_1<\infty).
 \end{gathered}}                                                     \tag{H1}
\]
热时 \(x\) 可复。这里取的是指数窄窗内的一批实际全零根，允许在碰撞处选部分重数。没有宣称固定窗或整个指数窄窗都满足末式。每个实 \(Y\) 另选一次，不需跨长边沿用同一编号。当 \(h\) 已小于误差尺度时允许取空集。

**无需预知指数率的选法。** 将 \(\mathbf k=0,\ |\mu|\le1\) 的根按 \((|\mu|,\mu)\) 递增排列，取前 \(\lfloor h\rfloor\) 份，不足则全取。这个选法也满足 H1 的计数、两项矩及热权估计，至多 \(e^{(a-c)Y}\) 份补入者只保证 \(|\mu|\le1\)。由此取 \(M_1=2\) 并缩小 \(c\)，就给 \(|x-1|\le1/2\) 上系数为一的热权误差上端。

证明分两步。先将 E1 中关于 \(h\) 的相对漏计换成以 \(e^{aY}\) 为尺度的绝对漏计，且取得一族解析投影。单凭这一步，\(h\) 乘以逐根误差仍可能过大。第二步在两只复热时分离近零根的一阶、二阶和。余谱向上复移长边时，能以更短的实长边估计。利用这两个和在实长边取实值，再由反射把指数节省送回目标点。

## 1　比目标短一段的盒子

取 \(N=8\lceil Y\rceil\) 和任意固定有限平移群分母 \(Q\)。由 U3 的证明，对三维有限平移群每一角色行分别取解析算子，作正交直和 \(B(S)\)。在 \(|S/Y-1|\le r_0\) 范数一致有界，实点正紧，非零实谱为 \(e^{\mu_i(S)/N}\)，保留角色行。这里 U3 的无零盘来自总行，再由各行行列式的乘积传给每一行。直和取最大算子范数，盘和模界均不依赖 \(Q\)。选 \(Q\) 只需在最终 \(Y\) 处去混叠。

记 \(B_0\) 为平凡角色行。取充分小的固定 \(d>0\)，以下常数先对小 \(d\) 一致，稍后将它固定。令
\[
 S(z)=Y(1-2d+dz),\qquad F(z)=d^{-1}(1-B_0(S(z))),
 \quad b=a_0/1024,\quad \epsilon=e^{-a_0dY/20},\quad
 L_Y=e^{(a-a_0d/2)Y}.
\]
如 E3，\(F(z)=\sum F_jz^j\) 满足 \(\|F_j\|\le C^j d^{j-1}\) 对 \(j\ge1\) 成立。在实 \(|z|\le1\)，令 \(P_z=\mathbf1_{[-\epsilon,\epsilon]}(F(z))\)，有
\[
 \big|\operatorname{rank}P_z-h\big|\le L_Y,\qquad
 \operatorname{rank}\mathbf1_{(-\infty,b)\setminus[-\epsilon,\epsilon]}
                  (F(z))\le L_Y .                                 \tag{H2}
\]
确实，\(S\le(1-d)Y\)，中心宽一窗的全零计数为 \(h+O(e^{aS}/\sqrt S)\)，全标记计数亦然。用 \(1\pm1/N\) 的实热时二差，三项同时减 \(h\)，由紧段 Lipschitz 及长时首簇上端得
\[
       \sum_i e^{\mu_i(S)}\mu_i(S)^2\le C N^2 e^{aS}.
\]
故 \(\mu_i\ge-32bdY,\ |\mu_i|>\epsilon\) 的份数至多
\(C N^2 e^{aS+32bdY}\epsilon^{-2}=o(L_Y)\)。\(|\mu|\le\epsilon\) 的平凡角色根全在 \(P_z\)，其内根满足 \(|\mu|\le 2Nd\epsilon<1\)。\(F<b\) 给 \(\mu>N\log(1-bd)\ge-32bdY\)，辅助零谱不在其中，遂得 H2。

## 2　只损失少量维数的解析投影

在平凡行写 \(P=P_0,\ R=\mathbf1_{[b,\infty)}(F(0)),\ J=1-P-R\)，故 \(\operatorname{rank}J\le L_Y\)。先把 \(F(z)\) 压到 \(P+R\) 得 \(G(z)\)，写
\[
 C_R=RGR|_{R\mathscr H},\quad
 L=PGP-PGR C_R^{-1}RGP .
\]
由系数界取固定 \(0<\rho<1\)，在 \(|z|\le\rho\) 上
\(\|F(z)-F(0)\|\le b/8\)，\(\|C_R^{-1}\|\le 2/b,\ \|L\|\le C_b\)。在实径上把 \(\operatorname{Ran}P_z\cap\ker J\) 中的向量 \(f+g\) 投到 \(f\in P\mathscr H\)，其中 \(g\in R\mathscr H\)。由 \(\|G(f+g)\|\le\epsilon\|f+g\|\) 的 \(R\) 分量知 \(\|f+g\|\le2\|f\|\)，代入 \(P\) 分量得 \(\|L(z)f\|\le C_b\epsilon\|f\|\)。这些 \(f\) 形成子空间，按 H2 在 \(P\mathscr H\) 的余维至多 \(3L_Y\)。

**有限多个实点同时取交。** 在 \([-\rho/8,\rho/8]\) 上取 \(p=\lfloor\kappa Y\rfloor\) 个含端点的等距插值点，\(\kappa>0\) 充分小。将相应 \(p\) 个子空间取交得 \(E\)，余维至多 \(3pL_Y\)。在复 \(|z|\le\rho/8\) 上有
\[
 \|L(z)|_E\|\le C_b\big[\epsilon(2e)^{p-1}+(2/7)^p\big]
                \le e^{-\beta Y}.                                 \tag{H3}
\]
事实上第 \(j\) 个 Lagrange 基函数的模至多
\((p-1)^{p-1}/[j!(p-1-j)!]\)，\(0\le j<p\)，加和后用阶乘下界。围道余项在 \(|\zeta|=\rho\) 上每个商至多 \((\rho/4)/(7\rho/8)=2/7\)。先选 \(d\) 再定 \(\kappa,\beta>0\)。写 \(L_j=[z^j]L\)，于是 \(\|L_j|_E\|\le e^{-\beta Y}(8/\rho)^j\)。此处全程用算子范数和余维，不乘 \(\sqrt h\)。

对 \(f\in E\) 写
\[
 f-C_R^{-1}RGPf=\sum_{j\ge0} z^jy_j(f),\qquad y_0(f)=f,\quad
 y_j(f)\in R\mathscr H\ (j>0).
\]
在小盘内左边乘 \(G\) 等于 \(Lf\)。对其实径二次型截到 \(j<k\)，用尾部在 \(R\) 内与 \(Lf\) 正交，取 \(2k\) 次系数，即 [E6](../physical-plateau313/Exponential.md)
\[
 \langle y_k,G_0 y_k\rangle=
    \sum_{0\le i,j<k}\langle y_i,G_{2k-i-j}y_j\rangle
                  -\langle f,L_{2k}f\rangle.
\]
令 \(\alpha=1/8\)。当 \(Cd/\alpha\le1/2,\ 4C^2d/\alpha^2\le b/2\) 时，对单位 \(f\) 归纳，双和由
\(\alpha^{2k}d^{-1}(\sum_{s\ge1}(Cd/\alpha)^s)^2\le(b/2)\alpha^{2k}\)
控制。取 \(K=\lfloor\eta Y\rfloor\)，\(\eta>0\) 充分小，则 H3 控制末项也至多 \((b/2)\alpha^{2k}\) 对 \(1\le k\le K\) 成立。因此 \(\|y_k\|_{E\to R}\le\alpha^k\)，这里 \(k>0\)。

令 \(U(z)f=\sum_{j=0}^Kz^jy_j(f)\)。如 E8，\(G U\) 的前 \(K+1\) 个系数为 \(L_j|_E\)，余项在 \(|z|\le3\) 上至多
\[
 d^{-1}\sum_{i=0}^K(3\alpha)^i\sum_{s\ge K+1-i}(3Cd)^s
     \le C_d(3\alpha)^K .
\]
前段至多 \(e^{-\beta Y}\sum_{j\le K}(24/\rho)^j\)。缩 \(\eta\) 后均指数小。为同时补回 \(J\) 行，再取 \([z^j]JFU\) 在 \(0\le j\le K\) 的公共核，余维仅再付 \((K+1)L_Y\)。在 \(|z|\le4\)，\(\|JFU\|\le C_d\)，故限制后 \(|z|\le3\) 的余项为 \(O_d((3/4)^K)\)。把所余空间按需截到 \(\lfloor h\rfloor\) 维，仍记 \(E\)，记 \(R_*=\dim E\)。于是某个固定 \(\sigma>0\) 满足
\[
 0\le h-R_*\le e^{(a-\sigma)Y},\qquad
 \sup_{|z|\le3}\|F(z)U(z)|_E\|\le e^{-\sigma Y}.                 \tag{H4}
\]
这里及下文可逐次缩小正指数率。\(d\) 可在 H3 前固定，因为它只须满足上述与 \(\rho,b,C,\alpha\) 有关的上限。

以 \(U^\#(z)=U(\bar z)^*\) 记全纯伴随族。\(U\) 减去 \(E\) 的自然嵌入后，值在 \(R\) 内，在 \(|z|\le3\) 范数至多 \(3/5\)。因此 \(\|U^\# U-1\|\le9/25\)，
\[
 \Pi(S(z))=U(U^\#U)^{-1}U^\# ,\qquad D(S)=(1-\Pi(S))B(S)(1-\Pi(S))           \tag{H5}
\]
是共同小盘上的有界解析族，\(\Pi\) 在其余角色行取零。实点 \(\Pi\) 为秩 \(R_*\) 的正交投影，\(D\) 是正紧算子。由 H4 及自伴性，
\[
        \|B(S)-(\Pi(S)+D(S))\|\le C e^{-\sigma Y}
             \quad(S\text{ 实},\ |S-Y|\le dY/2).                  \tag{H6}
\]
只用到了 \(E\) 上同一个截断多项式，未把局部的 \(C_R^{-1}\) 延到大圆。

## 3　原谱逐份配对，只有余谱支付扰动

以下把 \(|S-Y|\le rY\) 的固定小盘按需缩小，先令 \(r<d/2\)，使 \(h-R_*\le e^{aS-\sigma Y/2}\) 在实径成立。在平凡角色行分别按非增次序排列 H6 两侧实谱，必要时在零点补位。由极小极大原理，每对相差至多 \(Ce^{-\sigma Y}\)。把与 \(\Pi\) 贡献的 \(R_*\) 份一相配的真实根取为 \(I(S)\)，同值时任意区分重数。非平凡行不变。所得
\[
  |I(S)|=R_*,\qquad |\mu_i(S)|\le e^{-\sigma Y/2}\quad(i\in I(S)).
\]
在 \(S=Y\) 时预取 \(Q\) 大于 \(|\mu_i(Y)|\le1\) 的全部真三整数的最大绝对坐标，就有 \(\mathbf k_i=0\) 对 \(I(Y)\) 成立。其余 \(S\) 只需平凡余类，不要求 \(I(S)\) 逐根连续。

由 Window 和 CenterAudit，整个宽一中心窗的计数为 \(h+O(e^{aS}/\sqrt S)\)，窗外热权至多 \(Ce^{aS}\)。从窗内删去 \(R_*\) 份后有
\[
 \sum_{i\notin I(S)}e^{\mu_i(S)}\le Ce^{aS},\qquad
 \sum_{i\in I(S)}\mu_i(S)^2\le Ce^{aS}.                              \tag{H7}
\]
令 \(x=1+iu,\ |u|\le1\)。实径上用正谱定义 \(D^{Nx}\)，零谱值为零。有
\[
 \operatorname{Tr}D(S)^N\le Ce^{aS},\qquad
 \left|\operatorname{Tr}D(S)^{Nx}-\sum_{i\notin I(S)}e^{x\mu_i(S)}\right|
                    \le C e^{aS-cY}.                                \tag{H8}
\]
确实 \(\operatorname{Tr}D(S)^{N/4}\le\operatorname{Tr}B(S)^{N/4}=Z(S,1/4)\le e^{CY}\)，用正压缩、A277.2 的长时积分及 \(\log(2+h)=O(Y)\)。各对中如果较大值小于固定小 \(b_1>0\)，两侧的 \(N\) 次幂费用至多 \(2 b_1^{3N/4}e^{CY}\le e^{-Y}\)。其余对的两值相距指数小，且都至少 \(b_1/2\)，所以其 \(Nx\) 次幂差至多真实根 \(N\) 次幂乘 \(C_{b_1}N e^{-\sigma Y}\)。只用 H7 求和。这解释了先配走 \(R_*\) 份一的重要性。H6 对整张表的相对误差若直乘 \(Z(S,1)\)，会重新引入 \(h\)。

定义实值函数
\[
 M_j(S)=e^{-aS}\sum_{i\in I(S)}\mu_i(S)^j\qquad(j=1,2).
\]
由 H7，三阶以上 Taylor 余项受 \(Ce^{-\sigma Y/2}\) 控制，故在实径
\[
 e^{-aS}\left[Z(S,x)-h-\operatorname{Tr}D(S)^{Nx}\right]
      =x M_1(S)+\tfrac12 x^2 M_2(S)+O(e^{-cY}).                    \tag{H9}
\]
此式对各 \(x\) 使用相同的配对。左侧的解析逼近将给右侧实值系数的反射，无需这些配对随 \(S\) 解析。

## 4　余谱向上复移时由更短的实盒控制

对固定小 \(u>0\)，可构造在 \(|S-Y|\le rY\) 上全纯的 \(D_u(S)\)。写 \(S=s+ivY\)，在缩小后的盘内有
\[
 \begin{aligned}
 D_u(s)&=e^{-as}\operatorname{Tr}D(s)^{N(1+iu)}+O(e^{-cY}),\\
 |D_u(s+ivY)|&\le C\exp\{(-a u v+C v^2)Y\}+Ce^{-cY}.
 \end{aligned}                                                       \tag{H10}
\]
实直径和圆盘的常数对 \(0\le u\le u_0\) 一致。用多项式给出全纯逼近，避开零谱附近的复对数。

取 \(D\) 的固定有限正交压缩 \(D_l\)，\(l\) 表示强趋于恒等的投影序号。在稍大的实径有 H8 证明中的四分之一热时迹上端。用 [B6](../physical-farangle314/Angle.md) 对固定半盘插值，缩盘可使实径调和测度至少 \(1/2\)，从实径 \(S_{N/4}\) 范数界和圆弧算子范数界得 \(S_{N/2}\) 范数界。故在复点用任一 Schur 正交基，记对角元为 \(t_i\)，有
\[
           \sum_i |t_i|^{N/2}\le e^{C_1Y},\qquad |t_i|\le R/2,
\]
其中 \(R\ge2\) 固定。取
\[
 p_u(t)=t^N R^{iuN}\sum_{j=0}^N
            (-1)^j {iuN\choose j}(1-t/R)^j .
\]
系数绝对值之和（按 \(1-t/R\) 的幂计）至多 \(C e^{C_2 N}\) 对 \(|u|\le1\) 成立，例如在半径 \(1/2\) 对 \((1-w)^{iuN}\) 用 Cauchy。因此可先固定极小 \(b_2>0\)，使 \(|t_i|<b_2\) 的 \(|p_u(t_i)|\) 总和至多
\(C e^{C_2N+C_1Y}(3/2)^N b_2^{N/2}\le e^{-Y}\)。实点相应的真幂小模项同样指数小。

对于 \(|t_i|\ge b_2\)，固定当前的 Schur 基向量 \(e_i\)，写
\[
 b_i(w)=\langle e_i,D_l(s+wY)e_i\rangle .
\]
则 \(b_i(iv)=t_i\)，\(b_i\) 实径非负。由 Cauchy，缩小 \(|v|\) 后 \(b_i(0)\ge b_2/2\)，且 \(|1-t_i/R|\le q_0<1\)，常数对压缩及基一致。取 \(q_0<q_1<1\)，在 \(|w|=q_1\) 有 \(|(1-w)^{iuN}|\le e^{\pi |u|N/2}\)。故多项式与 \(t_i^{N(1+iu)}\) 之差至多
\[
          C |t_i|^N e^{\pi |u|N/2}(q_0/q_1)^N
                         \le C |t_i|^N e^{-c_1Y}
\]
对充分小的 \(u_0\) 成立，此处只在右半平面用主对数。

**实点的移位。** \(\log b_i\) 在零附近的共同小盘解析，前两阶导数一致有界且在实点取实值。于是
\[
 \Re[(1+iu)\log b_i(iv)]
      =\log b_i(0)-uv(\log b_i)'(0)+O(v^2)
      =\log b_i(-uv)+O(v^2).                                      \tag{H11}
\]
对正矩阵 \(D_l(s-uvY)\) 的 \(N\) 次幂使用 Jensen，再以 H8 求和，得到
\[
 \sum_{|t_i|\ge b_2}|t_i^{N(1+iu)}|
      \le e^{CYv^2}\operatorname{Tr}D(s-uvY)^N
      \le C e^{a(s-uvY)+CYv^2}.
\]
在同一批对角元上取 \(u=0\) 给 \(\sum |t_i|^N\le Ce^{as+CYv^2}\) 的相应上界，用来支付多项式误差。缩盘令 \(Cv^2<c_1/2\)。以上证明了 \(e^{-aS}\operatorname{Tr}p_u(D_l(S))\) 的 H10 型上端。每个固定层，实径上正紧压缩的有序根逐个收敛，由原谱的 \(N\) 次幂可和性支配，故多项式迹收敛。正规族唯一性给缩盘的全纯极限 \(D_u\)。实径的同一误差估计给 H10 首式。这里仅用有限压缩在复点的 Schur 对角元，未对无限秩非正规算子取复幂。

## 5　两个复热时与反射

取任一候选反例列，沿 [#318 CenterAudit (6) 及第二节](../physical-peaklaw318/CenterAudit.md) 提取首簇。对充分小的固定 \(u>0\)，实 \(s\) 在前述区间内有
\[
 e^{-as}[Z(s,1+iu)-h]=C_u(s)+O(e^{-cY}),\qquad
 C_u(S)=\sum_{j=1}^l e^{S(\alpha_{nj}(iu)-a)} .
\]
这里 \(C_u\) 对 \(S\) 整，\(\Re\alpha_{nj}(iu)\le a\)。极限实解析芽写作
\(\alpha_j(z)=a_*+s_j z+b_j z^2/2+O(z^3)\)，且
\(s_j\le0\Longrightarrow b_j>0\)。固定小 \(u\)，按 \(iu\) 处的无序根组配对。凡由非正斜率芽给出的根，充分晚时
\[
 \Re(\alpha_{nj}(iu)-a)\le-c_2u^2,\qquad
 |\Im\alpha_{nj}(iu)|\le C u .
\]
正斜率芽则给 \(\Im\alpha_{nj}(iu)\ge c_2 u\)。这些结论只需对选好的两个频率同时成立，不需频率趋零时的跨层配对速率。故当 \(|s-Y|\le rY\) 且 \(0<v\le c_3 u\) 时，
\[
           |C_u(s+ivY)|\le C e^{-c_4u vY}.                         \tag{H12}
\]
对前一类用 \(-c_2s u^2+C vYu\)，后一类用 \(-c_2 vYu\)。缩小 \(c_3\)，H10 在同一区域也有 H12 型上端。

选定充分小的 \(u>0\) 及 \(2u\)，置 \(x_1=1+iu,\ x_2=1+2iu\)。定义解析函数
\[
 \binom{F_1(S)}{F_2(S)}
 =
 \begin{pmatrix}x_1&x_1^2/2\\ x_2&x_2^2/2\end{pmatrix}^{-1}
 \binom{C_u(S)-D_u(S)}{C_{2u}(S)-D_{2u}(S)}.
\]
行列式为 \(x_1x_2(x_2-x_1)/2\ne0\)。由 H9、H10 及首簇逼近，实径上
\[
                         F_j(s)=M_j(s)+O(e^{-cY}) .                 \tag{H13}
\]
\(M_j\) 均为实值。因此解析函数
\(F_j(S)-\overline{F_j(\bar S)}\)
在实径上指数小，全盘由 H10 和有限首簇上控为 \(e^{CY}\)。分别在上下半盘用两常数估计，缩到同心的固定小盘，实径的调和测度可统一地充分接近一，故差在该小盘仍为 \(O(e^{-c'Y})\)。用 H12 上移及此反射下移，得到固定的 \(r_1,v_1,c_5>0\)，对 \(|s-Y|\le r_1Y,\ 0<v\le v_1\) 有
\[
                     |F_j(s\pm ivY)|\le C e^{-c_5 vY}.
\]
在矩形上应用最大模原理，先以 \(F_j(S)\exp[-K_0(S-Y)^2/Y]\) 替换 \(F_j\)。取 \(K_0 r_1^2>2C+2\)，再取固定 \(0<v<\min(v_1,r_1/2,c_5/(2K_0))\)。两竖边由粗界及高斯因子压到指数小，上下边的代价 \(K_0 v^2 Y\) 被 \(c_5 vY\) 吸收。因此 \(F_j(Y)=O(e^{-c''Y})\)，H13 给目标两项矩上端。

由 H4 及 \(|e^{x\mu}-1-x\mu|\le C_{M_1}\mu^2\) 对 \(|x|\le M_1,|\mu|\le1\)，得 H1。若无共同正指数率，可取晚层和 \(Y\) 同趋无穷、每一点连 \(1/j\) 的指数率都失败的列。以上提取给该列一个固定正指数率，矛盾。这也说明在预定的 \(Y/T\) 正紧段内常数一致。

最后证明首页的选法。记 \(I_0=I(Y)\)，\(C=\{i:\mathbf k_i=0,\ |\mu_i|\le1\}\)。将 \(C\) 的前 \(|I_0|\) 份组成 \(I_1\)。这批根也全在原指数窄窗内，而且
\[
 |I_0\triangle I_1|\le2(|C|-|I_0|)\le C' e^{aY}
\]
由 Window (1) 及 H4 即得。两批等长，故交换时热权中的常数一精确抵消，每个交换的副本只付 \(O_{M_1}(e^{-cY})\)，对两项矩亦然。再补到 \(\min(\lfloor h\rfloor,|C|)\) 份，至多补 \(h-|I_0|\) 份，每份费用有界。若已知 H1 的指数率，也可仅从 \(|\mu|\le e^{-cY}\) 的全零窗取前 \(\lfloor h\rfloor\) 份，不足全取，这时保留 H1 的逐根结论。对整个固定窗未经限额地一并删去，常数项没有上述保证。

## 6　对热筛选的用途

在 [#319 Filter (F4)](../physical-coldgap319/Filter.md) 采用 H1 的 \(I\) 作删集。对 \(|x-1|\le s\) 有
\[
 \left|e^{-axY}\left(\sum_{i\in I} e^{x\mu_i+2\pi i k_i\theta}-h\right)\right|
 \le C e^{-(c-as)Y}.
\]
先取 \(s\) 足够小再代入各实热时即可。删去的部分对所有真实角相位均为一。余谱一时总热权为 \(O(e^{aY})\)，由 Window 和 H1 即得。此结论补足 [Review 第三点](../physical-coldgap319/Review.md) 的热权误差。筛选还须在相应的实热时段上证明其余带缝标量估计，H1 单独没有给出这些估计。

限序与原稿相同。先在每个有限物理前缀列出所用有理菜单与共同分母，原史加细扩盒，才在同一实表上比较长度、作有限压缩、取层极限。所用整数和重数全部来自真实行。辅助投影只用于证明实谱上存在所述副本，不将其作为新的物理热权。没有验证 Wilson 的普通 S1 或质量隙。

## 7　有限核验

在本目录运行 `python3 -IB hardcheck.py`。标准库有理数和有理复数检查共 39,987 项。等距插值与余项 8,085 项，Schur 补 E6 恒等式 5,000 项，二维投影和排序配对 11,232 项，复热幂多项式系数 1,840 项，复移的线性与二次系数 4,950 项，两热时反演及高斯边界 6,870 项，选根限额及补位 1,984 项，另查 26 项链接和标号等格式。有限核验只检查代数、常数方向和所列有限情形，不能代替解析估计、无限谱极限及同史输入。
