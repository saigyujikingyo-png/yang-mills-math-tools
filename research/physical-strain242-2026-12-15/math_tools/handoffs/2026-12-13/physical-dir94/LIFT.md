# 按原时间平移动量数曲率方向，极慢层必须向高频复制

本页给一条独立于局部谱假设的二选一结论。只调用普通原格、[原词正窗 (7)](../../2026-12-12/arc-pressure62/WINDOW.md)、[单位速度 (11)](../physical-speed94/SPEED.md) 和 [四维行和](../physical-gauge93/CURVATURE.md) 所用的 [斜切 (T85)](../physical-twist88/MSEAM.md)。不假设局部条件 Poincaré 不等式或三段桥角度已知。

## 1　谱计数

取 \(\lambda>0\)，记 \(Y=A/a^2\)，\(N=R/a\)。在原格规范不变复标量空间上，令
\[
   {\cal P}_k=\frac1N\sum_{l=0}^{N-1}e^{-2\pi i k l/N}\tau_{la},
   \qquad
   n_k(I)=\operatorname{rank}{\cal P}_k{\bf1}_I(Y),\quad
   n(I)=\sum_{k\bmod N} n_k(I).
\]
\(\tau\) 总取欧氏时间平移，\(k\) 是整数标号，物理频率 \(2\pi k/R\)。\(Y\) 与平移对易。实算子的复化不增加总重数，互为共轭的两种字符分别计。符号 \(n_k\) 保留所有空间动量与其它扇区。

**二选一。** 若有一个支撑相在 \((0,\lambda)\) 有正谱，存在 \(c>0,\ C>1\)，可依赖见证和 \(\lambda\)，使所有充分大的原盒、每盒所有充分细的原格、每个
\(0<\eta\le\min(1,\lambda^2)\) 和每个整数 \(1\le K\le c/a\)，都有以下两条中的至少一条，
\[
 \begin{split}
  & n\big((c\eta/K^2,\lambda^2]\big)\ \ge cR^4,\\
  & \#\{\,1\le k\le C K R:\ n_k([0,\eta])\ge cR^3\,\}
            \ \ge\frac{c K R}{\,1+\log\min(K,R)\,}.
 \end{split}                                                       \tag{D78}
\]
可减小 \(c\) 使 \(CKR<N/2\)。第二行中的零端只在非连通群需特别注意。在连通群中核仅为常数，所有所数 \(k\) 非零，故可把 \([0,\eta]\) 换为 \((0,\eta]\)。各次出现的 \(c\) 统一缩小、\(C\) 放大即可。

还可保留方向信息。第二行由至少 \(cR\) 个
\(r\in[cR,CR]\) 的全部正倍数 \(r,2r,\ldots,K r\) 组成。对每个这样的动量 \(k\)，都有一个规范不变读数 \(h\)，
\[
  {\cal P}_k h=h,\qquad |h|\le1,\qquad
  \|h\|_2^2\ge c/R,\qquad
  {\cal E}(h)\le (\eta/2)\|h\|_2^2 .                              \tag{D79}
\]
大量仅在时间零动量的冻结方向无助于满足这一行。进一步把末行的幅界可见性提高到与 \(R\) 无关的正数，见 [MOMENT](MOMENT.md)。

对 [CURVATURE (G71)](../physical-gauge93/CURVATURE.md) 的相对曲率 \(C_{\rm rel}\)，可在相应规范等变一形式的**同一动量**上使用
\[
 n_k((0,u])\le
 \#\big\{\operatorname{spec}_k C_{\rm rel}\ \text{落在}\
              [-1,-1+c_B^{-1}\beta a^2 u]\big\}.                  \tag{D80}
\]
确实 \(F\mapsto B^{1/2}DF\) 在所用正谱空间单射，交织平移，按 (G73) 右半作极小极大即可。所以对连通群，第一行若失败，就必须在这些动量各出现至少三体积个相对曲率贴近 \(-1\) 的根。反向不能由相对曲率贴边直接判定 \(Y\) 的正根，尤其不能把第一行的**下切口**经单边极小极大搬到 \(C_{\rm rel}\) 上。

## 2　生成受控的时间字符

从 (7) 取原词 \(U\)，可在小盒内作规范平均。定义
\[
 \bar U=\frac1{d_N}\sum_{l=0}^{d_N-1}\tau_{la}U,\qquad
 f=2^{-3}(1-\tau_H)^3\bar U,\qquad d_N=1/a .
\]
\(H\) 为满足 (T85) 的固定大物理整数。\(f\) 是固定小盒内的实原词，\(|f|\le1\)，\(\|\tau_a f-f\|_\infty\le2a\)，且 \({\cal P}_0 f=0\)。两端保留 [FOUR (D17)](FOUR.md) 的正窗，只多了三阶差和单位时间平均的平方，在原正窗上乘子有固定正下端。给定 \(g_1<\lambda'<\lambda\)，取分隔 \(t\) 充分大，由 (D17) 下端和 [SPEED (11)](../physical-speed94/SPEED.md) 得
\[
                   \|{\bf1}_{[0,\lambda^2]}(Y) f\|^2\ge b>0        \tag{D81}
\]
在所有充分大的原盒、各盒充分细格上成立。这里 \(g_1\) 为所用正窗上端，\(t\) 选定后 \(b\) 可以很小，但不依赖 \(R,a\)。确实连续低切乘子模不超过一，另一端范数至多一，取固定 \(t\) 使余量小于正下端的一半即可。

写 \(f_x\) 为 \(x\in(\mathbb Z/R\mathbb Z)^3\) 个物理整数空间平移，\(M=R^3\)。由 (T85) 和 [第 93 轮 §5 的时间轴证明](../physical-gauge93/CURVATURE.md)，
\[
       |\langle f_x,\tau_s f_y\rangle|
          \le C(1+\max(|x-y|_\infty,|s|))^{-6},                  \tag{D82}
\]
距离均用圆距。于是四个物理整数平移的 Gram 矩阵范数至多 \(C\)。对任意与平移对易的谱投影 \(P\)，
\[
     R^4\|P f\|^2\le C\,\operatorname{rank}P,\qquad
     \left\|\operatorname{Gram}_{x}({\cal P}_r f_x)\right\|
                                                \le C/R.           \tag{D83}
\]
第一式是对所有整数平移求投影平方和，第二式用 (D82) 对三维整数空间位置和**所有**原时间步求和，再除以 \(N\)。任意共同作用的 \(L^2\) 收缩仍保第二个上端。

现在先选固定大数 \(A\)，令 \(j=\lceil A K^2/\eta\rceil\)，
\(\delta=c_0\eta/K^2\)，其中 \(c_0\) 充分小使 \(j\delta\le1\) 且 \(\delta<\lambda^2\)。第一行失败时由 (D83) 可令
\(\|{\bf1}_{(\delta,\lambda^2]}(Y)f\|^2<b/2\)。令
\(F=(1+Y)^{-j}f\)，则
\[
 \|F\|^2\ge e^{-2}b/2,\quad \|F\|_\infty\le1,\quad
 \|\tau_a F-F\|_\infty\le2a,\quad {\cal E}(F)\le 1/(2j-1).
\]
设 \(u_r={\cal P}_r F\)。取 \(-N/2<r\le N/2\) 的代表。由
\(|e^{2\pi ir/N}-1|\ge4|r|/N\) 和 Parseval，
\(\sum_{|r|>B R}\|u_r\|^2\le 1/(4B^2)\)。又每项至多 \(C/R\)，故可取一小一大的固定常数，在 \(c_1 R\le r\le C_1 R\) 找到至少 \(c_1 R\) 个正整数，同时满足
\[
               \|u_r\|^2\ge c_1/R,\qquad
                 {\cal E}(u_r)\le C_1/(jR).                       \tag{D84}
\]
先用尾部和低端计数留下正质量，按 \(F\) 实值取正半，再删去二范数过小和能量过大的项。后者由能量总和控制，常数不依赖 \(A,j,\eta,K\)。

## 3　一个不损失重数的齐次映射

对复向量 \(v\) 及正整数 \(m\) 置
\[
            \Phi_m(v)=v^{\otimes m}/\|v\|^{m-1},\qquad
                                      \Phi_m(0)=0 .               \tag{D85}
\]
输出范数仍为 \(\|v\|\)，相位转为 \(m\) 倍。作为实映射其 Lipschitz 常数至多 \(m\)。在单位向量 \(h\) 处把方向写作 \(\alpha h+w,\ w\perp h\)（复正交），微分沿 \(h^{\otimes m}\) 的系数为 \(\Re\alpha+i m\Im\alpha\)，另外 \(m\) 个互相正交的项各有范数 \(\|w\|\)。齐次性给全部非零点的微分界，穿零线段分段即可。对标量扩散的平方梯度和可逐点用此界，零集用 Lipschitz 复合的弱导数或光滑逼近。

取 \(v=(u_{r,x})_{x=1}^M\)，\(u_{r,x}\) 是 \(u_r\) 的整数空间平移。记 \(w=\Phi_m(v)\)，下标 \(\alpha\) 表张量坐标。则
\[
 \sum_\alpha\|w_\alpha\|_2^2\ge c_1 M/R,\qquad
 \sum_\alpha{\cal E}(w_\alpha)\le C_1 m^2 M/(jR),\qquad
        \|\operatorname{Gram}(w_\alpha)\|\le C/R .
\]
第三式是这里要保留的条件。逐场有
\[
 ww^*\ =\ vv^*\otimes(vv^*/\|v\|^2)^{\otimes(m-1)}
                 \ \le\ vv^*\otimes I .
\]
取期望即由 (D83) 得到，复 Gram 的转置不改范数。每个 \(w_\alpha\) 都在时间字符 \(mr\)。把 \(\eta\) 以上的平方范数按能量支付，\(A\) 充分大时至少剩 \(c_1M/(2R)\)。在投影后的 Gram 范数界下，所余秩至少 \(c M\)。同一映射只对单个复标量 \(u_r\) 使用，即得 (D79)。各级微积分只在当前有限格实施，\(m\) 可以随格变。

## 4　不同的乘积标号有多少

令 \({\cal A}\) 是 (D84) 的良好整数集合。乘积表 \(r m\) 有至少 \(c_1 R K\) 项。两个乘积相同，固定 \(m,m'\) 后可能的 \(r,r'\) 至多
\(C_1 R\gcd(m,m')/\max(m,m')\)。把 \(m,m'\) 同除公因数，按互素对中较大的数 \(l\) 分组，至多 \(2l\) 种对，每对允许至多 \(K/l\) 个公因数，且比值为 \(1/l\)。所以碰撞数至多 \(C R K(1+\log K)\)。交换两种因子的角色也得到 \(C RK(1+\log R)\)。Cauchy 给不同标号数至少
\(c R K/(1+\log\min(K,R))\)。取 \(K\le c/a\) 时无周期折回，得到 (D78)。

例如，固定小 \(\eta\)，若所用原盒和细格上非零时间字符的 \([0,\eta]\) 总秩至多 \(C_*R^4\)，则选一个与 \(R,a\) 无关的固定大 \(K\) 已可逼迫第一行。因此若还对每个固定 \(\delta>0\) 有 \(n((\delta,\lambda^2])=o(R^4)\)，便有 \(\inf_\xi\Delta_\xi\ge\lambda\)。零动量重数完全不限。条件必须在同一无界盒列及每盒任意深的共同细化上成立，不能把两行分别取到的小量拼在不同格上。此处没有假定实际 Wilson 计数满足该上端。
