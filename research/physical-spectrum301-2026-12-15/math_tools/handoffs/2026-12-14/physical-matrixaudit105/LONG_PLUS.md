# 随 \(\beta\) 增长的时长　用固定时长的桥段控制相对误差

本补证处理 [HEALTH_PLUS](HEALTH_PLUS.md) 的另一端，仍限于给定中间格。取 [HEALTH (H1)](../physical-matrixwell105/HEALTH.md) 原行或未截断直接 Wilson，任意闭合平移 \(b\)。\(B_{n,\beta}\) 始终取精确的 (M3)。在原行条件与 (H3) 的对数幂健康域下，对固定 \(0<a<1/6\) 和
\[
                         1\le\tau=T\delta\le C\beta^a
\]
有
\[
 \boxed{\quad
 \frac{ e^{-T B_{n,\beta}}\int\chi\,\mathscr W\,dU }
      {\operatorname{Tr}e^{-\tau{\bf H}}}
            =1+O(\mathcal P\tau\sqrt\delta)
            =1+O(\tau\beta^{-1/6+o(1)}) .\quad}                  \tag{G1}
\]
\(\chi\) 如 (H4)。而且健康域外的质量除以同一分母后仍小于任意 \(\beta^{-N}\)。这也允许 \(\tau\asymp\beta^{1/8}\)。总稿 (H5) 只在固定正紧区间取加性误差。在增长时间直接将这种误差除以热迹，不能得到 (G1)。

维数、\(y,W,n,\log\beta\) 的固定多项式界记为 \(\mathcal P\)，对原行数据 \(\mathcal P=\beta^{o(1)}\)，不会把 \(\tau\) 并入。全文 \(\epsilon_\infty\) 表示小于任意固定 \(\beta^{-N}\) 的上端，每次可变。按 [HEALTH §1](../physical-matrixwell105/HEALTH.md) 先将无限行截到 \(W\)，被改变的是逐场对数和 \(TB_{n,\beta}\) 各至多 \(\epsilon_\infty\)。所以即使分母指数小，这一替换也是相对误差。

## 1　大图和条件快高斯

取
\[
 m_*=\min\{1/6-a,(1/3-a/2)/8\},\quad
 \gamma=m_*/4,\quad s=\beta^{-m_*/2}.
\]
[FAR §1–3](../physical-matrixwell105/FAR.md) 中 (F2) 保留。零片树规和群交换子误差至多 \(\mathcal P\beta^{-1/3+a/2}\)，时间规下总变差至多 \(\mathcal P\beta^{-1/6+a}\)，复酉近似误差至多 \(\mathcal P\beta^{-(1/3-a/2)/8}\)。故高频换元代价至多
\(\mathcal P[1+T(s+\beta^{-m_*}/s)]\)，被 \(cT\beta^{-\gamma}/n\) 吸收。丢弃 (F2) 和 \(\rho(H)\ge\beta^{-\gamma}\) 的总质量在扣去 (M3) 后至多
\(C e^{-c\tau\beta^{1/3-\gamma}}\)，除以 \(e^{-\lambda_0\tau}\) 仍是 \(\epsilon_\infty\)。

[SLICE (S1)–(S5)](../physical-matrixwell105/SLICE.md) 的论证在上述图内不变。快高斯的 \(T\epsilon\mathcal P\sqrt{\log(TS)}=o(1)\)，故 (S5) 指数因子的条件期望为 \(1+O(T\epsilon\mathcal P)\)，二阶矩一致有界。(S3) 的快误差为 \(O(\mathcal P T/\beta)\)。这些都是对每个慢场的乘法估计。由
\[
 T\epsilon=\tau\, n^{3/2}\sqrt\delta
\]
可把它们计入 (G1)。两个零背景行列式的时间格别名误差仍可取 \(\epsilon_\infty\)。和固定时间一样，快变量的超出高斯好域的部分可按 Cauchy 和单坐标高斯尾作条件上界 \(\epsilon_\infty\)。在慢场积分完成前不将这个上界当作整份积分的绝对误差。

图内用 [SLOW](../physical-matrixwell105/SLOW.md) 的 \(Q,w,k\)，端点 \(w_T=O w_0,\ O=\operatorname{Ad}k\)。慢底测度精确为自由热核链。因 \(r_x\le\mathcal P\beta^{-\gamma}\)，可先限
\[
 R=\max_j|w_j|\le R_*=\beta^{1/3-\gamma/2},
              \qquad \delta R_*\le\beta^{-\gamma/2}.                \tag{G2}
\]
这是图内已有的限制。下文若扩大积分域，仅在上界的慢积分中扩大。

## 2　把慢指数误差局部化

只需证 \(\tau\ge2\) 的情形，余段用 (H3)、(H5)。取 \(J=\lfloor\tau\rfloor\)，把 \(T\) 个步分为 \(J\) 个长短相差至多一步的段 \(I_i\)。各段无量纲长度 \(t_i=|I_i|\delta\in[1/2,2]\)。步的下标从左端开始。设
\[
 \begin{split}
 L_i&=1+\max_{j\text{ 为该段格点，含两端}}|w_j|,\\
 D_i&=\sum_{j\in I_i}|\nabla w_j|^2,\qquad
 A_i=\delta\sum_{j\in I_i}V(w_j),\\
 {\cal N}_i&=\{h:\operatorname{dist}_{\mathbb Z/J}(h,i)\le 3\},\quad
 l_i=\sum_{h\in{\cal N}_i} L_h,\quad
 d_i=\sum_{h\in{\cal N}_i} D_h,\quad
 v_i=\sum_{h\in{\cal N}_i} A_h .
 \end{split}
\]
\(L_i,D_i,A_i\) 是本页的段量，与空间边长和快精度阵无关。跨缝范数不变。提取自由动能及 \(-\sum_i A_i\) 后，除 §1 的快高斯误差，慢对数误差 \(E\) 在 (G2) 的真实图内满足
\[
 |E|\le\epsilon_\infty+\mathcal P\sum_i
 \left\{
  \delta(l_i+l_i^2)+\delta l_i^2 d_i+
    \sqrt\delta\,l_i\sqrt{d_i v_i}+\delta l_i v_i
 \right\}.                                                     \tag{G3}
\]

**慢滤波。** 依 [BANDS §1](../physical-matrixwell105/BANDS.md) 的二项级数，以时间带宽 \(\mathcal P\) 的 Laurent 多项式逼近 \(N(U)=m(U)^{-1/2}\)，算子误差至多 \(e^{-c(\log\beta)^2}\)。可在标量圆上作统一逼近，故该多项式的 Fourier 系数一次绝对矩至多 \(\mathcal P\)，在 \(U=1\) 处的值为 \(1+O(\epsilon_\infty)\)。因 \(T,R_*,1/\delta\) 至多是 \(\beta\) 的固定幂，所有误差都可在有限次多项式运算后并入 \(\epsilon_\infty\)。这个近似仅用来证明局部界，实际变量换元保留精确行列式。逐移位望远镜给
\[
 \|Q\|_{\infty,I_i}\le\mathcal P l_i,\qquad
 \|\nabla Q\|_{2,I_i}+\|Q-w\|_{2,I_i}
                  \le\mathcal P\sqrt{d_i}+\epsilon_\infty .
\]
这里以及下文，可以先在本段和相邻一段上作估计，再用 \({\cal N}_i\) 总量包住。原行字长和多项式带宽都为 \(o(1/\delta)\)，两次扩大合计不超过所选邻域。

**动能和势能。** 令 \(A_i(Q)=\delta\sum_{j\in I_i}V(Q_j)\)。上式和括号的双线性给
\[
 \big|\sqrt{A_i(Q)}-\sqrt{A_i}\big|
     \le\mathcal P\sqrt\delta\, l_i\sqrt{d_i}+\epsilon_\infty .
\]
换势能的误差由 (G3) 的第二、三项控制。再看 (Q1) 的证明，按行首分段。空间三翻转在每个固定时间的行首就消奇项。两份领先的平方在全圆相加才作 \(m(U),b_0(U)\) 的函数演算，其余 Taylor 项的 \(x,e,c\) 只读行首前后 \(W+4\) 步。\(b_0(U)-I\) 的误差可用全局 \(\|\nabla c\|_2^2\) 上端，再按各步
\[
 |\nabla c_j|\le C(|x_j|+|x_{j+1}|)|e_j|
\]
分段。于是用本段及其相邻段上的
\[
 r_{\rm loc}\le\mathcal P\delta l_i,\quad
 \beta S\|e\|_{2,\rm loc}^2\le\mathcal P d_i/\delta+\epsilon_\infty,\quad
 \beta S\|c\|_{2,\rm loc}^2\le
      \mathcal P(v_i+\delta l_i^2d_i)+\epsilon_\infty
\]
代入 (Q1) 三项，利用 \(\mathcal P\delta l_i=o(1)\)，得 (G3) 的后三项。

**体积和快行列式。** (S3) 逐片取 \(x_j\) 可用 \(\mathcal P\sum_j |x_j|^2\)。对 (S6) 需将二阶上端同样局部化。令 \(L(t)=\partial_v R(tx,0),\ A(t)=L(t)^*L(t)\)。每个输出坐标在时间 \(j\) 的一、二阶导数行范数分别受 \(\mathcal P\) 倍相邻 \(O(W+1)\) 层最大 \(|x_l|\) 及其平方控制。每时刻输出坐标数至多 \(\mathcal P\)，各邻域覆盖重数亦然。故
\[
 \|L'\|_{\rm HS}^2\le\mathcal P\sum_j|x_j|^2,\qquad
 \|L''\|_1\le\mathcal P\sum_j|x_j|^2 .
\]
第二式为迹范数，将 \(L''\) 按行写成秩一之和。结合 \(L,A^{-1}\) 的算子范数界，
\[
 |(\log\det A)''|\le
  \|A^{-1}\|\|A''\|_1+\|A^{-1}\|^2\|A'\|_{\rm HS}^2
 \le\mathcal P\sum_j|x_j|^2 .
\]
原点一次项沿用缝秩估计 \(\mathcal P r_x\)。用 \(|I_i|\le 2/\delta\) 和局部 \(Q\) 上端即得 (G3) 第一项。至此 (G3) 的证明未把整圆的最差半径乘以整圆总长。

## 3　单段核的 Hilbert–Schmidt 界

以下任何单段有 \(M\) 步，\(t=M\delta\in[1/2,2]\)，起止点为 \(x,y\)。给定路径权 \(g\)，记
\[
 {\cal K}_g(x,y)=p_t(x,y)\mathbb E_{x\to y,t}g .
\]
使用自由连续桥的格点，记本段 \(L,D,A\) 与 §2 相同。把 \(L\le 1+R_*\) 作为所有离散核的公共限制，记
\[
 K^0_t={\cal K}_{e^{-A}\mathbf1_{L\le1+R_*}},\qquad
 H_t=e^{-t{\cal H}} .
\]
对固定 \(c_1>0\) 和 \(L'\ge 4,\ \delta L'\le c_0\)，有
\[
 \|{\cal K}_{e^{-c_1 A}\mathbf1_{L'\le L\le 2L'}}\|_{\rm HS}
                 \le C e^{-c L'} .                                \tag{G4}
\]
这里先证明核的逐点上端。若 \(|x|,|y|\le L'/3\)，穿出所需半径有 \(C e^{-c(L')^2}\) 的偏差桥尾。否则较大端点至少一列有长度 \(L'/(3\sqrt3)\) 以上，且两端长度都不超过 \(2L'\)。必要时逆读此桥，取最初 \(t/64\) 的区间，端点直线的该列始终至少 \((1/(3\sqrt3)-4/64)L'\)。除去同样的偏差桥尾，固定此列的整条桥，用第二列的自由前段和 [LIMIT §1](../physical-matrixwell105/LIMIT.md) 的块配方。有 \(cL'\) 个完整块，每块贡献固定小于一的因子。只用严格内部格点的势能，逆读时左端、右端的计数差无影响。这给 \(C e^{-cL'}\) 的点态界。端点都在 \(2L'\) 球内，积分只损失固定多项式，得 (G4)。连续桥的版本同理，由细网格极限得到，而且无 \(\delta L'\) 的限制。

设 \(K=(\log\beta)^2\)，取 \(1/2<P'<\min(P,1)\)。在单段中定义坏事件
\[
 {\cal B}=\{L>K\}\cup\{D>K\}\cup\{A>K\}
     \cup\{\max|\nabla w|>\sqrt\delta\,(\log\beta)^{P'}\}.
\]
对任意趋零的非负 \(u_\beta,v_\beta\)，令
\[
 g^\#=\mathbf1_{L\le1+R_*}
  \exp\!\left[-A/2+u_\beta L+
        v_\beta\,\delta^{-1}D\,\mathbf1_{\{D>K\}}\right].
\]
有统一估计
\[
 \begin{split}
 \|K^0_t-H_t\|_{\rm HS}&\le\mathcal P\sqrt\delta,\qquad
 \|K^0_t\|\le e^{-\lambda_0 t}+\mathcal P\sqrt\delta,\qquad
 \|K^0_t\|_{\rm HS}\le C,\\
 \|{\cal K}_{g^\#}\|_{\rm HS}&\le C,\qquad
 \|{\cal K}_{g^\#\mathbf1_{\cal B}}\|_{\rm HS}
                            \le\epsilon_\infty .
 \end{split}                                                     \tag{G5}
\]

先看第一行。连续与离散两边 \(L>K\) 的壳用 (G4) 求和。对同一路径若连续最大值与格点最大值分处 \(K\) 两侧，可先用半径 \(K/2\) 的壳，或在格点最大值 \(\le K\) 时只去掉连续最大值 \(>2K\) 的大振幅事件。端点在 \(K\) 球内时，端点连线的一步漂移至多 \(C K\delta\)，各步桥内振幅 \(\le\sqrt\delta\log\beta\) 之外的条件概率为 \(\epsilon_\infty\)。在剩下的路径上势能 Lipschitz 常数为 \(\mathcal P\)，Riemann 和误差 \(\le\mathcal P\sqrt\delta\)。端点体积只增 \(\mathcal P\)。这证明 Hilbert–Schmidt 差界，后两式由连续核的算子范数与半群迹得出。

第二行先处理 \(D>K\)。取固定 \(0<\rho<V_s/4\)，最终 \(v_\beta<\rho/2\)，故
\[
 \mathbf1_{\{D>K\}} e^{v_\beta D/\delta}
      \le e^{-\rho K/(2\delta)} e^{\rho D/\delta}.
\]
乘回全部自由核，第二个指数只把扩散时间 \(\delta\) 改成
\(\delta/(1-2\rho/V_s)\)，另付
\((1-2\rho/V_s)^{-dM/2}\le e^{C/\delta}\) 的归一。因 \(u_\beta(1+R_*)=o(1/\delta)\)，端点限制的体积至多为 \(\beta\) 的固定幂，所得 Hilbert–Schmidt 范数仍小于任意负幂。余下 \(D\le K\) 时，(G4) 吸收 \(u_\beta L\) 并支付 \(L>K\)。\(A>K\) 时用 \(e^{-A/2}\le e^{-K/4}e^{-A/4}\) 再用 (G4)。最后当 \(L\le K\)，单步漂移至多 \(C K\delta\)，桥增量并集给 \(C M e^{-c(\log\beta)^{2P'}}\)。若 \(u_\beta K\) 未知有界，可将该增量例外核的自由上端和 (G4) 的壳上端取几何平均后再乘 \(e^{u_\beta L}\)，逐壳积分。由于 \(u_\beta\to0\)，几何平均后仍有可和的指数壳尾。于是得到 (G5) 的全部估计。

## 4　把坏段的代价限在有限个相邻段

令 \(I\subset\{1,\ldots,J\}\) 为发生 \({\cal B}\) 的段的准确集合，
\(I^+=\{h:\operatorname{dist}(h,I)\le6\}\)，\(I=\varnothing\) 时取空集。则 \(|I^+|\le13|I|\)。在 (G3) 里，对 \({\cal N}_i\cap I=\varnothing\) 的项，所有局部量至多 \(7K\)，总费用至多 \(\mathcal P J\sqrt\delta\)。其余项只读 \(I^+\)。在这些项内，按每段最多七重覆盖取足够小的固定 \(\eta>0\)，
\[
 \mathcal P\sqrt\delta\,l_i\sqrt{d_i v_i}
       \le \eta v_i+\mathcal P_\eta\delta l_i^2d_i,\qquad
 \mathcal P\delta l_i v_i\le\eta v_i .
\]
总共耗用至多 \(\tfrac12\sum_{h\in I^+}A_h\)。对 \(\delta l_i^2d_i\) 中每个 \(D_h\)，若 \(D_h\le K\)，
\[
 \mathcal P\delta l_i^2D_h
           \le C\mathcal P K\delta(1+R_*)\,l_i=o(1)l_i .
\]
若 \(D_h>K\)，则此项至多
\[
 C\mathcal P[\delta(1+R_*)]^2\,\delta^{-1} D_h
              =o(1)\,\delta^{-1} D_h .
\]
剩余 \(\mathcal P\delta (l_i+l_i^2)\) 同样由 \(o(1)l_i\) 控制。故在每一个给定坏段集合上，用某组 \(u_\beta,v_\beta\to0\) 有逐场上界
\[
 e^{-\sum_i A_i+E}\mathbf1_{\{R\le R_*\}}
 \le e^{\mathcal P J\sqrt\delta}
 \!\!\prod_{h\notin I^+}\!\!
       \left[\mathbf1_{L_h\le1+R_*}e^{-A_h}\right]
 \!\!\prod_{h\in I^+\setminus I}\!\!g^\#_h
 \prod_{h\in I}g^\#_h\mathbf1_{{\cal B}_h}.                         \tag{G6}
\]
在 (G6) 两边均理解为限制在该坏段集合上。右边可扩大积分域，去掉未标记段的好事件约束。此时每段只读自身的点，接缝仅在总闭合端点 \(O\)。

## 5　按迹相乘并换回原积分

把 (G6) 乘自由热核并积分，右端给 \(J\) 个段核与 \(U_O\) 的乘积迹。因 \(J\ge2\)，任取两个段核的 Hilbert–Schmidt 范数，其余取算子范数，\(U_O\) 为酉。普通段的算子范数由 (G5) 控制。两处 Hilbert–Schmidt 损失只给有界因子。对 \(I\ne\varnothing\)，至多 \(13|I|\) 个位置把 \(e^{-\lambda_0 t_i}\) 的上界换成固定常数，其中每个 \(i\in I\) 另乘 \(\epsilon_\infty\)。按所有非空 \(I\) 求和，总坏质量至多
\[
 C e^{-\lambda_0\tau} e^{\mathcal P J\sqrt\delta}
       [(1+C'\epsilon_\infty)^J-1]
               \le e^{-\lambda_0\tau}\epsilon_\infty .            \tag{G7}
\]
这里 \(J\le C\beta^a\) 且 \(\mathcal P J\sqrt\delta=o(1)\)。这个估计也适用于没有 \(E\) 的截球离散慢积分。两处 Hilbert–Schmidt 因子若落在坏段上，仍可按 (G5) 保留其 \(\epsilon_\infty\)，不会丢掉最后一个小量。

在所有段都好时，(G3) 给 \(|E|\le \mathcal P J\sqrt\delta\)。反过来，用截球离散慢链生成这些好段。此时 \(R\le K\)，(Q2) 给 \(r_x\le\mathcal P\delta\)、
\(\|e\|_\infty\le y^C\delta^{3/2}(\log\beta)^{P'}\)，且 \(\|c\|_\infty\le\mathcal P\delta^2\)。快变量按 (S4) 条件高斯生成。仍取 \(\|v\|_\infty\le\epsilon\mathcal P\) 和
\(\|L^{\rm dir}_{x,k,b}v\|_\infty\le C y^C\epsilon(\log\beta)^{P'}\)，条件失败概率为 \(\epsilon_\infty\)。这些变量在 (S1) 的唯一逆区内。由 \(P'<\min(P,1)\) 与 \(y^C=(\log\beta)^{o(1)}\)，全部面满足 \(\mathcal D_P\) 及 (F2) 的补集，且 \(\rho(H)=o(\beta^{-\gamma})\)。所以可双向按相同的好域比较。快高斯坏事件的加权条件费用仍是 \(\epsilon_\infty\)，乘以慢积分的 (G6) 上端后至多 \(e^{-\lambda_0\tau}\epsilon_\infty\)。同一推导定位了健康域外的全部贡献。

最后把 \(\prod_i K^0_{t_i}\) 逐因子换成 \(\prod_i H_{t_i}\)。每项望远镜用差核的 Hilbert–Schmidt 范数，再用另一份 Hilbert–Schmidt 因子，其余位置用算子范数，得到对 \(O\) 一致的
\[
 \left|\operatorname{Tr}\left[\left(\prod_i K^0_{t_i}
      -e^{-\tau{\cal H}}\right)U_O\right]\right|
  \le C e^{-\lambda_0\tau}
          \mathcal P J\sqrt\delta\,e^{\mathcal P J\sqrt\delta}.    \tag{G8}
\]
这里先相乘再对 \(K_f\) 作概率平均，不能给各段另加独立投影。连续投影后的总迹至少为 \(e^{-\lambda_0\tau}\)，也至多为其固定倍数，因 \(\tau\ge1\) 且一时长热迹有限。合并 (G6)–(G8) 和 §1 即证 (G1)。

**结论边界。** (G1) 用的是实际真空扣除 (M3)，并不要求跨多步的行平方积分拥有一步正转移。若换成另一份有效作用，误差仍要在所取增长时长上独立控制。这里没有在 \(\tau\asymp\beta^{1/6}\) 主张相对收敛，(S5) 的累积因子在此尺度已不能保证趋零。

## 6　给定格 Wilson 的固定能级收敛速率

作为 (G1) 的推论，令 \(A=e^{-B_{n,\beta}}\mathscr T\)，按从大到小的正本征值定义 \(E_j=-\delta^{-1}\log\lambda_j(A)\)。固定 (M1) 的一个不同能量 \(\Lambda\)，令 \(I_\Lambda\) 为它的全部重数下标。则
\[
 \max_{j\in I_\Lambda}|E_j-\Lambda|
     \le\beta^{-1/12+o(1)},\qquad
 \left|\sum_{j\in I_\Lambda}(E_j-\Lambda)\right|
     \le\beta^{-1/6+o(1)}.                                       \tag{G9}
\]
对简单能级可用后一个精度。由 [CLUSTER_PLUS (A)](CLUSTER_PLUS.md)，最低簇中每一项也有后一个精度。因此改用真空归一差 \(E_j-E_1\) 和 \(\Lambda-\lambda_0\) 时精度不变。下标从一开始。

**证明。** 令 \(m=\lceil\delta^{-1}\rceil,\ s=m\delta,\ x_j=e^{-sE_j},\ y_j=e^{-s\lambda_j({\bf H})}\)。由 (G1)，对 \(1\le q\le C'\log\beta\) 的整数，
\[
   \left|\sum_jx_j^q-\sum_jy_j^q\right|
              \le\beta^{-1/6+o(1)} .
\]
这是加性上端，因 \(\sum_j y_j^q\) 有共同上端。由 [LIMIT §4](../physical-matrixwell105/LIMIT.md)，固定序号的 \(x_j\to e^{-\lambda_j({\bf H})}\)。

取无谱点的常数 \(M>\max(1,\Lambda)\)。将 \({\bf H}\) 小于 \(M\) 且不同于 \(\Lambda\) 的各个**不同**能量写为 \(\mu\)。设
\[
 p(X)=\prod_{\mu}(X-e^{-s\mu})^2,\quad
 y_*=e^{-s\Lambda},\quad
 r=\left\lfloor\frac{\log\beta}{6M}\right\rfloor .
\]
固定 \(M\) 后系数一致有界，\(p(y_*)\) 有正下端。对 \(X^r p(X)(X-y_*)^2\) 用矩比较，极限表中 \(M\) 以下全部项为零，以上尾至多 \(C_M e^{-sM(r-1)}\sum_j y_j\)。于是格上相同非负多项式的总和至多 \(\beta^{-1/6+o(1)}\)。每个 \(j\in I_\Lambda\) 有 \(x_j^r=\beta^{-\Lambda/(6M)+o(1)}\)，从中得到
\(\max |x_j-y_*|\le\beta^{-(1-\Lambda/M)/12+o(1)}\)。对每个固定 \(M\) 都成立，再令 \(M\) 增大，取对数幂的上极限得第一式。

接着对 \(X^r p(X)(X-y_*)\) 作同一比较。格上不属于本簇、但极限能量小于 \(M\) 的固定有限组，由第一式和 \(p\) 的双零点总共贡献至多 \(\beta^{-1/6+o(1)}\)。其余尾由第一个超过 \(M\) 的固定序号收敛和格上一次矩有界，仍至多 \(C_M e^{-sM(r-1)}\)。本簇中
\[
 x_j^r p(x_j)=y_*^r[p(y_*)+O_M((1+r)|x_j-y_*|)],
\]
因为 \(r|x_j-y_*|\to0\)。双零点估计及第一式给
\(\big|\sum_{j\in I_\Lambda}(x_j-y_*)\big|
 \le\beta^{-(1-\Lambda/M)/6+o(1)}\)。
同样先固定 \(M\) 再放大。最后在 \(y_*>0\) 附近使用 \(-s^{-1}\log X\) 的二阶余项，得到 (G9)。这里 \(o(1)\) 是对每个固定能量簇而言，并未对增长序号宣称统一速率。
