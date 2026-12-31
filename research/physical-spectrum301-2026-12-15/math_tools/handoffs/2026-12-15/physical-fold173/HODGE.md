# 在固定壁盒内校正真实曲率

2026-12-17，XF29–48。只处理 [XF25](GRID.md) 的成功四维盒 \(C\)，尺度记 \(s\)。先不取概率。\(z\) 是四块的闭盒边对数，\(D_1\) 为非壁边。\(D_2\) 在本页指非壁面，即至少触及一条 \(D_1\) 边的有向正面。这样的面在相应盒中完整出现，任一触及 \(D_1\) 的原面都在 \(D_2\) 内。所有对数在固定小图中计算。用 \(D\) 记非壁边延零后的有向面和，对闭盒边也用 \(D z\) 记含实有壁值的面和，\(D^*\) 只输出非壁边。

## 1　保持散度的隐式换元

对一张真实有序 Wilson 面 \(P(z)\) 定义三维实向量
\[
 {\cal F}(z)=\sqrt{\frac{2}{1+\operatorname{Re}P(z)}}\,
              \operatorname{Im}P(z)=D z+\gamma(z),\qquad
 1-\operatorname{Re}P(z)=\tfrac12|{\cal F}(z)|^2 .                 \tag{XF29}
\]
由四元数乘法，若 \(v_j\) 是有序的四条带号边，则
\[
 \gamma(z)=\tfrac12\sum_{j<l}[v_j,v_l]+O(|z|_p^3),\quad
     |\gamma(z)|\le C |z|_p^2,\quad
     |\gamma'(z)|\le C |z|_p .                                   \tag{XF30}
\]
\(|z|_p\) 代表该面四块全部入射对数长度和。一次导数中关于 \(z\) 线性的各个颜色块都是斜对称，剩余块为 \(O(|z|_p^2)\)。XF29 使校正项即使传遍盒内也不会留下逐面重复收取的四次 Taylor 余项。

每组边和面分别给四块排序上的正交矩阵 \(R_e,R_p\)，不动颜色。记全体边矩阵为 \(R\)，面矩阵为 \(S\)。使用 [ES20](../physical-spin172/SPIN.md)，在穿过商格定向缝的盒内先把两处提升的顺序搬回本盒一致次序。令
\[
 T=D^*D+\partial\delta,\quad K=T^{-1}D^*,\quad
        \Pi_2=DK,\qquad Q=I-\Pi_2 .                             \tag{XF31}
\]
由 XF8 的张量分解 \(T>0\)。因 \(D\partial=0\)，有 \(\delta T=\Delta\delta\)，所以 \(\delta K=0\)，\(\Pi_2\) 为到 \({\rm ran}(D|_{D_1})\) 的正交投影。给定 \(R,S\) 后，考虑
\[
 \boxed{\quad y=Rz-Kh,\qquad h=\gamma(y)-S\gamma(z).\quad}       \tag{XF32}
\]
\(K\) 的输出在切向壁边为零。因此在壁上仍是原旋转，校正后严格内点的散度**精确等于** \(\delta(Rz)\)。

以下 \(B=1+\log\beta,\ \varepsilon=B^{-16}\)。在 \(\|z\|_4\le C_0\varepsilon\) 上，XF32 有唯一 \(\|y\|_4\le2\|z\|_4\) 的解，且
\[
 \begin{split}
  &\|y-Rz\|_4\le C B\|z\|_4^2,\qquad
     \|y\|_2\le C\|z\|_2,\\
  &\|D_z(y-Rz)\|_{4\to4}\le C B\|z\|_4 .
 \end{split}                                                       \tag{XF33}
\]
由 XF8，\(K\) 的绝对核用 \(k_3(x,y)=(1+\operatorname{dist}(x,y))^{-3}\) 控制。截到盒直径的四维 \(k_3\) 的 \(4/3\) 范至多 \(CB\)，故 Young 给 \(2\to4\) 和 \(4/3\to2\) 两个界。XF30 给第一范数球内的自映射和 \(O(B\|z\|_4)\) 收缩。对二范用
\(\|\gamma(y)\|_{4/3}\le C\|y\|_4\|y\|_2\)
再吸收即可。求导用同一收缩常数。任一预定固定阶导数为 \(\beta\) 的多项式大小，因各维数 \(O(s^4)\)，解析局部函数的各阶有界，解线性化在四范有绝对逆界。若所有 \(R_e,S_p\) 同为恒等或同为原两份交换，\(h=0\)，这时不动任何内边的旋转结果。

在非壁边上，固定原壁值，有
\[
 \left|\log\left|\det D_{z_I} y_I\right|\right|
                          \le C\sum_{e\in C}|z_e|^2 .             \tag{XF34}
\]
下标 \(I\) 在这里指非壁边。微分 XF32，行列式为正交因子乘
\[
 \frac{\det(I+KS\gamma'_I(z)R_I^{-1})}
      {\det(I+K\gamma'_I(y))}.
\]
两个附加矩阵的二范均 \(O(B\varepsilon)\)，用 \(K:4/3\to2\) 即得。Hilbert–Schmidt 范数平方至多 \(C(\|z\|_2^2+\|y\|_2^2)\)，因为 \(k_3^2\) 的列和一致有界、每条边只入射固定数面的局部导数。迹的一次部分因 XF30 和 \(K,S,R^{-1}\) 在颜色上是标量而为零，其余按同一二次和收。求对数级数得到 XF34。由概率 Haar 对数坐标密度 \(h_0(\sin |z|/|z|)^2\)，同阶上界也覆盖改回群体积的费用。

## 2　为什么还要估计壁残差

令 \({\cal A}\subset D_2\) 包含所有一张面上 \(R_e,S_p\) 没有同为恒等或同为交换的位置。令
\[
 E=D(Rz)-S Dz,\qquad H^0=\gamma(Rz)-S\gamma(z),\qquad
                       b=Q D(Rz).
\]
\(E,H^0\) 都支撑于 \({\cal A}\)。直接从 XF32 得 \({\cal F}(y)=D(Rz)+S\gamma(z)+Qh\)，故
\[
 \begin{split}
 &\tfrac12\{\|{\cal F}(y)\|_2^2-\|{\cal F}(z)\|_2^2\}
            -\tfrac12\{\|D(Rz)\|_2^2-\|Dz\|_2^2\}\\
 &=\langle E,S\gamma(z)\rangle+
     \langle b,h\rangle+\langle Q S\gamma(z),h\rangle+
                  \tfrac12\|Qh\|_2^2 .                          \tag{XF35}
 \end{split}
\]
\(b\) 不一定为零，因为 \(Rz\) 有实际壁值。另一方面 \(h\) 可以在 \({\cal A}\) 外非零。要按不同宽带切盒，需要用**只在 \({\cal A}\) 上求和**的起点权控制后三项。

定义正数
\[
 u_p=\sum_{e\sim p}(\beta^{-1}+|z_e|^2)^{1/2},\qquad
 d_e=(\beta^{-1}+|z_e|^2)^{1/2}\ (e\subset\partial C),\qquad
 F_p=C_1\sum_{e\subset\partial C} k_4(p,e)d_e ,                  \tag{XF36}
\]
四块合并，\(k_j(x,y)=(1+\operatorname{dist}(x,y))^{-j}\)。XF25 对应的盒预算记
\[
 H_C^*=\sum_{e\in C}\frac{s}{1+t_e} H_e(g),\qquad
 W_p=\frac{s}{1+t_p}
\]
其中 \(t_p\) 是面四顶点到壁的最小距离。\(u\) 的四范在 XF13 支撑上 \(\le C\varepsilon\)，因 \(s/\sqrt\beta\le C\beta^{-\nu}\ll\varepsilon\)。并有
\[
 \sum_p W_p u_p^4+s\sum_{\partial C} d_e^4
                 \le C H_C^*/\beta^2,\qquad |b_p|\le F_p .        \tag{XF37}
\]
后一式因为 \(Q D\) 消掉所有零壁边量，只余 \(Q D(Rz|_{\partial C})\)，再由 XF8。记 \(\Sigma_t=\{p:t_p=t\}\)。对 \(a=2,4\) 有
\[
      \|F\|_{a,\Sigma_t}\le C(1+t)^{-1}\|d\|_{a,\partial C}.      \tag{XF38}
\]
最近壁层 \(\Sigma_t\) 按达到最小距离的壁分为至多八组。每组都在对应平壁的固定厚度平行层内，任一半径 \(l\) 的球内只含 \(O((1+l)^3)\) 个物件。与任一源壁的距离至少 \(t-O(1)\)。按二幂加 \(k_4\) 后行和与列和都至多 \(C/(1+t)\)，Hölder 即得。特别地
\[
 \sum_p F_p u_p^2\le C B\, s^{-1/2}\|d\|_{2,\partial C}
                           \left(\sum W_p u_p^4\right)^{1/2}.     \tag{XF39}
\]
这是逐层先二范再按 \(1/(1+t)\) 作 Cauchy。没有用整盒二范把贴壁的曲率付给所有深层面。

## 3　把隐式方程的非局部量归到活动面

令 \(A\) 为面到面的正矩阵 \(C_2 k_3\)，取固定大常数使 \(\sum_{e\sim p}|(Kh)_e|\le(A|h|)_p\)。令 \(P=C_2 k_4\) 同时控制 \(|Q|\)。有
\[
 \|A v\|_4\le CB\|v\|_2,\quad
 \|A v\|_{4,W}\le CB^2\|v\|_{2,\sqrt W},\quad
 \|P v\|_a\le CB\|v\|_a\quad (1\le a\le\infty).                  \tag{XF40}
\]
加权记号 \(\|g\|_{p,w}=(\sum w |g|^p)^{1/p}\)。证明中式，固定距离 \(l\) 的二幂档。按长 \(l\) 的方块划分输出，对每块 \(J\) 和固定倍扩块 \(J^+\)，该档输出上界为 \(C l^{-1}\|v\|_{2,J^+}\)。由 XF9，\(\sum_{J} W\le C B l^4\inf_{J^+} W\)，这里求和只取盒内的面，空扩块无须计。乘四次幂并合并有界重叠，至多 \(CB(\sum\sqrt W|v|^2)^2\)。在范数上累加各档即得。其余两式由 Young 或行列和。

固定足够大的 \(c_2\)，在非负二范小球取
\[
 h_*=c_2(u+A h_*)^2,\quad v=u+A h_*,\qquad
 N=c_3\,\operatorname{diag}(v)\,A .                              \tag{XF41}
\]
平方逐点，\(c_3\) 为固定大常数。XF40 使映射在 \(\|h_*\|_2\le 4c_2\|u\|_4^2\) 内收缩。因 \(\|v\|_4\le C\|u\|_4\)，由 XF40 和
\(\|v^2\|_{2,\sqrt W}\le\|v\|_4\|v\|_{4,W}\)
吸收得 \(\|v\|_{4,W}\le C\|u\|_{4,W}\)。\(N\) 在二范、\(N^*\) 在二范和四范的算子范数都至多 \(CB\varepsilon<1/2\)。对 \(h\) 的迭代从零起，XF30 每一步绝对值以 \(h_*\) 控制，故
\[
       |h|\le h_*,\qquad
       |h|\le C u^2{\bf1}_{\cal A}+N|h| .                        \tag{XF42}
\]
第二式先减 \(H^0\)，再对 \(\gamma(y)-\gamma(Rz)\) 用一次中值。以下定义在**给角之前**，完全由盒、点规和起点确定，
\[
 M=(I-N^*)^{-1}\big(N^* F+C_4 P(u^2)\big),\qquad
 q_p=\beta\left[u_p^4+u_p^2(F_p+M_p)\right].                    \tag{XF43}
\]
所有项非负，\(C_4\) 固定充分大。由 \((I-N^*)^{-1}F=F+(I-N^*)^{-1}N^*F\)，将 XF42 从二范 Neumann 级数转到 \(F\) 和 \(P(u^2)\) 上，得
\[
 \beta\left(|\langle b,h\rangle|+
       |\langle Q S\gamma(z),h\rangle|+\tfrac12\|Qh\|_2^2\right)
           \le C\sum_{p\in{\cal A}} q_p .                        \tag{XF44}
\]
末项用 \(\|h\|_2\le C\|u^2{\bf1}_{\cal A}\|_2\)。XF35 首项另用
\(\beta|\langle E,S\gamma(z)\rangle|\le C\beta\|E\|_2^2+C\sum_{\cal A}q_p\)。
因此不需要按活动带的最大盒宽扩大四次余项。

## 4　局部上端和整格一范

有以下两项估计
\[
  \sup_p(F_p+M_p)\le C,\qquad
             \|M\|_2\le C B^4\sqrt{H_C^*}/\beta .               \tag{XF45}
\]
首项由 \(\|F\|_4\le C\|d\|_4\)、XF40 和 \(N^*\) 四范收缩。对第二项只需处理 \(N^*F=c_3 A^*(vF)\)。固定一层 \(\Sigma_t\)，\(A^*\) 从该层到全盒的二范至多 \(CB\sqrt s\)，因为 \(k_3\) 沿层求和至多 \(CB\)，沿体求和至多 \(Cs\)。按 XF38 及带权 Hölder，
\[
 \begin{aligned}
 \|A^*(vF)\|_2
  &\le C B\sqrt s\|d\|_4\sum_t (1+t)^{-1}\|v\|_{4,\Sigma_t}\\
  &\le C B^2 s^{1/4}\|d\|_4\|v\|_{4,W}
       \le C B^2\sqrt{H_C^*}/\beta .                            \tag{XF46}
 \end{aligned}
\]
这一步给出了校正传到壁再传回的真实费用。若把 \(F\) 放进 XF45 第二式而不先作用 \(N^*\)，一般没有该二范阶数。

由 XF39、45，对一只成功盒
\[
 q_p\le C\beta u_p^2,\qquad
 \sum_{p\in D_2}q_p\le
 CB^4\left(\frac{H_C^*}{\beta}+\frac{(H_C^*)^{3/4}}{\sqrt\beta}\right).
                                                                    \tag{XF47}
\]
对 \(F\) 项用 \(\|d\|_2\le Cs^{3/4}\|d\|_4\) 和 XF37。层 \(i\) 至多有 \(C K_* A_i V/r_i^4\) 只四维盒，所以按 XF25 与 XF28 同一比率求和，
\[
        \boxed{\quad\sum_{C\ {\rm 四维成功}}\sum_{p\in D_2}q_p
                                    \le K_* V/\beta .\quad}       \tag{XF48}
\]
全部起点权都可在实际成功截断的邻域使用，向外光滑延拓。具体先将小对数在固定小图外延零，再在闭盒对数四范的充分大固定倍 \(\varepsilon\) 处截断，并在主值图外取零，附加截断在实际支撑的邻域恒一。正根的底不小于 \(\beta^{-1}\)，XF41 的四范与二范小量、XF43 的逆矩阵余量在所需的略大支撑上仍有，固定阶导数多项式有界。计算截断时不需要知道输出，更不需要对逆向的 \(Q\) 或 \({\cal A}\) 求导。下一页 [不同宽度的切换](BAND.md) 说明如何只用 XF48 的一范。
