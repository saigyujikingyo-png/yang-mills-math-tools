# 散布删片的临界常数及罕见错误

沿 [D277.1–7](../physical-peakrelay277/Threshold.md) 的峰圆、整号 \(G=J_F\) 和先后限。保持 \(I\) 及 \(G\) 不变，\(L=\log X\ge m\to\infty,\ T\sim mL,\ n=2k,\ s=T/n\in[1/2,1)\)。另用 [C2–C5](../physical-label118/CIRCLE.md) 的短时热尾与真实整步正性。写 \(b_j=\Pr_T(J(Z_0)=j)\) 表示单片边缘，\(p_j\) 表示样本内原格时间片比例，\(B\subset\{j:b_j\le X^{-1/2}\}\) 为事先确定的名单。对名单外读数输出 \(\bot\)。下文的 \(o(1)\) 对 \(-1\le w\le\log L\) 一致，也可把 \(-1\) 换成任意固定负数。

**空号上端。** 对任意同一预置单片分类 \(J\)，包括 P277.6 的原读数，
\[
 \Pr_T\left(G=\bot,\ \max_{j\in B}p_j\ge(\log L+w)/L\right)
 \le (\tfrac12+o(1))e^{-w}. \tag{1}
\]
给定 \(G=\bot\) 后上端为 \((1+o(1))e^{-w}\)。

**非空上端。** 可以重选一份满足 P277.6 的单片读数 \(J\)，令 \(B=I\cap\{j:b_j\le X^{-1/2}\}\)，\(\epsilon_m=m^{-1/2}\)。任意固定整数 \(q\ge2\) 都有
\[
 \Pr_T\left(G\ne\bot,\ [G\notin B\text{ 或 }p_G\le1-\epsilon_m/L]\right)
 \le C_q\left[X^{-1/2}+(L^{-1/3}m^{-1/2})^q+(L\sqrt m)^q/X\right].
 \tag{2}
\]
(2) 用到的更强逐号性质不主张对所有满足 P277.6 的分类成立。

取 \(q=4\)，(2) 为 \(o(L^{-1})\)。在 (1) 中把 \(w\) 减去 \(\epsilon_m\)。于是对每个 \(0\le w\le\log L\)，仅排除 \((1/2+o(1))e^{-w}\) 概率，任意保留至少 \((\log L+w)/L\) 比例的原片都可同时恢复 \(G\)。解码为在保留记录中超过 \(N_0(\log L+w-\epsilon_m)/L\) 次的正号，无则报空。成功集内至多一号超过门槛。故保留这些读数或完整原片的任意双真边缘更新的整号变化率至多 \((1+o(1))e^{-w}\)。检验可以读完两端后再选保留集合。固定 \(w\) 下这里只给上端。§5 给出 \(w\to+\infty,\ w\le\log L\) 时常数最优的普通正半群例。

## 1　短区间内多点同号的展开

沿 [Four.md](../physical-peakrelay277/Four.md) 取 \(\gamma_p=\log y_p,\ \mathcal H=\{p:\gamma_p>1/T\}\)，\(\xi_p\) 为实正交本征基。设 \(P={\bf1}_{\{\log y\ge-1\}}\) 为宽谱窗。记 \(M_j\) 为 \(J=j\) 的乘法投影，
\[
 A_j=M_jPM_j,\qquad
 \omega_{p,j}(C)=\frac{y_p^T}{F(T)}
    \|E_{A_j}(C)M_j\xi_p\|^2,\quad C\subset[0,1]\ \text{Borel}.
\]
这里 \(E_{A_j}\) 是谱投影测度。这些非负测度在 \(p\in\mathcal H,\ j\in B\) 上总质量至多 \(1/2+o(1)\)，由 F277.7 后 \(M=X+O(T\sqrt X+T^2)\)。

取 \(2\le d\le C(\log L)^7\) 个顺排的原格位置，跨长 \(h\le C T\log L/L\)，内部间距 \(a_1,\ldots,a_{d-1}\ge L^{-1/4}\)。令 \(D\) 表示全读到同一个名单内正号。则
\[
 \Pr_T(G=\bot,D)
 =\sum_{p\in\mathcal H,j\in B}\int e^{-\gamma_p h}\lambda^{d-1}
                        \,d\omega_{p,j}(\lambda)+O(X^{-1/4+o(1)}).
 \tag{3}
\]

**扣除非空。** 令 \(U=\sum_{j\in B}M_j W_{a_1}M_j\cdots W_{a_{d-1}}M_j\)。
逐点 \(0\le U\le W_h\)，故 \(\|U\|\le e^{ch}\le L^{O(1)}\) 及 \(\|U\|_2\le\sqrt{F(2h)}=O(\sqrt X)\)。后者短时用 C2，长时用 \(1\le2h\le T\) 的凸性。以含这些位置的整段网格弧 \(\ell s=h+v+v'\) 放宽全报 \(i\)，其中 \(0\le v,v'\le s\)。放宽事件与 \(D\) 的未归一交质量为
\[
 \operatorname{Tr}(Q_i^{n-\ell}W_v U W_{v'}) .
\]
跨度跨过时间零点时循环重排即可。由 O2、D277.3 及 \(\|Z_i^{n-\ell}\|_1\le d_i^{n-\ell}\)，上式换成 \(\langle f_i,Uf_i\rangle\) 总共付 \(L^{O(1)}\sqrt X\)。用到 \(|\rho_i^{n-\ell}-1|\le Cnd_i\) 及 \(\sum_I d'_i=O(\sqrt X)\)。放宽的总增量同阶，因为
\(\|(W_{\ell s}-1)g_i\|\le \ell e^{c\ell s}d'_i\)，且真全报质量逐号为 \(1+O(nd_i)\)。由事件嵌套，这控制交上 \(D\) 后的增量。另一方面 \(\Pr_T(D)F(T)=\operatorname{Tr}(W_{T-h}U)\)。其 \(\mathcal H^\perp\) 部分由 P277.4 可换成 \(\sum_I\langle f_i,Uf_i\rangle\)，误差 \(O(T\sqrt X)\)。二者相消。

**保留高部。** 对各内部间距有
\(\|W_a-P\|_2\le X^{o(1)}\)。在 \(L^{-1/4}\le a\le1\) 用 C4，在 \(1\le a\le h\) 用 \(\|W_a-W_1\|_2\le C(1+a)e^{ca}\sqrt V\)。将 \(M_j W_a M_j\) 逐个换成 \(A_j\)。一个因子替换的归一代价至多
\[
 e^{ch}\sum_{j\in B} b_j\|M_j(W_a-P)M_j\|
 \le e^{ch} X^{-1/4}\|W_a-P\|_2 .
\]
这里高部的端向量平方权之和至多 \(b_j\)，Cauchy 后用互斥对角块的 HS 平方和。其余核取算子范数。共 \(d-1\) 次仍在 (3) 的余项内。于是 \(A_j^{d-1}\) 的谱分解给 (3)。短时尾的使用满足 \(L^{-1/4}\gg L^{-1/3}\)，各固定物理前缀可以先取有限端点及外扩割线控制所用整步。

## 2　数首个命中点

记 \(u=\log L,\ N=\lceil Lu^6\rceil,\ \Delta=T/N,\ K=\lceil 12 Nu/L\rceil,\ b=\lceil N(u+w-u^{-1})/L\rceil\)。在每个宽 \(\Delta\) 的连续等分格中选一个实际时刻 \(t_i\)，任两相邻点相距至少 \(L^{-1/4}\)，按圆周延拓 \(t_{i+N}=t_i+T\)。要估计空号时有某一名单内号命中不少于 \(b\) 格的概率。

若有同一正号的两个命中点在下标圆上短距至少 \(K\)，真时间短距至少 \((K-1)\Delta\)。由 D277.6 对至多 \(N^2\) 对取并，空号且有此事的概率为 \(O(L^{-9+o(1)})\)。其余路径上，同一号的命中点都在长小于 \(K\) 的下标弧内。确实从任一命中点向两侧展开到最远命中，二者相距至多 \(2K<N/2\)，故也必小于 \(K\)。

依次在每个下标 \(i\) 检查以下事件。该点命中名单内某号，前 \(K\) 格均未命中这个号，后 \(K\) 格至少 \(b-1\) 个命中同号。只要有合格号就包含于这些事件的并。固定中心点，用其同号指示量作容斥展开，所有单项均含中心点及至少一个后方点，因为 \(b\ge2\)。对中心号求和，故每个单项恰用一次 (3)。绝对系数和至多 \(3^{2K}\)，共 \(N\) 处的余项仍为 \(X^{-1/4+o(1)}\)。

对 (3) 的每个谱参数 \((\gamma_p,\lambda)\)，中心点已命中。其左右各独立抽取参数 \(\gamma_p\) 的指数长度。在长度内每点以概率 \(\lambda\) 独立命中，其余不命中。该模型中一组指定点都命中的概率恰为 \(e^{-\gamma_p h}\lambda^{d-1}\)。所以逐点容斥主项正好是前方全空与后方足数的概率乘积 \(q_i^-q_i^+\)。无须假定原圆上的同号集合是区间，也不用 (3) 的单点版本。

写 \(x=\gamma_p\Delta\)。若 \(\gamma_p T<L-12u\)，其全部测度质量至多 \(O(T^2 L^{-12})\)，乘 \(N\) 仍为 \(o(L^{-1})\)，这里用 F277.2。其余谱满足 \(L-12u\le\gamma_pT\le L+O(1)\)。令 \(D_{i,k}=t_i-t_{i-k}\)。当 \(0<\lambda\le1\) 时
\[
 \begin{split}
 q_i^-&=\sum_{k=1}^K (1-\lambda)^{k-1}
       (e^{-\gamma_pD_{i,k-1}}-e^{-\gamma_pD_{i,k}})
                 +(1-\lambda)^K e^{-\gamma_pD_{i,K}},\\
 \sum_i q_i^-&\le \gamma_pT/\lambda+N e^{-x(K-1)},\\
 q_i^+&\le e^x\left(\frac{\lambda}{\lambda+e^x-1}\right)^{b-1}.
 \end{split} \tag{4}
\]
第二行先对 \(i\) 求和，每阶相邻间隙总长正好为 \(T\)。第三行把后续独立试验延至无穷，达到 \(b-1\) 次成功的下标 \(H\) 是 \(b-1\) 个几何变量之和。第 \(H\) 点的时间距离至少 \((H-1)\Delta\)，故用 \(E e^{-x(H-1)}\)。若 \(\lambda=0\) 则 \(q_i^+=0\)。

因为 \((b-2)(e^x-1)\ge1\)，函数 \(\lambda^{-1}(\lambda/(\lambda+e^x-1))^{b-1}\) 在 \((0,1]\) 非减。由 (4)，
\[
 \sum_i q_i^-q_i^+
 \le \gamma_p T e^{-x(b-2)}+N e^{-x(K-1)}
 \le (1+o(1))e^{-w}.
\]
这里 \(x(b-2)\ge u+w-u^{-1}-O(u^2/L+u^{-6})\)，第二项为 \(o(L^{-1})\)。乘总谱测度即得该网格上 \((1/2+o(1))e^{-w}\) 的上端。

## 3　回到全部真实原格位置

对固定路径若有某号的原格比例 \(p\ge (u+w)/L\)，按事先定序选一个见证号。独立均匀平移上述 \(N\) 等分格的共同起点，每格两端弃去物理长度 \(L^{-1/4}\)，独立均匀抽取格内余下的一张原格片。这样相邻抽样间隔符合 §2。相对见证号全部位置，落入弃去区域的平均比例为 \(2L^{-1/4}/\Delta=o(u^{-2})\)。由 Markov，概率 \(1-o(1)\) 下损失不超过 \(1/(8u^2)\)。每格余下原片数至多 \(N_0/N+1\)。故原格充分细时，给定这样的平移，命中数的条件均值 \(\mu\) 至少为
\[
   Np(1-1/(4u^2))\ \ge\ N(u+w-1/(2u))/L .
\]
条件方差至多 \(\mu\)，从而命中数小于 \(b\) 的概率至多 \(O(u^{-3})\)，用 \(\mu/(\mu-b)^2\) 在 \(\mu>b\) 上递减。所有界对给定路径一致。将 §2 的上端对独立选点平均，再除以 \(1-o(1)\)，就得到 (1)。随机选点仅用于证明。实际解码器既不抽样也不需要知道选择删片的规则。

## 4　把单片平均误差分到各号

用 [O2](../physical-peakrelay277/OPEN.md) 的非负单位向量 \(g_i,\ i\in I\)，置 \(\sigma_i=g_i^2dx,\ S=\sum_I g_i\otimes g_i\)。则
\[
 \sum_{i\ne j}\langle g_i,g_j\rangle^2=O(1),\quad
 \sum_i\|(W_s-1)g_i\|^2=O(1),\quad
 \|S\|\le C,\quad \|S-P\|_2\le CT .
\]
前两式由 O2 及其证明。第三式用 Gram 矩阵的非对角平方和。第四式由 \(\sum\|(1-P)g_i\|^2=O(1)\)、\(\operatorname{rank}P=X+O(1),\ |I|=X+O(T^2)\) 展开平方。

取任意先验 \(\alpha_i\ge0,\ \sum\alpha_i=1,\ \max\alpha_i\le a=X^{-1/2}\)。设
\[
 f=\sum_i\sqrt{\alpha_i}\,z_i g_i,\quad
 K_\alpha=\sum_i\alpha_i g_i\otimes g_i,\quad
 l(x)=\sum_i\alpha_i g_i(x)^2,\qquad
 v_i(x)=\sqrt{\alpha_i}g_i(x)/\sqrt{l(x)}
\]
其中 \(z_i\) 独立标准实高斯，零行取零。令 \(C_\alpha\) 为 \(|f|\) 的中心化协方差，\(\psi_*=1-2/\pi\)，\(\theta_{xy}=\langle v(x),v(y)\rangle\in[0,1]\)。由 [R14 的二维高斯积分](../physical-rate118/README.md)，
\[
 \operatorname{Tr}C_\alpha=\psi_*,\qquad
 0\le C_\alpha(x,y)\le\psi_* K_\alpha(x,y)\theta_{xy}
                             \le\psi_* K_\alpha(x,y).
\]
故 \(\|C_\alpha\|\le C a,\ \|C_\alpha\|_2\le C\sqrt a\)，因为 \(0\preceq K_\alpha\preceq a S\)，且核逐点支配可用在向量的绝对值上。

沿 C5 取 \(D=\delta L^{4/3}\)、真实正核时间 \(z\in[1/D,2/D]\)，使 \(P^\perp\) 中 \(\log y>-D\) 者至多 \(O(X^{1/4})\) 维。令 \(T_z=e^{-cz}W_z\)。正性与 D277.3 给
\[
 \operatorname{Tr}[(1-T_z)C_\alpha]
 \le E\langle f,(1-T_z)f\rangle
 \le cz+\sum_i\alpha_i d'_i
 \le cz+C\sqrt a .
\]
第一步扣均值和逐点取绝对值都只降费用。高能区 \(1-T_z\ge1-e^{-1}\)，中间区用协方差范数支付。因此
\[
 \operatorname{Tr}[(1-S)C_\alpha]
   \le C(cL^{-4/3}+X^{1/4}a+T\sqrt a)=:\eta_* .
\]
这里 \(\eta_*=O(cL^{-4/3})\)，因 \(c\sim1/m,\ m\le L\)。又 \(\operatorname{Tr}(S K_\alpha)=1+O(a)\)。于是
\[
 \begin{split}
 \sum_i\alpha_i\Big(1-\big\|\textstyle\int v\,d\sigma_i\big\|^2\Big)
 &\le\iint S(x,y)K_\alpha(x,y)(1-\theta_{xy})\,dxdy\\
 &\le C(\eta_*+a).
 \end{split}
\]
第一行只保留同号项，全部不同号项非负。第二行由协方差的核上端。对 \(\alpha_i>0\)，
\(\sqrt{\alpha_i}\int v_j\,d\sigma_i\le\sqrt{\alpha_j}\langle g_i,g_j\rangle\)，故上式中均值向量的异号坐标平方总贡献至多 \(Ca\)。由 Jensen，
\[
 1-\int l(x)\max_i v_i(x)^2\,dx
 \le 1-\int l(x)\sum_i v_i(x)^4\,dx
 =\sum_i\alpha_i\int (1-v_i^2)\,d\sigma_i
 \le C(\eta_*+a).
\]
最左为先验 \(\alpha\) 下最小单片错分率。

允许随机判别 \(r_i(x)\ge0,\ \sum r_i(x)=1\)。可达错误向量 \((\int(1-r_i)d\sigma_i)_i\) 构成有限维紧凸集，因 \(L^\infty\) 单位球弱星紧，所有约束弱星闭且 \(\sigma_i\) 有密度。对它和上述先验多面体用双线性极小极大，得到对所有先验同时满足该平均界的一份 \(r\)。按最大 \(r_i(x)\) 确定性报号至多把每一号的误差加倍。于是可在原格预选一份 \(J\)，使得
\[
 \sigma_i(J\ne i)\le C c L^{-4/3}
       \quad\text{除至多 }\lceil\sqrt X\rceil\text{ 个号外}. \tag{5}
\]
否则在这么多个超限号上取均匀先验即可矛盾。判别可以只依赖密度向量，先对向量生成的子代数作条件平均再最大化。若另要空间平移不变且 \(g_i\) 未必逐点不变，可改用 \(Pg_i\) 在全零动量窗上的投影，取 \(|P_{\rm inv}g_i|^2/\|P_{\rm inv}g_i\|^2\) 作密度（零列改用任一固定不变概率密度），前提是该投影在宽窗内删去 \(O(1)\) 维。此时 \(\sum_i\|g_i-|P_{\rm inv}g_i|\|^2=O(1)\)，对任一允许先验更改平均风险至多 \(O(\sqrt a)\)，仍可在受限的判别类作同一论证。

该读数满足 P277.6。在 \(I\) 上把 \(\sigma_i\) 换成 \(\nu_i=f_i^2dx\) 的总 TV 代价为 \(O(\sqrt X)\)。再按 P277.6 后的两项 HS 比较反向换回短圆真联合律。遗漏的 \(I_0\setminus I\) 只有 \(O(T^2)\) 个号，\(I_0\) 外短核平方和为 \(O(1)\)，故短圆错误为 \(O(cL^{-4/3}+X^{-1/2}+T^2/X)=O(cL^{-4/3})\)。这个吸收只在当前峰列使用。

**从逐号界到 (2)。** 先支付 (5) 的例外及因 \(b_j>X^{-1/2}\) 删去的号，合计 \(O(X^{-1/2})\)。固定另 \(q\) 个彼此圆距至少 \(4s\) 的原格位置。对每个余号 \(i\) 把含这些位置的 \(q\) 条网格弧放宽，插入乘子 \(M=1_{\{J\ne i\}}\)。每段剩余 \(Q_i^{l}\) 都有 \(l\ge2\)，以 \(\rho_i^l g_i\otimes g_i\) 替换的余项迹范数至多 \(d_i^2\)。主项是 \(q\) 个
\(\langle W_vg_i,M W_{s-v}g_i\rangle\le C(\sigma_i(J\ne i)+(d'_i)^2)\)
的乘积再乘 \(\rho_i^{n-q}\le C\)。因此非空而这 \(q\) 个点全错的概率（限余号）至多
\(C_q[(cL^{-4/3})^q+X^{-1}]\)。
若某个余号样本的错误比例至少 \(\epsilon_m/L\)，独立均匀抽 \(q\) 个原格位置全错且彼此间距合格的概率至少 \((\epsilon_m/(2L))^q\)，因为每处至多排除 \(8s/T+O(1/N_0)\)，且 \(\epsilon_m T/L\sim\sqrt m\to\infty\)。平均即得 (2)。

## 5　均匀刷新模型

在 D277 §5 的严格正模型取
\(r=(\log L+w+L^{-1})/L,\ 0\le w\le\log L\)，原格先够细以容纳取整。未条件 Poisson 圆上以 \(Z_r\) 数后续空长至少 \(r\) 的刷新点，\(\mu=\beta T=L+O(1/X)\)。每个固定 \(a\ge1\) 的降阶乘矩为
\[
 E(Z_r)_a=(\mu e^{-\mu r})^a(1-ar)_+^{a-1}.
\]
确实指定 \(a\) 个有序起点，彼此顺向至少相隔 \(r\) 时，待空弧互不重叠。固定第一点后将其余点绕圈排序，间隔单纯形中每段减 \(r\)，剩余体积比为 \((1-ar)_+^{a-1}\)。空弧联合概率为 \(e^{-a\mu r}\)。此积分可先按 Poisson 总数展开。用容斥或逐阶 Bonferroni，
\[
 \Pr(Z_r\ge1)=1-\exp(-e^{-w})+o(e^{-w})
\]
对上述 \(w\) 一致。事实上令 \(d=\mu e^{-\mu r}=(1+o(1))e^{-w}\)，从 \(a\ge2\) 起替换体积比为一，总误差至多 \(\sum_{a\ge2} d^a a(a-1)r/a!=r d^2 e^d\)。

在真圆上此支质量为 \(\Pr(Z_r\ge1)/Z,\ Z=1+(D_0-1)e^{-\mu}=2+o(1)\)。有刷新却全报非空的总质量由 O6 精确为 \((h_s^n-1)/h_T=O(L/X)\)。按 D277 §5 选长弧截取指定长度，在无刷新支独立均匀选同长度起点，带坐标的完整原片保留记录同律。故任意二值预测器的最坏删片错误、双向交换的可达换号率，分别至少
\[
 \tfrac12[1-\exp(-e^{-w})]+o(e^{-w}),\qquad
 1-\exp(-e^{-w})+o(e^{-w}).
\]
下端只用一个普通正半群，未验证 Wilson 换轴与共同历史。特别 \(w\to+\infty\) 时两个系数分别达到 \(1/2,1\)。

## 6　原稿交叉审计

D277.1–7 的逐弧放宽及远距对计数成立。P277.6 可用同一立方的 #140 B14 第一个排列证明配 #119 W21，后者第一轮直接用 #118 C5 的 \(c L^{-4/3}\) 项。三处都要选相同短圆、相同切口和可相容的字母数。此步不依赖 #126 的长方空间。P277.1 本身对任意名单和预置分类成立，D277.6 的主项还可显式写为 \((1/2+o(1))e^{-(a/T)(L-2\log T-C)}\)。D277.7 只需其常数级上界。

若保留原 P277.6 读数而不作 §4 的选择，则仍有 (1)，对非空样本只能直接援引 D277.5。此时取损失裕度 \(\epsilon_m/L\)，得到总失败上端 \((1/2+o(1))e^{-w}+O(m^{-1/2}L^{-1/3}+L\sqrt m/\sqrt X)\)。当 \(e^{-w}\) 比后项还小时，不能据此直接给出相对常数。

从项目根运行 `python3 -I -B math_tools/handoffs/2026-12-15/physical-turnclock279/check_sharp.py`。仅使用 Python 标准库，不写文件。有理数复核 936 组容斥与不等间距上界，以及 27 组带权角度和 Bayes 上界。该检查不验证 Wilson 前件。
