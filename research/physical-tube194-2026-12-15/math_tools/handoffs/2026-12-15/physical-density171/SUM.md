# 两份原号在一张壳上的有效维数

2026-12-17。ND11–28。只用 [原输入](../physical-stride168/INPUT.md) 的两份同长原圆和预定整色 \(T=K_{\diamond,C}\)。无序号对的读数 \(B_{jk}\) 是原号指示积减换序积，\(j<k\)。**交换算负票，固定空间全部扣除。** \(Y_i=\beta S(U_i)/\sqrt V\)，\(Y=Y_1+Y_2\)。按 [XC6](../physical-exchange170/SHELL.md) 的普通 S1 无界列，\(M=X+O(1)\)，\(p_*=\max_j p_j\le5/(4M)\)，\(D_*=XL^2\log X\)。以下所有概率均用原律或它的总值条件律。长时谱窗是辅助扫描的窗。

## 1　反对称投影的最优近似误差

几乎每个总值 \(y\) 处置
\[
 E_y={\bf1}_{[1-d,1)}(T_y),\quad
 \mu_i=\|B_i\|_y^2,\quad e_y=1-\sum_i\mu_i,\quad
 l_y=\sum_i\|(1-E_y)B_i\|_y^2,\qquad
 L_r(y)=\operatorname{Top}_r(\mu),\quad D_r=E L_r(Y).
 \tag{ND11}
\]
\(i\) 遍历 \(j<k\)，Top 为最大 \(r\) 项之和，\(r=0\) 取零。\(e_y\) 为同号质量。每格有
\[
 E e_Y=\sum_j p_j^2,\qquad E l_Y\le \zeta(d)
   =C[X^{-3/10}+(dD_*)^{-1}+e^{-cV}].
\]
令 \(N_y\) 的各列为 \(B_i/\sqrt{\mu_i}\)，删除零列。给定 \(0<\alpha<1\)，计
\(s_\alpha(y)=\operatorname{rank}{\bf1}_{[1-\alpha,1]}(N_y^*E_yN_y)\)。
这项计数保证一个共同系数空间上所有组合均保留 \(1-\alpha\) 以上的平方范数。另记
\[
 \delta_r(y)=\inf_{\operatorname{rank}P\le r}
       \sum_i\|(1-P)E_y B_i\|_y^2 ,
\]
其中 \(P\) 为正交投影。这项计数保留各列原概率权。两者分别满足
\[
 \boxed{\begin{split}
 \Pr\{s_\alpha(Y)\le r\}
    &\le\sum_jp_j^2+D_r+\zeta(d)/\alpha,\\
 0\ \le\ 1-e_y-L_r(y)-\delta_r(y)&\le l_y .
 \end{split}}                                                       \tag{ND12}
\]
第一式将 [XC29](../physical-exchange170/PAIR.md) 加强为条件归一的共同谱下端。确实，记 \(H=N_y^*E_y N_y\)，\(R={\bf1}_{[1-\alpha,1]}(H)\)。则
\(I-H\succeq\alpha(I-R)\)，同 \(\operatorname{diag}(\mu)\) 取迹即有
\(l_y\ge\alpha[1-e_y-L_{s_\alpha}(y)]\)，因为投影对角元在 \([0,1]\) 且和为秩。第二式的下端可直接保留最大 \(r\) 项的像。上端用
\(B^*E_yB\preceq B^* B=\operatorname{diag}(\mu)\)，故最优 \(r\) 维投影能收回的质量至多 \(L_r(y)\)。这可对矩阵对角化后再用投影对角元证明。两式都允许 \(r\) 随壳取值，此时右侧 \(D_r\) 相应改为 \(E L_{r(Y)}(Y)\)。

特别有两个方向的核验。设 \(0<\xi<\eta<1\)，则
\[
 \begin{split}
 0&\le 1-\sum_jp_j^2-D_r-E\delta_r(Y)\le\zeta(d),\\
 \Pr\{\delta_r(Y)\le\eta-\xi\}
   &\le \Pr\{L_r(Y)\ge1-\eta\}
                   +(\zeta(d)+\sum_jp_j^2)/\xi ,\\
 \Pr\{L_r(Y)\ge1-\eta\}&\le\Pr\{\delta_r(Y)\le\eta\}.
 \end{split}                                                       \tag{ND13}
\]
令 \(dD_*\to\infty,\ d<1\) 时，\(D_r\to1\) 与典型壳上 \(\delta_r\to0\) 依概率成立等价。名单几乎收齐时，不能仅由此否定不带权的代数秩。若只需预定固定精度，后文均可用 \(d=D/D_*\) 且 \(D\) 为充分大的固定常数。

## 2　单份能量密度的一个宽度无关判据

先给不需 Wilson 结构的实轴版。令 \(u_j\) 是 \((Y_i,A_i=j)\) 的未归一密度，\(g=\sum_j u_j\)，\(f=g*g\)。取任意 \(0\le v_j\le u_j\)，删去总质量 \(\epsilon_0=\sum_j\int(u_j-v_j)\)。允许用另一个容易计算的非负可积函数 \(b\) 上控。假定
\[
 \sum_jv_j\le b,\qquad v_j\le \theta b\quad(0<\theta\le1).
\]
总可取 \(v_j=u_j,\ b=g,\ \theta=1\)。置
\[
 c_b(y)=\mathop{\rm ess\,sup}_{x}\min\{b(x),b(y-x)\},\qquad
 \mathcal K(b)=\int_{\mathbb R}c_b(y)\,dy .
 \tag{ND14}
\]
对 \(F_t=\{b>t\}\) 用 \(F_t+_{\rm ess}F_t=\{y:({\bf1}_{F_t}*{\bf1}_{F_t})(y)>0\}\) 计和集，自动忽略任意零测修改。分层积分给
\[
 \mathcal K(b)=\int_0^\infty |F_t+_{\rm ess}F_t|\,dt .
\]
对任意 \(j<k\)，在 \(b(x)\le b(y-x)\) 的部分用 \(v_j(x)\le\theta c_b(y)\)，其余部分反过来用 \(v_k(y-x)\le\theta c_b(y)\)。于是
\[
 2(v_j*v_k)(y)\le2\theta c_b(y)(p_j+p_k)\le4p_*\theta c_b(y).
\]
两份中有一份被删的代价至多 \(2\epsilon_0\)。合并上端得
\[
 \boxed{\displaystyle
 D_r\le2\epsilon_0+
    \int\min\{ f(y),4rp_*\theta c_b(y)\}\,dy
 \le2\epsilon_0+4rp_*\theta\mathcal K(b).}
 \tag{ND15}
\]
另外 \(D_r\le2\epsilon_0+2r\theta^2\|b\|_1^2\)，用两个上端直接卷积。若改用密度近似 \(b\)，可取 \(v_j=u_j\min(1,b/g)\)（零分母取零），此时 \(\theta=1,\ \epsilon_0=\int(g-b)_+\)。若 \(b=g\)，删去后验 \(u_j/g>\theta\) 的点，则 \(\epsilon_0=\Pr\{\Pr(A_i=j\mid Y_i)|_{j=A_i}>\theta\}\)。上端仅查标签本身所见的后验尾。

**后果。** 对所需壳错误率 \(\epsilon>0\) 取 \(\epsilon_0\le\epsilon/16\)。若可令 \(\mathcal K(b)\le K\)，则在概率至少 \(1-\epsilon\) 的一张壳上有
\[
 s_\alpha(Y)\ge
       \left\lfloor c_\epsilon X/(\theta K)\right\rfloor ,
       \qquad d=D_{\epsilon,\alpha}/D_* .
 \tag{ND16}
\]
取 \(c_\epsilon\) 小、\(D_{\epsilon,\alpha}\) 大后用 ND12。允许 \(K,\theta\) 随格变。若 \(b\) 是概率密度，且各高度上超水平集为至多 \(k\) 个区间的并，则 \(\mathcal K(b)\le2k\)，因为所有两区间和的长度之和至多 \(2k|F_t|\)。单峰时恰为 \(2\)。平移和任意常数倍伸缩概率分布不改 \(\mathcal K\)。这覆盖任意宽的单峰分布、各峰相隔任意远的固定峰数分布，也覆盖高度集合有界倍增而峰数发散的分布。只需 \(L^1\) 近似到预定精度，容许近似复杂度依赖精度。

因此任意 \(O_\epsilon(1)\) 的上述倍增条件已经给 \(\Omega_\epsilon(X)\)。若还可取 \(\theta=O_\epsilon(X^{-\gamma})\) 则有 \(\Omega_\epsilon(X^{1+\gamma})\)，\(0\le\gamma\le1\)。例如单份后验能把候选名单缩到 \(X^\gamma\) 量级，仍须查其最大权的尾才能用后一结论。没有从熵的平均值强行推出逐号上端。

## 3　为什么在原格只需固定宽度的柱表

取 \(0<h\le1\) 为任意固定宽度，单份格号 \(K_i=\lfloor Y_i/h\rfloor\)，令
\[
 w_{j,s}=\Pr(A_i=j,K_i=s),\quad w_s=\sum_j w_{j,s},\quad
 B=K_1+K_2,\quad H=\lfloor(Y_1+Y_2)/h\rfloor .
\]
\(B\) 和 \(H\) 不相等，\(H-B\in\{0,1\}\)。以 \(D_r^B,D_r^H\) 分别表示只给这两个读数的最优无序异号名单命中率。特别
\[
 D_r^B=\sum_{n\in\mathbb Z}\operatorname{Top}_r
       \left\{2\sum_s w_{j,s}w_{k,n-s}:j<k\right\}.
 \tag{ND17}
\]
在原 \(SU(2)\) Wilson、\(A\) 可由两片读出时，有绝对常数使
\[
 \boxed{\displaystyle
 \tfrac12 D_r^B\le D_r\le C D_r^B+e^{-c\beta V}.}
 \tag{ND18}
\]
同时 \(D_r^H\le D_r\le C D_r^H+e^{-c\beta V}\)。这次比较保常数倍，和 XC30–31 的加法精度不同。上端只用一份的颜色条件密度。留出 [SC20](../physical-scales159/README.md) 中避开读号边的零色，在好外部上将单份 \(Y_1\) 的条件密度记作 \(k\)。它满足
\[
    k(x)\le (C/h)\int_{x-h}^{x+h}k(t)\,dt,\quad 0<h\le1 .
 \tag{ND19}
\]
确实，SC11 的各项密度对数凹，卷积保对数凹，见 [XC30 后](../physical-exchange170/PAIR.md) 的二阶子式证明。SC20 给峰高上端，[AG24](../physical-angle160/README.md) 在条件均值左右各一处都给绝对正下端，取位置为均值加减一即可。任选 \(x\) 处有正密度，向其中较远一点移 \(h\) 以内，沿途密度至少是两端密度的较小者，故至少 \(c k(x)\)。零钉的常量项只作平移。

给定这份外部及整个第二份原圆，标签均已给出，\(k\) 只平移。故把第一份的坏外部删去后，任一号对子密度都满足 ND19，不必先除以稀有号概率。对第 \(n\) 箱内任意 \(x\)，右边只用第 \(n-1,n,n+1\) 箱。先对列取 Top 再在本箱积分，至多相邻三箱各自 Top 和乘常数。按箱相加即可上控 \(D_r\)，被删坏外部只付一次。另一方面，给 \(B\) 后可列两张 \(H\) 名单的并，给 \(H\) 后也可列两张 \(B\) 名单的并。由 \(D_{2r}\le2D_r\) 及相应的离散式即得 ND18。两份对换对称只用于完整无序表，第一份删外部后不需再对称。

**直接只查无标签的柱表。** 离散版
\[
 c_n=\max_s\min(w_s,w_{n-s}),\quad
 \mathcal K_{\mathbb Z}(w)=\sum_n c_n
   =\int_0^\infty\#(E_t+E_t)\,dt,\qquad E_t=\{s:w_s>t\}.
 \tag{ND20}
\]
将 ND15 的证明按整数逐点求和，得到
\[
 D_r^B\le4rp_*\,\mathcal K_{\mathbb Z}(w),\qquad
 D_r^B\le\sum_n\min\{(w*w)_n,4rp_*c_n\}.
 \tag{ND21}
\]
允许删质量 \(\epsilon_0\) 后用上盖 \(b_s\) 和 \(\theta\)，同 ND15。尤其若 \(h=1\) 时单份整数分布，对任意 \(\epsilon>0\) 都能在总变差 \(\epsilon\) 内用 \(\mathcal K_{\mathbb Z}=O_\epsilon(1)\) 的表逼近，就有典型同壳线性下端。可先累加原柱表再排序高度做和集，**不需要读号**。此时的实际作用量分辨率是 \(L^2/\beta\)。反之若沿某列取 \(r=o(X)\)，在固定正比例的壳上 \(s_\alpha(Y)\le r\)，取 \(dD_*\to\infty\)，则该列上每份小于充分小固定误差的近似表均须满足
\(\mathcal K_{\mathbb Z}\ge cX/r\)（\(r\ge1\)），且 ND21 的截短和也须有正下端。方向失效迫使能量值具有加法分散，单看宽度发散不足以说明这一点。


## 4　趋一命中率在固定箱宽下也可双向判断

ND18 直接处理趋零，下面保留同一个 \(r\) 比较趋一。只在本节用 [ND2](LAW.md) 的原限序误差 \(\tau\)。对 \(0<h\le1\)，有
\[
 \boxed{\begin{split}
 1-D_r^B&\le 2e^{2h^2/9}\sqrt{1-D_r+2\tau}+2\tau,\\
 1-D_r&\le C(1-D_r^B+2\tau)+2\tau.
 \end{split}}                                                        \tag{ND22}
\]
从而在 \(dD_*\to\infty\) 下，
\[
 \delta_r(Y)\to0\ \text{依概率}
    \quad\Longleftrightarrow\quad D_r\to1
    \quad\Longleftrightarrow\quad D_r^B\to1.
 \tag{ND23}
\]
给定单份整数表 \(w_{j,s}\) 做一次离散卷积即能实施 ND23。\(r\) 可在每个格改变。既没有让箱宽随 \(r\) 变，也未把 \(B\) 误作真实总值的箱号。

**证明。** 先在 ND2 的独立高斯混合模型里证明。任意名单的成功或失败事件移到真律只付 \(2\tau\)，最优值亦如此。给定两份中心 \(c_1,c_2\) 及两号，总值 \(z\) 的条件密度 \(p(z)=\varphi_9(z-c_1-c_2)\)。

只给 \(B\)，可在 \([hB,h(B+2)]\) 均匀随机生成一个 \(z'\) 交给实值解码器。\(z,z'\) 都在这段，故 \(z'\) 的条件密度 \(p'\) 满足
\[
 p'(x)\le (2h)^{-1}\int_{-2h}^{2h}p(x+t)\,dt,\qquad
 \left\|\frac{p'}p\right\|_{L^2(p)}
         \le2e^{2h^2/9}.
\]
第二式由高斯平移的二范比 \(e^{t^2/18}\) 及积分三角。对失败事件用 Cauchy，再对中心和号平均。最优确定名单不差于随机名单，给 ND22 首行。

反向给总值 \(z\) 后，条件于中心和两号，第一份是均值 \((z+c_1-c_2)/2\)、方差 \(9/4\) 的高斯。故 \(\{Y_1/h\}\) 在单位圆上的密度
\(\sum_m h\varphi_{9/4}(h(m+t)-(z+c_1-c_2)/2)\) 有绝对正下端，只取括号内绝对值不大于一的项即可。记 \(s=\{z/h\}\)，若第一份小数部分 \(\le s\)，则 \(B=H\)，否则 \(B=H-1\)。选对应较长区间的那个 \(\widehat B(z)\)，则即使给定两号、中心和总值，命中这个 \(B\) 的条件概率仍至少 \(c>0\)。用 \(B\) 名单在 \(\widehat B(z)\) 处的值作实值解码。若此解码错，真正按 \(B\) 解码的条件错率至少 \(c\)。积分给第二行。两份相同亦计为名单未命中，所有不等式方向不变。

## 5　只查原场余项的整数分布

也可用 ND1 的 \(C_0\)，记 \(T_i=\lfloor C_0(U_i)/h\rfloor,\ B_0=T_1+T_2\)，\(D_r^{B_0}\) 用这个整数和猜同一原号对。由高斯平移直接有
\[
 \boxed{\begin{split}
 D_r&\le(1+2h/\sqrt{18\pi})D_r^{B_0}+2\tau,\\
 1-D_r&\ge 2\Phi(-h/3)(1-D_r^{B_0})-2\tau .
 \end{split}}                                                       \tag{ND24}
\]
\(\Phi\) 为标准正态分布函数。给 \(B_0=n\) 后，混合的中心和属于 \([nh,nh+2h]\)。该区间内所有方差九的高斯在实轴上逐点上包、下包的积分分别为 \(1+2h/\sqrt{18\pi}\) 与 \(2\Phi(-h/3)\)。给 \(n\) 和总值后，命中项按上包乘其先验，未命中项按下包乘其先验。对实值名单积分即可，无需假设中心的条件律单峰。于是 ND20–21 也可只查余项的整数柱表。实值总能量尽管包含这一份高斯波动，仍可能无法识别许多彼此相距大的峰属于哪些相。

## 6　有界概率宽度给几乎全维的子空间

这里用的条件弱于二阶矩一致有界。假设存在逐格中心 \(a\)，对任意 \(\eta>0\) 都有一个固定 \(W_\eta\)，使在原限序上
\[
 \Pr\{|C_0-a|>W_\eta\}\le\eta .
 \tag{ND25}
\]
可等价地用单份 \(Y_i\) 改写，因 \(Z\) 的二阶矩由 U18、U39 一致有界。则对任意 \(0<\epsilon,\alpha<1\) 存在固定 \(D\)，使
\[
 \boxed{\displaystyle
 \Pr\left\{s_\alpha(Y)\ge(1-\epsilon)\binom M2\right\}
          \ge1-\epsilon,\qquad d=D/D_* .}
 \tag{ND26}
\]
尤其即便比热很大，只要异常来自可删长尾，仍有几乎全维的真两份反对称表。

取 \(\eta\) 比 \(\epsilon\) 小充分多。除去至多 \(8\eta M/3\) 个号，各自的 \(\nu_j([a-W_\eta,a+W_\eta])\ge p_j/2\)。取固定 \(R\) 使 \(\Pr(|N(0,9)|>R)\le\eta\)。在 \(|y-2a|\le2W_\eta+R\) 上，两好号的
\(\widetilde f_{jk}(y)\ge c_\eta/M^2\)，且 \(\widetilde f(y)\le1/\sqrt{18\pi}\)。该区间外的真概率至多 \(3\eta+2\tau\)。由 ND9，在真壳平均下
\[
 E_Y\sum_{j<k}|\mu_{jk}(Y)-\widetilde f_{jk}(Y)/\widetilde f(Y)|\le8\tau .
\]
所以除去 \(o(1)\) 的壳，只再损失至多 \(\epsilon\binom M2/4\) 个号对，就有 \(\mu_{jk}(y)\ge c'_\eta/M^2\)。在这些条件归一的列上，\(I-H\) 的压缩迹至多 \(M^2 l_y/c'_\eta\)。用 Markov 及 ND11，取 \(D\) 大到使这笔迹除以 \(\alpha\) 后至多 \(\epsilon\binom M2/4\)，壳例外概率至多 \(\epsilon/4\)。由有限维极小极大原理得 ND26。保留空间可随 \(y\) 变化。没有由近全维计数推出每张壳有同一组固定系数。

**只取正比例质量的版本。** 若某个可移动的固定宽度区间有 \(C_0\) 质量至少 \(\xi>0\)，同样推理给至少 \(c_\xi X^2\) 个共同方向的壳概率有正下端。确实先保留在该区间的条件质量至少 \(\xi/2\) 的号，其总质量至少 \(\xi/2\)，数目至少 \(c_\xi X\)。两份中心都落入该区间的概率至少 \(\xi^2\)。再取高斯绝对值至多三并把中心相加，就在一只固定宽度的区间内得到固定正质量。沿用上段的下端和迹估计，最后只需异常概率小于这份质量的一半。这一版不保证 \(1-\epsilon\) 的高概率。

## 7　把条件写成一次可否证的上限

若仅有单份无标签柱表，可将 ND20 进一步截短。记
\[
 W_n=(w*w)_n,\qquad
 \mathfrak A(a)=\sum_n \min\{W_n,a c_n\}.
 \tag{ND27}
\]
当整数和 \(B\) 按原律抽取时，\(\mathfrak A(a)=E\min(1,a c_B/W_B)\)。因此 \(\lim_{a\downarrow0}\limsup\mathfrak A(a)=0\) 等价于 \(c_B/W_B\) 在原限序上依概率有界。这个条件只在真正遇到的和上计费，足以保证同壳线性下端。由 ND12、18、21，沿任意 \(dD_*\to\infty\)，若有 \(r=o(X)\) 和固定 \(\xi>0\) 使
\(\Pr\{s_\alpha(Y)\le r\}\ge \xi\)，则
\[
 \boxed{\displaystyle
 \Pr\{c_B/W_B\ge c_\xi X/r\}\ge c_\xi .}
 \tag{ND28}
\]
这一步由 \(\mathfrak A(4rp_*)\ge c\xi\) 分割阈值得到。上端检验不用二阶矩、\(A\) 或任一辅助钟。反向失效并不等于某张壳一定能用短名单解码真实号。查真实号时应使用 ND13、ND17、ND23。更高的柱表重建精度见 [ND29–36](RESOLVE.md)。

