# 原场平均下，热分辨率如何限制最优次序表

## C1　对象与结论

用 [Code CB1](../physical-order293/Code.md) 的 \(D_t=\|k_t*\mu_U-1\|_2^2\)，\(t>0\)，热核在单位三球，\(c_i=i(i+2)\)、\(N_i=i+1\)。总步数 \(k\le N\)。给表 \(\sigma\in\{\pm1\}^k\) 非负权 \(p_\sigma\)，总和一，至多 \(M\le2^k\) 张有正权；\(\mu_U\) 给读到的 \(G_\sigma(U)\) 这些权。表和权都在看场前定死。现取**原场平均**的最优值
\[
     D^{\rm ord}(k,M,t)=\inf_p E_\rho D_t .
\]
最坏条件核的最优值在 CB3。两种实验的输入不同。

沿 [Sequence](Sequence.md) 的原几何，固定横距 \(h,h'\)，假设 \(N_*/\beta^{1/10}\to\infty\)。令
\[
     k/\beta^2\to u\in(0,\infty),\quad t\downarrow0,\quad
     M t^{3/2}\to\gamma\in(0,\infty],\quad
     k^{-1}\log(t^{-3/2})\to R\in[0,\log2].
\]
定义一个只用 [Alternating](../physical-alternating304/Alternating.md) 的无限格数表的实函数
\[
 F(R)=\max_{\nu}\left\{\delta_0+
   2\sum_{j>0}\delta_j E_\nu\sigma_0\sigma_j:
   \ \nu\text{ 是双向平稳符号过程},\ h(\nu)\ge R\right\}.
\]
熵率 \(h=\inf_b H(\sigma_{[0,b)})/b\) 按自然对数计。费用满足
\[
 \boxed{\quad D^{\rm ord}(k,M,t)\longrightarrow
     \frac{\sqrt\pi}{4\cdot 2^{3/2}\gamma}
                 + k_{2uF(R)}(1)-1 .\quad}                        \tag{C1}
\]
对 \(R=0\) 有 \(F(0)=D_{\rm const}\)。在单位横距上，时钟 \(4F(0)>1.01661265\)。对 \(R=\log 2\)，\(F(R)=\delta_0\)，对应 \(4F<.98102508\)，见 [Integer](../physical-alternating304/Integer.md)。所以即使 \(M\) 始终准许全部表，只通过减小热分辨率 \(t\)，第二项的最优值也会严格升高。若 \(\gamma=0\)，费用由同表项发散。

## C2　近对的真实热密度不会抹掉对角

记 \(s=(\sigma-\tau)/2,\ E=\mathcal D_k(s)\)，\(\sigma,\tau\) 独立按同一份 \(p\) 抽，\(a=\sum p_\sigma^2\)。逐场卷积后
\[
 1+E_\rho D_t= a k_{2t}(1)+
        E_{p,p}\big[1_{\sigma\ne\tau}E_\rho k_{2t}(G_\sigma G_\tau^{-1})\big].
\]
只须考虑 \(E_\rho D_t\) 有界的子列，则 \(a=O(t^{3/2})=o(1)\)，且
\(a\ge1/M\)。这里用热核全体非负。对交叉项不能仅从有限个 Fourier 块一致近似就扣掉剩下的高频。

若 \(d(\sigma,\tau)\le\eta k\)，由 (1) 及 \(E\le d D_{\rm const}\)，对每个固定 \(s_0>0\) 有
\[
     \lim_{\eta\downarrow0}\liminf
        \inf_{d\le\eta k} E_\rho k_{2s_0}(G_\sigma G_\tau^{-1})
                     \ge k_{2s_0}(1).
\]
用一致收敛的热核级数逐项取有限前缀即可。取 \(t<s_0\)，谱展开给 \(D_t\ge D_{s_0}\) 逐场成立。展开后所有对在完整热核下非负，因此近对概率的二重上极限 \(\le C/k_{2s_0}(1)\)。再送 \(s_0\downarrow0\)，得到
\[
        \lim_{\eta\downarrow0}\limsup P_{p,p}(d\le\eta k)=0 .     \tag{C2}
\]
在远对 \(d>\eta k\) 上，密度版本的 (1) 给
\[
       E_\rho k_{2t}(G_\sigma G_\tau^{-1})
                         = k_{2t+4E/\beta^2}(1)+o_\eta(1)
\]
对任意小 \(t\) 一致，因为测试核的 Haar 积分恰为一。固定有限阶数 \(I\)，远对上的热核值下截到 \(I\)。以 (C2) 把有限和补回全部对，不影响下极限。因 \(\mathcal D_k\) 正半定，
\[
      E_{p,p}E=\tfrac12(E_p\mathcal D_k(\sigma)-\mathcal D_k(E_p\sigma))
                         \le \tfrac12 E_p\mathcal D_k(\sigma).
\]
为上控末项，取独立的长 \(k\) 码块，各按 \(p\)，再加均匀随机原点。所得双向平稳过程 \(\nu_k\) 的熵率 \(H(p)/k\ge-\log a/k\ge R-o(1)\)。给定原点时，长样本只丢两端至多两块，不给时熵差至多 \(\log k\)。每位能量和 \(E_p\mathcal D_k(\sigma)/k\) 差至多 \(2\sum j\delta_j/k\)，因为每个越块协方差项至多一。取有限维柱概率的对角子列，熵率是连续函数族的下确界，极限过程仍有熵率至少 \(R\)。能量函数一致收敛，故
\[
      \limsup E_p\mathcal D_k(\sigma)/k\le F(R).                  \tag{C3}
\]
同样的紧性给 \(F(R)\) 的最大值存在。逐固定阶用指数 Jensen，先取原下极限，再 \(\eta\downarrow0\)，后 \(I\to\infty\)，连同 \(a k_{2t}(1)\) 及 CB3 的三球常数即得 (C1) 下端。没有将有符号的单对角色逐项当正数。

## C3　用固定块的频数构造确定码本

先设 \(R<\log2\)。取能量尽量接近 \(F(R)\) 的平稳过程，与全部翻号等权混合，使每位均值零。再掺任意小比例的独立公平过程，使熵率严格大于 \(R\)。凹性或给混合标签直接给熵率下端。取固定大块长 \(b\)，其字母表 \(\mathcal A=\{\pm1\}^b\) 的边缘律为 \(p_b\)，则
\[
   H(p_b)/b>R,\qquad
   F_b=b^{-1} E_{p_b}\mathcal D_b(\sigma)
\]
可任意接近 \(F(R)\)。取 \(n=\lfloor k/b\rfloor\)，按 \(p_b\) 的整数量化频数（每项差至多 \(1/n\)）列成长度 \(n\) 的全部等频序列，余位填同一固定号。记集合 \(\mathcal T\)。由多项式系数或阶乘的对数积分比较，
\[
    \log|\mathcal T|= n H(p_b)+o(n).
\]
取 \(m=\min(M,|\mathcal T|)\)，有 \(m t^{3/2}\to\gamma\)。从 \(\mathcal T\) 无放回均匀选 \(m\) 张等权表。两张不同表在选表平均下恰为全频数类中无放回抽得的有序二元组。

对独立的两只表，逐块配对的平均能量
\[
 \frac1{nb}\sum_{l<n}\mathcal D_b((\sigma^{(l)}-\tau^{(l)})/2)
                         \to F_b/2
\]
依概率，且对任何固定正容差其例外概率指数小于一。确实联合频率表的概率是多项式因子乘以 \(\exp[-n I(\text{联合表})]\)，由两份固定边缘的排列数直接相除。边缘都趋 \(p_b\)，偏离积律固定量时互信息有正下端。去掉重合的一对只需除以 \(1-1/|\mathcal T|\)。同理 \(d/k\) 依概率趋 \(1/2\)，\(d<k/3\) 的概率至多 \(Ce^{-c_b k}\)。全段能量除以 \(k\) 与上式的差不超过 \(2\sum j\delta_j/b+O(b/k)\)。

需要处理的是例外对。若 \(5\le d<k/3\)，由 [TW1、TW5](../physical-order293/TwoWords.md)
\[
      E_\rho k_{2t}(G_\sigma G_\tau^{-1})
         \le 1+\sum_{i\ge1} N_i^2\min(1,C(1+\beta)/N_i)^5
         \le C'(1+\beta)^3 .
\]
若 \(1\le d<5\)，用 \(k_{2t}(1)\le C t^{-3/2}\)，但这样的对只有 \(O(k^4)/(|\mathcal T|-1)\) 的比例，严格熵率余量足够。因此对任何 \(t\) 的共同极限，交叉项的上极限至多 \(k_{2u(F_b-O(1/b))}(1)\)。取一套不比平均差的确定表，再放开块长和逼近精度，得所需上端。

若 \(R=\log2\)，取全体 \(2^k\) 张组成 \(\mathcal T\)。此时没有熵率余量，改在 \(1\le d<5\) 用 TW5 一次：
\[
 E_\rho k_{2t}(G_\sigma G_\tau^{-1})
    \le 1+C(1+\beta)\sum_{l\ge2} l e^{-2t(l^2-1)}
    \le C'(1+\beta)/t .
\]
总费用 \(O((1+\beta) k^4/(2^k t))=o(1)\)。其余异常对仍由次数五估计。独立两表的 \(d/k\to1/2\)，少于 \(k/3\) 的概率指数小；每一固定滞后的差列交乘均值趋零由有限依赖与方差界即可，故 \(E/k\to\delta_0/2\)。条件于不同表不改这些收敛。此时熵率上端强制每个有限块公平独立，\(F(\log2)=\delta_0\)。

## C4　有限能量的双向逼近与端点

取 \(F_b(R)=\max_{H(p)\ge bR} b^{-1}E_p\mathcal D_b(\sigma)\)，最大值只需一只块的概率表，令 \(B_1=\sum_{r>0}r\delta_r\)。有
\[
          F_b(R)\le F(R)\le F_b(R)+2B_1/b .                      \tag{C4}
\]
左边将最优表全翻号对称化，再取独立同分布块和均匀原点。右边在原过程上只收块内，漏掉至多 \(2B_1/b\)。如需精算，实参数 \(\theta>0\) 给
\[
   F_b(R)=\inf_{\theta>0}
    \frac{\log\sum_{\sigma\in\{\pm1\}^b}
                    \exp(\theta\mathcal D_b(\sigma))-bR}{b\theta}.
\]
由有限表相对熵非负给上端；权取正比上述指数时，熵对 \(\theta\) 连续，导数为 \(-\theta\operatorname{Var}(\mathcal D_b)\)。下端要求的熵若低于最大能量集合的等权熵，取 \(\theta\to\infty\)；若 \(R=\log2\)，取 \(\theta\downarrow0\)。这些论证包括 \(b=1\)。

定义 \(p_R\in[0,1/2]\) 由二元熵 \(h_2(p_R)=R\)。对任一可行过程、任一 \(r\)，其熵率至多 \(H(\sigma_r\mid\sigma_0)\le h_2(P(\sigma_r\ne\sigma_0))\)。因此
\[
 4p_R\sum_{r\ge1}\delta_r
 \ \le D_{\rm const}-F(R)
 \ \le4p_R B_1.                                                 \tag{C5}
\]
上端取平稳公平初位、以后逐步独立以 \(p_R\) 翻号的过程，滞后 \(r\) 不同概率至多 \(rp_R\)。\(F\) 因混合而凹，随 \(R\) 非增且 \(F(0)=D_{\rm const}\)，故 (C5) 强制它严格下降。两端也由 (C4) 或 (C5) 连续。

## C5　低熵端的精确一阶

令 \(R\downarrow0\)。实际上
\[
       D_{\rm const}-F(R)\sim 4 B_1 R/\log(1/R).                 \tag{C6}
\]
为说明孤立翻号和翻号簇的区别，固定整数 \(b\ge2\)。把翻号位看作点过程，相邻距离小于 \(b\) 就连成簇。令 \(p\) 是翻号率，\(q\) 是点前 \(b-1\) 个位置空的簇首率。从左到右记下簇首位，给全部首位后，只有在上一步至前 \(b-1\) 步有过点时还可能需要再花一位。对长段按链式或先给前 \(b\) 位及段内簇首表，得到
\[
             R\le h_2(q)+(b-1)p\log2 .
\]
取能量最大者，由 \(\delta_1>0\) 和 (C5) 得 \(p\le (B_1/\delta_1)p_R\)，故 \(q\ge(1-o_b(1))p_R\)。

关键四维输入是
\[
                    B_1< 2\delta_1.                             \tag{C7}
\]
这里不需要大截断。沿 [Width W2](../physical-alternating304/Width.md)，\(H_r\) 是正轴滞后整行和，\(a_1=-\Gamma(1,0)\)。有 \(H_r\) 递减，由同文 W5 的纵向逆式令面内横向频率为零即见。对任意固定宽度 \(h,h'\)，滞后一的对角绝对值至少 \(ha_1,h'a_1\)，跨侧绝对值至多 \(\min(h,h')(H_1-a_1)/2\)，因为所选面只落在另一侧。故
\[
 \begin{aligned}
 \delta_1/(hh')&\ge a_1^2-(H_1-a_1)^2/4>.00389,\\
 \sum_{r\ge2}r\delta_r/(hh')
   &\le \sum_{r\ge2}rH_r^2
      \le 2(1/6-H_1)^2 < .00382.
 \end{aligned}
\]
用 \(rH_r\le2\sum_{j=2}^r H_j\)。[capacity.py](capacity.py) 以 [Integer 的整数核](../physical-alternating304/Integer.md) \(m=24\) 验 \(.123<H_1<.125,\ a_1>.0685\)。整行和令一个频率为零，在三维邻接上取 \(R((2+\mathscr A_3)/8)\)，同一乘子误差的原点因子由 \(1/2\) 换成 \(2/3\)。

固定 \(b\)，令 \(s\) 为单点簇的空间率，即该位置有翻号，前后 \(b-1\) 个位置都没有翻号的概率。则 \(p-s\ge2(q-s)\)，因为非单点簇首和它的下一点是两个互斥选择，每个首点恰对应一个距离小于 \(b\) 的下一点。平稳性保证两选择的率相同。即使整条线上永远没有簇首，也不影响这个方向。对 \(1\le j\le b\)，任一含单点簇的 \(j\) 步段恰有该一次翻号。这给 \(P(\sigma_0\ne\sigma_j)\ge js\)。另在 \(j=1\) 仍有非单点簇贡献 \(p-s\)。由此
\[
 \frac14(D_{\rm const}-F(R))\ge
  s\sum_{j=1}^b j\delta_j+(p-s)\delta_1
     \ge q\sum_{j=1}^b j\delta_j.
\]
取 \(R\downarrow0\) 再 \(b\to\infty\)，由 \(p_R\sim R/\log(1/R)\) 和 (C5) 得 (C6)。还可反读近优性。若能量距最优为 \(o(p_R)\)，则 \(p/p_R\to1\)。确实保留 (C7) 的严格余量，右边还可加
\((p-s)(\delta_1-B_1/2)\)。先令 \(R\downarrow0\) 再放大 \(b\)，得非孤立部分可忽略，且 \(q\sim p_R\) 在该二重极限成立。

## C6　高熵端与最优的过去预测

另一端令 \(\zeta=\log2-R\downarrow0\)，\(A_2=\sum_{j>0}\delta_j^2\)，\(A_3=\sum_{r,j>0}\delta_r\delta_j\delta_{r+j}\)。则
\[
 \boxed{ F(R)=\delta_0+2\sqrt{2A_2\zeta}
                       +4 A_3\zeta/A_2+o(\zeta).}                 \tag{C8}
\]
给定完整过去的下一位均值记为 \(m\)，\(W=\sum_{j>0}\delta_j\sigma_{-j}\)。平稳与条件熵的单调收敛给
\[
  E\phi(m)=\log2-h(\nu)\le\zeta,\quad
  \phi(m)=\tfrac12[(1+m)\log(1+m)+(1-m)\log(1-m)]\ge m^2/2 .
\]
目标增量恰 \(2E[mW]\)。对 \(j>0\) 写 \(c_j=E[m\sigma_{-j}]\)，均有 \(|c_j|\le\sqrt{2\zeta}\)，所以
\[
 E W^2=A_2+2\sum_{j,r>0}\delta_j\delta_{j+r}c_r
        =A_2+O(\sqrt\zeta).
\]
先用 Cauchy 给平方根主项上端。

下端有一个显式可预测过程。固定小 \(a>0\)，令下一位按均值 \(m=aW\) 出号。平稳律可从全正过去起步，平均时间平移后取柱概率子列，因为 \(W\) 连续且截尾一致，此条件恒等式对所有过去柱事件传极限。由 \(|m|\le a\sum\delta_j\) 得 \(c_r=a\delta_r+O(a^2)\) 一致于 \(r\)。故 \(EW^2=A_2+2aA_3+O(a^2)\)，并有
\[
 E\phi(m)=a^2 A_2/2+a^3 A_3+O(a^4),\qquad
 2E[mW]=2a A_2+4a^2 A_3+O(a^3).
\]
取 \(t_0=\sqrt{2\zeta/A_2}\)，\(a=t_0-(A_3/A_2)t_0^2-t_0^{5/2}\)，严格有 \(E\phi(m)<\zeta\)，可达 (C8) 右端精度。

最后，在最优过程上 Cauchy 的主项已渐近饱和，代入平方展开得 \(\|m-t_0 W\|_2=o(t_0)\)。故 \(c_r=t_0\delta_r+o(t_0)\) 对 \(r>0\) 一致，\(EW^2=A_2+2t_0 A_3+o(t_0)\)。在 \(2E[mW]\le2\sqrt{2\zeta E W^2}\) 展开到下一项即得 (C8) 的另一侧。此处 \(A_3\) 只来自两个正滞后，未重复收取 \(r=0\) 的对角。

(C6)、(C8) 均先取原场和长度极限得到 (C1) 的变分曲线，再计算曲线端点。没有宣称对任意移动速率都有相应的二阶 Wilson 余项。