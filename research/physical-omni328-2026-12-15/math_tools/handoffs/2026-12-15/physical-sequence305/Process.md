# 内点的唯一最优过程与近优码本的局部规律

沿 [Capacity C1](Capacity.md)。设 \(\delta_j>0\) 对 \(j\ge1\) 成立，\(B=\sum_{j\ge1}j\delta_j<\infty\)。对平稳过程 \(\nu\) 记
\[
 w(\nu)=\sum_{j\ge1}\delta_j E_\nu\sigma_0\sigma_j,\qquad
 V_n(v)=\sum_{0\le i<j<n}\delta_{j-i}v_i v_j,\qquad
 \pi_{\lambda,n}(v)=\frac{\exp(\lambda V_n(v))}{Z_n(\lambda)}.
\]
本页 \(V_n\) 中每对只计一次，故 \(\mathcal D_n=n\delta_0+2V_n\)。

**结论。** 对 \(0<R<\log2\)，\(F(R)\) 的最优过程 \(\nu_R\) 唯一，平稳遍历、全翻号和时间反向对称、全支撑。存在唯一 \(\lambda(R)>0\) 使其熵率恰好为 \(R\) 且
\[
 E_{\nu_R}[\sigma_0\mid\sigma_j,\ j\ne0]
   =\tanh\left(\lambda(R)\sum_{j\ge1}\delta_j
                    (\sigma_j+\sigma_{-j})\right).               \tag{P1}
\]
它不具有任何有限阶 Markov 性质。曲线 \(F\) 在内点连续可微、严格凹，且 \(F'(R)=-2/\lambda(R)\)。第 3 节给出达到 (C1) 极限费用所强制的码本局部规律。

## 1　一次切口代价有界足以给出唯一性

固定 \(\lambda\ge0\)，\(K=\lambda B\)。拼接两段时跨缝相互作用绝对值至多 \(B\)。所以
\[
 |\log Z_{m+n}-\log Z_m-\log Z_n|\le K.
\]
重复拼接任一固定块长并控制余段，得极限 \(\Psi=\lim_n n^{-1}\log Z_n\) 且 \(|\log Z_n-n\Psi|\le K\)。又对任意平稳 \(\nu\)，
\[
 |E_\nu V_n-nw(\nu)|\le B,\qquad
 {\rm KL}(\nu_{[0,n)}\|\pi_{\lambda,n})=\log Z_n-H_n(\nu)-\lambda E_\nu V_n .
\]
故 \(h(\nu)+\lambda w(\nu)\le\Psi\)。

将长度 \(n\) 的 \(\pi_{\lambda,n}\) 独立逐块拼接，加均匀原点。该平稳律的熵率是 \(H(\pi_{\lambda,n})/n\)，跨块能量每位至多 \(B/n\)。任取柱概率收敛子列。由熵率上半连续、\(w\) 连续，极限 \(\mu\) 满足 \(h(\mu)+\lambda w(\mu)=\Psi\)。对任意长度 \(l\) 的字串 \(v\) 有
\[
 e^{-4K}\pi_{\lambda,l}(v)\le\mu[v]\le e^{4K}\pi_{\lambda,l}(v). \tag{P2}
\]
确实 \(n\to\infty\) 时该字串以趋一的概率落在一块内。将其左右各切一次，共付 \(2K\)，分子和分母分别比较即可。

对分居两个不交区间的柱事件 \(A,C\)，先把两者之间的间隙当作第三段，在 \(\pi\) 中切两次，再用 (P2) 比较整段和两个边缘，得
\[
 \mu(A\cap C)\ge e^{-16K}\mu(A)\mu(C).
\]
若有概率介于零一之间的平移不变事件，先用柱事件近似它，再将近似事件的补集平移到足够远处。交集概率可任意小，与此下端冲突。所以 \(\mu\) 遍历。

任何另一个达到 \(\Psi\) 的平稳律 \(\nu\) 满足
\[
 {\rm KL}(\nu_{[0,l)}\|\pi_{\lambda,l})\le 2K,\qquad
 {\rm KL}(\nu_{[0,l)}\|\mu_{[0,l)})\le6K
\]
因为 \(H_l(\nu)\ge l h(\nu)\)。若柱事件 \(A\) 的 \(\mu\) 概率很小，则
\(\nu(A)\log(1/\mu(A))\le6K+\log2\)，由把相对熵压缩到该事件得到。任一可测事件都可在 \(\mu+\nu\) 下用柱事件逼近，故 \(\nu\ll\mu\)。两律均平稳，其密度为平移不变函数，遍历性强制 \(\nu=\mu\)。记唯一者为 \(\mu_\lambda\)。

同一证明适用于有限个符号列组成的字母表，能量取各列 \(V_n\) 之和，\(K\) 乘列数。配分函数相乘，故唯一取等律是对应的独立积 \(\mu_\lambda^{\otimes b}\)，并且它遍历。这里不需要一般的遍历过程乘积仍遍历这类假设。

有限块律保持全翻号和反向对称，故极限也有这些对称性。(P2) 保证全支撑。在块内给出其余符号，原点条件均值为 (P1) 右端只算本块的表达式。离端部至少 \(m\) 时遗漏至多 \(2\lambda\sum_{j>m}\delta_j\)，离端部较近的原点比例至多 \(2m/n\)。用任意不含原点的柱函数检验，先取 \(n\to\infty\) 再取 \(m\to\infty\)，得 (P1)。正概率全支撑的有限阶 Markov 链给定其余全部符号的条件均值只依赖有限邻域，由条件概率连乘即可看出。若它与 (P1) 几乎处处相同，两个连续版本必处处相同。但在任意远处翻动一位都会改变 (P1)，当 \(\lambda>0\) 时矛盾。

## 2　熵参数及其对偶

由紧性、上半连续性和取等者唯一，\(\mu_\lambda\) 随 \(\lambda\) 柱概率连续。对相邻参数用各自的取等律互相测试，得到 \(\Psi'(\lambda)=w(\mu_\lambda)\) 连续。导数严格增加。否则在两不同参数间 \(\Psi\) 仿射，左端取等律也在右端取等，与 (P1) 和全支撑冲突。

因此 \(H(\lambda)=\Psi(\lambda)-\lambda\Psi'(\lambda)\) 连续且严格递减。对 \(0\le a<b\)，严格性来自 \(\Psi(b)-\Psi(a)<(b-a)\Psi'(b)\)。在零点取公平独立过程，\(H(0)=\log2\)。测试常号过程得 \(\sum\delta_j-w(\mu_\lambda)\le(\log2)/\lambda\)，于是翻号率趋零，熵率也趋零。每个内部 \(R\) 都唯一对应 \(H(\lambda)=R\)，并有
\[
 F(R)=\delta_0+2w(\mu_\lambda)
     =\inf_{v>0}\{\delta_0+2(\Psi(v)-R)/v\}.
\]
任何最优者必须使该 \(\lambda\) 下的压力取等，故 \(\nu_R=\mu_\lambda\)。用两相邻熵值对应的支撑直线夹差商，由 \(\lambda(R)\) 连续严格递减，得 \(F'(R)=-2/\lambda(R)\) 及严格凹性。微分只用一次导数的连续性。

## 3　达到原场极限费用的码本

假设 (C1) 的几何和联合极限，\(0<R\le\log2\) 且 \(0<\gamma\le\infty\)。对一列预定权 \(p^{(k)}\) 假设其原场费用趋于 (C1) 的最优右端。取 \(\lambda=\lambda(R)\)，在 \(R=\log2\) 时约定 \(\lambda=0,\ \nu_R\) 为公平独立律。则
\[
 \frac{H(p^{(k)})}{k}\longrightarrow R,\qquad
 \frac{{\rm KL}(p^{(k)}\|\pi_{\lambda,k})}{k}\longrightarrow0,\qquad
 \frac{\sum_v (p^{(k)}_v)^2}{t^{3/2}}\longrightarrow\frac1\gamma .
                                                                    \tag{P3}
\]
再从同一码本按权独立抽任意固定 \(b\) 张表，在它们的共同步号上取长度 \(l\) 的滑动窗口。对任意固定字串 \(w_1,\ldots,w_b\in\{\pm1\}^l\)，
\[
 \frac{1}{k-l+1}\sum_{a=0}^{k-l}
  \prod_{j=1}^{b}1_{\{\sigma^{(j)}_{[a,a+l)}=w_j\}}
              \ \xrightarrow{\ \Pr\ }\ \prod_{j=1}^b\nu_R[w_j].   \tag{P4}
\]
例如两张独立表必然 \(d/k\to1/2\) 依概率。这里的概率只对抽表，结论约束的是达到费用极限所必须具备的局部统计。

证明如下。沿任意子列，进一步使
\[
 a_k/t^{3/2}\to c,\qquad
 k^{-1} E_p\mathcal D_k(\sigma)\to v,\qquad
 k^{-1}\mathcal D_k(E_p\sigma)\to w,\qquad a_k=\sum p_\sigma^2.
\]
由原稿 (C2)–(C3) 的有界性及同一个有限阶 Jensen 下端，\(c\ge1/\gamma,\ v\le F(R),\ w\ge0\)，且
\[
 1+\lim E_\rho D_t\ \ge\
  \frac{\sqrt\pi\,c}{4\,2^{3/2}}+k_{2u(v-w)}(1)
\]
（热时为零时按无穷理解）。热核在单位元随热时严格递减，所以必有 \(c=1/\gamma,\ v=F(R),\ w=0\)。

把独立长 \(k\) 块按 \(p^{(k)}\) 拼接再均移。熵率 \(H(p^{(k)})/k\ge-\log a_k/k\ge R-o(1)\)，每位能量趋于 \(F(R)\)。任何柱概率极限都必须是 \(\nu_R\)。由熵率上半连续，熵率的上极限至多 \(R\)。代回有限块相对熵公式即得 (P3)。

对于 \(b\) 张独立表同时拼接，**共用一个均移**。熵率是 \(bH(p^{(k)})/k\)，相互作用按各列相加。每个极限都在第 1 节的乘积压力问题中取等，因此必为 \(\nu_R^{\otimes b}\)。这先给 (P4) 的期望，因为跨块的窗口只占 \(O(l/k)\)。要得到概率结论，记 \(f\) 为相应的柱指示函数减去目标均值。对任意固定 \(m\)，把 \(k\) 步均值改成 \(m\) 步滑动均值的再平均，端点误差 \(O((l+m)/k)\)。平方用 Jensen，平稳性与柱收敛给二阶矩上极限至多
\[
 E_{\nu_R^{\otimes b}}\left|m^{-1}\sum_{i<m}f\circ T^i\right|^2 .
\]
由乘积遍历性该量随 \(m\to\infty\) 趋零。也可直接在 \(L^2\) 中用平移差 \(g-g\circ T\) 的有限线性组合逼近零均值函数，因为该子空间的正交补恰是所有不变函数。故 (P4) 成立。

## 4　零熵端的码本也会选出一个特定混合

\(R=0\) 时能量最大者包括两个常号过程及其任意混合。对费用达到 (C1) 极限的码本，(P3) 的熵和碰撞两式仍成立，(P4) 则取
\(\nu_0=\tfrac12(\delta_{+\infty}+\delta_{-\infty})\)，其中两原子表示两条双向常号序列。这里不对 \(\lambda=\infty\) 写有限块相对熵。

事实上上节的 Jensen 下端仍强制 \(c=1/\gamma,\ v=D_{\rm const},\ w=0\)。因此抽一张表时，相邻翻号个数的期望为 \(o(k)\)，因为每次翻号在 \(\mathcal D_k\) 与常号最大值之差中至少付 \(4\delta_1\)。均移块过程的所有极限都支持于两条常号序列，所以熵率上极限为零。

对独立两表写 \(s=(\sigma-\tau)/2,\ X_k=\mathcal D_k(s)/k\)。此时 \(X_k\to D_{\rm const}/2\) 依概率。确实 \(0\le X_k\le D_{\rm const}\)，均值趋于所写值。若沿某子列的分布极限非常数，则在原稿 (C2) 后每个有限阶数上保留该分布再作 Jensen，第一非平凡阶的严格凸性已给固定正余量，放开截断后将违反最优费用。又
\[
 D_{\rm const}d-\mathcal D_k(s)
 =\sum_{r\ge1}\delta_r\sum_{a\in\mathbb Z}(s_{a+r}-s_a)^2
 \le4B\big(2+\#\text{第一表翻号}+\#\text{第二表翻号}\big),
\]
这里在段外补零，距离 \(r\) 的窗口若无相邻变化则不贡献。故 \(d/k\to1/2\) 依概率。

记 \(C_{ij}=E_p[\sigma_i\sigma_j]\)。两表的平均同位乘积 \(1-2d/k\) 二范趋零，故 \(k^{-2}\sum_{i,j} C_{ij}^2\to0\)。独立抽取任意固定 \(b\) 张表，对其中任意非空子集 \(S\) 有
\[
 E\left|\frac1k\sum_{a<k}\prod_{j\in S}\sigma^{(j)}_a\right|^2
   =\frac{1}{k^2}\sum_{i,j} C_{ij}^{|S|}\longrightarrow0 .
\]
单元素时用 Cauchy，其他情形用 \(|C_{ij}|\le1\)。把同位符号的每个联合指示函数展开成这些乘积，就得到均匀联合频率。固定长度窗口在各张表都为常号的比例趋于一，故得 (P4)。

