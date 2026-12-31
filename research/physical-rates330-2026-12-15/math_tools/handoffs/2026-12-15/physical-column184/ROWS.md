# 单列的判别力、全半片独立及两条端点

2026-12-17。沿 [CL1–10](CENSUS.md)、[CR1–7](../physical-cross181/ROOT.md)、[BR1–10](../physical-braid183/BRAID.md) 及 [BR20–25](../physical-braid183/PRICE.md)。第一只内壳围住 \(x\) 的第一半，能读下文全部近片报告。先设 \(A\) 为近片第一半 \(H_1\) 上的任意读法，连同平移的读法均在第一内壳。令 \(R=\Pr(Y\mid A)\) 在实号上取值，\(R'\) 是独立同律副本的对应量。实际接第二只壳时指定 \(A=(m,V)\)，不能拿 \(H_1\) 的后验替换。记 \(\ell=\log M\)，
\[
    C=\log^+(M R)\in[0,\ell],\qquad
    \Pr\{R<e^{-v}/M\}\le e^{-v}\quad(v\ge0).
 \tag{CL11}
\]
后式给 \(A\) 后把至多 \(M\) 个小原子相加。下文 \(C'\) 是第二根的值，\(C^*\) 是给 \(m\) 的独立伙伴的值，与常数 \(C_\delta\) 分开。

## 1　原号区分与交比区分

\(D_1\) 是第一种不加条件的原壳交比，\(D_1^\circ\) 是原根多抽一行（第一内壳和内侧按其边缘）给同一列的 BR20 比。用 \(Y'\) 表示第二根的远号。单列实验可用第二根生成另一行，保留 \(Y'\) 仅作证明。任意固定 \(\delta>0\)，任意 \(w\to\infty\)，
\[
 \begin{split}
 \Pr\{d(Y,Y')>\delta,\ \log D_1<2\ell+C+C'-w\}&=o(1),\\
 \Pr\{d(Y,Y')>\delta,\ \log D_1^\circ<\ell+C-w\}&=o(1).
 \end{split}\tag{CL12}
\]
特别，\(\Theta_1(k)=E(1-k/D_1)_+\)，则
\[
 \Pr\{d(Y,Y')>\delta\}
 \ \le\ \Theta_1(k)+o(1)\quad(k=o(M^2)),\qquad
 \Pr\{d(Y,Y')>\delta\}
 \ \le\ \Theta_1^\circ(k)+o(1)\quad(k=o(M)).
 \tag{CL13}
\]

证明。对两根均用 CL2 的检验。以 \(s,s'\) 记两行。正配对没有被拒，且两号保留时，距离大于 \(\delta\) 使两次交叉都拒绝。例外概率 \(o(1)\)。令 \(F_{12}=F(s,Y'),F_{21}=F(s',Y)\)。[CR27–28](../physical-cross181/POWER.md) 与 BR21 给
\[
 E{\bf1}_{F_{12}=F_{21}=1}
       \sqrt{\frac{RR'}{p_Yp_{Y'}D_1}}\le C_\delta/M,\qquad
 E{\bf1}_{F_{21}=1}\sqrt{\frac{R}{p_Y D_1^\circ}}
                         \le\sqrt{C_\delta/M}.
 \tag{CL14}
\]
确实第一种正向核为 \(\sqrt{\Lambda R/p_Y}\)。给列在行边缘下积 \(R/p_Y\) 为一，给行积 \(\Lambda\) 为一，故算子范数至多一。交叉核为 \(\sqrt\Lambda\,{\bf1}_{F=1}\)，HS 范数平方至多 \(C_\delta/M\)。单列只用一次交叉核和行上的常数一。附加同侧资料所用的原条件律不改变壳密度。于是令 \(v=w/4\)，用 CL11 使 \(MR\ge e^{C-v}\)，两根至多损失 \(2e^{-v}\)。CL12 首行违例给首个根号至少 \(4e^{w/4}/(5M)\)，次行违例给第二个根号至少 \(\sqrt{4/(5M)}e^{3w/8}\)。这就给 CL12。CL13 取 \(w\) 慢于两项对数余量。

因此若第一种有一列 \(k=o(M^2)\) 使 \(\Theta_1(k)\to0\)，或者单列有 \(k=o(M)\) 使 \(\Theta_1^\circ(k)\to0\)，则**整张 \(H_1\) 对 \(Y\) 渐近独立**，
\[
 {\rm TV}(\mathcal L(H_1,Y),\mathcal L(H_1)\otimes\mathcal L(Y))
  \le E\,d(Y,Y')\longrightarrow0 \quad(A=H_1).
 \tag{CL15}
\]
确实 \(\mathcal L(A)=\sum p_i\mu_i\)，用三角不等式再令 \(\delta\downarrow0\)。固定宽小区间内平移两片仍在内壳，故可取全第一半，包括指定的相对位置和各边，不需删去中心符号。用平移错率 XL3 也可在左端用近号，另付 \(O(1/M)\)。全半片的每个子读数同时有此上界。这不保证互信息本身趋零，对有 \(M\) 个取值的号只能径得 \(o(\log M)\)。

## 2　无须预设幂差

由条件律的定义，若 \(E_i=\{A:r_i(A)>e^v/M\}\)，则
\[
 \begin{split}
 \Pr\{C>v,\ d(Y,Y')\le\delta\}
  &\le\sum_{i,j}p_i p_j\mu_j(E_i)+\delta\\
  &\le M e^{-v}\sum_i p_i^2+\delta
          \le (5/4)e^{-v}+\delta,\qquad v>0 .
 \end{split}\tag{CL16}
\]
首步用两根独立及 \(\mu_i(E_i)\le\mu_j(E_i)+\delta\) 于近对。交换两根同理。因此任意 \(v,w\to\infty\)，
\[
 \boxed{\quad\begin{split}
 \Pr\{\max(C,C')>v,\ \log D_1<2\ell+C+C'-w\}&=o(1),\\
 \Pr\{C>v,\ \log D_1^\circ<\ell+C-w\}&=o(1).
 \end{split}\quad}\tag{CL17}
\]
先固定 \(\delta\) 再缩小即可。无须选择趋零的测试间隔。和 [SP26](../physical-split182/STEPS.md) 比，左端允许 \(v=o(\ell)\) 任意慢。还有一个无需 \(X\) 幂次的量化版。若 \(D_1/M^2\) 紧，则实际 \(MR\) 紧；若 \(D_1^\circ/M\) 紧也一样。反证取 \(v\) 缓增，CL17 取 \(w=v/2\)。CL15 的更强假设下，对 \(A=(m,V)\) 甚至有
\[
 E\left|1-\frac{p_Y}{R}\right|
   =2\,{\rm TV}(\mathcal L(A,Y),\mathcal L(A)\otimes\mathcal L(Y))=o(1),
       \qquad MR\to 1\quad\text{依概率}.
 \tag{CL18}
\]
有限格上两律等价，原面权严格正，\(Y\) 在与 \(A\) 不交的两片上，故上述等式无缺失质量。末项用 \(\sum_i(Mp_i-1)^2=O(1)\)。

## 3　把临界曲线闭起来

本节固定 \(A=(m,V)\)。\(D_2^=\) 用 [SP27](../physical-split182/STEPS.md) 同一 \(m\) 下的伙伴，\(D_2^\times\) 用 [BR3–5](../physical-braid183/BRAID.md) 两个独立 \(m,m'\) 给边缘相符的行解释，\(D_2^\circ\) 只给同一 \(m\) 后独立补一行。令 \(C_2=C^*\) 或 \(C'\)，在相应实验中
\[
 \begin{aligned}
 \Pr\{\max(C,C_2)\le\ell-v,\quad
             \log D_2<4\ell-C-C_2-w\}&=o(1),\\
 \Pr\{C\le\ell-v,\quad\log D_2^\circ<2\ell-C-w\}&=o(1)
 \end{aligned}\tag{CL19}
\]
对任意 \(v,w\to\infty\) 分别由 SP26、BR6、BR22 得到。特别若 \(D_1/M^2\) 紧或 \(D_1^\circ/M\) 紧，则
\[
 M^4/D_2^=,\qquad M^4/D_2^\times,\qquad M^2/D_2^\circ
             \quad\text{各自紧}.                            \tag{CL20}
\]
只用 \(C,C_2\) 各自紧。这里没有互换两个伙伴。

取任意随格的 \(0\le s\le\ell\)。对任意 \(k_i\ge1\) 有
\[
 \boxed{\begin{array}{lll}
 k_1=o(M^2e^s),\ \ k_2=o(M^4e^{-s})&
 \Longrightarrow E\min(1,k_1/D_1,k_2/D_2^\times)=o(1),\\
 k_1=o(Me^s),\ \ k_2=o(M^2e^{-s})&
 \Longrightarrow E\min(1,k_1/D_1^\circ,k_2/D_2^\circ)=o(1),\\
 k_1=o(M^2e^s),\ \ k_2=o(M^4e^{-2s})&
 \Longrightarrow \Theta_1(k_1)+\Theta_2^=(k_2)\ge1-o(1).
 \end{array}}\tag{CL21}
\]
前两行在同一批正根上读，亦给各自的 \(\Theta\) 和至少 \(1-o(1)\)。第二行两路可以用任意相依的补行，给定原根后各自的分布须正确。末行对旧实验的原均值成立。三行均包括 \(s=0\)，前两行也把门槛一直推到 \(s=\ell\)。例如首行等价于只要求 \(k_1=o(M^3),\ k_2=o(M^4),\ k_1 k_2=o(M^6)\)。第二行只要求 \(k_i=o(M^2)\) 和 \(k_1k_2=o(M^3)\)。

证明。取 \(v\to\infty,\ v=o(\ell)\) 慢于所有所用的对数余量。置 \(s'=\min(\ell-v,\max(3v,s))\)。首行按 \(C+C'>s'\) 分支，大侧有 \(\max(C,C')>v\)，用 CL17 得 \(\log D_1\ge2\ell+s'-v\)，小侧两数都不超过 \(\ell-v\)，用 CL19 得 \(\log D_2^\times\ge4\ell-s'-v\)，例外各为 \(o(1)\)。次行按 \(C>s'\) 分支。末行取 \(p=\Pr(C\le s')\)，第一路至少一数大于 \(s'\) 的概率为 \(1-p^2\)。第二路两数都小于等于 \(s'\) 的概率为 \(E\Pr(C\le s'\mid m)^2\ge p^2\)。积分即得。两项相同 \(s\) 的存在性也可直接取两个对数门槛允许区间的交，在两端各留一个缓增余量再截到 \([0,\ell]\)。

同样得原门槛 \(k_1=o(M^2e^s),k_2=o(M^4e^{-s})\) 时
\[
 \Theta_1(k_1)+\Theta_2^=(k_2)\ge
  1+\Pr(C+C'>s')-\Pr(C+C^*>s')-o(1)\ge2/3-o(1).
 \tag{CL22}
\]
最后一步仍用 [CR16](../physical-cross181/TAILS.md)。没有给共用截面的旧实验提出无条件三次幂系数一。CL21 也分别给两种同根数值统计量
\[
 \Pr\{D_1+M^{-2}D_2^\times<o(M^2)\}=o(1),\qquad
 \Pr\{D_1^\circ+D_2^\circ<o(M^{3/2})\}=o(1).
\]
第一式取 \(s=0\)，第二式取 \(s=\ell/2\)。写 \(o(M^a)\) 作事件阈值是指任一预定的该阶正数列。

按 [SP28–30](../physical-split182/STEPS.md) 与 [BR11–19](../physical-braid183/COUNT.md) 给同样的计数环。CL21 三行的 \(\Theta\) 和式及 CL22 可直接在有限表测，前两行还可保留真起点的同根小值，另见 [CL23–28](SAME.md) 的联合证明。末行的条件码仍须共用。这用到所有 \(k_i\le M^4\) 及 \((1+k_i)(L^{-10}+(1+\beta)L^{-3})=o(1)\)。有计数表的 \(\Theta_1(k)\to0,\ k=o(M^2)\) 也可推出 CL15，取原 \(\Theta\) 先用 SP30 上代。
