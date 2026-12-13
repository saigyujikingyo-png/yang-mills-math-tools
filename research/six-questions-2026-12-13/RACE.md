# 把共同标签的存在性变成抽取规则

对 [OVERLAP (F3)](OVERLAP.md) 的同一对称端片律，保留相同的 $\chi$、不交组损失 $D_*$ 和等权版 $D_{\rm eq}$。以下只需原两片有相对边缘乘积的密度。用 $\pi$ 作两端底测度，写 $\psi_x=\sqrt{dP_x/d\pi}$，$C(x,y)=\psi_x(y)$。行范数为一， $C$ 对称，$P$ 是平稳可逆 Markov 算子。$P$ 作用在已条件化的两片间，通常与原时间推进转移不同。

**结论。**
$$
 \boxed{\quad \chi/2\ \le D_*\le 14\chi,\qquad
  \chi/2\le D_{\rm eq}\le[2\sqrt{28\chi}+\sqrt{32\mathcal E/9}]^2 .\quad} \tag{R1}
$$
固定用 $w_i=\pi(S_i),\,\rho_i=\pi(\cdot\mid S_i)$ 时同样存在一套标签，平方亲和损失至多 $36\chi$。若 $C$ 半正定，可用 $28\chi$。没有最小组权、组数或谱秩的先验下端。下述第一步给可抽取的标签。第二步的评价用完整条件核，粗表不能代替。

## 1　反向下端

任取有限或可数个不交组 $S_i$，有剩余集时增添一组。对每个正质量组记 $B_i=1_i C1_i$ 是限制在同组内的块，$\tau_i=\|B_i\|_{\rm op}$。在给定划分下，
$$
            \sup_Q\operatorname{Aff}(p,Q)^2=\sum_i\tau_i^2.             \tag{R2}
$$
因为对称逐元非负紧核的范数可以由非负单位向量 $g_i$ 的 Rayleigh 商取到，取绝对值只提高商的绝对上端。选 $\rho_i=g_i^2\pi$，权重正比于 $\tau_i^2$，再用 Cauchy 即得。全零时两边同为零。对与 $\pi$ 奇异的部分，去掉再归一不会降低亲和。以下也可先对有限表证明再直接使用同一 Hilbert 空间论证。

若 $x\in S_i$，置 $c_x=P_x(S_i^c)$。在 $c_x<1$ 时记 $u_x=1_i\psi_x/\sqrt{1-c_x}$，$a_x=1-\langle u_x,g_i\rangle^2$。$c_x=1$ 时把 $(1-c_x)a_x$ 取零。则
$$
  1-\sum_i\tau_i^2=\int[c_x+(1-c_x)a_x]\,d\pi(x),
$$
因为 $\int_{S_i}|\langle 1_i\psi_x,g_i\rangle|^2d\pi=\tau_i^2$。同组两行有 $1-\langle u_x,u_y\rangle\le a_x+a_y$。当右边不小于一时用非负性，否则把两行和 $g_i$ 的夹角记为 $A,B$，则 $\cos(A+B)>0$，且
$1-\cos(A+B)\le1-\cos(A+B)\cos(A-B)=a_x+a_y$。
又
$$
 1-\sqrt{(1-c_x)(1-c_y)}
        \le\frac12\left(\frac{c_x}{1-c_x}+\frac{c_y}{1-c_y}\right).
$$
限制在同组真实边上积分，两个分母恰由该组的条件质量约去，贡献至多 $\int c_xd\pi$。组外真实边再付 $\int c_xd\pi$。对 $a_x+a_y$ 用同组边缘，便得 $\chi\le2(1-\sum\tau_i^2)$。

## 2　先走两步，才共用随机数

记 $d(x,y)^2=1-\langle\psi_x,\psi_y\rangle$，
$h(x)=\int d(x,z)^2 P_x(dz)$，$\int h\,d\pi=\chi$。
将两个两步条件律相减，有确切的零质量分解
$$
\begin{split}
 P_x^2-P_y^2={}&d(x,y)^2 (P_x-P_y)\\
 &+\int(\psi_x-\psi_y)(z)\psi_x(z)(P_z-P_x)d\pi(z)\\
 &+\int(\psi_x-\psi_y)(z)\psi_y(z)(P_z-P_y)d\pi(z).
\end{split}                                                         \tag{R3}
$$
用 $\|\cdot\|_{\rm TV}=\sup_B|\cdot(B)|$ 及
$\|P_z-P_x\|_{\rm TV}\le\sqrt2 d(x,z)$。两次 Cauchy 后
$$
 \|P_x^2-P_y^2\|_{\rm TV}
     \le d(x,y)^2+2d(x,y)(\sqrt{h(x)}+\sqrt{h(y)}).
$$
按真正一条边 $p(dx,dy)$ 取均值，上端 $5\chi$。一步行的总变差只套 Hellinger 通常给平方根损失。这里两步指沿 $P$ 连续走两次，不能使用 $C^2$ 的逐元平方替代。

在 $\{(t,u,z):t,u\ge0\}$ 取强度 $dt\,du\,d\pi(z)$ 的**同一份** Poisson 点。每行 $x$ 取时间最早且 $u\le dP_x^2/d\pi(z)$ 的点作标签 $L(x)$，点上的 $z$ 记作 $Z(x)$。故 $Z(x)\sim P_x^2$。对一对行，共同接受区的强度为 $1-v$，并集强度为 $1+v$，其中 $v=\|P_x^2-P_y^2\|_{\rm TV}$，故
$$
     \Pr\{L(x)\ne L(y)\}=2v/(1+v)\le2v .
$$
这一步是 [Angel 与 Spinka 的共同耦合](https://arxiv.org/abs/1903.00632) 的 Poisson 构造。标签是点的编号，两个点的 $z$ 相同也可区分。点集可数，按有限矩形枚举即可，最早点几乎处处唯一。Fubini 允许给零测例外集任意标签。平均异组真质量 $\epsilon$ 不超过 $10\chi$。

把 $\psi$ 当作以 $x$ 为变量、值在 $L^2(\pi)$ 的单位场。两步误差的期望满足
$$
 \mathbb E\int\|\psi_x-\psi_{Z(x)}\|^2d\pi(x)
    =2\langle\psi,(I-P^2)\psi\rangle
    \le4\langle\psi,(I-P)\psi\rangle=4\chi,
$$
差来自 $(I-P)^2\ge0$。对点集每一实现，用各组行均值替代该组公共的 $\psi_{Z(x)}$ 只会降低总平方。以 $f_i=1_{S_i}/\sqrt{\pi(S_i)}$ 记单位组向量，有
$$
  \mathcal V=\sum_i(\|B_i\|_{\rm HS}^2-\|B_i f_i\|^2)
           \le\int\|\psi_x-\psi_{Z(x)}\|^2d\pi .
$$
左侧是在组内限制坐标后的行方差之和。故存在划分满足 $\epsilon+\mathcal V\le14\chi$。用 $\tau_i^2\ge\|B_i f_i\|^2$ 和 (R2) 即得 (R1) 第一项的上端。取到的正根核与 $C$ 的平方距离至多 $2D$，其中 $D$ 是平方亲和损失。按 [OVERLAP §2](OVERLAP.md) 的平坦列截取与三角不等式，得到等权结论。可数组用截尾和归一得到相同的有限组下确界。

## 3　保留原边缘或直接检验一片

上述划分用原边缘时，令 $m_i=\pi(S_i),\ a_i=\langle B_i f_i,f_i\rangle\in[0,\sqrt{m_i}]$。亲和度为 $\sum_i \sqrt{m_i}a_i$。把每个块按 $f_i$ 和其正交补写成二乘二，得
$$
  a_i^2\ge2\|B_i f_i\|^2-\|B_i\|_{\rm HS}^2 .
$$
所以 $1-\operatorname{Aff}\le\epsilon+2\mathcal V$。在随机划分上直接取期望得到 $18\chi$。若 $C\ge0$ 按算子序成立，用
$\|B_i f_i\|^2\le\sqrt{m_i}a_i$，平均上端下降到 $14\chi$。平方亲和损失再乘二。

还有一个无需做第二片乘积拟合的充分检验。对给定的有限划分，
$$
 \lambda_{\max}(C C^*)\ge\max_i\|B_i f_i\|^2,\qquad
 u=\operatorname{Tr}(C C^*)^2\ge\sum_i\|B_i f_i\|^4 .                  \tag{R4}
$$
这是用不同组正交试向量在 $C^* C$ 的对角读数，每组再舍去同组外的行。利用 $\epsilon+\mathcal V$ 的存在上端，若另有同一实现的组数至多 $k$，则 $u\ge [1-\epsilon-\mathcal V]_+^2/k$。这一步要求实际读到该划分的组数和成本，不能把另一次随机划分的低组数与本次的低费用合并。

## 4　有限可复算形式

对有限正边缘表，枚举所有非空点标签 $A\subseteq\{1,\ldots,N\}$。对标记 $z$，接受集合恰为 $A$ 的速率为
$$
       w(A,z)=\left[\min_{i\in A}P^2_{iz}
                        -\max_{j\notin A}P^2_{jz}\right]_+ .
$$
空集的最大值按零处理。可直接取各列从大到小的层差。未标号行递归地选首个打中其中至少一行的 $A$，一次标记全部命中行。不同递归深度用新点。有限表程序 [race.py](race.py) 逐项积分这个分组过程，不模拟稀有起点。逐元根为有理数及边缘开根可有理化时可精确比较。一般表采用有向开根的下端。

真实 Wilson 使用时，$P_x^2$ 需要同一半圆真实端点的条件律。若只喂入粗表，输出只评价该粗表。未读细场、完整路径的交换率和物理提取各自需要证书。没有任何结论允许用一次经验直方图的分组成本替代真实 $u$。