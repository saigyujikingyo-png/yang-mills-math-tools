# 从谱上接近等权反推可测分组

本页回答何时值得在第一张片上寻找一个有限标签。假设 $C=\sqrt p$ 对称、逐点非负且半正定，$p$ 是两片概率，$\pi$ 是共同边缘。普通热圆满足这三项。全程在可分空间，所有归一见 [GATE](GATE.md)。不要求非平凡本征值单重。以下给出的常数只求显式。

## 1　结论

置 $\xi=\sqrt{\mathcal E/u}$。若 $135\xi<1$，存在有限个不交可测集 $S_i$，$1\le i\le k$，及余集 $S_0$。记 $w_i=\pi(S_i)$，则
$$
 w_0\le135\xi,\quad w_i>2u/3\ (i>0),\quad
 \sum_{i>0}|w_i-u|\le67.5\xi,\quad k<3/(2u).
 \tag{6}
$$
只取正序号组，定义等权同组乘积概率
$$
 Q=\frac1k\sum_{i=1}^k\pi(\cdot|S_i)\otimes\pi(\cdot|S_i),\qquad
 \operatorname{Aff}(p,Q)^2\ge1-344\xi .                           \tag{7}
$$
右边为负时只保留平凡界。该逼近直接使用真实单片条件分布。标签可以同时对两片用。它们从完整条件核构造，通常会依赖盒、格距和参数，未证明由某个固定局部环族给出。

## 2　从谱到条件向量

忽略 $\pi=0$ 的点，在 $L^2(\pi)$ 中把 $C$ 的核按两个 $\sqrt\pi$ 相除。这是等距搬运，记新核为 $A$。行向量 $\psi_x=A(x,\cdot)$ 为单位非负向量。$K(x,y)=\langle\psi_x,\psi_y\rangle$ 正是 $A^2$ 的核，亦即两条件律的亲和度。令 $x,y$ 独立同律 $\pi$，置
$$
 s(x)=E_y K(x,y)^2,\qquad l(x)=E_y K(x,y)(1-K(x,y)),\qquad \delta=E l .
$$
有
$$
 Es=u,\quad E|s-u|\le u\sqrt{\mathcal E},\quad
 \delta\le\lambda_1-u\le\sqrt{u\mathcal E}.                      \tag{8}
$$
确实，$E|\psi_x\rangle\langle\psi_x|=A^2$，$s(x)=\langle\psi_x,A^2\psi_x\rangle$。向量方差非负给 $E s^2\le\operatorname{Tr}A^6=v$。又 $E K=\langle1,A^2 1\rangle\le\lambda_1$。在 $\sum\lambda_i(\lambda_i-u)^2=u^2\mathcal E$ 只取首项，用 $\lambda_1\ge u$ 即得最后一式。

## 3　空环带与分组

使用假度量 $d(x,y)=\sqrt{1-K(x,y)}=\|\psi_x-\psi_y\|/\sqrt2$，开球记为 $B(x,r)$。记
$$
 a(x)=|s(x)-u|+44 l(x),\qquad \alpha=E a/u\le45\xi .
$$
当 $3/20\le r\le9/20$ 时，
$$
       |\pi(B(x,r))-u|\le a(x).                                 \tag{9}
$$
球内 $(1-K^2)/(K(1-K))=(1+K)/K<44$，球外 $K^2/[K(1-K)]\le391/9<44$，端点直接用乘法形式。称 $a(x)<u/3$ 的点为好点，坏点质量至多 $3\alpha$。

两好点的距离不可能在 $[3/10,3/5]$。若在其中，则以第一点为心、半径 $3/20$ 的球内各点到第二点的距离在 $[3/20,3/4]$。这个球质量 $>2u/3$。第二点的 $l$ 至少为
$$
 (2u/3)\min_{z\in[9/400,9/16]}z(1-z)>u/132 ,
$$
与好点定义冲突。因此好点中距离 $<3/10$ 构成等价关系，跨类距离 $>3/5$。每类取一点 $z_i$，用整个 $S_i=B(z_i,3/10)$。这些球不交，质量各 $>2u/3$，故类数有限。它们覆盖好点。若 $x\in B(z_i,3/20)$，则 $B(x,3/20)\subset S_i\subset B(x,9/20)$，由 (9) 有 $|w_i-u|\le a(x)$。对不交小球积分求和，得 $\sum|w_i-u|\le3\alpha/2$，证明 (6)。

## 4　同组乘积概率的成本

令 $\Pi$ 为 $1_{S_i}/\sqrt{w_i}$ 张成空间的正交投影，$i>0$。同一 $S_i$ 内 $K\ge16/25$，故
$$
 \operatorname{Tr}(\Pi A^2)
 =\sum_{i>0}\frac1{w_i}\int_{S_i^2}K\,d\pi d\pi
 \ge1-3\alpha-\frac{75\delta}{32u}.
$$
此处要用 $A$ 半正定，才有 $A^2\le\sqrt{\lambda_1} A$。逐元正开根的 $Q$ 在该空间对应 $\Pi/\sqrt k$。所以
$$
 \operatorname{Aff}(p,Q)\ge
 \frac{[1-3\alpha-75\delta/(32u)]_+}{\sqrt{(1+3\alpha/2)(1+\xi)}}.
$$
用 $1-(1-x)_+^2/[(1+y)(1+z)]\le2x+y+z$，非负 $x,y,z$ 下损失系数至多 $2(135+75/32)+67.5+1<344$，得 (7)。当 $\mathcal E=0$，即得到精确的等权同组表示。若核在乘积支撑上严格正，此时只能有一组。

## 5　联合使用正向证书

给第一片用 $S_0,\ldots,S_k$，第二片用相同标签。空的 $S_0$ 直接略去。设 $D=\sum w_i^2d_i$ 用理想条件亲和，$\widehat O=\sum_{i\ne j}w_iw_j a_{ij}^2$ 用第二片标签。则
$$
 D\le(25/8)\delta+w_0^2,\quad \widehat O\le4\Pr_p(\text{标签不等})\le1376\xi .
$$
第一式用 $1-K^2\le(25/8)K(1-K)$ 在正序号同组上逐点成立。第二式把第 $i,j$ 两行的亲和按标签 $i$ 及其余切开，上界是 $\sqrt{1-t_{ii}}+\sqrt{1-t_{jj}}$，平方后加权。由 (7) 和 Cauchy，匹配事件的真概率至少是亲和度平方。若使用端点后验的公平重抽，$\int 2PQ/(P+Q)\ge\operatorname{Aff}(P,Q)^2$，同组可用的实际失败上端 $1-2\Pr(+\to-\mid +)$ 至多 $2d_i$。这需要精确条件重抽或有误差预算，有限路径不自动给同样上端。

沿任何 $u\ge u_*>0$ 的序列，$\mathcal E\to0$ 时，(6) 使 $\sum w_i^3-(\sum w_i^2)^2\to0$，并有 $\operatorname{Tr}G^3\le \widehat O^{3/2}$。所以 [GATE (2)](GATE.md) 的右边趋零。反向显然。由此获得存在性等价，包括标签数有共同上端、同组只要两份短圆及异组只要粗标签的方向。具体能否有效地构造标签、运输内部场并控制所有误差，仍由原 Wilson 输入决定。若 $u\to0$，须保留 (6)–(9) 的 $u$ 成本。不能把误差上端的 $344$ 当作临界常数。

**量词。** 可在每个固定正物理长度先用一套分组，再在同一参数及同一横截面上检验。由存在某个分组不能推得单轴符号、中心标签或固定词库达标。[三态例](REDTEAM.md)显示即使谱误差为 $O(t^4)$，任意互斥分组的同组乘积近似也可能付 $\Omega(t^2)$；[有符号试词](SIGNED.md)可保原阶。
