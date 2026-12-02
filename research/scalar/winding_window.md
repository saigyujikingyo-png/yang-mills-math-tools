# 等距粗图的条件 Haar 临界窗

取四维周期 \(SU(2)\) 基本表示 Wilson 格，在 \(M\) 条路径上分别更新 \(m_j\ge1\) 条细边。每条路径恰通过自身的每条更新边一次，其余因子仅使用未更新链接及其逆。假设各条路径的更新边集互不相交，任一基本面至多含一条更新边，每条更新边周围有完整的六个面。给定全部其余边 \(y\) 后，各路径矩阵的条件律为乘积 \(\mu_y\)，\(\nu\) 为同维数的乘积 Haar 概率。设
\[
 B=6\beta,\quad A(B)=I_2(B)/I_1(B),\quad
 t_j=A(B)^{m_j},\qquad T=\max_j t_j,\quad \Lambda_k=\sum_{j=1}^M t_j^k .
\]
以下沿格子列取 \(T\to0\)。上确界取遍原有限 Wilson 律的外部条件，全平坦外部属于其拓扑支撑。等长时 \(\Lambda_k=M A(B)^{km}\)。总变差使用 \(\tfrac12\|d\mu/d\nu-1\|_1\)。[条件更新的几何与角色系数](winding_haar.md)

## 三种距离的极限

若 \(\Lambda_1\to u\in[0,\infty]\)，则
\[
             \sup_y\|d\mu_y/d\nu-1\|_\infty\ \longrightarrow\ e^{4u}-1 .
\]
若 \(\Lambda_2\to\lambda\in[0,\infty]\)，记 \(\Phi\) 为标准正态分布函数，则
\[
 \sup_y\chi^2(\mu_y\Vert\nu)\ \longrightarrow\ e^{4\lambda}-1,\qquad
 \sup_y\operatorname{TV}(\mu_y,\nu)\ \longrightarrow\
                          2\Phi(\sqrt\lambda)-1 .                         \tag{1}
\]
这些极限刻画给定外部后的最坏误差。对外部取真实 Wilson 平均可能降低误差。

写 \(\chi_l\) 为维数 \(l+1\) 的角色，\(r_l(B)=I_{l+1}(B)/I_1(B)\)。全平坦外部的第 \(j\) 条路径的一致密度偏差恰为 \(D_{m_j}=\sum_{l\ge1}(l+1)^2r_l(B)^{m_j}\)，在单位元取到。其卡方散度恰为 \(D_{2m_j}\)。两者也分别控制任何外部。由 \(r_l(B)\le A(B)^l\) 得 \(D_{m_j}=4t_j+O(t_j^2)\)，\(D_{2m_j}=4t_j^2+O(t_j^4)\)，常数对 \(T\le1/2\) 一致。有限格最坏量分别为 \(\prod_j(1+D_{m_j})-1\)、\(\prod_j(1+D_{2m_j})-1\)。取对数得到前两个极限。

总变差需要密度波动。给定任意一列外部，在各自 Haar 坐标中平移掉核中心，令 \(x_j=\prod_{e\in j}A(\kappa_e)\le t_j\)，其中 \(\kappa_e\in[0,B]\) 是该边的实际条件系数，取 \(A(0)=0\)。单路密度满足
\[
 p_j=1+2x_j\chi_1+R_j,\qquad \langle1,R_j\rangle=\langle\chi_1,R_j\rangle=0,
 \qquad \|R_j\|_\infty\le C x_j^2 .
\]
末式由逐边 \(r_l(\kappa_e)\le A(\kappa_e)^l\) 求和。Haar 均方 \(\|\chi_1\|_2^2=1\)。若沿子列 \(\sum_jx_j^2\to v<\infty\)，则对 Haar 下独立的 \(Z_j=p_j-1\)，有 \(\sum_j\mathbf E Z_j^2\to4v\)，\(\max_j\|Z_j\|_\infty=O(T)\)。三角阵中心极限定理给 \(\sum_j Z_j\Rightarrow N(0,4v)\)，\(v=0\) 时用二阶矩。又 \(\operatorname{Var}(\sum_j Z_j^2)\le CT^2\sum_jx_j^2\)，\(\sum_j\mathbf E|Z_j|^3\le CT\sum_jx_j^2\)。展开 \(\log(1+Z_j)\) 即得
\[
      \log(d\mu_y/d\nu)\ \Longrightarrow\ N(-2v,4v)
                         \quad\hbox{在 \(\nu\) 下}.
\]
对有界连续函数 \((1-e^z)_+\) 取期望，就是 \(2\Phi(\sqrt v)-1\)。若 \(\lambda<\infty\)，任意逼近最坏外部的序列再取子列均有 \(v\le\lambda\)，全平坦外部给 \(v=\lambda\)。若 \(\lambda=\infty\)，全平坦外部的乘积 Hellinger 亲和度不超过 \(\exp(-\Lambda_2/8)\)，故总变差趋于 1。有限格密度连续、外部律满支撑，上述上确界亦可取本质上确界。[Lindeberg 三角阵定理](https://doi.org/10.1007/BF01494395)

## 耦合斜率确定到哪一阶

令 \(s=\log(1/a)\)，固定物理盒长，空间或时空粗图维数 \(d=3,4\)。取 \(b=\kappa s^2+O(1)\)，\(m_j=b+O(1)\) 一致，\(M\asymp(ab)^{-d}\)，\(\beta/s\to c>0\)。记 \(l_\beta=-\log A(6\beta)\)，则
\[
 l_\beta=\frac1{4\beta}+\frac1{48\beta^2}+O(\beta^{-3}),\qquad
 \log\Lambda_k=d s-2d\log s-k\kappa s^2 l_\beta+O(1).
\]
于是 \(\kappa_*=4dc/k\)，其中 \(k=1\) 对应一致距离，\(k=2\) 对应总变差和卡方。临界 \(\kappa=\kappa_*\) 仍由次阶量决定。例如两条有限 Wilson 参数列 \(\beta_\pm=cs\pm\sqrt s\) 具有相同的一阶斜率，而
\[
           \log\Lambda_k=\pm(d/c)\sqrt s-2d\log s+O(1).
\]
若更精确知道 \(\beta=cs+C\log s+O(1)\)，临界点上 \(\log\Lambda_k=d(C/c-2)\log s+O(1)\)。特别地，\(\beta=cs+O(1)\) 时该临界点的距离趋零。两条例子说明一阶运行条件本身的辨别力。对十月选定的实际参数列须使用它自己的次阶估计。[Bessel 大参数展开](https://dlmf.nist.gov/10.40) · [固定提交的一阶 running 条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L9-L13)

## 单步 Wilson 密度的确定性积分核对

取每线一步、全平坦外部和 \(B=2/\sqrt M\)，此时 \(\Lambda_2\to1/4\)。这是小 \(B\) 的独立检验，公式 (1) 同样适用于大 \(B\)、足够多步的粗图。对 \(u=\operatorname{ReTr}H/2\)，Haar 密度为 \(2\sqrt{1-u^2}/\pi\)。令 \(Z(z)=2I_1(z)/z,\ Z(0)=1\)。单线条件密度为 \(e^{Bu}/Z(B)\)。令 \(q=1/2+it\)，由 \(e^{-|x|/2}\) 的 Fourier 表达式及 \(\min(1,e^x)=e^{x/2}e^{-|x|/2}\) 得到两个一维复算式
\[
 1-\operatorname{TV}=\frac1\pi\int_0^\infty
   \frac{\operatorname{Re}\{[Z(Bq)/Z(B)^q]^M\}}{t^2+1/4}\,dt,\qquad
 \chi^2=\left[\frac{Z(2B)}{Z(B)^2}\right]^M-1 .
\]

| \(M\) | \(\Lambda_2\) | 总变差 | 卡方散度 |
|---:|---:|---:|---:|
| 16 | 0.24489801 | 0.38225195 | 1.62515998 |
| 64 | 0.24870466 | 0.38275393 | 1.69389797 |
| 256 | 0.24967490 | 0.38288200 | 1.71211264 |
| 1024 | 0.24991865 | 0.38291418 | 1.71673488 |
| 极限 | 0.25 | 0.38292492 | 1.71828183 |

表中积分用 SciPy 的复 Bessel 函数及自适应积分，在 \(0\le t\le64\) 的绝对、相对容许误差均设为 \(3\times10^{-12}\)。尾部可以单独严格控制。函数 \(2\sqrt{1-u^2}e^{Bu/2}/\pi\) 单峰且两端为零，其总变差至多 \(4e^{B/2}/\pi\)。分部积分并用 \(Z(B)\ge1\)，在 \(t\ge t_0>0\) 的绝对积分余项至多为 \([4e^{B/2}/(\pi B t_0)]^M/[\pi(M+1)t_0]\)。表中取 \(t_0=64\) 均小于 \(7\times10^{-25}\)。区间内数值为浮点积分。[Bessel 积分表示](https://dlmf.nist.gov/10.32)
