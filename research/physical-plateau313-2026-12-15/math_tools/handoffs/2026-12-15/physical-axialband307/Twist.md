# 换基时携带两个旁观方向的任意平移

同[主稿](Ranks.md)的几何、原史及限序。先对有理角 \(\psi\in(\mathbb Q/\mathbb Z)^2\)，写
\[
 Z^{\theta,\psi}(z;t)=
  \sum_i \exp\{z\mu_i(t)+2\pi i(\theta k_i(t)+\psi\cdot l_i(t))\}.
\]
\(x=\Re z\) 在一的固定邻域。对任一固定 \(M\)，存在正常数 \(c_M,C_M\)，使最简 \(b/p\)、\(2\le p\le c_M t,\ |\Im z|\le M\) 时
\[
 |Z^{b/p,\psi}(z;t)-h_n|
 \le\exp\{(t/p)A_n(px)+C_M p+C_M\log(2+t)\}.                     \tag{R6}
\]
常数与 \(\psi\) 的两个分母无关。实角由 Fourier 绝对收敛恢复。此处的 \(M\) 是频带上端，下面的 \(D_0\) 是整数差分阶数。

## 1　原商格和每一次幂

在 \((t,x,\text{旁观两轴})\) 坐标省略不动的两条单位周期。取 \(a b\equiv1\bmod p\)。按 [SH6](../physical-shape127/README.md) 同一整数换基有
\[
 \big((t,0,0),(bt/p,x,\psi)\big)
     \longmapsto
 \big((t/p,a x,a\psi),(0,p x,p\psi)\big).
\]
行列式为一。新时间 \(t/p\) 的真实空间为周期 \((p x,p\psi)\) 的商格，时间缝是该周期的 \(a/p\) 倍。它是保持空间格与原作用的平移。其基本平移 \(U=(x,\psi)\) 满足 \(U^p=1\) 在此商格上，即使 \(\psi\) 的分母不整除 \(p\)。对 \(j\eta\) 时间及 \(U^c\) 的插入，置
\[
 S_j^c(x)=\operatorname{Tr}(W^\psi_{j\eta} U^c),\quad
 g=\gcd(c,p),\quad d=p/g,\qquad h(c/g)\equiv1\bmod d .
\]
当 \(d=1\) 取 \(h=0\)。改回另一时间轴，两周期可写成 \((dj\eta,0,0),(hj\eta,gx,g\psi)\)，故
\[
                    S_j^c(z)=Z^{h/d,g\psi}(g z;d j\eta).          \tag{R7}
\]
右边给出全纯延拓。各个 \(c\) 用的是同一张斜空间，按 \(U\) 角色分解时仍有正整数重数。对每一有限物理前缀先对齐整步。若需看全部 \(j\)，按 [#107 §4](../../2026-12-14/physical-mark107/README.md) 的较短时间迹上端取热谱极限，附带 \(p\) 个有限角色即可。R7 同时固定了每份有限时迹。无须为这张斜空间另证消混叠。

## 2　为什么原 CR9 的指数仍能使用

逐项说明 [#143 CR3–9](../physical-curves143/README.md) 所需的三条输入。固定 \(\eta\in[1,2]\)，在覆盖目标的一只稍宽复矩形中，常数可以依赖 \(M\)。

1. \(|S_j^c(z)-h_n|\le C_M e^{C_M pj}\)。R7 对应的两条轴都至少为固定正下界，面积为 \(p j\eta\Re z\)。普通实迹减平台用 [#120 L11–12](../physical-long120/README.md) 的逐轴外推，先定足够小的固定底长。普通虚时间增量用实二阶矩沿竖线积分，中心差支付实二阶矩，一阶导用割线，均只损 \(e^{C_M pj}\)。在任何虚时间上插缝的差至多为相同实时间下全部非零整数标记热权的两倍，用 **R7 的普通矩形** 上的 L7 与三个实迹，常数不依赖任何分母。
2. 对 \(S_{j,r}=p^{-1}\sum_{c=0}^{p-1}e^{-2\pi i cr/p}S_j^c\)，按 CR4 实底阶乘界和复矩形指数界，\(D_r(w,z)=\exp(-\sum_{j\ge1}S_{j,r}w^j/j)\) 从小 \(w\) 延到整平面。固定层的整函数阶统一有界，乘法常数允许依赖层与分母。总行 \(D=\prod_r D_r\) 的全部非零倒根 \(s\) 满足 \(|s|\le e^{\eta A_n(px)}\)。因为 **只取 \(c=0\)** 就有
\[
         |S_j^0(z)|=|Z^{0,p\psi}(p z;j\eta)|
                   \le Z(j\eta,px)\le C_{n,p,x}e^{j\eta A_n(px)} .
\]
小 \(w\) 级数给相应无零圆盘，分解中不能消掉任何零点。
3. 以 \(f(s)=s^2(1-s)^2\) 为倒根的总行行列式，其幂和是 \(S_{2j+b}^0-h_n\) 的二项式组合。故在复矩形内系数有 \(e^{C_M pj}\) 上端，实底上的一次和至多 \(e^{C_M p}\)，还得 \(1/j!\)。在缩小矩形应用两常数估计保留 \((j!)^{-\gamma_M}\)，\(\gamma_M>0\)。如 CR6–7 的 Jensen 计数，选固定充分大偶数 \(D_0\)，有
\[
                   \sum_s |s|^{D_0}|1-s|^{D_0}\le e^{C_M p}.
\]
这里 \(f(s)\) 倒根的行列式可按 CR6 前对 \(1-w f(s)\) 作分解得到。先估大根，再以半径 \(2^{j+2}\) 控制 \(2^{-j-1}\le |f(s)|<2^{-j}\) 的数目至多 \(e^{C_M p}2^{C_M j}\)，即可求和。没有给各角色行另付一份与层有关的乘法常数。

按 CR5 后的大幂和等式，\(j\ge D_0\) 可用全部倒根的 \(j\) 次幂读 \(S_{j,r}\)。这是先固定层，以整函数阶控小根尾后按实径唯一性延拓。于是对 \(S_j^c-h_n\) 取 \(D_0\) 阶前差，其模至多 \(e^{C_Mp+j\eta A_n(px)}\)，因为角色只赋单位模系数。初值 \(j=D_0,\ldots,2D_0-1\) 用第一项。逐次求和最多再乘 \(C_M(1+j)^{D_0}\)。取 \(j=\lfloor t/p\rfloor\ge2D_0,\ \eta=t/(p j)\)，\(c=a\)，即得 R6。在复时长上只使用标量延拓。

## 3　对每一横向整数系数反演

取 [Tilt344 证明 (7)](Proof.md) 的 \(x\in G_n,\ \delta=1-x,\ t\ge T\)，先固定左段再作足够慢的对角。P3 给
\[
 A_n(x)-A_n(px)/p\ \ge\
 (1-p^{-2})(A_n(x)-q_0 x)\ge c\delta .
\]
又有 \(h_n e^{-tA_n(x)}\le C e^{-c\delta t}\)。故缩小 \(c_M\) 后，对 \(\theta=b/p\ne0,\ 2\le p\le c_M\delta t,\ |u|\le M\)
\[
 \sup_\psi\left|E_{p_{t,x}}e^{iu\mu+2\pi i(\theta k+\psi\cdot l)}\right|
                        \le C_M e^{-c'_M\delta t}.
\]
此式还成立于每一固定左段、\(A_n(x)\) 与 \(a_n,q_0x\) 都有共同正差处。单个 \(l=\ell\) 的 Fourier 系数同样小。用 [R5](Transverse.md) 截在 \(|\ell|_\infty\le\sqrt t\exp(\epsilon\delta t)\)，内有 \(O(t e^{2\epsilon\delta t})\) 个点，外尾 \(C e^{-2\epsilon\delta t}+C e^{-ct}\)。取 \(\epsilon\) 充分小，得到
\[
 \boxed{\quad
 \sum_{\ell\in\mathbb Z^2}
   \left|E_{p_{t,x}}\big[{\bf1}_{l=\ell}\, e^{iu\mu+2\pi i\theta k}\big]\right|
                  \le C_M e^{-c''_M\delta t}.\quad}               \tag{R8}
\]
分母无关的实角色界本身只给每个 \(\ell\) 一个上端，要得到这条一范和，须另控横向尾或有效支撑大小。反演模 \(Q\) 的纵向所有非平凡角色时至多再付 \(Q\) 倍，或按 \(1/Q\) 归一后不变。故对 Fourier 变换为支撑于 \([-M,M]\) 的有限测度的 \(F\)，任意实中心 \(u_0\)，有
\[
 \sum_\ell
 \left|
 E_{p_{t,x}}\Big[{\bf1}_{l=\ell}\,
   (Q{\bf1}_{k\equiv r\ (Q)}-1)\,F(\mu-u_0)\Big]
 \right|\le C_M\|\widehat F\|_{\rm TV} e^{-c'''_M\delta t}.          \tag{R9}
\]
对 \(Q\le c_M\delta t\) 和全部 \(r\) 同时成立，\(Q=1\) 恒为零。常数已吸收 Fourier 归一因子。
