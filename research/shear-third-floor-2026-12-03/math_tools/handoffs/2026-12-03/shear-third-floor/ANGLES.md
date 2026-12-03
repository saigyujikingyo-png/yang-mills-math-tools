# 真空投影角怎样同时给单边总量下端和超阶代价上端

[相关预印本](https://arxiv.org/pdf/2611.11534#page=211) 中 `35.4–35.5 将空间 Hamiltonian 真空的两块角与集体余量分开处理。这里在各向同性 Wilson 的**单片边际**重做两投影运算，并引入 [超阶判据](ORDER.md) 中需要的双边余项。没有移植该文的耦合常数或连续结论。

对任意两条空间边 \(e,k\) 给定中央其余边。令 \(\alpha_{ek}\) 为条件最大相关的本质上确界。它是除掉共同外部函数后，两条件期望投影像的夹角余弦。固定有限格的严格正连续密度保证 \(\alpha_{ek}<1\)，不提供行和。设 \(D_e=I-E_e^\pi,\ S_{\mathcal M}=\sum_{e\in\mathcal M}D_e,\ b_e=\|D_e f\|_\pi\)，令 \(A\) 的非对角为 \(\alpha_{ek}\)、对角为零。

## 两边同时看

令 \(Q_{ek}\) 为到 \(\operatorname{ran}D_e\cap\operatorname{ran}D_k\) 的正交投影。由正交补，对应的 \(\|Q_{ek}f\|^2=\mathcal R_{ek}\) 正是式 (1) 的单对最小代价。写 \(D_e f=Q_{ek} f+u,\ D_k f=Q_{ek} f+v\)。则
\[
 |\operatorname{Re}\langle D_e f,D_k f\rangle-\mathcal R_{ek}|
 \le\alpha_{ek}\sqrt{(b_e^2-\mathcal R_{ek})(b_k^2-\mathcal R_{ek})}.         \tag{A}
\]
证明可逐外部纤维完成。去掉常数和纯交互后，剩下两个单坐标中心化函数空间的闭和。设在这两空间间的条件期望为 \(C\)，范数至多 \(\alpha_{ek}\)。若 \(f=a(X_e)+b(X_k)\)，则 \(u=a-Ca,\ v=b-C^*b\)。两者范数分别为 \(\|(1-C^*C)^{1/2}a\|,\|(1-CC^*)^{1/2}b\|\)。交叉为这两个向量经 \(-C\) 配对，用多项式逼近可见平方根交织。两者相乘并对外部用 Cauchy 即得。即使只保留各自真实的纤维范数和纤维相关，也可先积分它们的乘积，再求和。

由此直接得到
\[
 2F \le 2\mathcal R\le
 \|S_{\mathcal M} f\|^2 - L + b^\top A b .                             \tag{B}
\]
式 (A) 还允许逐对保留扣除 \(\mathcal R_{ek}\) 的平方根。式 (B) 中 \(\|S_{\mathcal M} f\|^2\) 是所有单边余项在**同一片**相加后的平方。只要拿到这一个全交叉量及活动边加权的角度成本，所有未显式测量的高阶也在预算内。以 \(b^\top A b/L\) 取代最坏行和只对给定 \(f\) 有效。两单边几乎相消时绝不能丢掉最后一项。例为两个公平号相关 \(\rho\)，\(f=X+Y\) 给 \(\mathcal R=0\) 以及 \(\langle D_ef,D_k f\rangle=-\rho(1-\rho^2)\)。

## 什么时候不需要再测单边总量

对全部空间边令 \(S=\sum_eD_e\)。若 \(\|A_{\rm all}\|\le1-\delta<1\)，(A) 给 \(S^2\succeq\delta S\)。因严格正密度下同时遗漏每一边的函数只有常数，谱定理给 \(\sum_e b_e^2\ge\delta\operatorname{Var}_\pi f\)。有一个稍弱的前提也够用。只需在同一中心化 \(f\) 的所有 \(e^{-tS}f,\ t\ge0\) 上有 \(b(t)^\top A b(t)\le(1-\delta)L(t)\)。则 \(L'(t)=-2\|S e^{-tS}f\|^2\le-2\delta L(t)\)，积分给同一结论。只在一个 \(t\) 上检验角度不足。

对偶周期空间格，平均 [上游诱导匹配](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f09131ff7ef9f13ba7e4deb6caca701a895ecaad/research/propagated-inner-arms-2026-12-03/scalar/shear_pin_ratio.md) 的全部平移和三轴，单边入选概率 \(\theta=\lfloor L_{\rm box}/4\rfloor/(3L_{\rm box})\)。若同时有平均 \(F\le K\,E_{\mathcal M}L\)，取 \(r>K/c\)，式 (3) 给中心化 \(z\)
\[
 \frac{\langle z,(I-P^{4d})z\rangle}{N}\ge
 A_0\frac{\|P^d z\|^2}{N},\qquad A_0={4d\,\theta\delta\over r+1}(c-K/r).
\]
因为 \(\|P^d z\|^2\ge\langle z,P^{4d}z\rangle\)，最终至少 \(A_0/(1+A_0)\)。要付 \(1/4\) 只需 \(A_0\ge1/3\)。若只在指定真实态上另证 \(\sum b_e^2\ge\delta\|f\|^2\)，可直接从平均那一步用它。以上给出**可分开否决的两个输入**，不主张生产点有统一 \(\delta,K\)。

## 一个有限格上的无条件基准

在真空中给定全部其余原场，改变一条空间边使作用的对数振幅至多 \(12\beta\)。单片密度与 Haar 的最大最小比至多 \(e^{12\beta n_{\rm e}}\)，其中 \(n_{\rm e}=3L_{\rm box}^3\)。逐边条件方差用最小平方误差定义，与积 Haar 的张量化比较，即得上段可用 \(\delta=e^{-12\beta n_{\rm e}}\)。更小的固定支撑也可在给定外部后照此比较，仅给该支撑的条件方差。全盒常数随体积消失。高阶也总有 \(F\le(|\mathcal M|-1)L/2\)，同样没有体积一致性。因而现有原场输入能使有限系统的检验完整运转，却尚不足以完成物理极限。
