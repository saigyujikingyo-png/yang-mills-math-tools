# 附录 FC　中心字符内的谱隙、首值偏移与近首谱计数

**PROVED-DRAFT，固定格型。** 沿用 [FT](Feedback_toron.md) 的三维固定空间环面、原 Wilson 整片转移 $T$、规范平均 $P$、中心翻号群 $\mathcal C$ 以及首对 $(\lambda,\phi)$。只讨论物理空间 $\operatorname{ran}P$ 的谱。记
$$
 \epsilon=\beta^{-1/3},\qquad q=\lceil\epsilon^{-1}\rceil,\qquad
 g=3(V-1),\quad h=6(V-1),\quad k=g+9,\quad
 \omega_\beta=\beta^{-h/2}\epsilon^9 .
$$
$\lambda_{\chi,n}$ 表示字符 $\chi$ 内从大到小、计重数的第 $n$ 个本征值，$\lambda_{\chi,1}=\lambda_\chi$。以下结论均在 $\beta$ 充分大时成立，常数允许依赖固定格型。

$$
 \boxed{\quad c\epsilon\le r_0-\lambda\le C\epsilon .\quad}
 \tag{FC1}
$$

对任意固定整数 $n\ge2$，每个字符均有
$$
 \boxed{\quad
 c\epsilon\le\lambda_{\chi,1}-\lambda_{\chi,n}
 \le\lambda-\lambda_{\chi,n}\le C_n\epsilon .
 \quad}
 \tag{FC2}
$$
对任意固定 $L>0$，有
$$
 \boxed{\quad
 \operatorname{rank}\mathbf1_{[\lambda-L\epsilon,\lambda]}(PT)
 \le C_L .
 \quad}
 \tag{FC3}
$$
（FC2）不含不同字符的首态分裂，该分裂仍服从（FT2）的指数上界。这里没有声称缩放谱的极限存在，也没有空间扩盒的一致界。

## FC.1　中心管的体积与首态质量

令 $E_a,E$ 为（FT10）–（FT15）中取定的集合。若把其距离和作用阈值常数换成任意固定 $R,M_0>0$，记
$$
 E(R,M_0)=\{d_0\le R\epsilon,\ \beta A\le M_0\}.
$$
则
$$
 |E(R,M_0)|\le C_{R,M_0}\omega_\beta .
 \tag{FC4}
$$
这里及以下体积取积概率 Haar。每条中心轨道 $\mathscr Z_a$ 是紧嵌入子流形。在其充分小且宽度固定的管内，沿最近点的法指数坐标写成 $(p,y,v)$，其中 $p\in\mathscr Z_a$，$y$ 为 $h$ 维硬变量，$v$ 为九维常模，按原边正交范数计。具体地，局部光滑选取将 $p$ 送到全单位片的等距变换，法向量的梯度块恰为零。此时
$$
 d_0^2=|y|^2+|v|^2,\qquad
 c\,|y-b(v)|^2\le A(y,v)\le C(|y|^2+|v|^4).
 \tag{FC5}
$$
这是（FT3）和硬块一致强凸性，其中 $b(v)$ 是梯度块取零时的极小点。体积元与 $d\operatorname{vol}_{\mathscr Z_a}(p)\,dy\,dv$ 一致可比，有限多张局部标架足够。在 $E(R,M_0)$ 上，$|v|\le R\epsilon$ 且 $|y-b(v)|\le C\sqrt{M_0/\beta}$，给出（FC4）。

反过来，在一个固定正体积的轨道贴片中取 $v/\epsilon$ 落在固定非空有界开集 $O\subset\mathbb R^9$，$|y|\le c_0/\sqrt\beta$。只要 $O$ 在（FT10）的半径常数内留有余量，$c_0>0$ 充分小，则由（FC5）和 $\beta\epsilon^4=\epsilon$，该集合 $F$ 包含在 $E_a$ 中。因而由（FT15），
$$
 |F|\ge c_O\omega_\beta,\qquad
 \int_F\phi^2\,dx\ge c'_O>0 .
 \tag{FC6}
$$
以下仅用两类这样的开集，分别为径向薄壳以及两个方向常色向量不平行的小球。

## FC.2　字符内的任意固定序号

取 $n$ 个支撑互不相交的 Lipschitz 帽 $0\le\eta_i\le1$，其支撑在 $(0,1)$ 内，每个帽在一段正长区间上等于一。可将这些半径统一缩小以适合 $E_a$。令
$$
 w_{a,i}(x)=\eta_i(d(x,\mathscr Z_a)/\epsilon),\qquad
 f_{a,i}=w_{a,i}\phi .
$$
所有 $8n$ 个向量规范不变且支撑互不相交。由（FC6）在每个帽等于一的区间内部取一段常模壳，因 $\beta^{-1/2}=o(\epsilon)$，有 $\|f_{a,i}\|^2\ge c_n>0$。由 $T\phi=\lambda\phi$ 和对称性得
$$
 \begin{aligned}
 \langle f_{a,i},(\lambda-T)f_{a,i}\rangle
 &=\tfrac12\iint T(x,y)\phi(x)\phi(y)
      (w_{a,i}(x)-w_{a,i}(y))^2\,dx\,dy\\
 &\le C_n/(\beta\epsilon^2)=C_n\epsilon .
 \end{aligned}
 \tag{FC7}
$$
最后用 $2\phi(x)\phi(y)\le\phi(x)^2+\phi(y)^2$、$T\le k_\beta$ 的逐点界以及（WT3）电面核的二阶矩。由 $\lambda-T\succeq0$ 的 Cauchy 不等式和正交性，同一商上界放大一个只依赖 $n$ 的因子后适用于整个张成空间。

每个 $i$ 的八个向量在 $\mathcal C$ 下按正则表示置换，因为 $\phi$ 对该群不变。故每个字符有一个 $n$ 维试探空间，极小极大原理给出 $\lambda_{\chi,n}\ge\lambda-C_n\epsilon$。由（FT1）–（FT2），对 $n\ge2$ 有 $\lambda_{\chi,n}$ 至多 $\lambda-c\epsilon$，同字符首态至少 $\lambda-Ce^{-c'\sqrt\beta}$。重新选取 $c>0$ 即得（FC2）。

## FC.3　保留软势给出的严格首值损失

（FT1）已给出 $r_0-\lambda\le C\epsilon$。为证明另一向，需要把局部硬振子的误差降到 $o(\epsilon)$。用两个辅助尺度
$$
 \rho=\beta^{-1/4},\qquad \zeta=\beta^{-5/12}.
$$
有 $\epsilon=o(\rho)$，$\rho^2+\zeta=o(\epsilon)$，$\beta\zeta^2=\beta^{1/6}$。以中心轨道上的 $\rho$ 网作（FT.5）那样的非负平方分割 $\chi_\alpha,\chi_\infty$。各近帽支撑于中心片半径 $C\rho$ 的法坐标球，远帽在 $d_0\le\rho$ 时为零，重叠有界，平方梯度和至多 $C/\rho^2$。由（FT12）在 $s=\rho$ 的首态尾和（FT.3）的分割误差，
$$
 \lambda\le\sum_\alpha\langle F_\alpha,T F_\alpha\rangle+o(\epsilon),
 \qquad F_\alpha=\chi_\alpha\phi .
 \tag{FC8}
$$
此处 $1/(\beta\rho^2)=o(\epsilon)$。以下坐标取每个近帽自身的中心片为原点，允许 $u$ 含梯度分量，$a_\alpha(u)$ 表示该图中（FT3）的软势。

**单图上界。** 对任意支撑于该球的非负 $F$ 有一致估计
$$
 \langle F,TF\rangle
 \le r_0\int e^{-\beta a_\alpha(u)}F^2\,dx
       +o(\epsilon)\|F\|^2 .
 \tag{FC9}
$$
先去掉 $|y-b(u)|>\zeta$ 的部分。硬块强凸给出该部分 $A\ge c\zeta^2$，故由端点乘子和 $\|k_\beta\|\le1$，误差至多 $2 e^{-c\beta\zeta^2}\|F\|^2$。其余部分令 $Y=y-b(u)$，有
$$
 A(y,u)\ge a_\alpha(u)+\tfrac12\langle Y,H_-(u)Y\rangle,
 \qquad H_-(u)=H(u)-C\zeta I>0 .
$$
电面核仍在原正交坐标 $(y,u)$ 中比较。经 Haar 半密度等距变换，用精度 $p=\beta(1-C\rho^2)$ 的归一欧氏高斯卷积作逐点上界，仅付总因子 $1+O(\rho^2+\beta^{-1})$，同（FT.3）。令 $\widetilde F$ 为去掉尾部并作等距变换后的函数，延零到全空间。固定 $u$，置
$$
 d_u(y)=\exp[-\beta\langle Y,H_-(u)Y\rangle/4]\,
          \widetilde F(y,u).
$$
记 $K_p^y,K_p^u$ 为硬、软变量各自的高斯卷积。由正半定性，
$$
 \langle d_u,K_p^y d_{u'}\rangle
 \le \langle d_u,K_p^y d_u\rangle^{1/2}
      \langle d_{u'},K_p^y d_{u'}\rangle^{1/2}.
$$
右端两个因子可各自平移到本端的 $b(u)$ 或 $b(u')$。缩放后第一个因子的平方至多
$$
 R\big((\beta/p)H_-(u)\big)\|\widetilde F(\cdot,u)\|_2^2
 \le (r_0+C(\rho^2+\zeta))\|\widetilde F(\cdot,u)\|_2^2
$$
且另一项同理。这里用（FT4），$H(u)$ 保留至分别取振子范数之后，因此没有 $O(\rho)$ 的冻结损失。两端还各有 $e^{-\beta a_\alpha/2}$，用 $\|K_p^u\|=1$ 即得（FC9）。

**重叠图中一致的软势。** 在（FC6）取同一基点的第 1、2 方向常色向量，使它们除以 $\epsilon$ 后位于两个固定非平行向量的充分小邻域。记所得集合为 $F_*$。由（FT5）之前的整圈展开及 $|y|=O(\beta^{-1/2})=o(\epsilon)$，对 $x\in F_*$ 这两个整圈 $L_1,L_2$ 满足
$$
 |\Im L_i|\le C\epsilon,\qquad
 |\Im L_1\times\Im L_2|\ge c\epsilon^2 .
$$
这些量在变规和截缝翻号下不变。故在任意覆盖 $x$ 的近帽图中仍成立。由 $A(x)\le M_2/\beta$ 和硬块强凸，图内把 $y$ 换为 $b(u)$ 的位移至多 $C\beta^{-1/2}$。两个整圈都是固定长度的光滑乘积，故叉积变化至多 $C(\epsilon\beta^{-1/2}+\beta^{-1})=o(\epsilon^2)$。在该极小点用（FT5）的交换子铺面估计，有
$$
 a_\alpha(u)\ge c\epsilon^4,\qquad
 1-e^{-\beta a_\alpha(u)}\ge c'\epsilon
 \quad (x\in F_*,\ \chi_\alpha(x)\ne0).
 \tag{FC10}
$$
由于 $F_*\subset\{d_0\le\rho\}$，其上近帽平方和为一。由（FC6）、（FC8）–（FC10）得
$$
 \lambda\le r_0-r_0 c'\epsilon\int_{F_*}\phi^2\,dx+o(\epsilon)
 \le r_0-c''\epsilon .
$$
这就证明了（FC1）。

## FC.4　固定倍数谱窗内的秩

取 $L>0$ 固定。对每个物理单位向量 $f$，若 $\langle f,Tf\rangle\ge\lambda-L\epsilon$，由（FT6）和（FT1）得 $\int d_0|f|^2\le C_L\epsilon$。故可选定依赖 $L$ 的常数 $R_0$，使 $d_0\le R_0\epsilon$ 内有至少 $3/4$ 的平方质量。按（FT.5）选取同一批近帽 $\eta_\alpha$ 及一个远帽，网距 $\epsilon$，近帽支撑球 $B_\alpha$ 的半径为 $(R_0+4)\epsilon$。令 $E'=E(R_0+4,M')$，$M'$ 稍后选定。置 $S_\alpha=T_{B_\alpha}$ 及乘法算子 $D_\alpha=\eta_\alpha 1_{E'}$。存在 $c_L>0$ 使
$$
 \sum_\alpha\langle f,D_\alpha S_\alpha^q D_\alpha f\rangle
     \ge c_L\lambda^q .
 \tag{FC11}
$$
确实，近帽总质量 $m_*\ge3/4$，由分割误差和远帽的商上界 $\lambda$，近帽一次配对的和至少为 $\lambda m_*-C_L\epsilon$。压缩算子正半定，对各近帽谱测度之和用 Jensen，未插入 $1_{E'}$ 时的 $q$ 步配对和至少为
$m_*(\lambda-C_L\epsilon/m_*)^q\ge c'_L\lambda^q$。在近帽支撑内 $E'$ 只截去 $\beta A>M'$ 的端点，误差至多 $2e^{-M'/2}\lambda^{q-1}m_*$。取 $M'$ 充分大即得（FC11）。所有帽与截断对整族 $f$ 统一。

对所求谱窗内任一物理正交归一族 $f_1,\ldots,f_J$，有
$$
 c_L J\lambda^q
 \le \sum_\alpha\operatorname{Tr}(P D_\alpha S_\alpha^q D_\alpha P).
 \tag{FC12}
$$
这是（FC11）和 Bessel 不等式，使用 $Pf_j=f_j$。记 $d\nu(s)$ 为顶点规范群的概率 Haar。每项迹等于
$$
 \int_M\int D_\alpha(x)D_\alpha(sx) S_\alpha^q(x,sx)\,d\nu(s)\,dx .
$$
确实 $S_\alpha$ 是 Hilbert–Schmidt 算子，$q\ge2$，循环移去末端的 $P$ 后，将幂拆成 $S_\alpha$ 与 $S_\alpha^{q-1}$，用两个 Hilbert–Schmidt 核的迹公式并作群平均即可。该步骤不要求局部球或乘子与 $P$ 对易。

由（FT8）及（FT.5）的轨道小球上界 $\int 1_{B_\alpha}(sx)\,d\nu(s)\le C_L\epsilon^g$，每项迹至多
$$
 C_L\lambda^q\beta^{h/2}\epsilon^{-k}\epsilon^g
     |E'\cap B_\alpha| .
$$
这个小球上界以 $B_\alpha$ 的中心片作逆群作用，使用的是中心轨道维数 $g$。球有界重叠，故由（FC4）和 $k-g=9$，总迹至多
$$
 C_L\lambda^q\beta^{h/2}\epsilon^{-9}|E'|
 \le C'_L\lambda^q .
$$
代回（FC12）得 $J\le C''_L$，证明（FC3）。这解释了为何秩估计需在物理空间求和。去掉规范平均后，以上迹估计会多出 $\epsilon^{-g}$。
