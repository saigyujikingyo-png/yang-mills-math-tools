# PL · 真实 Wilson 场的局域试探态和有限格去截断

**PROVED-DRAFT。** 实际四维 SU(2) 纯 Wilson，固定有限 $\beta>0$，周期空间三边至少 4。概率 Haar，完整 Gauss 平均，普通无扭转迹。PL1–3 不假设任何纯度起点。记 $D(s)=\int_{S^3}e^{s x_1}dx$，$C(s)=e^s/D(s)$，$a(s)=D'(s)/D(s)$。有与空间盒无关的单步格能**上界**
$$
 E_1(L)\le U_\beta
 =\log\!\left[144 C(5\beta)^4 C(\beta)^4
 (1+1/(4a(\beta)^4))\right]. \tag{PL}
$$
非常粗。对 $\beta=2.299188$ 右端小于 29.21，与 $YE_1\le8.79865$ 的软态检验还有很大距离。这里不能推出任何正的能隙下界。

## PL1 · 保留时间键的 Gauss 平均

传递背景见 [Lüscher 1977](https://doi.org/10.1007/BF01614090) 和 [时间规下的动能与空间面分解](https://arxiv.org/pdf/hep-lat/9804029#page=8)。取 $H(x)=\exp(\beta\sum_{p\ {\rm spatial}} f_p(x)/2)$，$f_p=\operatorname{ReTr} U_p/2$。去掉共同标量，一步传递在规范不变向量上可写成 $T=H K H$，其中
$$
 K(x,y)=\prod_e e^{\beta x_e\cdot y_e}
$$
按三维切片上的每根键取单位四元数内积。理由是把连接两片的时间键逐点当作 y 上的规范变换，作用于规范不变输入时用 Haar 换元消掉该变换。完整算子还含正交 Gauss 投影，K 与同时规范变换对易。下文仅在不变向量的矩阵元上去掉投影。严格正的连续积分核在紧空间有严格正且简单的首根向量 $\Omega$，规范不变，取二范数 1。也可先在完整切片上对 $HKH$ 取首根，再以对称性识别。每键核逐次幂展开为非负系数的张量 Gram 核，故 K 正半定。

写 $b(x)=H(x)\Omega(x)$，则
$$
 \lambda_0 b=H^2 K b .
$$
按密度正比于 b 条件化任意单键，固定其余键时，这是单键密度 $\exp(v\cdot x_e)/D(|v|)$ 的正混合。四个空间面及一条时间配对给 $|v|\le5\beta$，混合权中包含归一化因子。$C(s)$ 非减，故此密度至多 $C(5\beta)$。

## PL2 · 一张空间面留下非零试探向量

选一个空间面 $f=f_p$，令 $m=\langle\Omega,f\Omega\rangle$，$g=f-m$。则 $g\Omega\perp\Omega$，且 $0<\|g\Omega\|^2\le1$。记 A 为此面四条键，B 为其余键。固定其余三条，f 是第四条的单位方向线性读数，在 Haar 下于 $[-1,1]$ 上的密度为 $2\sqrt{1-u^2}/\pi\le1$。由 PL1，按 b 给定其余键，$\Pr(|g|\le t)\le 2tC(5\beta)$。对 $2t\Pr(|g|>t)$ 从零到 $1/(2C(5\beta))$ 积分，再放开其余三条。于是逐 B 有
$$
 b_2=\int_A g^2 b\ \ge\ [12 C(5\beta)^2]^{-1} b_0,\qquad b_0=\int_A b .
$$

## PL3 · 正算子截断只用在分子

写 $K=K_A\otimes K_B$。单键常数和四个线性函数的本征值分别为 $D(\beta)$ 和 $D'(\beta)>0$，由旋转对称和微分得出。f 在每个变量上线性，故是 $K_A$ 的本征函数，平方范数为 $1/4$，与常数正交。对 $g=f-m$ 和任意 h，用这两个子空间及其余谱的非负性得到
$$
 |\langle g,h\rangle|^2\le
 D(\beta)^{-4}[m^2+1/(4a(\beta)^4)]\langle h,K_Ah\rangle .
$$
因 $K_B$ 正半定，张量化此算子不等式并在 $gb$ 上取值。随后使用 $K_B$ 的**逐点非负性**及 PL2，
$$
 \langle g\Omega,Tg\Omega\rangle
 \ge\frac{D(\beta)^4\langle b_2,K_B b_2\rangle}{1+1/(4a(\beta)^4)}
 \ge\frac{D(\beta)^4\langle b_0,K_B b_0\rangle}
 {144 C(5\beta)^4(1+1/(4a(\beta)^4))}.
$$
分母 $\lambda_0=\langle b,Kb\rangle\le e^{4\beta}\langle b_0,K_B b_0\rangle$ 直接用 $K_A$ 核的上界。故
$$
 \lambda_1/\lambda_0\ge
 \frac{\langle g\Omega,Tg\Omega\rangle}{\lambda_0\|g\Omega\|^2}
 \ge e^{-U_\beta}.
$$
分子本身除以 $\lambda_0$ 也有同一下界。这是局域面的一步连通相关，若有 [PE](PERIODIC.md) 的固定格距周期极限，则该极限的反射空间常数正交补非零。选 [CN](COUNT.md) 的 $Y>jU_\beta$，**在该截止**可去掉截断。$jU_\beta$ 并未随加细一致有界，故 CN7 仍按固定物理 H 取极限。

## PL4 · 强耦合端的实际检验

回查 [WG1–2](../etd47-swap-projection-20270101/axis47.md) 无盖情形。单键线性读数方差至多 $1/4$ 的一个独立证明是令 $t=|v|^2$，$D(\sqrt t)=\sum_{k\ge0}t^k/[4^k k!(k+1)!]$。其对 t 的对数导数为按这些项归一后对 $1/[4(k+2)]$ 的期望，随 t 非增，因求导给与 k 的协方差除以 t。Hessian 的切向及径向上界同为 $1/4$。WG1 的角向与径向试函数分别消去 $5a+1$、$5a+2$ 一次项，得到一般弦距 1-Lipschitz 函数方差上界 $1/3$。WG2 开带左端固定，右端保持 Haar 平均，内层同层伙伴数 $4\times3=12$，另有两根法向邻居。最大值原理对 $2q^{j-i}$ 的充分条件是 $\beta(12+q+q^{-1})\le\sqrt{12}$，无须外借锐常数。

故在 $0<\beta<\sqrt{12}/14$ 时选任一满足该式的 $0<q<1$，沿用 WG2 开带比较及 [SD4](../etd56-wilson-dilation-20270102/SEED.md) 得
$A_j\le12\beta(2j)^3q^{j-1}$，充分大的 j 均通过。固定一次起点先用 CN、PL 得有限正的 $e^\infty_\beta$。再对每个更大的 j 分别使用 RF1 后取盒极限，最后令 j 增长得
$$
 -\log q\le e^\infty_\beta\le U_\beta.
$$
例如 $\beta=0.24,\ q=0.54,\ j=30$ 给 $A_j<0.0108$，$0.616< e^\infty_\beta <19.88$。[plaquette.py](plaquette.py) 以正项和及几何余项核对。这里是强耦合对照，不外推至目标物理轨道。
