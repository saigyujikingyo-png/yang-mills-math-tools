# 附录 VJ　任意投影方向的窄条估计

沿用 [VE](Vertex_equation.md) 的二槽方程与时间缓冲。$e=(x,i),f=(y,j)$，取起点位移 $d=y-x$，时间用**原格有向时间坐标**，空间取最近周期代表。$r_{ef}=|d|_\infty$。方向 $b\in\mathbb R^4$ 为任意单位向量，可逐格改变，本节与短臂长度用不同语境区分。记 $s(d)=b\cdot d$。

## VJ.1　有限格结论

$W=W_0$ 在本节表示窗口半径，$\varepsilon=W^{-4}$。设 $\log(2+\beta)=o(R)$、$R=o(W)$、$W^6\le C\beta$、$W\le C m$。半径 $8R+12$ 范围内要求空间位移无周期歧义。取闭内区 $I'\Subset \operatorname{int} I$，$I\Subset(a,1)$，$a$ 为短臂长度与 $m$ 之比的极限。这里 $I'$ 供（VE4）使用，$I$ 更宽。用 $E_I$ 表示折叠时间 $j_e/m\in I$ 的边。两端片及源区与支撑相隔正比例时间。实权中的 $s(d)$ 始终不折叠。

取（VE4）所用的 $Q_x$，用到的性质是 $0\le Q_x\le1$，且 $Q_x>0$ 蕴含下角在 $B_W(x)$ 中的各面均有 $w_p<4\varepsilon$。半径按下角或按整面约定相差至多一。记 $T_{ef}=\nabla_f h_e$，$N=E\sum_e |h_e|^2\le C M_m$，其中 $M_m=m^2D_m/\beta>0$。置

$$
 \begin{aligned}
 U&=\frac1{M_m}E\!\!\sum_{\substack{e,f\in E_{I'}\\r_{ef}\le2R+6}}
               Q_x^4Q_y^4\|T_{ef}\|_{\rm HS}^2,\\
 J_b(8R)&=\frac1{M_m}E\!\!\sum_{\substack{e,f\in E_I\\r_{ef}\le8R}}
               s(d)^2\|T_{ef}\|_{\rm HS}^2 .
 \end{aligned}
 \tag{VJ1}
$$

则充分大格子上有

$$
 \boxed{\qquad U\le C(1+J_b(8R)).\qquad}
 \tag{VJ2}
$$

常数对 $b$ 一致，允许依赖缓冲和（470）中的费用比。只用局部小曲率门，没有假设整格 Hessian 非负。下文的 $L^2$ 范数包括后验期望和有序槽求和。

## VJ.2　条带投影与物理格缺口

写 $\mathcal A=K+D_AD_A^*$、$\mathfrak A Z=\mathcal A Z+Z\mathcal A$。令 $P$ 为保留 $|s(d)|<1/5$ 且 $r_{ef}\le 7R$ 的物理边对的正交投影。径向条件仅用于远离位移代表不连续处。$P$ 按整块取舍，不读构型。选择 $k$ 满足 $|b_k|\ge1/2$。在所用盒内，沿第 $k$ 轴把任一槽的起点移动一步，会将窄条内的点移到窄条外，因为 $2/5<1/2$。

对单槽色场写 $\Delta_A$ 为每个轴分量上的正最近邻格 Laplacian，同一对邻点之间以对应链路的伴随作用比较颜色。对于支撑上每条边附近固定半径内的面均满足 $w_p\le8\varepsilon$ 的场，$\mathcal A$ 与 $\Delta_A$ 的二次型偏差至多 $C W^{-2}$ 乘该场的平方范数。可直接用 [（477）的证明](../wilson-ward-2026-12-21/Wilson_Ward_20261221.md) 中的旋度加余散度计算，这次余散度已在 $\mathcal A$ 内，无需水平性。也可在每个输出附近沿固定树平凡化，有限条非树边相对单位的偏差至多 $C\max |1-P_p|\le C W^{-2}$，再用（VE2）后的平坦系数及有限行列和。无需整格共用一个标架。

因此对 $Z=PZ$，若两槽都满足该小曲率支撑条件且远离端片，则逐构型有

$$
 \langle Z,\mathfrak A Z\rangle_{\rm lat}
 \ge (4-C W^{-2})\|Z\|_{\rm lat}^2 .
 \tag{VJ3}
$$

确实固定第二槽对第一槽求和时，第 $k$ 轴方向的邻接非对角配对全为零，留下 $2\|Z\|_{\rm lat}^2$，其余各方向的差分平方非负。交换两槽再得一次。颜色矩阵按列、按行分别应用单槽结论。

## VJ.3　控制截断损失

为使门在（VJ1）所要求的位置严格等于一，另取
$$
 \widetilde q_x=\min_p\left(1-c_p
 \left(1-\frac{(\operatorname{dist}_\infty(x,x_p)-W/4)_+}{W/4}\right)_+\right),
 \qquad c_p=\operatorname{clip}_{[0,1]}\frac{w_p-4\varepsilon}{4\varepsilon}.
$$
$Q_x>0$ 时 $\widetilde q_x=1$，而 $\widetilde q_x>0$ 时 $B_{W/4}(x)$ 内的面作用低于 $8\varepsilon$。相邻点的门差为 $O(W^{-1})$。由于 $|dw_p|\le C\sqrt{w_p}$，构型梯度满足 $|d\widetilde q_x|\le C W^2$。这里只用 Lipschitz 函数的弱一阶导数。

取确定性时间帽 $\eta\in[0,1]$ 在 $I'$ 上为一，紧支于 $I$ 内部，另取 $\vartheta\in[0,1]$ 在 $[0,3]$ 上为一，在 $[5,\infty)$ 为零，二者 Lipschitz 常数固定。置
$$
 \xi_{ef}=\eta(j_e/m)\eta(j_f/m)
       \widetilde q_x\widetilde q_y\vartheta(r_{ef}/R),\qquad
 \delta=C(R^{-1}+W^{-1}+m^{-1}+W^2/\sqrt\beta).
$$
在 $\mathfrak A$ 耦合的两对槽之间，$\xi$ 差至多 $\delta$，且 $\beta^{-1/2}|d\xi|\le\delta$。$\delta=O(1/R)$。涉及 $\xi$ 的邻对都在 $E_I$、$r_{ef}\le8R$ 内，特别是在投影的径向边界之前有缓冲。

令 $w=\xi^p$，$p\ge1$ 为整数。对任意固定小 $\epsilon>0$ 和邻对 $\alpha,\alpha'$，逐点有
$$
 |w_\alpha-w_{\alpha'}|^2+\beta^{-1}|dw_\alpha|^2
 \le\epsilon w_\alpha^2+C_\epsilon(C_\epsilon p\delta)^{2p}.
 \tag{VJ4}
$$
确实，两项开根后分别至多 $p\delta(\xi_\alpha+\delta)^{p-1}$。当 $\xi_\alpha\ge A p\delta$ 时，此界至多 $e^{1/A}w_\alpha/A$，其余情形直接以 $(C_Ap\delta)^p$ 控制。先定 $A$ 再选 $p$。该估计也可交换邻对的两端。选 $p=\lfloor c_\epsilon/\delta\rfloor$，其中 $c_\epsilon$ 足够小。则最后的加性误差至多 $C_\epsilon e^{-c'_\epsilon R}$。这是直接对高次幂做估计，无需反复对门微分。

记 $Z=PT$。以 $w^2Z$ 测试（VE2）。因 $P$ 与构型协变导数交换，粗糙 Laplacian 的贡献为
$$
 \beta^{-1}\langle w^2 Z,\mathscr L T\rangle
 =\beta^{-1}\|\nabla(wZ)\|^2
 -\beta^{-1}E\sum_\alpha |dw_\alpha|^2 |Z_\alpha|^2 .
$$
$(4+\sigma)-2\mathcal R$ 在同边的纯迹方向为 $\sigma$，无迹方向为 $6+\sigma$，异边为 $4+\sigma$，故其项非负。物理格部分分成 $\mathfrak A Z$ 与 $\mathfrak A(1-P)T$。对前者，利用自伴性得
$$
 \left|\langle w^2 Z,\mathfrak A Z\rangle-
   \langle w Z,\mathfrak A(w Z)\rangle\right|
 \le C E\!\!\sum_{\alpha\sim\alpha'} (w_\alpha-w_{\alpha'})^2
                      (|Z_\alpha|^2+|Z_{\alpha'}|^2).
$$
只计权差可能非零的邻对。局部有界度和（VJ4）控制以上两种截断损失，总计至多
$$
 C\epsilon\|wZ\|^2+C_\epsilon e^{-c'_\epsilon R}\beta N .
$$
这里用了 $E\sum_{e\in E_I,f}|T_{ef}|^2\le C\beta N$，可对源外的一槽方程（HX3）逐输出与 $h_e$ 分部，再用 $H$ 的有界行列和。若有需要可在 $I$ 外再加固定缓冲。由 $\log(2+\beta)=o(R)$，此余项为 $o(N)$。

交叉项只读窄条外且在（VJ1）窗口中的邻对，那里 $|s(d)|\ge1/5$。因此
$$
 |\langle w^2 Z,\mathfrak A(1-P)T\rangle|
 \le C\|wZ\|\sqrt{M_m J_b(8R)} .
$$
（VE2）右端的局部源项配对至多 $C\sqrt N\|wZ\|$，因为仅同边、共顶点或共面槽有贡献，每个 $h$ 槽只重复有界次。由（VJ3）及 Young 不等式，取 $\epsilon$ 足够小，得到
$$
 \|wZ\|^2\le C\{N+M_m J_b(8R)\}.
 \tag{VJ5}
$$
在（VJ1）第一式中有 $Q_xQ_y>0$ 的槽上 $w=1$，窄条内由（VJ5）控制，窄条外直接用 $25s(d)^2\ge1$。这证明（VJ2）。本估计需要 $\beta e^{-cR}\to0$ 的尾项控制，没有从 $R\to\infty$ 单独推出它。

## VJ.4　用同一方向的矩控制谐余项

以下是确定性格引理。$H$ 是 $B_R=\{d\in\mathbb Z^4:|d|_\infty\le R\}$ 内调和的有限维向量值函数，调和指正最近邻 Laplacian $\Delta_0 H=0$ 于内点。对任意单位 $b$，有
$$
 \|H\|_{\ell^2(B_{R/2})}
 \le \frac C R\big(\|sH\|_{\ell^2(B_R)}+\|H\|_{\ell^2(B_R)}\big).
 \tag{VJ6}
$$
特别地，若右侧两项范数各为 $O(\sqrt{\log R})$，则 $B_{R/4}$ 内 $\sup|H|\le C\sqrt{\log R}/R^3$，且在 $B_{R/\log R}$ 内 $\|sH\|_2=o(\sqrt{\log R})$。

先自证所需的局部均值界。取 $G$ 为正格 Laplacian 的基本解，即格 Fourier 乘子 $(4\sum_i\sin^2(k_i/2))^{-1}$ 的反演。其 $j=0,1$ 阶格差分满足 $|\partial^j G(z)|\le C(1+|z|)^{-2-j}$。确实在半径 $\ell$ 的二进频带，差分乘子给 $j$ 次零点，积分分部得 $C_n\ell^{2+j}(1+\ell|z|)^{-n}$，取 $n>3$ 求和，离零频率部分用光滑周期性。令 $\psi$ 为半径 $r/3$ 内等于一、$2r/3$ 外为零的固定光滑帽缩放采样。按乘积差分，$\Delta_0(\psi G)=\delta_0+O(r^{-4})$，误差只在截断环及其一步邻域。若 $B_r(z)\subset B_R$，取 $r$ 足够大将平移后的等式与 $H$ 求和分部，得
$$
 |H(z)|^2\le Cr^{-4}\sum_{B_r(z)}|H|^2 .
 \tag{VJ7}
$$
有界 $r\ge1$ 可扩大常数。

记 $E(t)=\sum_{B_t}|H|^2$。若 $t+r\le R$，$0<\gamma<1$，$r\ge1/\gamma$，则
$$
 E(t)\le C\gamma E(t+r)+(\gamma r)^{-2}\|sH\|_{\ell^2(B_R)}^2.
 \tag{VJ8}
$$
厚区 $|s|>\gamma r$ 直接用权。薄区逐点用（VJ7）再换序，每个 $B_r$ 内满足 $|s|\le\gamma r$ 的点至多 $C\gamma r^4$ 个，因为沿 $|b_k|\ge1/2$ 的轴固定另三坐标后至多 $4\gamma r+1$ 个。取 $C\gamma<1/8$，从 $t=R/2$ 开始逐次加 $R/4,R/8,\ldots$，到下一步小于 $1/\gamma$ 时停止。带权项因 $4C\gamma<1$ 可和，尾项至多 $C R^{-3}E(R)$，即得（VJ6）。最后再用（VJ7）及 $\sum_{B_l}s(d)^2\le Cl^6$ 得所述两项推论。各常数均不依赖于方向的有理性。

