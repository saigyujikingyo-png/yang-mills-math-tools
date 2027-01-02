# LW · 只追踪低能时间模在切口的矩阵元

**PROVED-DRAFT，应用有条件。** 对有共同标架的周期 Wilson 律，低带截断可以在记录密度处恢复正性。LW2 给双向逼近，LW3–4 给完全去掉远端读数积分的单向判据。均不用 [SL2](../etd62-wilson-stars-20270102/SLAB.md) 对所有时间边界函数取的算子范数。早迹输入和低带矩阵的导数估计仍 OPEN。

## LW1 · 低带可在哪里截

[OpenAI 长稿存档](https://github.com/yang-mills-group/OpenAI-informal-20261115) 是非形式化原稿。[Pei v1 的条件及勘误说明](https://hexagonmath.org/users/user_0c27e831-c1c8-4f32-b04f-bf4b5ce84700) 与 [Theorem 1.2](https://hexagonmath.org/pdf/2701.01119v1#page=3) 有两个限制。小空间盒的极限来自固定层、固定有限键的子列收敛。离散谱结论作用在有时间余量的反射重构空间。它没有把全体格点态的谱与极限谱等同。这里的源同时作用于随加细增长的整片，且需要短周期热迹。取一个固定的极限低带直接替代这些态没有依据。

在 [NS1](../etd60-wilson-cubes-20270102/NOISE.md) 和 [SC1](../etd60-wilson-cubes-20270102/SCORE.md) 的符号下，$h\ge4$ 偶，$m=3L^3,\ n=4m$，$0<t\le\beta$。$P=DD^*$ 的正谱写成 $\lambda_i=e^{-E_i}$，取实正交归一 $e_i$ 和 $\psi_i=D^* e_i/\sqrt{\lambda_i}$。未投影步 $P_0=D_0D_0^*$ 逐点正且范数一，在物理子空间上等于 P。记 $Z_s=\operatorname{Tr}P^s$。相对端片 Haar 和远端高斯底，隐变量概率密度为
$$
 p=Z_h^{-1}P_0(x,y)H(x,w)H(y,w),\quad
 H=P^{h/2-1}D=\sum_i\lambda_i^{(h-1)/2} e_i\otimes\psi_i.
$$
取 $I=\{i:hE_i\le R\}$，$R>0$，$T=I^c$。分别以 $H_I,H_T$ 取代 H 得 $p_I,p_T$，允许有符号。置
$$
 B=Z_{h-1}/Z_h,\quad \theta=\sum_T\lambda_i^{h-1}/Z_h,\quad
 \tau=\sum_T\lambda_i^h/Z_h\le\theta.
$$
将乘积差拆成 $H_T H+H_I H_T$，逐列取绝对值，再用 $P_0$ 的算子范数和列间 Cauchy，得 $\int|p-p_I|\le2\sqrt{B\theta}$。此处保留未投影的 $P_0$。

加独立标准高斯 G，$z=tY+\sqrt t G,\ Y=x+y$。相对 $d\gamma_t(z)=N(0,t\,1_n)(dz)$，核为 $k_z=\exp(z\cdot Y-t\|Y\|^2/2)$。令 $q,q_I,q_T$ 为三个密度乘 $k_z$ 后积分掉 x,y 的结果。固定 z 的核 $P_0 k_z$ 是正半定的，因为除两侧正乘子外为 $\exp((\beta-t)x\cdot y)$，按幂级数逐项是 Gram 核。故
$$
 A_{ij}(z)=\frac{(\lambda_i\lambda_j)^{(h-1)/2}}{Z_h}
 \langle e_i,(P_0 k_z)e_j\rangle,\quad i,j\in I,\qquad
 q_I=\psi_I(w)^\top A(z)\psi_I(w)\ge0.
$$
其两边缘 $a_I=\operatorname{tr} A$，$b_I=\sum_I\lambda_i^h\psi_i^2/Z_h$，总质量 $1-\tau$。同理 $q_T\ge0$，总质量 $\tau$。正半定核诱导的半范数给 $|\sqrt q-\sqrt{q_I}|\le\sqrt{q_T}$，积分平方至多 $\tau$。两边缘同样成立，由每根纤维上二范数的反三角不等式即得。核展开只需二范数收敛，固定格及 z 下 $P_0k_z$ 有界。整个步骤不要求截断后的 H 非负。

## LW2 · 截断对数和高斯乘子

直接对 $q_I$ 取对数导数会放大零点。改用 [Guo–Shamai–Verdú](https://arxiv.org/abs/cs/0412108) 对应的 SC1 乘子，先近似对数本身。记 a,b 为 q 的边缘，$\ell=\log(q/(ab))$。取 $K\ge1$，$c_K$ 截到 $[-K,K]$，令
$$
 l_I=c_K\left(\log\frac{q_I}{a_I b_I}\right),\qquad
 S=n-\|G\|^2,\qquad J_{I,K}=\int S\,l_I(z,w)\,p_I\,d(x,y,w)\,d\gamma(G).
$$
有零因子时取 $l_I=0$。略去的归一常数只影响截断，定义如上。计算时在 A 的核中多乘 $n-\|z-tY\|^2/t$ 得 $A_S$，则 $J_{I,K}=\int l_I\,\psi_I^\top A_S\psi_I\,d\gamma_t d\gamma$。这仍有 w 积分，只读有限个 $\psi_i$。对 $0<r\le1/2$，$H_r=\log Z_{(1-r)h}-(1-r)\log Z_h$，
$$
 \boxed{
 |tm g(t)-J_{I,K}|\le\sqrt{2n}
 \left[\frac{\sqrt{2(e^{H_r}+1)}}r e^{-rK/2}
 +12K\sqrt\tau+2K\sqrt{B\theta}\right].} \tag{LW2}
$$
证明如下。由 SC1–2，$tm g(t)=E_p S\ell$，$E_p e^{r|\ell|}\le e^{H_r}+1$。积分超额尾得 $E_p(\ell-c_K\ell)^2\le 2(e^{H_r}+1)e^{-rK}/r^2$。对任意 $u>0,v\ge0$，
$$
 \sqrt u\min(2K,|\log(u/v)|)\le4K|\sqrt u-\sqrt v|.
$$
若 $\sqrt{v/u}\ge1/2$，用对数导数界，否则用 $2K$。两截断对数之差至多三项分别截幅至 $2K$ 的绝对对数差之和。即使某截断因子为零亦成立。套用 LW1 的三条平方根界和三角不等式，$\|c_K\ell-l_I\|_{L^2(q)}\le12K\sqrt\tau$。两次误差均乘 $\|S\|_2=\sqrt{2n}$。最后把 p 换成 $p_I$ 时，利用 $|l_I|\le K$ 及 G 的独立性，再付 $2K\sqrt{2n B\theta}$。没有对有符号隐变量律使用信息恒等式。

## LW3 · 对有符号隐变量仍有效的最优风险

为了进一步消去 w，考虑另一条路线。令 $\mathcal C$ 为 m 个半径 2 的四维球的直积，$Y\in\mathcal C$。令 $R_U(p)$ 为只用观测 U、动作限于 $\mathcal C$ 的均方风险下确界。$M=mg(t)=R_z(p)-R_{z,w}(p)$。把 p 换为 $p_I$ 后仍按有界动作取下确界，记差为 $M_I$。每一损失在 $[0,16m]$ 内，故
$$
 |M-M_I|\le64m\sqrt{B\theta}. \tag{LW3}
$$
$M_I$ 一般不能直接写成两个截断条件均值的平方差。令 $\xi=\nabla_z\log q_I,\ \xi_0=\nabla_z\log a_I$，在各自零集置零。因 $k_z$ 的导数插入 Y，非负光滑密度在零点导数为零，逐点优化得
$$
 M_I=\int q_I [f(\xi)-f(\xi_0)]\,d\gamma_t d\gamma,\qquad
 f(u)=\sup_{v\in\mathcal C}(2v\cdot u-\|v\|^2).
$$
两项消掉同一个 $\int\|Y\|^2 p_I$。最优动作是欧氏投影 $\Pi_{\mathcal C} u$。由投影变分不等式 $\langle u-\Pi u,v-\Pi u\rangle\le0$，两点互换得 $\|\Pi u-\Pi u'\|\le\|u-u'\|$，参照[凸集投影性质](https://cmps-people.ok.ubc.ca/bauschke/Research/39.pdf#page=3)。于是 $\nabla f=2\Pi_{\mathcal C}$，一阶展开余项在 $[0,\|u-u'\|^2]$ 内。因 $\int q_I(\xi-\xi_0)d\gamma(w)=0$，
$$
 0\le M_I\le \int q_I\|\xi-\xi_0\|^2\,d\gamma_t d\gamma .
$$

## LW4 · 删掉远端读数的矩阵判据

对每个坐标 k 置 $G_k=\partial_k A-\xi_{0,k} A$，在 A 的正交本征基上记本征值为 $\rho_i$。定义
$$
 \mathcal F_I(t)=\int\sum_{k=1}^n\sum_{\rho_i+\rho_j>0}
 \frac{2|(G_k)_{ij}|^2}{\rho_i+\rho_j}\,d\gamma_t,\qquad
 \boxed{m g(t)\le\mathcal F_I(t)+64m\sqrt{B\theta}.} \tag{LW4}
$$
这是 [Barndorff-Nielsen–Gill 的测量 Fisher 上界](https://arxiv.org/abs/quant-ph/9808009) 在这里的非归一形式。直接证明可处理 $t=\beta$ 时的降秩。因 $A(z)\succeq0$ 对所有 z 成立，零空间上导数的二次型为零，极化后零零块为零。取 $L_{ij}=2(G_k)_{ij}/(\rho_i+\rho_j)$，零分母置零，则 $G_k=(AL+LA)/2$。对 $v=\psi_I(w)$，
$$
 \frac{(v^\top G_k v)^2}{v^\top A v}\le v^\top LAL v .
$$
左侧零分母取零。对 w 用 $\int vv^\top=1_I$，得 $\operatorname{tr}(LAL)$，正是上式 k 项。左侧则为 $q_I|\xi_k-\xi_{0,k}|^2$。这一步是充分上界，未断言低带测量达到该上界。$\mathcal F_I$ 只需切口矩阵和一次插入 Y 的矩阵，仍要控制它们在低带内的相对响应，不能只计态数。

## LW5 · 如何选带宽

同一裸参数下若 $Z_s=O(1)$，$s/h$ 留在 $(0,1)$ 的紧子区间，例如 [SC4](../etd60-wilson-cubes-20270102/SCORE.md) 的立方差输入可用且 $L/s=O(1)$，则 $B,e^{H_r}=O(1)$，取 $r=\min(1-s/h,1/2)$。记 $\alpha=1-(s+1)/h>0$，有
$$
 \theta\le Z_s e^{-\alpha R}/Z_h,\qquad |I|\le Z_s e^{sR/h}.
$$
任意固定 $\varepsilon>0$，取 $K=(1+\varepsilon)\log m/r$，$R=(1+\varepsilon)\log m/\alpha$，LW2 误差全区间为 $O((\log m)m^{-\varepsilon/2})$。因而在任意 $[c\beta,\beta]$，$c>0$ 固定，$\sup_t |J_{I,K}|=O(1)$ 与 $\sup_t\beta m g(t)=O(1)$ 等价。若希望彻底删掉 w，另取 $R=2(1+\varepsilon)\log(m(1+\beta))/\alpha$，LW4 乘 t 后误差为 $o(1)$，只需 $\sup_t t\mathcal F_I(t)=O(1)$。两者都未固定秩。首种带宽若 $s/h\le 1/2-\delta$，可取充分小的 $\varepsilon$ 使 $|I|=o(m)$。这不表示求矩阵元的代价也是次线性。

最后，长时谱信息不足以支付这笔预算。取抽象正谱含首根 1，另有 $\lfloor e^{cu}\rfloor$ 根 $e^{-u/h}$，$1<c<2,\ u\to\infty$。$Z_{2h}\to1$ 且 $hE_1=u$，但 $Z_h\to\infty$。可取 $P=e^{-u/h}\mathbf1+(1-e^{-u/h})vv^\top$，$\mathbf1$ 是单位矩阵，v 为常数单位列，故甚至有严格正核。此例只排除从长时迹和谱隙作一般谱论推断，未排除 Wilson 局域结构提供额外输入。

[low.py](low.py) 用小型高斯通道核核对正性恢复、有符号风险、信息乘子和降秩矩阵界。没有用数值结果代替轨道上的估计。

