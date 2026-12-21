# 附录 SL　沿平坦路径搬运与指定中心的等候

**PROVED-DRAFT，固定空间格型。** 沿用 [WT3–6](../wilson-ward-2026-12-21/Ward_toron.md) 和 [FT](../wilson-feedback-2026-12-21/Feedback_toron.md)。这里 $h=\beta^{-1/2}$，$D=\dim M=9N_1N_2N_3$，$T$ 的核相对于积概率 Haar，$\widehat T=T/\lambda$，$P$ 为整片规范平均。$h$ 在本附录不表示硬块维数。设 $\mathscr Z_a$ 是三条整圈中心号为 $a$ 的平坦片轨道。

## SL.1　结论

在一个公共圆群中写三条整圈 $\exp(I\theta_i)$，$|I|=1$。角度按 $2\pi$ 周期和同时反号识别。记 $V_s=N_1N_2N_3$，定义
$$
 G_{ii}=V_s/N_i^2,\quad G_{ij}=0\ (i\ne j),\qquad
 V(\theta)=\log(r_0/R(\theta))=4[S(2\theta)-S(0)] .
$$
这里 $R$ 为（WT5）的局部首值，$r_0=\max R$。$V$ 非负连续且仅在八个中心消失。用 $d_a(B)$ 表示从平坦片 $B$ 的角度到扇区 $a$ 的 Agmon 距离，即对角环面上的分段光滑曲线取下确界
$$
 d_a(B)=\inf\int\sqrt{2V(\theta)}\,|d\theta|_G .
$$
同时反号是等距对称并固定各中心，故选择任一初始角代表均可。常值代表的**单边角**为 $\theta_i/N_i$，这里没有把伴随扭角 $2\theta_i$ 代入度量。

**短段。** 给定 $\delta>0$ 和固定 $b_0>0$，存在 $T_\delta<\infty$，取 $p=\lceil T_\delta/h\rceil$。充分小 $h$ 时，对所有平坦 $B$、任一指定 $C\in\mathscr Z_a$ 及 $d(x,B),d(y,C)\le b_0 h$，一致有
$$
 \boxed{\quad \widehat T^p(x,y)\ge
             \exp[-(d_a(B)+\delta)/h] .\quad}
 \tag{SL1}
$$
这是未作规范平均的逐点核。对 $P\widehat T^p$ 也成立，因为可以任取 $C$ 在轨道中的代表。积分到 $h$ 球只损失多项式因子。

**长段。** 对任意平坦 $B,B'$，$d(x,B),d(y,B')\le b_0h$，有
$$
 \liminf_{h\downarrow0}\left[
 h\log \widehat T^n(x,y)
 +\min_a\{d_a(B)+d_a(B')\}\right]\ge0
 \qquad(nh\to\infty).
 \tag{SL2}
$$
此外，首函数满足
$$
 \liminf_{h\downarrow0}\left[h\log\phi(x)+\min_a d_a(B)\right]\ge0 .
 \tag{SL3}
$$
两式均允许端点随 $h$ 变化。（SL2）不需要 $n$ 的上限。

若要指定等候的中心，取半径 $r$ 充分小且固定，令 $D_a=\{d(\cdot,\mathscr Z_a)<r\}$，
$W_l=1_{D_a}(1_{D_a}\widehat T1_{D_a})^l1_{D_a}$。当 $nh\to\infty$ 且 $\log n=o(1/h)$ 时，对（SL1）中的 $p$ 有
$$
 \boxed{\quad
 \liminf_{h\downarrow0}\left[
 h\log (\widehat T^p W_{n-2p}\widehat T^p)(x,y)
       +d_a(B)+d_a(B')\right]\ge -2\delta .
 \quad}
 \tag{SL4}
$$
即中间全部 $n-2p$ 步都可限制在指定中心邻域。也允许 $r=r_h\downarrow0$，只须
$r_h^{3/2}/[h(\log(n+2)+|\log h|)]\to\infty$。（SL2）、（SL4）对核左乘 $P$ 仍成立，所用距离和限制集都规范不变。各结论只给振幅下界。

## SL.2　固定步数的二次核下界，包括退化点

设 $H$ 为平坦片处磁作用 $A$ 在原边正交标架中的全 Hessian，$0\le H\le C I$。在 $\mathbb R^D$ 上令
$$
 J_H(z,z')=(2\pi)^{-D/2}
 \exp\left[-\frac{|z'-z|^2}{2}
           -\frac{\langle z,Hz\rangle+\langle z',Hz'\rangle}{4}\right],
 \qquad
 R(H)=\exp[-\operatorname{tr}\operatorname{arsinh}(\sqrt H/2)] .
$$
取固定 $b\ge\max(1,b_0)$。对任意整数 $L\ge1$、$|z|,|z'|\le b$，
$$
 J_H^L(z,z')\ge c_b L^{-D/2}R(H)^L .
 \tag{SL5}
$$
此处 $c_b>0$ 与 $H,L$ 无关。对角化后，单坐标本征值 $\ell\in[0,C]$，记
$$
 d=\sqrt{(1+\ell/2)^2-1},\qquad a=(1+\ell/2+d)^{-1}.
$$
将该核除以 $\sqrt a$ 并乘 $\exp[-d((z')^2-z^2)/2]$，得到均值 $az$、方差 $a$ 的高斯转移。这是直接配方，$\ell=0$ 时即自由卷积，无需可积的首函数。$L$ 步后均值 $a^L z$，方差 $a\sum_{i=0}^{L-1}a^{2i}\in[c,L]$，而端点指数之比在固定球上有正下界。各坐标相乘即得（SL5），无需对最小正本征值作统一下界。

每个固定 $L$ 可取有限 $M_L>b$，把全部中间点限制在 $|z_i|\le M_L$ 后仍保留（SL5）右端的一半。确实 $J_H$ 逐点不超过自由高斯核，固定 $L$ 时删掉的积分随 $M_L\to\infty$ 一致趋零，且 $R(H)\ge c>0$。这里先固定 $L$ 再选 $M_L$。此顺序允许 $M_L$ 很大。

若每步电面位移换成 $z_{i+1}-z_i+v$，$v$ 在块内为常向量，则整个被积式恰乘
$$
 \exp[-L|v|^2/2-\langle v,z_L-z_0\rangle] .
 \tag{SL6}
$$
截断中间球不影响此恒等式。固定端点球使最后一项只损失与块数成正比的对数，而非与总步数成正比的对数。

## SL.3　沿整片上的移动法坐标拼接

取平坦路径 $\Gamma:[0,T_*]\to M$，连续、分段 $C^2$。考虑固定 $T_*$、分段数及各段速度和二阶导数有共同界的路径族。记
$$
 \mathcal I(\Gamma)
 =\int_0^{T_*}\left[
       \tfrac12|\dot\Gamma(t)|^2+\log\frac{r_0}{R(\Gamma(t))}
                  \right]dt .
$$
对 $p=\lceil T_*/h\rceil$，在末端常值延长至 $ph$。取两端距相应路径端点至多 $b_0h$ 的 $x,y$。下证一致估计
$$
 \liminf_{h\downarrow0}\big[h\log \widehat T^p(x,y)+
                      \mathcal I(\Gamma)\big]\ge0 .
 \tag{SL7}
$$
一致性指可在上述界内任取随 $h$ 变化的路径。

记 $X_i=\Gamma(ih)$，在每个节点使用原边标架的法坐标 $x_i=\exp(hz_i)X_i$，指数及乘法逐边取。体积元为 $J_h(z_i)\,dz_i$，其中
$$
 J_h(z)=h^D\operatorname{Vol}(M)^{-1}(1+O(h^2|z|^2)).
$$
沿同一光滑段取 $L$ 步，从时间 $t$ 起，冻结 $v=\dot\Gamma(t)\Gamma(t)^{-1}$ 及同标架的 $H=\operatorname{Hess}_{\Gamma(t)}A$。在 $|z_i|\le M_L$ 上逐步有
$$
 \begin{aligned}
 h^{-2}|x_{i+1}-x_i|_{\rm chord}^2
     &=|z_{i+1}-z_i+v|^2+O_L(h),\\
 h^{-2}A(x_i)&=\tfrac12\langle z_i,H z_i\rangle+O_L(h).
 \end{aligned}
 \tag{SL8}
$$
第一行用每条边的四元数嵌入，$X_{i+1}X_i^{-1}=1+hv+O_L(h^2)$。第二行用 $A(X_i)=0$、$dA(X_i)=0$ 及 Hessian 沿路径变化 $O_L(h)$。所有常数允许依赖 $M_L$。电面指数正是第一行的负一半。由（WT3）的 $z_\beta\sim(2\pi h^2)^{D/2}/\operatorname{Vol}(M)$，每步核乘两端 $J_h^{1/2}$ 后，与（SL5）使用的核加上（SL6）的逐步漂移之比为 $1+o_L(1)$，其中 $h\to0$ 时 $L$ 固定。在整块上中间密度因此恰好配平。

将中间点限制到前述移动球，端点限 $|z_0|,|z_L|\le b$。由（SL5）–（SL8），对充分小 $h$，换回原测度后，此块的归一化核至少为
$$
 c h^{-D} L^{-D/2}
 \exp\left[-L\left(\tfrac12 |v|^2+
                   \log\frac{r_0}{R(\Gamma(t))}
                   +\log\frac{\lambda}{r_0}\right)\right] .
 \tag{SL9}
$$
$c>0$ 可与 $L$ 无关，因为只需把固定块长下的相对误差控制在 $1/2$ 内，且 $|v|$ 一致有界。（WT6）给 $\log(\lambda/r_0)=o(1)$。

把 $p$ 步切成长度 $L$ 的块和末段余数。跨过折点的块与余段至多含 $O(L)$ 步，对它们逐步用 $c h^{-D}$ 下界即可。事实上两端点分别在相应半径 $bh$ 移动球内时，步距 $O(h)$ 且 $A=O(h^2)$。所有块接口都在半径 $bh$ 的球内积分，每个接口体积至少 $c_b h^D$，抵消上一块的 $h^{-D}$。于是固定 $L$ 后取 $h\downarrow0$，
$$
 \liminf\big[h\log\widehat T^p(x,y)+\mathcal I(\Gamma)\big]
 \ge -\frac{T_*}{L}\big(C+\tfrac D2\log L\big).
$$
这里 $C$ 与 $L$ 无关，Riemann 和一致收敛由 $R$ 的一致连续性和分段导数界给出。最后令 $L\to\infty$ 得（SL7）。退化点由（SL5）直接包含，路径经过中心无需拆掉一段。

## SL.4　从定时作用回到角距离

取角度曲线的连续提升，令 $U_i(x)=\exp(I\theta_i/N_i)$。此常值片的速度平方是 $\sum_i V_s\dot\theta_i^2/N_i^2$，路径上 $\log(r_0/R)=V(\theta)$。对任一角度路径，
$$
 \tfrac12|\dot\theta|_G^2+V(\theta)
 \ge\sqrt{2V(\theta)}\,|\dot\theta|_G .
$$
反向近似时，先取接近距离下确界的有限折线。分段光滑路径可在有限坐标片中作折线近似，因权连续、长度有限，带权长度误差可任意小。以 $G$ 弧长 $s$ 计，在每一小段上取常速 $v>0$，作用为 $\int (v/2+V/v)\,ds$。先取 $v(s)=\sqrt{2(V+\eta)}$，令 $\eta\downarrow0$，被积函数一致趋于 $\sqrt{2V}$，差在 $[0,\sqrt{2\eta}]$ 内。再固定正 $\eta$，以有限分片常速度逼近，所得时间有限，作用任意接近带权长度。全程提到常值片后只用一次固定规范变换把初端送到 $B$。终端是某个 $C_0\in\mathscr Z_a$。

要在未平均核中到达指定代表 $C$，用顶点群的一条路径把 $C_0$ 送到 $C$。每个顶点取长度至多 $\pi$ 的一参数弧，统一时长 $T_g$，则整片速度至多 $C_{\rm lat}/T_g$。中心轨道上 $V=0$，这段作用至多 $C_{\rm lat}^2/(2T_g)$，可使其小于任意指定误差。该段不能简单略去，否则只能得到轨道平均的结论。

为使时间和光滑性界统一，在角环面选一张充分细的有限网。每个网点到八个中心各取如上的一条有限分段路径。初角接至最近网点，网距为 $r$ 时用时 $r$，速度至多一，作用 $O(r)$，且 $d_a$ 的改变量也为 $O(r)$。拼接时按需平移角提升 $2\pi$ 的整数倍。常值片的提升起点可由固定规范变换送到所给 $B$，因为同一平坦整圈数据确定一个规范轨道。最后加前述中心轨道弧。各项误差合计选在 $\delta/2$ 内，再在终端常值等候以补齐同一时间 $T_\delta$。由有限网和顶点群紧性，所得分段数、速度、二阶导数均有共同上界。因此（SL7）给出（SL1）。

## SL.5　中心球读数与任意长的等候

取 $U=B(C,c_* h)$，固定 $c_*>0$ 充分小且不超过 $b_0$。按（FT15），
$$
 \int_U\phi\,dx\ge c h^D .
 \tag{SL10}
$$
事实上 $d_0\le c_*h$，$\beta A\le C c_*^2$，故 $U$ 在（FT15）所用的 $E_a$ 内，该式还给出更强的多项式。由 $\phi=\widehat T^p\phi$ 及（SL1）得（SL3）。对不限制的 $l\ge0$，$\widehat T\succeq0$ 且 $\widehat T\phi=\phi$，所以
$$
 \langle1_U,\widehat T^l1_U\rangle
 \ge\left(\int_U\phi\,dx\right)^2\ge c h^{2D}.
$$
在等候段两头用（SL1）及核的对称性，再对 $a$ 取最优、$\delta\downarrow0$，即得（SL2）。

对（SL4），记 $S=1_{D_a}\widehat T1_{D_a}$，$f_a=1_{D_a}\phi$。由（FT12）与中心对称性，$\|f_a\|^2=1/8+o(1)$，且
$$
 0\le\langle f_a,(1-S)f_a\rangle\le C e^{-c r^{3/2}/h}.
 \tag{SL11}
$$
确实用首态方程后只余与 $D_a$ 外部的配对。其他七个中心管与 $D_a$ 相隔固定正距离，配对至多 $Ce^{-c/h^2}$，其余区域由（FT12）控制。所允许的变化半径满足 $r\gg h^{2/3}$，故首值下界保证（FT12）适用。

取 $Q$ 为 $S$ 在 $[1-e^{-c r^{3/2}/(2h)},1]$ 的谱投影，$c$ 为（SL11）的常数。由谱定理，
$\|(1-Q)f_a\|\le C e^{-c r^{3/2}/(4h)}$。这比任意固定次幂的 $h$ 小，故由（SL10）有
$$
 \|Q1_U\|\ge
 \big(\langle1_U,f_a\rangle-\|1_U\|\|(1-Q)f_a\|\big)/\|f_a\|
 \ge c' h^D .
$$
又 $n e^{-c r^{3/2}/(2h)}\to0$，$S$ 正半定，故对 $0\le l\le n$，
$\langle1_U,W_l1_U\rangle\ge (1-o(1))\|Q1_U\|^2\ge c''h^{2D}$。取 $l=n-2p$，再在两端各用一次（SL1）即得（SL4）。这里使用的是同一中心管内的近首谱质量，不需要先给出八个中心之间的真实分裂指数。
