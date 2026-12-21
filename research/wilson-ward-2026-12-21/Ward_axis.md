# 附录 HA　只用一根轴的距离平方

这里把 [HS](Ward_symmetric.md) 的四维径向矩改成单轴矩，权在同层上**恰为零**。结果只收取与该轴同向的输出质量。空间轴的下界不能改读为时间轴的下界。以下沿用 HS 的中点 $p_e$、有序边对、$\mathcal E_m$ 的归一和 HS.4 的支撑缓冲。

## HA.1　消除同层项

固定轴 $s\in\{1,2,3,4\}$。设 $z=p_f-p_e$ 为短位移。对 $a_x\in[0,1]$ 用 HS.4 的 $A,V,P,D$，但仅计 $i=s$ 的分量，分别记为 $A_s,V_s,P_s,D_s$。令

$$
 \mathcal J_s(R)=\frac1{M_m}E
 \sum_{\substack{e,f\in E_I\\r_{ef}\le R}} z_s^2\|\nabla_f h_e\|_{\rm HS}^2 .
$$

这里 $\mathcal J_s$ 仅指该距离矩，勿与旧稿的 Fisher 费用混淆。则

$$
 \boxed{\quad
 8A_s\log R\ \le\ \sqrt{\mathcal J_s(R)}
 \left[\sqrt{(60\pi^2\log R+C)V_s}
       +C\sqrt R\,D_s+CR^{5/2}P_s\right].
 \quad}\tag{HA1}
$$

**证明。** 取光滑径向函数 $f_0(z)$，在 $r\le1$ 取 $\log R$，$2\le r\le R/2$ 取 $\log(R/r)$，$r\ge3R/4$ 取零，中间光滑连接，使 $1\le k\le4$ 时 $|\partial^kf_0|\le C_k(1+r)^{-k}$。在（HS3）中只用 $\ell=s$，将 $F_{is}$ 换成

$$
 F_s(z)=f_0(z),\qquad
 F_i(z)=-z_s\partial_i f_0(z)\quad(i\ne s).
 \tag{HA2}
$$

所有坐标运输都约定**最后走 $s$ 轴**。在根边两端恰有 $F_i=\delta_{is}\log R$，所以（HS4）的右边用 $A_s$。若 $z_s=0$，两边要么都沿 $s$，要么都不沿 $s$。后一情形（HA2）在目标边两端为零。前一情形目标边起点与根边起点在同一层，至目标边末点的路径恰为至起点的路径再走该边，且 $f_0$ 在目标边两端相等。故即使曲率非零，$L_{ef}=L_{fe}=0$。现在可在（HS4）中只保留 $z_s\ne0$，分母中的权变为 $z_s^{-2}$。

## HA.2　有限格误差和主常数

用 HS.4 的同一坐标换序估计。半格平移后，每个非零 $|z_s|\ge1/2$。在半径 $\rho\ge1$ 的二进环带，按 $z_s$ 求和得到
$$
 \sum_{r\asymp \rho,\ z_s\ne0}z_s^{-2}\le C\rho^3 .
$$
因此把两行运到同一标架时，HS.4 的几何误差按平方求和最多花费
$C P_s^2\sum_{\rho\le 2R}\rho^5(1+\log_+(R/\rho))^2\le C'R^5P_s^2$。这里及以下 $\rho$ 仅取二的幂。将反向行 $v_{y,s}$ 换成 $v_{x,s}$ 的平方费用至多 $C D_s^2\sum_{\rho\le 2R}\rho\le C'R D_s^2$。这是（HA1）的后两项。

剩下的两行差分已在同一平坦标架内，用 $F_i$ 的负对称梯度替换，其误差为 $O((1+r)^{-3})$，因为两条差分都在中点取值。此误差的加权平方和有界，和主项的加权交叉项也有界。具体地，负对称梯度 $S$ 的各分量为
$$
 S_{ss}=-\partial_s f_0,\qquad
 S_{sa}=z_s\partial_{sa}f_0/2,\qquad
 S_{ab}=z_s\partial_{ab}f_0\quad(a,b\ne s).
$$
故 $|S|\le C |z_s|/(1+r)^2$，由上面的环带计数，交叉项每环带至多 $C\rho^{-2}(1+\log\rho)$。内外截断环的主项费用有界。中间区域写 $t=z_s/r$，则

$$
 \sum_{i,j} S_{ij}^2/z_s^2
 = r^{-4}\left[1+2t^2(1-t^2)+3-4(1-t^2)+4(1-t^2)^2\right]
 =r^{-4}(4-2t^2+2t^4).
 \tag{HA3}
$$

这里各求和项先当作连续函数，除去 $z_s$ 后可光滑延拓到该坐标平面。不同轴对的半格偏移只带来有界求和误差，删掉 $z_s=0$ 的三维格层也至多花费 $C\sum_{\rho}\rho^{-1}$。单位三球上 $t^2,t^4$ 均值为 $1/4,1/8$，故总角均值为 $15/4$。乘 $2\pi^2$ 和括号平方常数 8，即得（HA1）的 $60\pi^2$。这里的常数未声称最优。

取正文（477）的门或其固定正整数次幂，便有 $D_s\le CR/W_0$（沿长至多 $C R$ 的坐标路径逐步相加），$P_s\le CW_0^{-2}$。因此 $R\to\infty$ 且 $R=O(W_0^{2/3})$ 时，两项均为 $o(\sqrt{\log R})$。因 $V_s\le A_s$ 且质量有界，得到
$$
 \boxed{\qquad
 \mathcal J_s(R)\ \ge\
 \left(\frac{16}{15\pi^2}A_s-o(1)\right)\log R .
 \qquad}\tag{HA4}
$$
即使 $A_s$ 没有统一正下界，上式的加性误差仍成立，可按其各收敛子列分别看正极限与零极限。（HA4）只用集体对称的 Hessian 约束，不能把 $\mathcal J_s$ 换成所有独立最小行费用之和。

## HA.3　空间轴的偏振约束

若 $s$ 是空间轴，$I$ 外另留固定正比例缓冲 $I'\Subset(a,1)$。记
$N_\perp=E\sum_{t_e\in I',\,e\not\parallel s}|h_e|^2$。则
$$
 \mathcal J_s(R)\le C\beta\left[\sqrt{N_\perp/N}+(R/m)^2\right]
 \tag{HA5}
$$
需 $N/M_m$ 有界。取光滑时间帽 $\eta$ 在 $I$ 上为一，紧支于 $I'$。在（HF1）使用确定性二维实乘子
$R\eta(t_e)(\cos(k p_e^s),\sin(k p_e^s))$，逐分量相加。频率 $k$ 为 $2\pi/N_s$ 的整数倍，取在 $[1/(2R),1/R]$ 内，$N_s\ge16R$ 保证可以选到。内区距离不超过 $R$ 时，乘子差平方支配 $c z_s^2$。对共面边，时间帽变化费用统一为 $C(R/m)^2$。若两边都沿 $s$，则空间相位相同，此外无费用。其余共面配对至少一端横向，按有界邻接度和 Cauchy 不等式，费用至多 $C\sqrt{N_\perp N}$，得（HA5）。

因此若 $A_s$ 有固定正下界，且 $\beta(R/m)^2=o(\log R)$，则
$N_\perp/N\ge c(\log R/\beta)^2$。此项排除横向输出极小的一类单轴响应，未排除仍带其他轴分量的响应。若 $m/(\sqrt\beta\log\beta)\to\infty$，可取 $R=\min(\lfloor W_0^{3/5}\rfloor,\lfloor\log\beta\rfloor)$。
