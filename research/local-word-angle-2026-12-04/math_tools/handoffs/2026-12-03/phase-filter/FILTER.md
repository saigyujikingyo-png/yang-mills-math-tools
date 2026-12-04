# 一张普通热圆上的单向谱窗

## 源、热权与截止

保持 [上游四词估计](../phase-rank/TREE.md) 的同一物理周期 $P$、裸作用和空间盒。$T^s=\exp(-sH)$，$Z=\operatorname{Tr}T^P$，$\gamma=T^P/Z$，$G=\sqrt\gamma$，$p_i=e^{-PE_i}/Z>0$。只在正支撑上计算。对宽 $w$ 的反射自伴词 $A_X$ 和与场无关的位置抽样权 $\pi_X$，取 $w<\tau<P/2$，写

$$
 F_X(\tau)=\sqrt{\pi_X/Z}\,T^{(\tau-w)/2} A_X T^{(P-\tau-w)/2},
 \qquad F=[F_X]_X,\qquad \Gamma=\bigoplus_X\gamma .
$$

方向是列 i 进入，行 l 出去，$\omega=E_l-E_i$。$C=\|F\|_2^2$，$K=\|F\Gamma^{-1/4}\|_4^4$。下标为 Schatten 指数。K 正是同一抽样的四词量，不能改成固定一个未抽样位置。正压缩 J 与 H 及空间平移对易，记 $\widetilde J=\oplus_X J$。在选择器的共同基中令 $\nu_{\tau,J}$ 对能差 $\omega$ 赋质量 $\sum_X J_{ii}|F_{li,X}|^2$，无需选简并块内的特别基，亦不除以保留率。

对非增函数 $0\le\phi\le1$，$\phi(\omega)\ge\kappa>0$ 于 $\omega\le E$，取
$B_{li,X}=\phi(\omega)F_{li,X}$。则

$$
 \kappa^2\nu_{\tau,J}((-\infty,E])\le\|B\sqrt{\widetilde J}\|_2^2,
 \qquad K_B=\|B\Gamma^{-1/4}\|_4^4\le4K.                         \tag{1}
$$

**后一个常数的来历。** 这是经典三角投影界在重复能量列的应用，见[来源](SOURCES.md)。先令 $V=F\Gamma^{-1/4}$，用指示 $\omega\le u$ 截出 W。按能量升序，第 k 行留下的列包含于前面每一行留下的列，重复标签和端点等号照留。因此 $l\le k$ 时 $(WW^*)_{lk}=(VW^*)_{lk}$。另一半由共轭给出。
$$
 \|W\|_4^4\le 2\|VW^*\|_2^2\le2\|V\|_4^2\|W\|_4^2.
$$
严格阈值同理。对任意这样的 $\phi$ 按其水平集积分，再用 Schatten 三角不等式。有限截断之间的差也满足同一界，故可取极限。矩阵逐项减小并不保证四次费用下降，见 [tests.py](tests.py)。

## 在输出而非全部热谱上计数

采用 [rank-arms 的连续尺度](../rank-arms/OUTPUT.md)，把左侧依赖 $Q=e^{PE}$ 的截止改为上面的能差窗。定义
$$
 H_s=[B_X G(G^2+sI)^{-1}]_X,\quad
 \Psi_\theta(B)=\int_0^\infty\operatorname{Tr} f_\theta(H_s^*H_s)\,ds,
 \quad f_\theta(x)=\min(x,\theta),\quad\theta>0.
$$
则
$$
 0\le \|B\|_2^2-\Psi_\theta(B)\le\frac{K_B}{12\theta}\le\frac{K}{3\theta},
 \qquad
 |\sqrt{\Psi_\theta(B)}-\sqrt{\Psi_\theta(D)}|\le\|B-D\|_2 .      \tag{2}
$$

事实上 $\int\|H_s\|_2^2 ds=\|B\|_2^2$。令 $b_{iX}=B_X|i\rangle/\sqrt{p_i}$。展开四次方，每个交项为 $|\langle b_{iX},b_{lY}\rangle|^2$ 乘两项 $[p/(p+s)]^2$ 的积分，由 Cauchy 至多支付 $\sqrt{p_i p_l}/3$。故 $\int\|H_s\|_4^4 ds\le K_B/3$。用 $(x-\theta)_+\le x^2/(4\theta)$ 即可。逐 s 用奇异值截断，费用等于 $\inf_R\{\theta\,\operatorname{rank}R+\|H_s-R\|_2^2\}$。每个候选平方根都是 1-Lipschitz，再在 s 上用二范数。若有独立试核，选秩 $r_s$、残差平方 $e_s$，也有 $\|B\|_2^2\le\int e_s ds+\sqrt{(4K/3)\int r_s ds}$。

## 用带符号的有限时间平移读取

取整数 $1\le l\le n$，物理步 h 取相容格时，$P-2\tau>2nh$。在整个半圆内保留全部插入。令
$$
 W_{nl}(z)=\sum_{k=l}^n {n\choose k}z^k(1-z)^{n-k},
 \quad \phi(\omega)=W_{nl}(\min(1,e^{-h\omega})),
 \quad \kappa=W_{nl}(e^{-hE}).
$$
正半轴上随能量非增，负半轴取 1。若 $e^{-hE'}<l/n<e^{-hE}$ 留固定距离，$E'>E>0$，则 $\kappa\to1$ 且 $\omega\ge E'$ 上的权指数小于 1 并趋零。这由二项分布尾界得到。多项式来自项目并行的 rank-residual 路线。本处允许任意奇偶差，负能差只在估计内截平。可直接读取的原核为
$$
 B_{\rm raw}=\sum_{r=l}^n(-1)^{r-l}{n\choose r}{r-1\choose l-1} F(\tau+2rh).
$$
展开二项式并用交替部分和恒等式即得，系数绝对值之和至多 $3^n$。若舍入 h，先用实际格步重算。令 $d=n-l+1$，$a=(P-2\tau)/h-2n>0$，$c_{nl}=\sum_{k=0}^{l-1}{n\choose k}$。有

$$
 \boxed{\ \|B_{\rm raw}-B\|_2\le\delta\sqrt C,\qquad
 \delta=c_{nl}\left(\frac{a}{a+2d}\right)^{a/2}
                   \left(\frac{2d}{a+2d}\right)^d .\ }              \tag{3}
$$

只需处理负差。正能差 $\omega>0$ 令 $x=e^{-h\omega}$。原自伴性给逆向平方恰为正向平方乘 $e^{-(P-2\tau)\omega}$。又
$|1-W_{nl}(1/x)|\le c_{nl}x^{-n}(1-x)^d$，这是补尾取绝对值。最大化 $x^{a/2}(1-x)^d$ 即得 (3)。**逆向用全圆未筛选的 C**。J 可以不对称，右乘其平方根只会降低误差。零能差精确保留。若 $h,\tau$ 固定、$n\asymp\log P$、$l/n$ 留在 $(0,1)$ 的紧子集，则 $\log\delta\le-c(\log P)^2$ 对充分大的 P 和某个 $c>0$ 成立。此时 $3^n$ 只是多项式，但要对实际交乘收取符号抵消的统计代价。

## 原格可用的试核上端

取末片 y 上的乘法试词 $U_X=M_{u_X}$，已含标签权平方根，$D_X=U_X G$。用同圆对径片 $y,x$ 的联合律 $|G(y,x)|^2dy\,dx$。固定两片后两个真实半圆条件独立，将两臂同向对齐，记 $O^{\pm}_{X,n}$ 为各臂对应上述系数的整个插入和。则
$$
 R=\|B_{\rm raw}-D\|_2^2
  =\mathbb E\sum_X \overline{(O^-_{X,n}-u_X(y))}(O^+_{X,n}-u_X(y)).
$$
这保留每个时间和空间交叉项。若使用规范投影，试词取规范不变，端片按同一 Haar 参考律。条件均值乘 G 给每个插入核。两臂不可共享同一内噪声。

**无需端片全表的版本。** 令 $M_{XY}=\mathbb E_\rho\overline{u_X}u_Y$，其中 $\rho$ 是单片真实边缘。定义 $g_\theta(x)=x$ 于 $0\le x\le\theta$，其余 $g_\theta(x)=2\sqrt{\theta x}-\theta$。则
$$
 \boxed{\quad
 \kappa^2\nu_{\tau,1}((-\infty,E])
 \le\left(\sqrt{\operatorname{Tr}g_\theta(M)}+\sqrt R+\delta\sqrt C\right)^2
             +\frac{K}{3\theta}.\quad}                              \tag{4}
$$
证明时令 $M_i$ 为向量族 $U_X|i\rangle$ 的 Gram，$\sum_i p_i M_i=M$。把 $H_s(D)$ 的列按 i 分块，逐块挑选最佳秩，拼接时总秩至多为和，残差平方恰相加。因此
$\Psi_\theta(D)\le\sum_i p_i\operatorname{Tr}g_\theta(M_i)$，其中
$g_\theta(x)=\int_0^\infty\min(\theta,x/(1+v)^2)dv$。标量凹性在 M 的本征基上逐向用 Jensen 即得所需迹上界。代入 (1)–(3)。有限表只需保留前 r 个方向的迹 m 与余量 e，即 $\operatorname{Tr}g_\theta(M)\le r g_\theta(m/r)+e$，由任意 r 维投影分块的对角 Jensen 亦成立。r 为零时只付 e。**必须给出真实总体 Gram 的上端。** 用同一噪声表选特征向量又直接取样本特征值会产生选择误差。

**保留端片表的版本。** 若另有自伴 $\widehat G$，$\|\widehat G-G\|_2\le e_G$，试词在表格单元内常值，$A^2=\|\sum_X|u_X|^2\|_\infty$，将 (4) 中第一个根号替为
$$
 \left[\int_0^\infty\sum_i\min\{\theta,\sigma_i([U_X\widehat G^2(\widehat G^2+sI)^{-1}]_X)^2\}ds\right]^{1/2}
 +\frac{2}{\sqrt3}A e_G .                                          \tag{5}
$$
事实上 $d_s(t)=t^2/(t^2+s)$ 满足 $\int|\partial_t d_s(t)|^2ds\le4/3$。沿实线积分后在 G 与 $\widehat G$ 两套本征基中展开 HS 距离即可。只要求自伴，不能把表的负本征值当作真实热权。截去 $(0,u),(v,\infty)$ 另付 $A^2\sum_i[u p'_i/(u+p'_i)+(p'_i)^2/(v+p'_i)]$ 到根号内，$p'_i$ 是表的本征值平方。中段的输出 Gram 是非增的正算子，可左矩形求上和。原[直方图合同](../rank-arms/CELLS.md)仍适用。

(4)、(5) 都没有 $e^{PE/2}$ 的显式误差因子。后者仍可能需要极细的分箱，前者仍可能要极大的标签 Gram。也可以令试词全零，这时只剩原窗口本身的平方估计，不能据此推断动力学上端。选择部分热权另见 [SELECTOR](SELECTOR.md)。
