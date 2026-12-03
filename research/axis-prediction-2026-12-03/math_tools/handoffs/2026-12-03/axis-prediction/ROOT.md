# 两张独立远片的预测残差与归一费

本节给[单侧变分式](PREDICTION.md)以外的第二条路线。它沿用第 265 阶段的两份独立 $X,X'\sim\rho$。在整个第二片 $y$ 上记
\[
 R=h_{X'}(y)/h_X(y),\quad
 A(y)=p_X(y)R,\qquad A'(y)=p_{X'}(y)/R,\quad
 Z=\int A,\ Z'=\int A'.
\]
同一普通圆的两个方向相乘时 $R$ 消去。由 $E_{X'}h_{X'}(y)=1$，有 $E Z=E Z'=1-D$，从而
\[
 L_{\rm aff}-D=\tfrac12 E\int(\sqrt A-\sqrt{A'})^2
 = R_0+\sum_i E\int\sqrt{A_{<i} A'_{<i}}\,\ell_i\,d\eta,\quad
 R_0=\tfrac12 E(\sqrt Z-\sqrt{Z'})^2.                              \tag{7}
\]
这里 $\ell_i$ 是两种**改权后**的下一块条件 Hellinger 平方，$A_{<i},A'_{<i}$ 是未归一的前缀质量。用算术平均得第二项至多
\[
 C_{\rm pair}=E_{(X,Y)\sim J,X'\sim\rho} R(Y)\sum_i\ell_i(X,X',Y_{<i}) .
\]
两臂都要按整个 $R,1/R$ 改权并积分未读场，不能移用旧前缀的数值。两片独立抽到 $Y,Y'$ 时有直接上界
$R_0\le \tfrac12 E(\sqrt{R(Y)}-\sqrt{1/R(Y')})^2$。下文用同一预算中尚未花费的 $\delta(q-D)$ 减少这项费用。

## 1　逐轨道支付

记 $P$ 为 $Y$ 轨道的均匀平均，取任意固定 $c_0>0$。在一条轨道上写 $h=h_X,g=h_{X'}$，$Ph=Pg=1$，$a=\sqrt{p_X}$，令
\[
 b=Pa,\quad B_0=P a^2,\quad A_0=P(a^2g/h),\quad
 e=(a-bh)/\sqrt h,\quad V=P e^2=P(a^2/h)-b^2.
\]
积分最后一项得到 $q-D$。由 $(u-v)^2\le2(u-s)^2+2(v-s)^2$ 及反三角，
\[
 R_0\le 2E(\sqrt Z-\sqrt{c_0})^2
 \le 2E\int(\sqrt{A_0}-\sqrt{c_0 B_0})^2\,dy .
\]
若在轨道上一致有
\[
 2(\sqrt{A_0}-\sqrt{c_0 B_0})^2-\delta V\le\kappa B_0,            \tag{8}
\]
则直接在 $(X,Y)\sim J,X'\sim\rho$ 上计 $\kappa$。做不出小上端的轨道用 Jensen 退回 $2(\sqrt{g(Y)/h(Y)}-\sqrt{c_0})^2$，仍保持上界。退回与否必须在整轨道上决定。所得费用记 $F_\delta$。有
\[
 R_0-\delta(q-D)\le E F_\delta,\qquad
 r-\delta q\le C_{\rm pair}+E[F_\delta+(1-\delta)d_G] .             \tag{9}
\]
这里 $d_G=1-1/h_X(Y)$。$\delta=1$ 可直接隔离 $r-q$。若还需三重层和更高重数层，按[式 (6)](MULTIPLICITY.md)再减 $E S_\delta$，此时 $\delta$ 可用范围缩小。

## 2　解析上端

令 $\nu=P(hg)/P(h^2)$，$m=\min(g/h)$，$d=\sqrt m+\sqrt{c_0}$，
\[
 K=\max(1,\sqrt{\nu/c_0})\|\sqrt g-\sqrt{\nu h}\|_\infty
       +\sqrt{P[h(g-\nu h)^2]}/d,\qquad u=|\nu-c_0|/d.
\]
由 $P[h(g-\nu h)]=0$，
\[
 A_0-\nu B_0=P[(g-\nu h)e(a/\sqrt h+b\sqrt h)] .
\]
第一部分用 Cauchy、$(g-\nu h)=(\sqrt g-\sqrt{\nu h})(\sqrt g+\sqrt{\nu h})$ 以及三角不等式，上控为
$\sqrt V\|\sqrt g-\sqrt{\nu h}\|_\infty(\sqrt{A_0}+\sqrt{\nu B_0})$。
其余用 $|b|\le\sqrt{B_0}$。除以 $\sqrt{A_0}+\sqrt{c_0 B_0}\ge d\sqrt{B_0}$，得绝对差至多 $u\sqrt{B_0}+K\sqrt V$。故当 $2K^2<\delta$ 时，(8) 可取
\[
 \kappa=2u^2\delta/(\delta-2K^2) .
\]

## 3　一次标量搜索的补充

令 $v=\sqrt{c_0}$，$r_i=g_i/h_i$，$s>0$，$z_i(s)=2(1-v/s)(r_i-vs)$。左边第一项是 $P[a_i^2 z_i(s)]$ 对 $s$ 的上确界，最优点 $s_*=\sqrt{A_0/B_0}$ 位于 $[\sqrt{\min r_i},\sqrt{\max r_i}]$。给定网格点和试上端 $k$，验
\[
 d_i=k+\delta/h_i-z_i(s)>0,\qquad \delta P(1/d_i)\le1 .
\]
则 $P(d_i a_i^2)\ge\delta(Pa_i)^2$，正好得到该点的界。这是对角阵减秩一的半正定条件，对所有真实轨道振幅同时有效。均匀网格步长 $w$，最优点和最近格点的归一差恰为 $2v(s_*-s)^2/s$。故可取 $\kappa=k+v w^2/(2\sqrt{\min r_i})$。

[数值重放](response.py)先用解析上端，在其大于 $10^{-4}$ 时尝试 128 等分和 $k=10^{-5},4\cdot10^{-5},.00016,.00064$，同一轨道选择较小的合法界。若仍大于 .001 才退回直接读数。网格余项在程序中明确相加。浮点检查留出容差，不将这 32 链声明为形式化数值证书。[有理脚本](audit.py)另验 4224 个有限点。

## 4　不能删除空前缀

见[四态表](audit.json)。$c=1/2,v=0$ 的完美方向预测给每一步 $\ell_i=0$，但 $R_0=.00005746778486$。故把两个未归一质量先各自除掉会漏掉 (7) 的一项。更强的 $v=.0625$ 情形，$r-D=.0038171913868$，余下两片费用 $C_{\rm pair}=.0038169889867$，即使只求 $r$ 的上界也会失败。[单侧方案](PREDICTION.md)通过同一个参考片的 Rayleigh 商消除了这项费用，改变了两支条件分布。
