# 两个 SO(3) 标量的有理界

取 [MOMENTS](../small-numeric72/MOMENTS.md) 的坐标 \(Y\in\mathbb R^{3\times 3}\)，
\(s=r^2=\operatorname{tr}(Y^*Y),\ q=e_2(Y^*Y),\ d=\det(Y^*Y),\ Q_{\rm c}=q/2,\ h=-\Delta/2+Q_{\rm c}\)。
在本页 \(Y\) 是单位叉积的原坐标，不是乘 \(\sqrt{7/2}\) 后的积分坐标。分别取 \(h\) 的基态或首个张量态 \(u\)，归一，能级为 \(e\)，同自旋的其余谱至少为 \(B=6.38\) 或 \(6.4\)。张量情形同时旋转色单态与张量值，以 [MOMENTS §1](../small-numeric72/MOMENTS.md) 的各分量直和作计算。令
\[
 m=\langle u,r^2u\rangle,\qquad
 F=|\nabla Q_{\rm c}|^2=s q+3d,\qquad
 b=\langle u,F u\rangle,\qquad
 p=\langle (r^2-m)u,(h-e)^\dagger (r^2-m)u\rangle .                \tag{9}
\]
逆在本自旋空间的正交补上，\(r^2\) 在目标簇内压缩为 \(mI\)。\(0\le F\le (8/3)s Q_{\rm c}\)，因 \(9d\le s q\)，后者对三非负特征值由算术几何平均得到。

## 1　从真波残差传回加权矩

取 [RADIUS](../spatial-shape72/RADIUS.md) 的主波 \(w\)，归一并选真波 \(u=Pw/\|Pw\|\)。写 \(\mu=\langle w,hw\rangle,\ \sigma=\|(h-\mu)w\|,\ v=(1-P)w,\ \bar m=\langle w,r^2w\rangle,\ \epsilon_e=\sigma^2/(B-\mu)\)。已知
\[
 0\le\mu-e\le\epsilon_e,\quad
 \|v\|\le a,\quad\|r v\|\le X_*,\quad
   \|Pw\|\ge1-a^2 .
\]
沿用 [RADIUS (17)–(19)](../spatial-shape72/RADIUS.md) 的 \(a,X_*,m_-,m_+\)。对 \(d_0=u-w\)，
\[
 \begin{split}
 \|d_0\|&\le D=a+a^2,\qquad \|r d_0\|\le D_1=X_*+a^2\sqrt{m_+},\\
 \|r h d_0\|&\le E_*=\mu D_1+\|r(h-\mu)w\|+\epsilon_e\sqrt{m_+},\\
 \|r^2 d_0\|&\le D_2=\tfrac12(E_*+\sqrt{E_*^2+\tfrac92 D D_1}).
 \end{split}                                                       \tag{10}
\]
末行把 \(h\ge r\) 用于 \(r^{3/2}d_0\)，用带权分部积分得到
\(\|r^2 d_0\|^2\le\|r^2d_0\|\,\|r h d_0\|+9\|r d_0\|\|d_0\|/8\)。以上所有向量有快速衰减。对权 \(r\) 再用同一恒等式，
\[
 0\le\langle d_0,Fd_0\rangle\le
 \tfrac83\big(D_1E_*+\tfrac92D^2\big).
\]
事实上用 \(r\) 的梯度模长为 1 可把 \(9/2\) 换成 \(1/2\)，脚本保留较大的数。若 \(b_w=\langle w,Fw\rangle\)，则
\[
 b-b_w=
   2\operatorname{Re}\langle d_0,(F-b_w)w\rangle+
       \langle d_0,F d_0\rangle-b_w\|d_0\|^2.                       \tag{11}
\]
第一项用 \(2D\|(F-b_w)w\|\) 取绝对值上端。

## 2　慢回返的双侧估计

使用 [RADIUS §2](../spatial-shape72/RADIUS.md) 的同一辅助波 \(T\)，它可含同簇分量。令
\[
 z=(r^2-m)u,\qquad
 A_w=2\operatorname{Re}\langle (r^2-\bar m)w,T\rangle
                          -\langle T,(h-\mu)T\rangle .
\]
取 \(\epsilon_m=\max(|m_\pm-\bar m|)\)，
\[
 \begin{split}
   \xi&=D\|(r^2-\bar m)T\|+\epsilon_m\|T\|,\\
   \eta&=\|(r^2-\bar m)w-(h-\mu)T\|+
              D_2+\bar m D+\epsilon_m+\epsilon_e\|T\|.
 \end{split}
\]
则
\[
    A_w-2\xi-\epsilon_e\|T\|^2\ \le\ p\
           \le A_w+2\xi+\eta^2/(B-\mu).                             \tag{12}
\]
证明为 \(p=2\operatorname{Re}\langle z,T\rangle-\langle T,(h-e)T\rangle+
\langle z-(h-e)T,(h-e)^\dagger(z-(h-e)T)\rangle\)。
最后一项的向量与整个目标簇正交，范数至多 \(\eta\)，正逆的上端 \(1/(B-\mu)\) 对两个自旋分别成立。对末两项以外的配对用 \(\xi\) 控误差。这里 \(h-e\) 限到给定自旋后为非负，不能不加说明地在全空间对激发态用该近似下界。

## 3　数值

[response.py](response.py) 只读取前一轮两份整数波和有理内积，按 (9)–(12) 向外计算。

| 主态 | \(b\) 的开区间 | \(p\) 的开区间 |
|---|---|---|
| 基态 | \((15.09835,15.09866)\) | \((1.3123020,1.3123435)\) |
| 张量态 | \((30.03834,30.06269)\) | \((2.9981893,3.0029118)\) |
| 张量减基态 | \((14.93968,14.96434)\) | \((1.6858458,1.6906098)\) |

差的界取未舍入输入。特别地，\(-4\mathscr D(1,1)^2(p_T-p_0)\) 在
\((-0.1532184,-0.1527866)\)，\(\mathscr D\) 用 [第 72 轮的立方区间](../small-shape72/CERTIFICATE.md)。
