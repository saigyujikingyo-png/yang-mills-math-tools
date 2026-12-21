# 附录 HS　对称 Hessian 的集体 Ward 估计

在四轴无限的局部极限中，固定窗口内的协变平行响应迫使各向同性二阶距离加权的构型导数费用至少按对数增长。以下给出双计约定、有限格不等式、极限下界和一个只满足线性 Ward 条件的锐性对照。最后的对照不满足全部指定源条件。

## HS.1　范围和主张

沿（436）的带根极限，设 $M_m=m^2D_m/\beta$，$E\sum_e|h_e|^2/M_m$ 有界。所有空间周期趋于无穷，时间端片远离所用内区。取固定闭内区 $I\Subset(a,1)$，固定光滑实函数 $\chi$ 支撑于 $I$ 内部，设（436）的截断在 $I$ 的开邻域为一。记 $t_e=j_e/m$，$E_I=\{e:t_e\in I\}$。用 $\mathcal F$ 表示全平坦背景，使用（463）证明中的全平坦支标记协变平行性。写

$$
 \mathfrak m_\chi=\int_{\mathcal F}\chi(t)^2\,d\mu .
$$

此处**所有四个边轴**都计入，包括时间轴。所以 $\mathfrak m_\chi\ge\int\chi^2\,d\nu_{\rm fs}$。沿 $i$ 轴的正向边 $e=(x,i)$ 的中点记为 $p_e=x+\widehat i/2$，其中 $\widehat i$ 为坐标单位向量。取欧氏最短周期距离 $r_{ef}=|p_e-p_f|$，时间用原始层坐标，不折回另一臂。令 $H'_{ef}=\nabla_f h_e$，系数均在 $\dot U_e=h_e U_e$ 的标架中。因为 $h$ 是梯度，$H'_{ef}=(H'_{fe})^\top$。按**有序**边对定义

$$
 \mathcal E_m(R)=\frac1{M_m}E
 \sum_{\substack{e,f\in E_I\\r_{ef}\le R}}(1+r_{ef}^2)\|H'_{ef}\|_{\rm HS}^2 .
$$

若 $\|\chi\|_\infty\le1$，则

$$
 \boxed{\quad\liminf_{R\to\infty}\frac{\liminf_m\mathcal E_m(R)}{\log R}
 \ \ge\ \frac8{\pi^2}\mathfrak m_\chi .\quad}
 \tag{HS1}
$$

$\log$ 为自然对数。这里 $m$ 沿选定子列，先固定 $R$ 再取格子极限。没有以仅含时间差的权替代四维距离平方。没有将右边乘以 $\beta$。

## HS.2　有限格的对偶场

令 $C(v)u=[u,v]$，故 $C(v)^\top=-C(v)$，$\langle C(v),C(w)\rangle_{\rm HS}=8v\cdot w$。对 $R>16$ 取实对称张量 $F_{i\ell}(z)$，在 $r=|z|\le1$ 为 $\delta_{i\ell}\log R$，在 $2\le r\le R/2$ 为

$$
 F_{i\ell}(z)=\delta_{i\ell}\log(R/r)+b\,n_i n_\ell,
 \qquad n=z/r,\qquad b=1/3 .
 \tag{HS2}
$$

在 $r\ge3R/4$ 置零。两端用光滑径向截断拼接，内环截断的是相对 $\delta_{i\ell}\log R$ 的差。故一、二阶导数分别至多 $C/(1+r)$ 和 $C/(1+r)^2$。

对根 $e=(x,i)$ 定义从颜色空间到顶点颜色场的线性映射

$$
 (\Xi_{e\ell}u)(z)=F_{i\ell}(z-p_e)\,\mathscr U_{z\leftarrow x}u .
$$

$\mathscr U$ 是从 $x$ 到 $z$ 沿某固定坐标顺序最短路径的伴随运输，尤其沿正向边取 $\operatorname{Ad}_{U_e}^{-1}$。支撑远离端片，无需选长程规范。由端点取值 $(M_A\Xi_{e\ell})_e=\delta_{i\ell}\log R\,I_3$。取 $0\le q_e\le1$ 为局部链路截断，$a_e=\chi(t_e)^2 q_e$。构造矩阵

$$
 L_{ef}=a_e\sum_{\ell=1}^4 C(h_{x,\ell})(D_A\Xi_{e\ell})_f^\top,\qquad
 Z_{ef}=\tfrac12(L_{ef}+L_{fe}^\top).
 \tag{HS3}
$$

仅在 $a_e\ne0$ 的行需要定义 $\Xi$。对任意固定 $R$，充分大格子上非零 $Z$ 只在（HS1）求和范围内。由（HF9）后的 Ward 恒等式，

$$
 \sum_{e,f}\langle H'_{ef},Z_{ef}\rangle_{\rm HS}
 =\sum_{e,f}\langle H'_{ef},L_{ef}\rangle_{\rm HS}
 =8\log R\sum_e a_e|h_e|^2 .
$$

第一步必须用全 Hessian 转置对称性，第二步逐颜色列代入 Ward，再用括号范数。测试在每个构型取值，不对 $q_e,\Xi$ 或 $h_{x,\ell}$ 另作微分。Cauchy 不等式给出可直接在有限格复算的式子

$$
 \mathcal E_m(R)
 \cdot \frac1{M_m}E\sum_{e,f}\frac{\|Z_{ef}\|_{\rm HS}^2}{1+r_{ef}^2}
 \ \ge\
 \left(\frac{8\log R}{M_m}E\sum_e a_e|h_e|^2\right)^2 .
 \tag{HS4}
$$

## HS.3　分母和角积分

固定 $R$，让 $q_e$ 取 $[1-l\max_{p\subset B_l(x)}|1-P_p|]_+$，$l$ 为正整数。先取格子极限，再令 $l\to\infty$，使所有相隔有界距离的门都趋于 $\mathbf1_{\mathcal F}$。（HS4）右边括号趋于 $8\log R\,\mathfrak m_\chi$。

左边第二因子展开为固定个数的局部双线性项，每项形如 $\langle h_g,A(U)h_{g'}\rangle$。按 $g$ 换根后为 $\langle Y_g,A(U)Y_{g'}\rangle$，增长仅一次，固定偏移二阶矩有界。零槽时对应原项为零。因而可以取同样的两个极限。以下在平坦构型中统一平移颜色到一个点，以下标 $v_i$ 记各轴协变常值，所有 $v_i$ 的乘积都按上述双线性规则积分。特别地，对角项 $\sum_i|v_i|^2$ 在权 $\chi^4$ 下恰给 $\mathfrak m_{\chi^2}:=\int_{\mathcal F}\chi^4\,d\mu$，不用在每个根上直接求所有邻居平方。

设 $F_i(v,z)=\sum_\ell F_{i\ell}(z)v_\ell$，$z=p_f-p_e$，$f=(y,j)$。在平坦标架中，$L_{ef}$ 由 $F_i$ 沿 $j$ 的负中心差分再作用 $C$ 给出。$L_{fe}^\top$ 的位移反号与 $C^\top=-C$ 抵消。略去共同的 $\chi^2$ 后，在 $3\le r\le R/2-1$，

$$
 \begin{aligned}
 Z_{ef}&=C\!\left(\frac{T_{ij}(n,v)}r\right)+O(|v|/r^2),\\
 T_{ij}(n,v)&=\tfrac{1-b}{2}(n_i v_j+n_jv_i)-b\delta_{ij}p+2b n_i n_jp,
 \qquad p=\sum_\ell n_\ell v_\ell .
 \end{aligned}
 \tag{HS5}
$$

这里 $|v|^2=\sum_i|v_i|^2$。$T/r$ 是 $F_i$ 的负对称梯度。取径向为首轴，分别计径向对角、三个横向对角和两份混合分量，得

$$
 \sum_{i,j}|T_{ij}|^2
 =(1+3b^2)|p|^2+\tfrac12(1-b)^2(|v|^2-|p|^2).
$$

球面均值 $\fint|p|^2=|v|^2/4$。右侧均值系数 $(1+3b^2)/4+3(1-b)^2/8$ 在 $b=1/3$ 取最小值 $1/2$。对每一对轴各自平移了半格的 $z$ 求和，$r^{-4}$ 乘光滑角函数的求和与积分之差一致有界，因为各单位胞误差 $O(r^{-5})$ 可和。内区有限项的差分为 $O(1)$，外截断环也只贡献 $O(1)$。结合 $|S^3|=2\pi^2$ 和 $C$ 的范数，（HS4）的第二因子在两个极限下至多

$$
 (8\pi^2\log R+O(1))\mathfrak m_{\chi^2}.
$$

这一步的 $O(1)$ 可按二次型各系数先求和，再用各轴换根的 Cauchy 不等式控制。因 $\mathfrak m_{\chi^2}\le\mathfrak m_\chi$，即得（HS1）。若没有使用 Hessian 对称性，只用 $b=0$ 的原始行测试 $L$，角均值系数是 1，同样推导只给 $4/\pi^2$。

## HS.4　允许增长窗口的有限误差

（HS4）直接允许随格子改变的门和半径，不取极限。设 $R>16$ 小于最短空间周期的 $1/16$，支撑距 $E_I$ 外至少 $4R+4$ 步。用同一点的公共门 $a_x\in[0,1]$ 代替 $a_e$，令
$$
 v_{x,i}=a_x h_{x,i},\qquad
 A=\frac{E\sum_{x,i}a_x|h_{x,i}|^2}{M_m},\qquad
 V=\frac{E\sum_{x,i}|v_{x,i}|^2}{M_m}\le A.
$$
把 $v$ 在未定义处延零。记
$$
 \begin{aligned}
 \epsilon_x&=\max_{p\subset B_{4R}(x)}|1-P_p|,\qquad
 P^2=M_m^{-1}E\sum_{x,i}\epsilon_x^2 |v_{x,i}|^2,\\
 D^2&=\sup_{|z|\le R+2}M_m^{-1} E\sum_{x,i}
 |v_{x+z,i}-\mathscr U_{x+z\leftarrow x}v_{x,i}|^2 .
 \end{aligned}
$$
和式按所有可能触及支撑的点计算。于是

$$
 8 A\log R\ \le\ \sqrt{\mathcal E_m(R)}
 \left[\sqrt{(8\pi^2\log R+C)V}
       +C\sqrt{\log R}\,D+CR^2 P\right].
 \tag{HS6}
$$

**证明。** 每对输出 $e=(x,i),f=(y,j)$，先把 $f$ 的颜色经固定坐标路径运回 $x$。在 $L_{ef}$ 中，从 $x$ 运到 $y$ 再走一条边与直接从 $x$ 运到 $y+\widehat j$ 仅需交换 $C(1+r)$ 次相邻异轴步，$r=r_{ef}$。每次交换付至多 $C\epsilon_x$，由双不变性可累加。故以平坦负中心差分替换 $L_{ef}$ 的误差至多
$$
 C|v_x|\epsilon_x(1+r)\big(1+\log_+(R/(1+r))\big).
$$
反向行有同样估计，根换成 $y$。两条反向坐标路径与严格逆路之差另付 $C(1+r)^2\epsilon_y$，但它乘的是已取差分的 $C|v_y|/(1+r)$。所有比路径都在相应盒内。求加权平方和再开根即得 $CR^2P$，这里用到四维球壳计数和 $\sum_{r\le R}(1+r)^3(1+\log_+(R/(1+r)))^2\le CR^4$。把平坦反向差分中的 $v_y$ 运回并换成 $v_x$，再用每条差分系数至多 $C/(1+r)$，付 $C\sqrt{\log R}\,D$。剩下的平坦对称式逐 $x$ 用 HS.3 的角积分，得到（HS6）。

若只知 $P$，不用对称化，取 $b=0$ 和 $L_{ef}$。不更换 $v_y$ 即有
$$
 8 A\log R\ \le\ \sqrt{\mathcal E_m(R)}
 \left[\sqrt{(16\pi^2\log R+C)V}+C R^2P\right].
 \tag{HS7}
$$
因此 $A$ 下界正且有界、$R^2P=o(\sqrt{\log R})$ 时，已有 $\mathcal E_m(R)\ge(4/\pi^2-o(1)) A\log R$。若另有 $D=o(1)$，常数提高到 $8/\pi^2$。这些是定量条件，不由逐个固定窗口平坦单独推出。

## HS.5　线性对称 Ward 问题的锐性对照

只在平坦无限格上考虑常标记 $h_i$。要求张量核 $B_{ef}$ 满足紧支规范方向的线性约束
$$
 B_{ef}=B_{fe}^\top,\qquad
 \sum_f B_{ef}(D_0\xi)_f=C(h_i)(M_0\xi)_e .
$$
以下给出这两条约束的显式解。它不构造有限温度下的真实 $df$，亦未施加指定源的椭圆方程。令 $k\in[-\pi,\pi]^4$，$p_j=2\sin(k_j/2)$，$m_j=\cos(k_j/2)$，$Q_i=m_i C(h_i)$，$S=\sum_i p_i Q_i$，$d=|p|^2$。写
$$
 \begin{aligned}
 B_{ef}&=\int e^{{\rm i} k\cdot(p_f-p_e)}\widehat B_{ij}(k)\frac{d^4k}{(2\pi)^4},\\
 \widehat B_{ij}&=-{\rm i}\left[
 \frac{Q_i p_j+Q_j p_i}{d}
 -\frac{p_i p_j S}{d^2}
 -\frac13\left(\delta_{ij}-\frac{p_i p_j}{d}\right)\frac S d\right].
 \end{aligned}
 \tag{HS8}
$$
注意带边下标的 $p_e,p_f$ 仍为边中点。被积函数局部可积，半格相位恰消去符号换周期时的正负号。核为实对称块矩阵，因为乘子关于 $k$ 为奇、关于 $i,j$ 为对称、关于颜色为反对称。将（HS8）乘 $\mathrm i p_j$ 再求和，得 $Q_i$，正是两端平均的 Ward 约束。最后一项在散度下为零，但调整了加权费用的首项。

为计算远场，只需在 $k=0$ 保留齐次 $-1$ 次项，即将 $p_j,m_j$ 换成 $k_j,1$。余项以光滑截断局限在原点附近，各阶导数为 $O(|k|^{1-|\alpha|})$。用二进环带分割，每个半径 $\lambda$ 的环带经分部的界为 $C_N\lambda^5(1+r\lambda)^{-N}$，故余项为 $O(r^{-5})$。远离原点的光滑部分可任意次分部，周期边界项由相位抵消。对主项去掉频率截断也只产生远处快速衰减的误差，高频环带此时用 $C_N\lambda^3(1+r\lambda)^{-N}$ 即可。

在四维，$(-\Delta)^{-1}$ 和 $(-\Delta)^{-2}$ 的基本解分别是 $1/(4\pi^2 r^2)$ 及 $-\log r/(8\pi^2)$，由球面法向通量和再施一次负 Laplace 可验。仅需其一阶和三阶导数，齐次乘子在零点均局部可积。逐项微分得
$$
 B_{ef}=\frac1{\pi^2r^3}C(T_{ij}(n,h))+O(|h|r^{-5}),\qquad
 n=(p_f-p_e)/r ,
$$
其中 $T$ 恰为（HS5）在 $b=1/3$ 时的张量。因此每格点计四个输出轴，按有序输入求和，有
$$
 \sum_i\sum_{f:\,r_{ef}\le R}(1+r_{ef}^2)\|B_{ef}\|_{\rm HS}^2
 =\frac8{\pi^2}\log R\sum_i|h_i|^2+O(|h|^2),\qquad e=(x,i).
 \tag{HS9}
$$
这说明纯线性对称 Ward 要求在平坦模型上只迫使这一量级。对真实非平坦场，若要把该对数增长升级到超过 $O(\beta)$ 的构型导数预算，仍需额外的动力学输入。
