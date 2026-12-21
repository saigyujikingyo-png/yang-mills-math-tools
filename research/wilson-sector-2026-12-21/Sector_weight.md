# 附录 SW　典型端片、真实插值与中心换号的 Fisher 费用

**PROVED-DRAFT / CONDITIONAL。** 固定三个空间周期，采用 [FT1–2、FT12–13](../wilson-feedback-2026-12-21/Feedback_toron.md) 的八态分离与 [WT3、WT7–9](../wilson-ward-2026-12-21/Ward_toron.md) 的禁区和路径估计。下面两个结论方向不同。

* 不预设平坦或同端。把三段桥的端点 Fisher 矩阵乘回端点核，得到全体端片一致的指数上界。对短圆、平稳联合、同端迹及真实插值律，这排除了有温和高阶矩的速度在典型端片上产生大响应。
* 若实际插值迫使概率在八个中心标签间转移，角带上可行速度恰好必须违反上述矩条件。用原来按似然阈值定义的插值区间可得到指数**下界**。此处读数采用中心轨道标签，不能无条件认作（70）中的一般分类器。本限序的规范化热迹趋于 8，不能代替原普通 S1 无界支。

## SW.1　两种指数尺度

设 $H_j=\lambda^{-j}PT^j$，核和算子同记，$\phi>0$ 为单位首向量。$dx$ 均为积概率 Haar，$m$ 为四分圈的格步数。设
$$
 \beta\to\infty,\qquad
 m/(\sqrt\beta\log(2+\beta))\to\infty,\quad
 \log m=o(\sqrt\beta),\qquad L=\min(\sqrt\beta,m\beta^{-1/3}).
$$
用 $O_L$ 表示 $O(e^{-cL})$，用 $O_B$ 表示 $O(e^{-c\sqrt\beta})$，各处 $c>0$ 可变。固定次幂的 $\beta$ 可吸入两者。中心翻号相互置换的八个固定小开管 $U_a$ 取闭包分离、规范不变，余集记 $F$。写 $w_a=\phi\mathbf1_{U_a}$，$b=\|w_a\|_2^2=1/8+O_B$。令
$$
 \mathcal D_x H_j=\nabla_x H_j-(\nabla\log\phi)(x)H_j.
$$
对任意固定 $\rho>0$，有如下统一界，第二式同时适用于所列范围内的所有整数 $j$。
$$
 \begin{aligned}
 \|H_j\|_\infty&\le C\beta^C,\qquad
 |\nabla_xH_j|\le C\beta H_j,\qquad |\nabla\phi|\le C\beta\phi
 &&(j\ge1),\\
 \|\mathcal D_x H_j\|_\infty&=O_L &&(j\ge\rho m),\\
 H_j(x,y)&=8\sum_a w_a(x)w_a(y)+O_L
 &&(\rho m\le j\le j_{\max},\ \log j_{\max}=o(\sqrt\beta)).
 \end{aligned}\tag{SW1}
$$

第一行由首步正核的对数导数、$\lambda\ge c>0$、一步核行的 $L^2$ 多项式界及中间算子范数至多一得到。令 $\phi_\chi$ 为八个实单位首态，按 FT13 定号，$\psi_\chi=\sum_a\chi(a)w_a$。则
$$
 \|\phi_\chi-\psi_\chi\|_\infty+\|\nabla\phi_\chi-\phi_\chi\nabla\log\phi\|_\infty=O_B .
$$
第二项没有对不连续的 $\psi_\chi$ 求导。确实由本征方程先把 $\phi_\chi$ 写成 $(\lambda/\lambda_\chi)H_1\psi_\chi$ 加 $C^1$ 指数小误差。若 $x$ 在 $U_a$ 的更小同心管内，$H_1$ 及其一阶导作用于 $\psi_\chi-\chi(a)\phi$ 给 $O_B$，因支撑与该小管相距固定正距离。规范平均不改变管间分离。在全部小管之外，$\phi$ 和 $H_1|\psi_\chi|$ 都一致为 $O_B$，由 WT7 配合一步行界及跨固定距离的高斯尾即得。再用首行的导数估计和 FT2 得上述两项。余谱用 $H_1$ 从两端各平滑一步，在中间的算子范数至多 $(1-c\beta^{-1/3})^{j-2}$。故 $\mathcal D_x H_j$ 满足第二行。最后在 $j\le j_{\max}$ 时用 $(\lambda_\chi/\lambda)^j=1+O_B$，再做字符正交求和，得第三行。

对换号概率还可避开 $L$ 的损失。设 $U_a$ 只用固定半径，则
$$
 \sup_{\substack{\rho m\le j\le j_{\max}\\
   x\in F\ \text{或}\ y\in F\ \text{或}\ x,y\ \text{在不同管}}}
 H_j(x,y)=O_B.
 \tag{SW2}
$$
在 $x\in F$ 时用 WT7 的固定禁区谱点 $0<a_0<r_0$。高谱每个单位本征函数在 $F$ 上由小一号禁区和一步平滑得一致 $O_B$，本征函数数目至多 $\beta^C$。低谱部分在两端平滑后为 $O(\beta^C(a_0/\lambda)^{j-2})$。另一端同理。若两端在不同管，正核路径或经过 $F$，或有一步跨不同管。对于第 $i$ 步经过 $F$ 的积分，一侧长度至少 $j/2$，可在此端用刚证的禁区估计，另一侧行积分至多多项式。一步跨管的核上界为 $C\beta^C e^{-c\beta}$，左右行积分仍只损失多项式。零步以恒等算子解释。对 $j$ 个位置取并集得（SW2）。在后一估计中仅支付 $j_{\max} O_B$，未用 $j_{\max}O_L$。

## SW.2　先消去桥的端点分母

以 $z=(x,y)$ 为两张任意空间片，$u,w$ 为从两端各走 $m$ 步后的两片。取
$$
 K_z(du\,dw)=
 \frac{H_m(x,u) H_m(u,w) H_m(w,y)}{H_{3m}(x,y)}du\,dw,\qquad
 I_z=E_{K_z}[d_z\log K_z\otimes d_z\log K_z].
$$
这里 $I_z(v,v)=d_m$ 为指定端点速度的实际远端得分平方。对所有 $x,y$，
$$
 \boxed{\qquad
 \|I_z\|\le C\beta^2,\qquad
 H_{3m}(x,y)\|I_z\|=O_L .
 \qquad}\tag{SW3}
$$
取单位速度 $v=(v_1,v_2)$，在两臂未中心化的得分中各减去常数 $v_i\cdot\nabla\log\phi$。方差不变，所得两项绝对值均至多 $C\beta$。以这个界支付一份绝对值，另一份放回联合密度，于是
$$
 H_{3m}(x,y) I_z(v,v)
 \le C\beta\int\!\left[
    |\mathcal D_x H_m(x,u)|H_{2m}(u,y)
    + H_{2m}(x,u)|\mathcal D_y H_m(y,u)|
                  \right]du .
$$
（SW1）即给出结论。此式没有先对稀有端点相除。

写 $Z_j=\operatorname{Tr}H_j$。以下三种概率律均有 $E\|I_z\|=O_L$，
$$
 \begin{aligned}
 \pi(dx\,dy)&=H_m(x,y) H_{3m}(x,y)\,dx\,dy/Z_{4m},\\
 \pi_{\rm st}(dx\,dy)&=\phi(x)H_{3m}(x,y)\phi(y)\,dx\,dy,\\
 \pi_{\rm diag}(dx)&=H_{3m}(x,x)\,dx/Z_{3m},\qquad z=(x,x).
 \end{aligned}\tag{SW4}
$$
由 $Z_j\ge1$ 和（SW1）可直接验证。对角律检测的是两端可分别取速的 Fisher 矩阵。若用平稳律的间隔 $m$ 而非 $3m$，由（SW1）和 $\phi$ 在 $F$ 上一致 $O_B$，两种平稳联合律都距 $\frac18\sum_a\nu_a\otimes\nu_a$ 至多 $O_L$ 总变差，其中 $\nu_a=w_a^2 dx/b$。所以结论仍成立。亦可将 $\pi_{\rm diag}$ 换成 $\phi(x)^2dx$。对这些律的任一子事件都可加指标，不能再除以一个任意小的事件概率。

## SW.3　真实外端与源权

沿用《Wilson 回程的逐层方差增量、换号区间与远端 Fisher 费用》第 1 节的核约定。取整数 $r,l\ge1$，$k=r+1+l$，另假设 $\log k=o(\sqrt\beta)$。外端 $(A,B)\sim\pi$，给定外端后
$$
 q(x,y)=\frac{H_{rm}(A,x)H_m(x,y)H_{lm}(y,B)}{H_{km}(A,B)},\quad
 \Psi=\log(q/\pi),\quad
 A_s=\int\pi^{1-s}q^s,\quad
 \mu_s=\pi^{1-s}q^s/A_s,\quad g_s=\Psi-E_{\mu_s}\Psi .
$$
概率与密度按上下文区分。记 $s_*=4/7$。对任意外端、任意 $0\le s\le s_*$，由（SW3）得
$$
 A_s E_{\mu_s}\|I_z\|
 \le (E_\pi\|I_z\|)^{1-s}(E_q\|I_z\|)^s
 \le C e^{-c(1-s)L} .
 \tag{SW5}
$$
右端第一步是 Hölder，对任意概率密度 $q$ 都成立。下面说明对真实外端能统一去掉 $A_s$。

取充分小常数 $\eta>0$，置 $G_a=U_a\cap\{\phi\ge e^{-\eta L}\}$。由（SW1–2），$Z_{jm}=8+O_L$ 对 $j=3,4,8$ 成立，且以 $1-O_L$ 的外端概率，有 $A,B\in G_a$，其中 $a$ 由外端决定。确实剔除低 $\phi$ 部分只付 $O(e^{-2\eta L})+O_L$。下面全部结论在同一外端好集上成立，常数一致。取 $\eta$ 小于（SW1）误差率的十分之一，则
$$
 \frac q\pi=8+O_L\quad\text{在 }G_a^2,\qquad
 \pi(G_a^2)=1/8+O_L,\qquad q(G_a^2)=1+O_L .
 \tag{SW6}
$$
第一式在比值中约去 $H_m(x,y)$ 后，将其余四个核分别换成 $8\phi(\cdot)\phi(\cdot)$。第二式用 $\int_{G_a}\phi^2=b+O_L$，第三式由积分。故 $\inf_{0\le s\le1} A_s\ge c>0$，并且（SW5）给
$$
 \boxed{\quad
 \sup_{0\le s\le s_*}
 E_{\mu_s}\!\left[(1+|g_s|^p)\|I_z\|\right]=O_L
 \quad}\tag{SW7}
$$
对每个固定 $p\ge0$ 成立。这里 $|\Psi|\le C\beta$ 一致成立，因一步核全域下界为 $e^{-C\beta}$，任意 $j\ge2$ 可留首尾各一步，中间双积分至少 $(\int\phi)^2\ge\beta^{-C}$，上界用（SW1）。任何 $\mu_s$ 角带指示均可附加于（SW7）。外端不在好集时，$\|I_z\|\le C\beta^2$ 和源上界仍成立，因而（SW7）的左端再对真实外端取平均亦为 $O_L$。

允许 $v$ 另读旧桥，期望中先作旧桥条件平均。对任意可测角带 $E$、$D\subset[0,s_*]$，令 $\mathbb A_E$ 表示 $ds\,\mu_s$ 在 $D$ 和 $E$ 上的未归一积分。对任何固定 $p>1$，在好外端上
$$
 \mathbb A_E d_m
 \le C_p e^{-c_pL}\left(\mathbb A_E |v|^{2p}\right)^{1/p}.
 \tag{SW8}
$$
这是（SW7）和 $\|I_z\|\le C\beta^2$ 的 Hölder 推论。特别，若逐点有（V3）型的 $I_z(v,v)\ge c\beta^{-2}m^{-2}|v|^2$，则非零速度所在的 $\mu_s$ 概率为 $O_L$。确实由（SW7）只需额外付 $C\beta^2m^2$，而 $\log m=o(L)$。在 $L=\sqrt\beta$ 时这是原假设，在 $L=m\beta^{-1/3}\le\sqrt\beta$ 时有 $m\le\beta^{5/6}$ 且 $L\gg\beta^{1/6}\log(2+\beta)$。这个概率估计并未按 $d_m$ 重新加权。仅有二阶可积性也不够在（SW8）取 $p=1$。

## SW.4　同一似然区间的宽度

下面保留原问题的似然阈值。在 $U=\gamma H_m$ 上取 $\operatorname{Tr}U^4=\operatorname{Tr}U^8$，故
$$
 X= Z_{4m}^2/Z_{8m}=8+O_L,\qquad
 A_*=\{\Psi\ge\log X-1\},\qquad p(s)=\mu_s(A_*).
$$
用 $p(s_1)=p(s_*)/4$、$p(s_c)=p(s_*)/2$ 定义 $D=[s_1,s_c]$。对上述好外端，
$$
 \begin{aligned}
 q((U_a^2)^c)&=O_B,\qquad
 \sup_{s\le s_*}\mu_s(A_*\triangle U_a^2)=O_L,\\
 p(0)&=1/8+O_L,\qquad p(s_*)=1+O_L,\qquad
 c/\sqrt\beta\le |D|\le s_c\le C/\sqrt\beta .
 \end{aligned}\tag{SW9}
$$
此处和下文的 $s$ 均非负。第一式用（SW2）于 $H_{rm}$ 或 $H_{lm}$，分母由（SW1）至少为 $c e^{-2\eta L}$。预先让 $\eta$ 也小于（SW2）误差率的十分之一。对称差在 $G_a^2$ 内为空，$U_a^2\setminus G_a^2$ 用 $\mu_s(E)\le C\pi(E)^{1-s}q(E)^s$；在 $A_*\setminus U_a^2$ 上有 $\pi\le Cq$，故只需付 $O_B$。于是首行及两个端值成立。真实密度严格正，且 $p'(s)=\operatorname{Cov}_{\mu_s}(\mathbf1_{A_*},\Psi)>0$，所以两根存在唯一。对 $s\le s_*$ 有
$$
 1-p(s)\le C e^{-cs\sqrt\beta}+O_L
$$
由第一行和 Hölder 即得，故 $s_c\le C/\sqrt\beta$。

为证反向尺度，只需在 $G=\bigcup_a G_a$ 上给跨管核的下界。对 $\rho m\le j\le km+8m$ 有
$$
 \inf_{x,y\in G}H_j(x,y)\ge e^{-C\sqrt\beta}.
 \tag{SW10}
$$
确实，取每管核心 $E_a$ 为 FT.4–5 的相同标签小核，$\int_{E_a}\phi\ge\beta^{-C}$ 由 FT11 与对称性得到。任意两管核心之间存在 $j_0=O(\sqrt\beta)$ 的统一真步数，$H_{j_0}\ge e^{-C\sqrt\beta}$。按 WT8 的树规路径分别把两端送到各自中心片，再在平坦片中经公共圆群把三个中心号逐一连接。每步距 $O(\beta^{-1/2})$，总长度有界，磁作用 $O(1/\beta)$，必要时在中心片停留以凑足步数。逐步节点球的体积及规范平均损失同 WT8。把 $j-j_0$ 均分为两段，分别由 $x,y$ 传至自身同管的 $E_a$。用（SW1）在相应核心积分，所得各至少为 $c\phi(x)\beta^{-C}$、$c\phi(y)\beta^{-C}$，因为相对步长仍有固定下界且 $\eta$ 充分小。三段相乘即证（SW10）。

故在 $G^2$ 上 $|\Psi|\le C\sqrt\beta$，在其余集合上用 $C\beta$，该余集 $\mu_s$ 质量由（SW6）附近的 $\pi$ 估计及 Hölder 为 $O_L$。得到 $|p'(s)|\le C\sqrt\beta$，求出（SW9）的宽度下界。这里的 $m$ 与 $k$ 假设不允许时钟长达中心隧穿时间。

## SW.5　角带稀有与实际可行速度的反向约束

以上述外端管 $a$ 为标签。令 $H(u,w)\in[0,1]$ 为中心读数，例如 $H=\mathbf1_{U_a}(u)$。也可在 $u,w$ 之间的真实 $m$ 步中段补出条件桥，取任意有界 $[0,1]$ 读数的条件平均，只要整段所有片同在一管 $U_b$ 时读数恰为 $\mathbf1_{b=a}$。这包括按（240）的小弧时钟在两弧均判定为指定中心标签 $a$ 时记一的滑动读数。这里没有把 B11 的一般分类器等同于八个中心管的标签。记
$$
 f(z)=E_{K_z}H,\quad \vartheta(z)=2\arcsin\sqrt{f(z)},\quad
 E=\{\delta<\vartheta<2\delta\}.
$$
下述两节只需 $\delta\to\delta_0\in(0,\pi/2)$。写 $\ell=\log X$，可分别取（240）的 $\delta=\ell^{-7/192}$ 或（253）的 $\delta=\ell^{-49/768}$。两者在这里均满足该条件，因为 $\ell\to\log 8$。在同一好外端上
$$
 \begin{aligned}
 \sup_{s\le s_*}\left(\mu_s(E)+E_{\mu_s}\operatorname{Var}_{K_z}(H)\right)&=O_B,\\
 \boxed{\qquad\mathbb A_E d_m\ \ge\ c e^{c\sqrt\beta}\qquad}
 &\quad\text{若}\quad \delta_{\mu_s}v=g_s\quad\text{在 }D\text{ 几乎处处成立}.
 \end{aligned}\tag{SW11}
$$
第二行用（SW9）的同一 $D$，速度可在旧桥平均后满足约束。

**稀有度。** 把 $\pi$ 与给定端片的新桥相乘，正是 $4m$ 步 Wilson 迹圆。其任一层位于 $F$ 的概率由 $H_{4m}(x,x)/Z_{4m}$ 和（SW2）为 $O_B$，一步落在两个不同管的概率由 $H_1 H_{4m-1}$ 的固定距离高斯尾为 $O(e^{-c\beta})$。并集后整个圆以 $1-O_B$ 概率全在同一管。记 $J(z)=\mathbf1_{U_a^2}(z)$，则 $0\le E_{K_z}|H-J|\le1$ 且它在 $\pi$ 下的均值为 $O_B$。补中段条件桥时使用条件 Jensen 即可。对 $s\le s_*$ 用 Hölder 及 $A_s\ge c$，得
$$
 E_{\mu_s}\big[|f-J|+\operatorname{Var}_{K_z}(H)\big]=O_B .
$$
由于 $\delta_0\in(0,\pi/2)$， $E$ 上的 $f$ 与 0、1 有固定正距离，第一行成立。

**通量。** 取固定光滑斜坡 $R$，在 $f\le\sin^2(\delta/2)$ 处为零、在 $f\ge\sin^2\delta$ 处为一，导数一致有界且支撑紧含于两阈值之间。因阈值收敛且严格分离，可对充分大 $\beta$ 取同一斜坡。由（SW9）和上面的均值界，
$$
 E_{\mu_{s_c}}R(f)-E_{\mu_{s_1}}R(f)
 =p(s_*)/4+O_L=1/4+O_L.
$$
$H$ 在固定外端后不读 $z$，否则下式会多出一项。对正光滑核求导，
$$
 |df(v)|^2
 =\left|E_{K_z}\big[(H-f)d_z\log K_z[v]\big]\right|^2
 \le \operatorname{Var}_{K_z}(H)\,I_z(v,v).
$$
故原约束和 $d\mu_s/ds=g_s\mu_s$ 给
$$
 1/4+O_L
 =\int_D E_{\mu_s}d[R(f)](v)\,ds
 \le C\big(\mathbb A_E d_m\big)^{1/2}
       \big(\mathbb A_E\operatorname{Var}_{K_z}(H)\big)^{1/2}.
$$
这就证明了（SW11）。若原费用无限则结论直接成立。也可先对每个 $s$ 在所有可行速度中取角带费用下确界，再对 $s$ 积分，因左端导数与速度选择无关。特别是 $I_z\le C\beta^2$ 已迫使可行速度在该带的普通平方费用指数增长。与（SW7）并无矛盾，前者积分的是原散度问题的解，后者只估计单位速度的算子范数及似然源矩。

## SW.6　逐插值参数的量级与反向穿带估计

仍取同一中心读数。估计可加强为以下逐 $s\in D$ 的结论，速度约束仅几乎处处成立时最后一式亦按几乎处处读。
$$
 \begin{aligned}
 p'(s)&\asymp\sqrt\beta,\qquad E_{\mu_s}g_s^2\asymp\beta,\\
 e^{-C\sqrt\beta}\le\mu_s(E)&\le C e^{-c\sqrt\beta},\qquad
 e^{-C\sqrt\beta}\le \int_E\|I_z\|d\mu_s\le C e^{-c\sqrt\beta},\\
 \int_E I_z(v,v)\,d\mu_s&\ge c\beta e^{c\sqrt\beta}
       \qquad(\delta_{\mu_s}v=g_s).
 \end{aligned}\tag{SW12}
$$

取 $c_1>0$ 使 $q((U_a^2)^c)\le e^{-2c_1\sqrt\beta}$。在 $(U_a^2)^c\cap\{\Psi>-c_1\sqrt\beta\}$ 上有 $\pi\le e^{c_1\sqrt\beta}q$，故该集的 $\mu_s$ 质量为 $O_B$。又由（SW9），$A_*^c$ 在 $D$ 上有固定正质量，其中除 $O_L$ 外全落在 $(U_a^2)^c$。于是
$$
 p'(s)=p(s)(1-p(s))\left(E_{\mu_s}[\Psi\mid A_*]-E_{\mu_s}[\Psi\mid A_*^c]\right)
 \ge c\sqrt\beta .
$$
上界及 $\Psi$ 的二阶矩上界由（SW10）后的估计给出，$g_s$ 的二阶矩下界由协方差 Cauchy 得到。将 $\mathbf1_{A_*}$ 换成 $R(f)$ 时，对 $s$ 导数的误差至多 $C\beta E_{\mu_s}|\mathbf1_{A_*}-R(f)|=O_L$。对每个 $s$ 单独使用（SW11）证明中的 Fisher 配对即得末行。

反向穿带沿相同平坦端点 $z=(B',B')$ 作辅助比较。对任意平坦 $B'$，有
$$
 H_m(B',B'),\ H_{3m}(B',B'),\
 H_{rm}(A,B'),\ H_{lm}(B',B)\ \ge\ e^{-C\sqrt\beta}.
$$
同端两项由正半定谱展开与 WT9 得到。另两项的平坦端先用 WT8 的任意平坦起点版本走 $O(\sqrt\beta)$ 步到外端所在管的核心 $E_a$，再按（SW10）证明中的核心积分传到相应外端。因此 $\mu_s$ 相对积 Haar 的密度在整条同端平坦路径上至少 $e^{-C\sqrt\beta}$，这里用 $A_s\le1$。距路径 $O(1/\beta)$ 内仍有此界，因为 $\pi,q$ 对端片的对数导数至多 $C\beta$。

在精确中心代表 $(B_a,B_a)$ 上 $f=1+O_B$，在另一中心代表 $(B_b,B_b)$ 上 $f=O_B$。确实 $\phi(B_a),\phi(B_b)$ 由 FT15 至少为负幂量级，桥分母同样如此。连接两相同中心端的整条 $3m$ 步路径若失去原标签，必经过禁区或有一步跨管，完全同（SW2）的分割。两边界值对所用的中段读数亦成立。取一条由沿固定圆群改变三个环绕角得到的同端平坦路径，长度不超过格型常数。选固定 $a_1<a_2$ 严格位于两极限阈值 $\sin^2(\delta_0/2),\sin^2\delta_0$ 之间。路径总有一段在 $[a_1,a_2]$ 内穿越，故某点 $|\nabla f|\ge c>0$。由首步正核二阶微分，$|\nabla^2 H_j|\le C\beta^2 H_j$，对 $K_z$ 的商微分亦得 $|\nabla^2 f|\le C\beta^2$。因而该点半径 $c'/\beta^2$ 的全维球在 $E$ 内且 $|\nabla f|\ge c/2$。由 Fisher 配对，$\|I_z\|\ge |\nabla f|^2$。该球的 Haar 体积只损失固定次幂，得到第二行两个下界。上界分别用（SW11）与 $\|I_z\|\le C\beta^2$。这仅给角带本身和单位速度算子范数的双侧指数尺度，未给可行场费用的匹配上界。

**有限核对。** [verify_sector_weight.py](verify_sector_weight.py) 核对端点常数抵消、归一化得分、Fisher 配对和八标签有限转移中的角带积分。后者不带连续端点速度，不能验证 Wilson 禁区率或（SW12）的速度下界。

**适用限度。** 以上使用的是同一短圆、真实长桥、实际倾斜密度、似然阈值与弱散度。一般分类器若无中心管内的一致读数性质，仍有（SW3）–（SW8），不自动有（SW11）。即使读数换成这里的中心标签，按本限序 $X\to8,\ \|U\|\to1$，并不满足原普通 S1 的 $X\to\infty$ 及 $\|U\|\ge1+c_b$。这里没有给出扩盒一致常数、可行速度的小费用构造或物理质量间隙。
