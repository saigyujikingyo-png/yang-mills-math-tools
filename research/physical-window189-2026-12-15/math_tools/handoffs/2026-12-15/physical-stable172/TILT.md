# 任意有限熵的局部倾斜

NV7–16。沿 [NV1–6](README.md)。本页用 [DA3–9 节](../physical-audit149/README.md) 的四开、零源、\(s=\beta\) 档。保留显式幂，\(C\) 不隐含任何 \(b\) 幂。用 \(\ell\) 表 DA 的工作边长，避免和真实格数 \(L\) 混淆。

## 1　尺度及上游

置 \(\epsilon=\beta^{-1/2},\ \Lambda=1+\log\beta,\ K_0=10000,\ \ell=\lceil\beta^3/16\rceil\)，
\[
 t_0=[\beta^{6/25} b^{-K_0}]_2^\downarrow,\quad
 u=[\sqrt\beta\, b^{-K_0}]_2^\downarrow,\quad
 D_*=32u,\quad h=\epsilon b^{30},\qquad d_a=\epsilon b^{42}.
 \tag{NV7}
\]
方括号下取二的幂。工作盒 \(W\) 四边的点数均在 \([\ell,3\ell]\)，有 \(M\) 个顶点、\(E\) 条正边，\(S_W\) 只含完整内面，\(\rho_W^o=Z_W^{-1}e^{-\beta S_W}dU\)。取 \(q=M/u^4+M/\ell\)。本页的合格集 \(\mathfrak G_W\) 要求每个各边宽不超过 \(10u\) 的内开矩形均有逐边距一至多 \(C_{\rm fr}h\) 的点规。这里开矩形有其两端点，无边缘识别。\(C_{\rm fr}\) 为预选固定常数，足以容纳 [F §7.1](../physical-force146/README.md) 的跨四缝合并。盒内所有宽 \(D_*\) 的闭子块有精度 \(h\) 的标架当然足够。由 [DF8–11](../physical-difference148/README.md) 与 DA §3.1–3.2、§9.1，有 \(e^{Cq\Lambda}\) 以内的固定图，满足内区重数下端 \(I\ge e^{-Cq\Lambda}\) 于 \(\mathfrak G_W\)，各截面 \(\|a\|_\infty<d_a\)。令
\[
 \eta_\beta=
   (u^{-4}+\ell^{-1})\Lambda+
   (\beta+u^2+\Lambda)/\ell+
   b^{1000}\big(\beta^{-2}\Lambda^3+\beta^{-1}u^{-2}\big).
 \quad
 \log Z_W\ge M P_*-C M\eta_\beta,\qquad
 \beta^{3/2}\eta_\beta=o(1). \tag{NV8}
\]
下端直接取 DA §6.2 与 DA29 后的平坦四开下端。也可将 \(W\) 各向复制到任意大的周期格，删去接缝面显然使积分增大，剩下 \(Z_W\) 的乘方。DA31 给同一结论，因为 \(P_R^0\ge P_*\)，原对数档 \(u\) 不小于这里的 \(u\)。因此下端不需要预先知道 \(W\) 在开律下的合格率。

两种 \(b\) 均满足 \(\Lambda^4\le b\le\beta^{1/100000}\)（充分晚），故 \(u\gtrsim\beta^{2/5}\)，\(\eta_\beta\le C\beta^{-8/5}\Lambda\)。第二档只在 DA §11.3 已列出幂次的**筛选与条件熵**中改尺度。该节写 \(b_1\) 为短圆参数的函数，此处四轴全开，逐条用其核算范围，未在长圆上代入短圆 \(H\)。

* \(t_0\gtrsim\beta^{7/50}\gg b^{50}\)，\(\epsilon u\le b^{-K_0}\)。DA7 截尾仍为任意负幂以下，\(b^6 u h=o(1)\)，\(b^3u d_a=o(1)\)。F9 的低点 \(s^{-45}\) 球和 DF11 的重数下端只付 \(Cq\Lambda\)，无需控制重数的导数。图中低列数只用 DA8 前的计数。
* DA8、DA9、DA22–28、DA29 的谱项、定标与熵余项沿用明列幂次。四开 \(J\le C\Lambda,\ m_u\le C/u^2\)。其中 \(b^{500}\epsilon^2u^2 J=o(1)\)，\(b^{1000}\beta^{-1}u^{-2}\le C\beta^{-179/100}\)，\(b^{1000}\beta^{-2}\Lambda^3\le\beta^{-199/100}\Lambda^3\)。\(q\Lambda/M\) 已单列。真壁 \(u^2/\ell\)、添行法 \(C\epsilon^2d_a^2J\) 也都在 NV8 内。这里未将 DA33–46 任何隐去次数的误差直接替换为 \(\beta\) 的正幂。若只采原 \(b=\Lambda^4\)，整条证明可略过变尺度核对。

## 2　代表与 KL 的方向

给任意支撑在 \(\mathfrak G_W\) 的概率 \(\sigma\)，\(D_W=D(\sigma\Vert\rho_W^o)<\infty\)。在每个合格原场上，用 DF9 各图及点规对 \(I\) 的贡献**除以 \(I\)** 抽一个代表 \(U(a)=\exp(a)U^0\)。按 DF18 再读 \(z=T_2^*a+\epsilon u G_2\)，\(G_2\) 独立标准高斯。记 \(\widetilde\sigma\) 为 \((j,a,z)\) 的像律。这是仅用于熵计算的概率核，在合格集上已归一。不做分部，因而可以完全省去 \(\lambda\) 与拒绝分支。具体可由 DF9 的局部非奇异截面坐标解积测度，或将 DF10 的联合测度对原场作正则条件分布。零测例外因绝对连续无影响。

记 \(\omega=2\pi^2\)，\(\varphi_{\epsilon u}\) 为该图低列数维、标准差 \(\epsilon u\) 的高斯密度。把同一概率核用于有限测度 \({\bf1}_{\mathfrak G_W}Z_W\rho_W^o\)。其像等于
\[
 \begin{split}
 d\Xi&={\bf1}_{\mathfrak G_W}(U(a))
       \frac{\chi(a)^{k_0}}{I(U(a))}\,d\Xi_0,\qquad
                              \Xi\le e^{Cq\Lambda}\Xi_0,\\
 d\Xi_0&=\omega^{M-E}w(a)e^{-\beta S_W(a)}
        \varphi_{\epsilon u}(z-T_2^*a)\,da\,dz
                    \quad\text{每图的完整截面上}.
 \end{split} \tag{NV9}
\]
指标为零时比值按零。由 DF10 先固定点规换原边变量，再用 \(H^*a=0\) 消去正交列，任意 \((j,a,z)\) 测试函数都可保留。这里用到合格集、\(I\)、Wilson 权的点规不变性，**不要求** \(\sigma\) 点规不变。若直接在截面处代入任意倾斜密度的某个版本，这一步可能失效。

对概率与有限非零参考测度记 \(\mathcal D(P\Vert\Xi)=\int\log(dP/d\Xi)dP\)。除去参考总质量即可用通常的数据处理。由 NV9
\[
 \log Z_W-D_W\le-\mathcal D(\widetilde\sigma\Vert\Xi)
               \le Cq\Lambda-\mathcal D(\widetilde\sigma\Vert\Xi_0).
 \tag{NV10}
\]
写 \(c=(j,z)\) 表条件，\(p_c\) 为 \(a\) 在完整截面里的条件密度，\(\mathcal H\) 表相应离散或微分熵。于是
\[
 -\mathcal D(\widetilde\sigma\Vert\Xi_0)=
 \mathcal H(j,z)+ E_c^{\rm out}\mathcal F_c(p_c),\quad
 \mathcal F_c(p_c)=\mathcal H(p_c)+E_{p_c}\log
               \frac{d\Xi_0}{da\,dz}(j,a,z),\quad
 \mathcal H(j,z)\le C q\Lambda. \tag{NV11}
\]
图数及低列数用上游计数，每坐标二阶矩至多多项式，卷积高斯密度有界，故外熵有限且有此上端。每个固定有限盒，截面半径有界、\(w\) 在闭支撑有正上下界，噪声对数项有有限绝对矩。NV10 和有限测度 KL 的下端给出有限 KL，故可解积，几乎每个条件密度有有限熵。这里和下文 \(E_c^{\rm out}\) 只对图和读数积分，\(E_{p_c}\) 对其内的随机性积分。

## 3　DA 的变分上端可作用于这个密度

令 \(a_*=E_{p_c}a\)，\(F_*\) 为中心 \(U(a_*)\) 上每面两条正对角路之差。用 DF20 后的完整 Gram 与 DA8 写
\(a-a_*=\epsilon L_1Y,\ E_{p_c}Y=0,\ \|L_1Y\|_\infty\le 2b^{42}\)。
令 \(\mathcal T(y)=y+\epsilon B(y)\)，其中 \(B\) 如 DA25，\(D'=D(\mathcal T_\#P_Y\Vert\gamma)\)，\(\gamma\) 是标准高斯。则
\[
 \mathcal F_c(p_c)\le
 M P_*+C M\eta_\beta-c_0\!\left(D'+\beta\|F_*\|^2\right).
 \tag{NV12}
\]
核对这一变分读法如下。

1. \(a_*\) 在原图的凸域内。把 \(\mathcal H(p_c)\) 换为 \(Y\) 的熵和常数雅可比。低读数核的二次项与面 Gram 一起产生 \(-\|Y\|^2/2\)，线性项期望为零，坏符号的可能性只在读数归一常数，至多 \(Cq\Lambda\)。读数核在中心处的平方项非正。DA §3.2 的行列式按完整协方差取低块 Schur 下端，给共同 \(p_0\) 及真壁误差，曲率成本可取 \(\beta\|F_*\|^2/32\)。
2. DA22 在这里展开的是 \(\log(d\Xi_0/(da\,dz))\) 的变量部分。熵加高斯二次项给 \(-D(P_Y\Vert\gamma)\) 加高斯常数。DA25 的推前换元只用支撑、有限熵与均值零，\(\epsilon u b^{42}=o(1)\) 保证图内单射。DA24–27 的比较只在固定矩阵下进行，耦合可按 [F22 后](../physical-force146/README.md) 对非凸支撑使用。DA28 总余项至多 \(D'/2+\beta\|F_*\|^2/8+C M b^{500}(\epsilon^4 J^3+\epsilon^2 m_u)\)。初始负项为 \(-D'-\beta\|F_*\|^2/2\)，与上一步合并仍各留绝对正比例。
3. DA9 将二阶高斯常数换成 \(c_{\rm vac}\)，误差已含于 NV8。以上只对参考权展开。DA36 中的外壁、截断及倾斜因子都没有混进被展开的密度。特别无需倾斜后的律强对数凹或满足 DA39 的分部公式。

合并 NV8、10–12 得
\[
 \begin{split}
 E_c^{\rm out}\!\left[D'+\beta\|F_*\|^2\right]
   &\le C(D_W+M\eta_\beta),\\
 E_c^{\rm out}E_{p_c}\|L_1(Y-g)\|^2
   &\le C u^2(D_W+M\eta_\beta)+C M\beta^{-1}\Lambda^2 .
 \end{split} \tag{NV13}
\]
第二式是 DA26 中 \([L_1v]_2\) 的平方，\(g\) 在每个条件下为标准高斯。下文只需逐条件存在这种耦合，可先在该条件下推出无耦合变量的上端，再积分。没有对抽出的代表重定条件或把 \(g\) 当成和 \(Y\) 独立。

## 4　整格加权及小盒检验

取任意全场倾斜 \(\nu\)，按 \([\ell,3\ell]\) 分成四开工作盒，\(p_W=\nu(\mathfrak G_W)\)，\(\sigma_W=\nu_W(\cdot\mid\mathfrak G_W)\)，零概率的项置零。则
\[
 \sum_W p_W D(\sigma_W\Vert\rho_W^o)
 \le D(\nu\Vert\rho)+C\beta V/\ell+\#\{W\}\log2 .
 \tag{NV14}
\]
事实上参考积律取各 \(\rho_W^o\) 和漏掉边的概率 Haar。原律对其对数比上界 \(C\beta V/\ell\)，来自横切面的非负作用与每面至多 \(2\beta\)。对积参考的 KL 至少是各边缘 KL 之和。每盒按二值事件分解，去掉补事件相对同一参考的非负 KL，只需补二元熵。故 NV13 可按 \(p_W\) 加总，右首项的 \(D_W+M\eta_\beta\) 换成 \(D(\nu\Vert\rho)+C V\eta_\beta\)。这一步本身没有给坏盒的体积比例，后者另由 NV23 控制。

在一只工作盒内给定一族边、面重叠次数至多固定常数的闭立方 \(\mathscr C\)，共同宽 \(d\le r=\lceil\sqrt\beta\rceil\)。对前述任意合格支撑的 \(\sigma\) 有
\[
 E_\sigma\sum_{Q\in\mathscr C}\mathcal K(Q;U)
 \le C M+C \beta^{3/2}D_W . \tag{NV15}
\]
逐条件写 \(x=L_1Y,\ y=L_1g\)。每边用
\(|x_e|^3\le8|y_e|^3+4|x_e||x_e-y_e|^2\)。
DA8 对角有绝对上端。故涨落总费至多
\(C M+C b^{42}u^2(D_W+M\eta_\beta)+C b^{42}M\beta^{-1}\Lambda^2\)。
中心场在各 \(Q\) 取均匀根的轴次序树规。按 [BT34](../physical-bath171/AREA.md)，一边扫至多 \(Cd\) 张面，逐面平均重数至多 \(Cd\)。一次 Cauchy 和弦距不超过二使中心三次总费至多
\(C\beta^{3/2}d^2 E\|F_*\|^2\le C\sqrt\beta\, d^2(D_W+M\eta_\beta)\)。
代表到中心的弦距不超过 \(\epsilon|x_e|\)，相同点规保持它。用 \(b^{42}u^2\le\beta,\ \sqrt\beta\,d^2\le C\beta^{3/2}\) 与 NV8，即得 NV15。只收每盒的期望即可，因为下一步条件化的事件要求每只保留小盒都超过阈值。

设 \(E_W\subset\mathfrak G_W\)，在 \(E_W\) 上有 \(\sum_{\mathscr C}\mathcal K(Q;U)>A M\)。取绝对充分大 \(A\)，则
\[
                 \rho_W^o(E_W)\le e^{-c M/\beta^{3/2}}. \tag{NV16}
\]
对正质量事件取 \(\sigma=\rho_W^o(\cdot\mid E_W)\) 代 NV15 即得。这里用开盒原值作分母，后续删外部横切面的费用只能在这一指数之内支付一次。
