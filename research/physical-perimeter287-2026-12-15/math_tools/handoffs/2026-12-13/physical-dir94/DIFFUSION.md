# 有界输入的局部扩散谱窗，抛物时间带门槛从 3 降至 3/2

## 1　确定的局部检验

用 [LOCALIZE](LOCALIZE.md) 的原物理扩散 \(Y=\partial^*\partial\)，及四维盒或单轴开带。在单位域 \(D=(0,1)^k\) 上取连续有界权 \(w\)，内部严格正，外部取零，边界值可取零。四维时要求反射及置换对称。中心点坐标、权和冻结区域均采用原格，定义
\[
 B_z=L^2\sum_e w\big((aP x_e-z)/L\big)\partial_e^*\partial_e ,
      \qquad T_z=(1+B_z)^{-1},\qquad b_w=\int_D w .                 \tag{D33}
\]
固定所有非正权边，以真条件律计算。只有碰到内部的原面用于局部密度。\(B_z\) 为条件标量扩散，\(T_z\) 是收缩的 Markov 预解，代表一次均值一指数时长的平衡更新。对各框积分也可以把它看成整圆 \(L^2\) 上的算子。单带的平移中点若落在片与片之间，内部有时包含两端的一根过界时间键。下文采用**实际正权边**定义条件方差，静态推论可只用严格内含的开弧。

这里及以下 \(\int_*\) 使用 [LOCALIZE §1](LOCALIZE.md) 的平移积分及法向平均。单轴的四个法向有相同原律，只需在一根轴上验证统一的输入。固定 \(\kappa>0\)，要检验的第一个量为
\[
 \boxed{\displaystyle
 \int_* E_b\sup_{|h|\le1}
      \big\langle h,((1+\kappa)T_z-I)(I-T_z)h\big\rangle_b
                                     \longrightarrow0 .}          \tag{D34}
\]
\(b\) 为冻结外框，取原场边缘。只需对保留外框不动的内部顶点规变不变的实输入。所用原盒列无界，每个盒取任意深的共同指定细化，箭头指在固定盒上 \(a\to0\)。按框求上确界可选可数稠密有界测试并作内部规变平均，或采用任一可测共同上端。严格说只需对保持全部冻结边的端点固定、其余点变换的子群作不变平均。由 [FOUR §1–2](FOUR.md) 的有界逼近，同一检验也可以直接在各固定区域对可随外框变化的有界函数作。

(D34) 的标量乘子为
\[
       \frac{x(\kappa-x)}{(1+x)^2}.
\]
这只问原条件平衡在零、一次、两次独立指数时长的自相关。与 (D11) 同证，(D34) 等同条件 \(B_z\) 在每个紧区间 \(J\subset(0,\kappa)\) 的有界输入投影平方按相同上确界、框平均及平移积分趋零。先用 \(T_z\) 的多项式逼近支撑在该窗上的连续谱截断，Markov 性给所需的幅界。反向在窗外正贡献至多 \(o_{J\uparrow(0,\kappa)}(1)\)。零端可以有任意重数的聚积。

第二个输入只用于静态端，容许另选一个固定物理长度 \(L_0>0\) 的时间开弧 \(I\)。可选 [STATIC](STATIC.md) 的弧标记。令 \(B_I^0=L_0^2\sum_{e\in I}\partial_e^*\partial_e\) 在开弧真实条件律上作用，\(P_I^\Gamma\) 是给定外部及弧标记的条件期望。所需的一个充分检验是
\[
 \boxed{\displaystyle
  \lim_{\eta\downarrow0}\limsup_a E_b
     \sup_{\substack{|h|\le1\\\langle h,B_I^0 h\rangle_b\le\eta}}
                \|(1-P_I^\Gamma)h\|_{2,b}^2=0 .}                 \tag{D35}
\]
用整格对齐的固定长度，向下取整即可。按时间平移，同一长度只算一处。它不要求统一的正比例常数。若有依赖 \(R\) 的正比例下端加趋零幅界误差，即已足够。也可在 (D35) 用以同一开弧为支架且有统一上端的正权。标记无需随扩盒共用，固定 \(R\) 的可数群版本需 [STATIC §1](STATIC.md) 的紧性。

## 2　结论与直接数值

对任意非零的上述几何内光滑、非负、紧支撑试探 \(\chi\)，四维时取各轴对称，令
\[
  \gamma_\chi=
      \frac{\,\kappa b_\chi^2/b_w-\tfrac34 e_\chi\,}{L^2 c_\chi},
  \qquad \gamma_*=\sup_\chi\gamma_\chi .
\]
在 [原相窗口](../../2026-12-12/arc-pressure62/WINDOW.md) 及 [单位速度](../physical-speed94/SPEED.md) 的输入下，
\[
      \boxed{\displaystyle
          \text{(D34)、(D35)}\quad\Longrightarrow\quad
            \inf_\xi\Delta_\xi\ge\sqrt{\max(0,\gamma_*)}.}          \tag{D36}
\]
两项局部输入均尚未在生产参数上证实。若只给 (D34)，则下文第 3 节的原扩散正谱窗结论仍成立。此时可用 [ORBIT (D94)](ORBIT.md) 或 [RANK (D101)](RANK.md) 的一个完整四维动量检验代替 (D35)。

最方便的一份检验可只用抛物时间带。对该带的真条件律，若
\[
 \int_* E_b\sup_{|h|\le1}
       \left(\kappa\operatorname{Var}_b h-\langle h,B_z h\rangle_b\right)
                                               \longrightarrow0 ,  \tag{D37}
\]
则已同时保证 (D34) 和所需的静态结论，无须另检 (D35)。确实把局部谱乘子 \(T_z\) 的多项式先乘一个 \(T_z\)，其值域在 \(B_z\) 定义域中，用 (D37) 检验。对 \(x\) 在 \([0,\infty)\) 一致有界的 \((\kappa-x)/(1+x)^2\) 作重权，用同样的谱截断逼近，得 (D34) 的各个紧子窗版本。若有界全场输入满足 \(\langle F,YF\rangle\to0\)，则 (D37) 给开带条件方差的平移积分趋零。每条足够短的双段开弧被固定正测度的一簇这样的带严格包含，用 [STATIC §5](STATIC.md) 即得 (D5)。四维**小盒**的 (D37) 只在这里用来保证 (D34)，仍可另给静态检验。

以下在 \(\gamma_\chi\) 取 \(\chi=w\) 的 \(H^1_0\) 逼近。单位带 \(w(x)=x(1-x)\) 给 \(b_w=1/6,c_w=1/30,e_w=1/3\)。四维盒用 [BOX §3](../physical-gauge93/BOX.md) 的 \(w=r(1-r)\)，\(r\) 是离最近盒面的距离，给 \(1/12,1/96,2/3\)。由此
\[
 \begin{array}{c|c|c}
  \text{几何与输入}&\text{足够的 }\kappa&
                         \text{每个支撑相的隙下端}\\\hline
  \text{时间带，(D37) 或 (D34)+(D35)}&>3/2&
                            L^{-1}\sqrt{5(\kappa-3/2)}\\
  \text{四维盒，(D34)+(D35)}&>6&
                            L^{-1}\sqrt{8(\kappa-6)}
 \end{array}                                                        \tag{D38}
\]
单用一根法向而不做原盒旋转时，时间带门槛为 \(2\)。与第 93 轮相比，平移平方和损失减半，物理速度因子取一。一般的优化及更小的四维阈值见 [WEIGHTS](WEIGHTS.md)。

## 3　局部谱窗怎样限制全场正谱

暂固定 \(R,\chi\)，令 \(F\) 为 [LOCALIZE §1](LOCALIZE.md) 的有界输入。记 \({\cal E}=\|X\|^2\)，
\(G_z=\partial^*(\chi_z X)\)，\(\chi_z\) 是 (D28) 的乘子。无论它如何依赖场，都有
\[
 \int_* \langle F,G_z\rangle=b_\chi {\cal E},\quad
 \int_* \langle F,B_z F\rangle=L^2 b_w {\cal E},\quad
 \int_*\|G_z\|^2\le c_\chi\|YF\|^2+
                   (3/4+\epsilon)e_\chi {\cal E}/L^2+o_a(1).       \tag{D39}
\]
第一个内积中的 \(F\) 按确定的 \(B_z\) 分成三段。给 \(0<\delta<\kappa/2\)，

* 在 \([0,\delta]\) 的部分 \(F_{\rm lo}\) 满足
\[
 |\langle F_{\rm lo},G_z\rangle|
 \le\frac1L\langle F_{\rm lo},B_z F_{\rm lo}\rangle^{1/2}
       \left(E\sum_e\frac{|\chi_z(e)|^2}{w_z(e)}|X_e|^2\right)^{1/2}.
\]
  分母为零的项取零。由于 \(\chi\) 紧支撑及 (D30) 只移动固定格步，非零项的 \(w_z\) 有正下界。全平移积分的绝对值至多 \(C_{R,L,\chi,w}\sqrt\delta\)。这一步使用真实条件扩散的形式域。只需沿活动边分部，冻结方向不求导。
* 在 \((\delta,\kappa-\delta)\) 上，由 (D34) 及一致幅界，积分平方范数趋零，用 (D39) 作 Cauchy。
* 在 \([\kappa-\delta,\infty)\) 上，积分平方范数至多
\(L^2 b_w{\cal E}/(\kappa-\delta)\)。

先在固定盒取任何使 \({\cal E},\|YF\|^2\) 收敛的子列。让 \(\delta\to0\)，再令 (D28) 的 \(\epsilon\to0\)，得到
\[
 b_\chi^2\,(\lim{\cal E})^2
     \le \frac{L^2 b_w}{\kappa}\lim{\cal E}\,
               (c_\chi\lim\|YF\|^2+\tfrac34e_\chi\lim{\cal E}/L^2).
\]
即使 \(\lim{\cal E}=0\)，仍有
\[
            \liminf_a\left[\|YF\|^2-\gamma_\chi\|X\|^2\right]\ge0.  \tag{D40}
\]
上式最关键的是用**小能量**控制第一段，允许这段的 \(L^2\) 质量为一。

给任意一致有界的规范不变原读数 \(U\)，取
\(F=(1+Y)^{-1}p((1+Y)^{-1})U\)，\(p\) 为任意实多项式。由 Markov 性，\(F,YF\) 均满足所需幅界。令 \(\nu\) 是有限测度 \(\langle U,{\bf1}_{dx}(Y)U\rangle\) 在 \([0,\infty]\) 的任一细化极限。由 (D40)，
\[
      \int\frac{x(x-\gamma_\chi)}{(1+x)^2}
                       |p((1+x)^{-1})|^2\,d\nu(x)\ge0 .
\]
测试任意紧支撑于 \((0,\gamma_\chi)\) 的连续函数，得到
\[
                           \nu((0,\gamma_*))=0 .                  \tag{D41}
\]
这条结论只在有界输入的谱测度上使用。它没有排除任意大的 \(N_Y^{\rm inv}\)，也不能连同 \(x=0\) 一起删去。

## 4　静态端与向真实质量的传递

现在取 \(U=(1-\tau_2)V\)，\(|V|\le1\)。若 (D35) 成立，令 \(F_k=(1+Y)^{-k}U\)。幅界至多二，且
\(\langle F_k,YF_k\rangle\le4\sup_{x\ge0}x(1+x)^{-2k}\to0\)。
在任一 \(I\) 上，条件弧能量的框平均也趋零。用 (D35) 分成条件能量不超过 \(\eta\) 和较大的两段，后一段费用由 Markov 不等式及幅界控制。因此弧重抽的条件方差趋零，限序为先细化后 \(k\to\infty\)。用 [STATIC (D5)](STATIC.md)，
\[
        \nu(\{0\})=\lim_{k\to\infty}\lim_a\langle U,F_k\rangle=0 .  \tag{D42}
\]
这里沿定义 \(\nu\) 的子列取极限。若直接使用时间带 (D37)，由第 2 节末段同样得到 (D42)。

若有支撑相在 \((0,\lambda)\) 有正谱且 \(\lambda<\sqrt{\gamma_*}\)，取 [FOUR (D17)](FOUR.md) 的两端原差词。可先在各自支架作局部规变平均，正间距下配对不变。由 (D41)、(D42)，其一端在 \([0,\lambda^2]\) 的有界输入谱质量趋零。对分隔 \(t\) 的两端用 [SPEED (11)](../physical-speed94/SPEED.md)，任意 \(g_1<\lambda'<\lambda\) 给配对模上端 \(4\operatorname{sech}((t-1)\lambda')\)，先固定 \(t\)，取充分大原盒后细化。令 \(t\) 大即同 (D17) 矛盾。得到 (D36)。

反向看，若有过低物理正窗，每一充分大固定原盒都必须在可见的局部中间谱或静态检验上留下缺陷。局部中间谱的检测不会把趋零的玻璃态重数混入费用。若静态端本身携带非平移不变的读数，就必须另行排除，(D41) 本身无此效力。
