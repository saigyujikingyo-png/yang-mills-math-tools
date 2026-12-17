# 原扩散的平移平方和可以只付四分之三

## 1　算子和所保留的方向

沿用 [SPEED §1–3](../physical-speed94/SPEED.md) 的归一、原四维环面、真实 Wilson 权和 \(\beta\ge c\log(1/a)\)。记
\[
  \partial=\frac{D}{a}=\frac{\nabla^{\rm conf}}{a\sqrt\beta},
     \qquad Y=\partial^*\partial,\qquad W_a=W/a^2 .
\]
\(W_a\) 作用在配置一形式上。按 [CUT (N12)](../physical-nonabelian92/CUT.md)，
\[
 W_a\ge\partial\partial^*,\quad W_a\partial=\partial Y,\quad
 W_a=(\nabla^*\nabla+\mathrm{Ric})/(\beta a^2)+\mathrm{Hess}\,S/a^2 .
\]
\(\nabla\) 是配置联络。取真实规范不变标量 \(F=F_a\)，满足
\[
          \|F\|_\infty+\|YF\|_\infty\le C_R,\qquad X=\partial F.
\]
故 \(\|X\|^2=\langle F,YF\rangle\le C_R^2\)。边速度记在出发点。给顶点 \(v\)，对每根相接边把速度转到从 \(v\) 向外的记号，入边应取 \(-\operatorname{Ad}(U_e^{-1})X_e\)。记结果为 \(X_e^v\)，按方向 \(i\) 将两根相反的向外速度相加得 \(Z_i(v)\)。由逐场无穷小规变不变性，
\[
                               \sum_i Z_i(v)=0.                     \tag{D27}
\]
场可以取值在群的任意分支。

设 \(L>0\) 为固定物理宽度。下面同时处理两套几何。

* 四维平移盒，\(k=4\)，选 \(\chi\in C_c^\infty((0,1)^4)\) 实、非负，关于中心的轴反射与置换不变。
* 单轴开带，\(k=1\)，用 \(\chi\in C_c^\infty(0,1)\) 实、非负。最终对带法向 \(r=0,1,2,3\) 作算术平均。

在所用坐标 \(k\) 维环面上，以 \(dz/L^k\) 积分所有物理平移 \(z\)。同一记号 \(\int_*\) 包含单轴时的四个法向平均。取 \(R>2L\)。令
\[
 b_\chi=\int\chi,\quad c_\chi=\int\chi^2,\quad e_\chi=\int|\nabla\chi|^2 ,
\]
右边均为单位域的 Lebesgue 积分。给定任意 \(\epsilon>0\)，可对每个细格构造一组非负乘子 \(\chi_z(e,U)\)，只在边中点严格位于该盒或开带内时可能非零。每根边逐场满足
\[
        \int_* \chi_z=b_\chi,\qquad \int_*\chi_z^2=c_\chi .
\]
同时有
\[
 \boxed{\displaystyle
 \int_*\|\partial^*(\chi_z X)\|^2
       \le c_\chi\|YF\|^2+
             \frac{(3/4+\epsilon)e_\chi}{L^2}\|X\|^2+o_a(1).}      \tag{D28}
\]
常数先固定 \(R,L,\chi,\epsilon\)。在四个法向分别保留费用时，可把纯 \(r\) 带的主损失 \((3/4)\|X\|^2\) 换成 \(\sum_{j\ne r}\|X_j\|^2\)。\(X_j\) 指所有 \(j\) 向边。

这里的平移乘子使用随场轻微变化的坐标。后续 [DIFFUSION](DIFFUSION.md) 所要求检验的扩散仍用**原中点的确定权**。这很重要，否则新坐标会修改需要计算的局部问题。

## 2　稀少的粗糙面及梯度能量

固定小 \(t>0\)，称 \(s_p=1-\Re\operatorname{tr}P_p/d\ge t\) 的面活跃。给任意固定格步半径 \(H\)，令 \(\mathcal B\) 表示某个顶点附近半径 \(H\) 的球内有至少 \(M\) 张不同活跃面。可先选 \(M=M(t,c)\) 充分大，再取任意固定的 \(H\)，使
\[
                     E[{\bf1}_{\mathcal B}|X|^2]=o_a(1).          \tag{D29}
\]
这里 \(|X|^2\) 是全场的平方和。由 [SPEED (5)](../physical-speed94/SPEED.md) 的棋盘界，任意指定 \(M\) 张面均有 \(s_p\ge t/2\) 的概率至多 \(\exp(-\beta tM/768)\)。对一个候选集取光滑乘积截断 \(\xi\)，各因子在 \(s_p\ge t\) 为一、在 \(s_p\le t/2\) 为零。在 \(\langle \xi^2F,YF\rangle\) 中分部，混合项移回一半，得
\[
 E\,\xi^2|X|^2
  \le2 E\,\xi^2 |F\,YF|+4 E |\partial\xi|^2 |F|^2
  \le C_{R,t,M} a^{-2} e^{-\beta tM/768}.
\]
候选集数至多 \(C_{H,M,R}a^{-4}\)，于是 (D29) 成立。没有直接用不带梯度的坏事件概率来代替 (D29)。

## 3　四个坐标同时缓慢收缩

现在用格步单位，\(x_e\) 为各边中点。构造覆盖空间上与周期相容的映射
\(\Phi(z+n)=\Phi(z)+n\)，其中 \(n\) 为任意周期向量，\(z\in\mathbb R^4\)。不同于前面的平移积分，本节 \(z\) 表要变换的格步坐标。目标是对所有局部方向一起收缩，保留 (D27) 的消项。

取 \(0<\eta<1/(4M)\)。选光滑 \(0\le l\le1\)，\(l(r)=1\) 于 \(r\le3\)，\(l(r)=0\) 于 \(r\ge D_0\)，\(|r l'(r)|\le\eta\)。例如在对数坐标上留足长度，\(D_0\) 可极大但固定。对每张面取光滑 \(\sigma_p\in[0,1]\)，在 \(s_p\le t\) 为零，\(s_p\ge2t\) 为一。将面中心 \(p\) 在环上按距离不超过 \(3D_0+10\) 的邻接图着色。贪心着色可用固定上端 \(K=K(D_0)\)。取充分细使 \(D_0\) 远小于周期。每种颜色及其周期副本同时更新，初始 \(\Phi(z)=z\)，在相应球中作
\[
      \Phi_{\rm new}(z)=\alpha_p(z)\Phi_{\rm old}(z)
                    +(1-\alpha_p(z))\Phi_{\rm old}(p),\qquad
      \alpha_p(z)=1-\sigma_p l(|z-p|).                             \tag{D30}
\]
球互不交，球外不动。使用彼此相近的提升，故与周期相容，规变不变。全场各步的位移和对配置变量及空间变量的一阶导数都有与细化无关的有限上端。可逐步归纳，旧的两点值相差至多 \(D_0\) 加两倍旧位移，旧导数取相同的凸组合，另加乘子的一次导数乘这份差。配置方向使用全部边的梯度范数，\(\sigma_p\) 只读四边。

在 (D29) 取 \(H>2D_0+20\)。好事件上，以 \(B\) 表所有中间步骤的空间导数范数上确界。在固定 \(z\) 处至多 \(M\) 次非平凡更新，每次
\[
  \nabla\Phi_{\rm new}(z)=\alpha_p(z)\nabla\Phi_{\rm old}(z)+E_p(z),
       \qquad \|E_p(z)\|\le\eta B .
\]
确因 \(|\Phi_{\rm old}(z)-\Phi_{\rm old}(p)|\le B|z-p|\)。于是
\(B\le1+M\eta B\le 1+B/4\)，从而 \(B\le2\)。记 \(\alpha(v)=\prod_p\alpha_p(v)\)，每顶点只用附近面。沿距 \(v\) 不超过二的线段上各乘子的总变化为 \(O(M\eta)\)。故对面上任一对边中点，以该面任一顶点 \(v\) 为参照，
\[
       \Phi(x_e)-\Phi(x_f)=\alpha(v)(x_e-x_f)+O(M\eta),\qquad
            0\le\alpha(v)\le1 .                                   \tag{D31}
\]
若 \(v\) 接触一张 \(s_p\ge2t\) 的面，则 \(\alpha(v)=0\)。所有移动可以同时停在坏面附近，邻近转角的主阶系数仍是同一个 \(\alpha(v)\)。

## 4　积分平方和

回到物理平移 \(z\)。以 \(P\) 表保留全部坐标或投到第 \(r\) 坐标，令
\[
           \chi_z(e,U)=\chi\big((aP\Phi(x_e)-z)/L\big),
\]
对环面作周期延拓。位移为固定格步上端，故充分细时其支架严格在原盒内部，平移积分两式精确成立。由 \(W_a\ge\partial\partial^*\)，展开 \(\int_*\langle\chi_z X,W_a\chi_z X\rangle\)。主项为 \(c_\chi\|YF\|^2\)。配置联络的额外费用是
\[
    (\beta a^2)^{-1}E\sum_e |X_e|^2\int_*|\nabla^{\rm conf}\chi_z(e)|^2
                            \le \frac{C}{\beta L^2}\|X\|^2 ,
\]
因为 \(\int_*\chi_z(e)^2\) 对配置为常数。剩余项为
\[
  -\frac1{2a^2}E\sum_{e\ne f}
       \Re\langle X_e,(\mathrm{Hess}\,S)_{ef}X_f\rangle
                           \int_*(\chi_z(e)-\chi_z(f))^2 .         \tag{D32}
\]
光滑输入可直接分部。一般上述有界 \(F,YF\) 在各个固定格的椭圆定义域内，可先对 \(F\) 用 \(e^{-\delta Y}\) 光滑化，再令 \(\delta\downarrow0\)。两项幅界不增，所有有限格乘子光滑有界，(D32) 的上端可由强收敛传回。

只有共面异边需计算。每对充分细时恰在一面。好事件上经四个法向平均，或利用四维 \(\chi\) 的对称性，
\[
 \frac1{a^2}\int_*(\chi_z(e)-\chi_z(f))^2
       =\frac{e_\chi}{4L^2}\big(\alpha(v)^2 |x_e-x_f|^2+O(M\eta)\big)
                   +O_\chi(a).
\]
这是平移变量内的一次差商平方。坏事件仍有固定粗上端，由 (D29) 只付 \(o_a(1)\)。

对边的中点距离为一。混合块范数至多一，每根边六个对边，计入 (D32) 的 \(1/2\) 及两项平方平均，损失至多 \(3e_\chi\|X\|^2/(4L^2)\) 加上述误差。转角的中点距离平方为 \(1/2\)，各共同顶点的主系数相同。按 [SPEED (4)](../physical-speed94/SPEED.md)，在该点向外记号上有
\[
 \Re\langle X_e,(\mathrm{Hess}\,S)_{ef}X_f\rangle
        =-\Re\langle X_e^v,X_f^v\rangle
                          +O(\sqrt{s_p})|X_e||X_f| .
\]
若 \(\alpha(v)>0\)，残差只有 \(O(\sqrt t)\) 量级。转角主项合并，(D32) 中每个顶点按正系数乘
\[
   \sum_{i<j}\Re\langle Z_i(v),Z_j(v)\rangle
                         =-\tfrac12\sum_i|Z_i(v)|^2\le0 .
\]
这里用了 (D27)。若只看单个 \(r\) 带，平移差商换成 \(e_\chi\alpha(v)^2|(x_e-x_f)_r|^2/L^2\)。转角只在含 \(r\) 的方向对上出现，每点主项按正系数乘 \(-|Z_r(v)|^2\)。平行对边仅 \(j\ne r\) 的边各有两个有贡献的对边，给第 1 节所列单带版本。先取 \(t\) 小，再取 \(M\) 大，再取 \(\eta\) 使 \(M\eta\) 小，最后固定全部辅助半径取细化，即得 (D28)。

费用 \(3/4\) 用到了真标量梯度的 Gauss 约束、各方向一致的中点变化及真实小面概率。不从逐场 Hessian 的非负性推出它。后者在实测度上已经有 [负方向对照](../physical-nonabelian92/NEGATIVE.md)。
