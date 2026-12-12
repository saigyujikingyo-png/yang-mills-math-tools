# 全四维原热浴的端点正谱和原速率

记 \(B=\sum_e D_e\) 为 [SPECTRUM](SPECTRUM.md) 的全原边生成元，每根边速率一。另取原律下的正扩散
\(A=-\beta^{-1}\sum_e\Delta_e+\nabla S\cdot\nabla\)，与 [第 67 轮 WEIGHT](../bulk-seven67/WEIGHT.md) 时间归一相同。固定两个不同顶点 \(x,y\) 在不绕回的有限盒中。令 \(F\) 是矩阵值函数，顶点规变 \(g\) 作用满足
\[
             F(g\cdot U)=\pi(g_x)F(U)\pi(g_y)^* .
\]
\(\pi\) 为固定不可约酉表示，归一度量及 \(\mathcal C_\pi\) 见 [SPREAD](SPREAD.md)。记
\(R_4(x,y)=2(\mathscr G_4(0)-\mathscr G_4(x-y))\)。
设 \(F\) 可依原格变化、支撑任意，逐场 \(\|F\|\le1\)。则对 \(X=B,A\) 分别有
\[
 \boxed{\quad
    \liminf_{\beta\to\infty}
     \left[c_X\beta\langle F,XF\rangle
                  -\mathcal C_\pi R_4(x,y)\|F\|_2^2\right]\ge0 ,
       \qquad c_B=6,\quad c_A=1 .
         \quad}                                                    \tag{869}
\]
扩散取二次型域。若 \(x,y\) 的周期距离也趋于无穷，可将 \(R_4\) 换为 \(2\mathscr G_4(0)\)。有界性不能直接删掉，任意 \(L^2\) 的全带电谱见 [CHARGE](CHARGE.md)。

## 1　局部正则化

只需沿 \( \beta\langle F,XF\rangle\le C\) 的子列证明。先在任一固定有限边集 \(\mathcal D\) 对热浴版构造有界 \(F'\)，满足
\[
 \|F'-F\|_2=O_{\mathcal D}(\beta^{-1/2}),\qquad
                  \sum_{e\in\mathcal D}\|\nabla_e F'\|_2^2
                                      =O_{\mathcal D}(\sqrt\beta).
                                                                     \tag{870}
\]
作法为只在这组边上逐根施行一遍 \(R_e\)。每步之前的 \(L^2\) 改变至多是已有误差加 \(\|D_e F\|_2\)，故固定多步仍为第一式的阶。各中间函数 \(H\) 均有 \(\|H\|_\infty\le1,\ \|D_eH\|_2=O_{\mathcal D}(\beta^{-1/2})\)。在更新一根边 \(f\) 后，它自己的导数为零。对上一根已有导数的边 \(e\ne f\)，
\[
 \nabla_e R_f H=R_f\nabla_e H
           -\beta R_f\big[(H-R_f H)\nabla_e S^{(f)}\big],
\]
其中 \(S^{(f)}\) 只取含 \(f\) 的原面。由 (840)，\(\|\nabla_e S^{(f)}\|_4=O(\beta^{-1/2})\)，而 \(\|D_f H\|_4=O_{\mathcal D}(\beta^{-1/4})\)。故一次只增加 \(O_{\mathcal D}(\beta^{1/4})\) 的导数二范数。固定每个原格可先从有界光滑逼近开始，也可直接对已更新坐标逐次作条件核求导。每根核的积分变量是该根原链接，先前消去的坐标只由光滑权重重新进入。以上证明 (870)。扩散版直接用 \(F'=F\)。

## 2　把端点变化配对到每根真实边

先取含两个端点的固定四维开盒 \(D\)，\(G_D\) 为域外零 Dirichlet 标量 Green，\(\mathcal D\) 取所有至少一端在 \(D\) 的边。对 \(z=x,y\)，取 \(b^z(v)=G_D(v,z)\) 在域外延零。沿固定树从根到各顶点平移同一正交李基，在顶点 \(v\) 得 \(T_v^a\)。以 \(Z_z^a\) 表如下原边向量场，边 \(e=(v,w)\) 上取左乘方向
\[
        (Z_z^a)_e=b^z(v)T_v^a-b^z(w)\operatorname{Ad}(U_e)T_w^a .
\]
这正是沿顶点规范轨道的向量场。定义
\[
     P_x^a(H)=d\pi(T_x^a)H,\qquad P_y^a(H)=-H d\pi(T_y^a),\qquad
     \mathcal T(H)=
        \sum_{z,z'=x,y}G_D(z,z')\sum_a
                   \operatorname{Re}\langle P_z^a(H),P_{z'}^a(H)\rangle .
\]
由 \(G_D(x,y)\ge0\) 及两端 Casimir，
\[
       \mathcal T(H)\ge
           \mathcal C_\pi (G_D(x,x)+G_D(y,y)-2G_D(x,y))\|H\|^2 .
                                                                     \tag{871}
\]
对真实规变 \(Z_z^a F=\sum_{z'}G_D(z,z')P_{z'}^a(F)\)。此式只需在已有的方向取一阶，求导时没有再对方向本身求导。对单边热浴的 \(L^2\) 版本，可先在整个产品群用独立双不变光滑热核逼近 \(F\)，保留规变协变和幅度。先固定格令逼近参数趋零，以下各配对由分部积分保持。

取矩阵值边上场 \(W_e=\sum_{z,a}(Z_z^a)_e P_z^a(F')\)，含李代数方向下标，令 \(T=E\mathcal T(F)\)。则
\[
 \begin{split}
     \sum_e E\operatorname{Re}\langle\nabla_e F,W_e\rangle
                       &= T+O_D(\beta^{-1/2}),\\
            E\sum_e\|W_e\|^2
                       &= T+O_D(\beta^{-1/2}).
 \end{split}                                                       \tag{872}
\]
第一式直接用规范轨道等式和 (870)。第二式使用
\(\operatorname{Ad}(U_e)T_w^a-T_v^a=O_{L^2,D}(\beta^{-1/2})\)，由 (840) 对树圈成立。平坦替代后各内积恰为
\(\sum_e db^z(e) db^{z'}(e)=G_D(z,z')\)。余下固定项按 (870) 和有界性控制。这里两份颜色表使用同一根的框架，无需把远端乘法矩阵替换为恒等。

## 3　单边的系数六

扩散直接在 (872) 用 Cauchy。对单边，令 \(\nabla_e^*W_e\) 为只对该边坐标的真实条件散度。其条件均值为零。利用每根边只有六个面，得
\[
      \sum_e E\|\nabla_e^* W_e\|^2
                  \le 6\beta\sum_e E\|W_e\|^2+O_D(\sqrt\beta).
                                                                     \tag{873}
\]
确实在 (844) 的证明中只保留同一根的方向。该根原作用的对称二次导数在任一单位李方向至多六，每个单面至多一，因为 \(-\operatorname{Re}\operatorname{tr}(T^2 V)\le\|T\|^2\) 对酉 \(V\) 成立，迹用归一值。求和的 Hessian 项只读对称部分。其余项由 (870) 和固定树的有界导数控制。于是 (872) 第一式可写成
\(\sum_e E\operatorname{Re}\langle D_eF,\nabla_e^*W_e\rangle\)，Cauchy 后
\[
       (T+O_D(\beta^{-1/2}))^2
                 \le \langle F,BF\rangle[6\beta T+O_D(\sqrt\beta)] .
\]
取 \(T\) 的任意收敛子列，若极限为零只用非负性。否则除以 \(T\)。扩散的对应上端把 \(6\beta\langle F,BF\rangle\) 换为 \(\beta\langle F,AF\rangle\)。由 (871) 再让固定盒增大得到 (869)，Dirichlet 格林核用杀死游走的单调收敛。若端点间距趋于无穷，则在两端分别取不相邻的等半宽固定盒，各自树规和各自 Dirichlet 单源，(872) 没有交项，常数与两中心的具体平移无关。故得第二种情况。

## 4　原开路的未加权谱恰收敛到一点

对每条固定原路 \(S_0:x\to y\)，\(f=\pi(U_{S_0})\)，有
\[
 \boxed{\quad
         \langle f,{\bf1}_{\,\cdot\,}(\beta X) f\rangle
                  \ \Longrightarrow\
                  \delta_{\mathcal C_\pi R_4(x,y)/c_X},
                     \qquad X=B,A .
        \quad}                                                      \tag{874}
\]
特别地对每个固定 \(t\ge0\)，\(e^{-t\beta X} f\) 与
\(e^{-t\mathcal C_\pi R_4/c_X} f\) 的 \(L^2\) 差趋零。

先取固定盒中的最小能量单位流，由电势递减分解成简单路径表，记对应矩阵平均为 \(M\)。与真实固定路的 \(L^2\) 差由 (840) 至多 \(O_D(\beta^{-1/2})\)。由 (864) 的零次矩对有限线性组合的同一证明，
\[
           \beta\langle M,B M\rangle
                     \longrightarrow
                         \tfrac16\mathcal C_\pi\sum_e j_e^2 .
\]
\(j\) 为带符号的最小流。扩散同样取一阶导数而没有 \(1/6\)。用指数凸性给 \(\langle M,e^{-t\beta X}M\rangle\) 下端，再换回 \(f\)，放开固定盒。开盒最小能量趋于 \(R_4(x,y)\)，可按 [FLOW (7)](../spatial-perimeter67/FLOW.md) 的余弦基证明逐字取四个因子，低频半径 \(\eta\) 的误差为 \(O(\eta^2)\)。因此下极限至少为 \(e^{-t\mathcal C_\pi R_4/c_X}\)。

为得上端取 \(F=e^{-s\beta X/2} f\)。正 Markov 性给幅度一，协变性来自原律和各更新的规范等变。按谱单调，
\(\beta\langle F,XF\rangle\le\beta\langle f,X f\rangle=O(1)\)。
式 (869) 的误差可取与 \(s\ge0\) 一致，因为任意违反的 \(s_\beta\) 序列仍满足同样的假设。对
\(q(s)=\langle f,e^{-s\beta X}f\rangle\) 有
\(-q'(s)\ge(\mathcal C_\pi R_4/c_X)q(s)-o(1)\)，逐 \(s\) 积分给相匹配的上极限。两个 Laplace 值 \(t,2t\) 即得上述强逼近，亦由对 \(e^{-\lambda}\) 的一、二阶矩得到 (874)。闭路情形 \(x=y\) 直接用 \(f\to I\) 于 \(L^2\) 和 Markov 收缩，结论按 \(R_4(x,x)=0\) 解读。

(874) 本身不允许传递未截断的一阶矩。固定路当前的 \(\beta\langle f,B f\rangle\) 趋于 \(\mathcal C_\pi\|j_{S_0}\|^2/6\)，其中超过 (868) 的部分正是 (864) 非零频率的贡献。这两份测度对同一原场同时成立。
