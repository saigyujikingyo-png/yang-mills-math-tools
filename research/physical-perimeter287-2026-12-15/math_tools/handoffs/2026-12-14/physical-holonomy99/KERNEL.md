# 两路径在过渡区的全部有界距离窗

接 [LIMIT (20)](LIMIT.md)。\(\epsilon=\beta^{-1/2}\)，
\(C_R\) 为固定正交表示的 Casimir，\(M=3g_4 C_R\)。
\(\mathcal O\) 为固定有界开轴矩形。以 (21) 的正交 \(R_x\) 标架表示所有向量。
零外延 Dirichlet，有限网格上的 \(L^2\) 用 \(\epsilon^4\) 计。
把格向量作小立方常值延拓，记其等距嵌入为 \(J_\epsilon\)，
值于 \(L^2(\mathbb R^4)\)，并设 \(V_\epsilon=J_\epsilon R_\cdot^*\)。
连续核也以零延拓到整个空间。
对每个 \(t>0\) 和 \(u>0\) 有
\[
 \begin{split}
 V_\epsilon e^{-t L_\epsilon} V_\epsilon^*
       &\longrightarrow e^{-t L},\\
 V_\epsilon (u+L_\epsilon)^{-1} V_\epsilon^*
       &\longrightarrow (u+L)^{-1},
 \qquad L=-\Delta_{\mathcal O}^{\rm Dir} I+M .                     \tag{27}
 \end{split}
\]
热核为迹范数，预解为算子范数，收敛均依概率。
注意 \(L_\epsilon=\epsilon^{-2}H_U\)；这里的 \(L\) 指算子，开盒格半径另记 \(N\)。

**证明。** 任一热时间的迹由自由热核支配，
\(\operatorname{tr}e^{-tL_\epsilon}
 \le D|\Lambda_\beta|p_{t/\epsilon^2}(0)\le C_\mathcal O D t^{-2}\)，
\(D=\dim R\)。
有限能窗外的热迹因而由半时刻迹乘 \(e^{-tE/2}\) 控制，
预解尾按 \(1/(u+E)\) 控制。取正端点 \(E\) 避开极限谱，
按 (20) 证明末段对整个有限能窗作同时收敛，允许重根内旋转。
迹及算子两种范数均可先截后取极限。(27) 的热核还在固定正时刻
对迹范数的一切有限矩收敛，因上端确定。

## 1　远离格林核的对角

当两端在 \(\mathcal O\) 内的欧氏距离至少 \(r>0\) 时，
重标 \(L_\epsilon^{-1}\) 的核（格测度下）为
\[
             \epsilon^{-2} R_x^* G_U(x,y)R_y .                     \tag{28}
\]
它在该区域上的平方可积范数收敛于
\(G_{\mathcal O}^{M}(x,y)=\int_0^\infty p_t^{\mathcal O}(x,y)e^{-tM}\,dt\)
的对应核，收敛理解为两核之差的 \(L^2\) 范数趋零，
依概率且在均值中。
首先 \(\|e^{-tL_\epsilon}\|\le e^{-c_\mathcal O t}\)，
因为对模长取 Dirichlet 能量降低，自由第一根重标后有正下端。
所以热积分长尾按迹范数一致可去。
中段由 (27) 以及有界收敛。
对 \(0<t<t_0\)，若嵌入后的两点相距至少 \(r\)，格距至少 \(r/(2\epsilon)\)。
自由路径支配给移除近对角后的 HS 范数平方至多
\[
    C_n\epsilon^{-4}(1+t/\epsilon^2)^{-2}
              \min(1,[(t+\epsilon^2)/r^2]^n) .
\]
见 [SCALE §2](SCALE.md) 的自由尾。取 \(n=4\) 后开根并积分，
对固定 \(r\)，先取 \(\epsilon\to0\) 再取 \(t_0\downarrow0\) 得零。
连续自由核有同样结论。于是平方范数本身的积分也收敛。
这里不能在含对角的全盒上直接使用四维 HS 收敛。

## 2　原点壳的确定曲线

在 [BUBBLE](BUBBLE.md) 的普通圆内，取任意
\(0<r<R<\infty\) 固定，先令原格细到 \(\beta\to\infty\)，
要求四周期均为偶数且与 \(\sqrt\beta\) 的比趋无穷。对原点的 Dirichlet 盒取
\(N/\sqrt\beta\to\infty\) 且满足该页周期条件。
对任意固定表示，\(m_i^2\) 记 \(M\) 各个本征值，按重数计。
\[
 \boxed{\displaystyle
 \mathcal B_{r\sqrt\beta,R\sqrt\beta}
   \longrightarrow \frac{1}{8\pi^2}
       \sum_i\int_r^R [1-(m_i u K_1(m_i u))^2]\,\frac{du}{u}
                     \quad\text{在 }L^1 .}                          \tag{29}
\]
\(K_1\) 是修正 Bessel 函数，参数为零的系数按极限一处理。
开盒限制的变化可由自由路径控制；为获得**固定起点**的 \(L^1\)
收敛，还须处理格林核的逐行平方范数，单纯平均壳值不够。

具体取起点的平移 \(x\) 遍历 \([0,1]^4\) 的 \(\epsilon\) 网格。
移动整只开盒后，以原律平移不变性，
\(\mathcal B_{r/\epsilon,R/\epsilon}\) 到任一目标常数的
平均绝对误差与固定起点相同。在这些起点上把每个大盒换成
**同一**边长 \(2A/\epsilon\)、中心在零的开盒，\(A>4(R+2)\) 固定。
相差的路径都曾离开公共盒，到任一所需终点的自由核余量至多
\(C\epsilon^2/A^2\)，这是从首次退出点使用无限格核上端。
每个原核至多 \(C\epsilon^2/r^2\)，故绝对误差至多 \(C_{r,R}/A^2\)，逐场成立。
现在 (28) 的强核收敛给平方核的 \(L^1(dx\,dy)\) 误差趋零，
所以先对 \(y\) 求和再对 \(x\) 取绝对值也可以。
半径圆整引起的边界层在整个 \(x,y\) 积分中趋零，
可用自由上端。取 \(A\to\infty\)，连续自由核也有同阶退出误差。
在全空间，
\[
 \int_0^\infty (4\pi t)^{-2}e^{-u^2/(4t)-m^2t}\,dt
  ={1\over4\pi^2u^2}\int_0^\infty e^{-v-m^2u^2/(4v)}dv
  ={m u K_1(m u)\over4\pi^2u^2}.
\]
换变量、平方及径向积分给 (29)。
因目标不依赖平移起点，平均绝对误差的结论正好给原点的 \(L^1\) 收敛。
这还允许对原点取有限个不同方向的壳读数，每个分别控制。

## 3　从逐壳到有限部分

在上一节条件下取 \(R_\beta/\sqrt\beta\to\infty\)，
\(R_\beta/N\to0\)。令 \(D_*=\operatorname{rank} C_R\)，
\(i\) 只在 \(m_i>0\) 上求和。则在 \(L^1\) 中
\[
 \begin{split}
 \mathcal B_{1,R_\beta}-{D_*\over8\pi^2}\log(R_\beta/\sqrt\beta)
  &\ \longrightarrow\ {1\over8\pi^2}\sum_{m_i>0}
                   [\log m_i+\mathfrak c],\\
 \mathfrak c&=\int_0^1[1-(vK_1(v))^2]{dv\over v}
                   -\int_1^\infty (vK_1(v))^2\,{dv\over v} .
 \end{split}                                                        \tag{30}
\]
下尾由 [CROSS (19)](CROSS.md) 的几何和一致可去。
上尾中确定自由壳由 (3) 读出对数，协变部分由 (5) 在去不动子空间后
一致有界于任意反幂。中间段用 (29)，再将两端截点分别送零和无穷。
积分收敛也可由上面的 Laplace 积分直接验证，小 \(v\) 处分段到 \(v^2\)
给 \(1-vK_1(v)\le C v^2(1+|\log v|)\)，大 \(v\) 用指数衰减。
最后改变变量 \(v=m_i u\)，即得所列常数。
若 \(\mathfrak g\) 有中心，伴随表示在中心上的零贡献必须在取上尾前先消去。

## 4　有限部分可化成初等常数

记 \(E_1(s)=\int_s^\infty e^{-t}dt/t\)，
\(\gamma_{\rm E}=-\lim_{s\downarrow0}(E_1(s)+\log s)\)。
取 \(X,Y\) 独立率一指数变量，\(A=(X^{-1}+Y^{-1})/4\)。
由上面的 Laplace 表，
\[
 \int_\eta^\infty (vK_1(v))^2 {dv\over v}=\tfrac12 E E_1(\eta^2 A).
\]
\(\log A\) 绝对可积，且 \(E_1(s)+\log s\) 单增并在 \(s\ge1\)
只按对数增长，故可以取极限。
由 \(\int_0^\infty e^{-t}\log t\,dt=-\gamma_{\rm E}\)
及 \(\int_0^\infty te^{-t}\log t\,dt=1-\gamma_{\rm E}\)
（分部后从上面定义得到），有
\(E\log A=1+\gamma_{\rm E}-\log4\)。
代入 (30) 得
\[
                 \mathfrak c=\gamma_{\rm E}+\tfrac12-\log 2 .
\]
此常数与表示无关，表示的影响全部保留在各 \(m_i\)。
