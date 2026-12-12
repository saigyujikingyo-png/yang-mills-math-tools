# 有界坐标图上的共同方向方差

本页把 [GEOMETRY (2)](GEOMETRY.md) 的端片估计传给一大类非高斯律。允许任意有限个条件独立的盒。误差只乘导数预算和端片差，不按原读数范数或活跃盒数收取。

## 1　定理

用标准高斯的白化坐标 \(z=(z_k)\)，各块维数为 \(n_k\)。在开球的乘积
\(\Omega=\prod_k\{|z_k|<T_k\}\) 上，取概率律
\[
  d\mu=\prod_k c_k e^{-V_k(z_k)}(1-|z_k|^2/T_k^2)^\nu dz_k ,
  \qquad \nu\ge8.
\]
各 \(V_k\) 在闭球附近光滑。假定
\[
 \|\nabla^2 V_k-I\|\le\epsilon\le1/10,\qquad
 \|\nabla V_k(0)\|\le\epsilon T_k,\qquad
 \theta_k:=n_k/T_k^2+\epsilon^2\le1/4 .
\]
令
\[
   \eta=\epsilon+\max_k\big(2\nu/T_k^2+6\theta_k\big)+12/\nu.
\]
不要求所有坐标上的密度比接近一。令 \(U,V,W\) 为三个线性观测的行空间，分别作为首片、末片和增量信息，满足
\[
                   P_U P_W P_U\preceq P_U(I-P_V)P_U .                \tag{8}
\]
观测可含任意固定的仿射平移。若 \(\eta\le1/10\)，则对光滑 \(F\) 与任意 \(f(P_U z),g(P_V z)\) 有
\[
 \boxed{\quad
  \operatorname{Var}_\mu F
    \le (1+C\eta)\,E_\mu|P_{W^\perp}\nabla F|^2
      + C\big(\|F-f\|_{2,\mu}+\|f-g\|_{2,\mu}\big)^2 .
 \quad}                                                            \tag{9}
\]
常数为绝对常数。右边的投影在白化坐标下计算，将坐标换回去即 [GEOMETRY](GEOMETRY.md) 的共同导数二次型。这里假定 \(W\) 是逐块观测的直和。因此固定 \(P_W z\) 后各块的可行部分仍是球。

## 2　径向权产生的 Hessian

记 \(D=\nabla\)，\(D^*\) 是 \(\mu\) 的伴随，\(L=D^*D\)。下文先用光滑紧支撑函数。记总负对数密度的 Hessian 为 \(H\)，取一个块，略去下标，记 \(s=T^2-|z|^2,\ X=z/s\)。径向部分的 Hessian 为
\[
                  B=2\nu I/s+4\nu zz^*/s^2 .
\]
对任意向量场 \(a\)，把 \(X|a|^2\) 做加权分部积分，得
\[
 (2\nu-2)E |X|^2|a|^2
    +E\frac{z\cdot\nabla V}{s}|a|^2
  = n E\frac{|a|^2}{s}
        +2\operatorname{Re} E\langle a,D_X a\rangle .
\]
用 \(z\cdot\nabla V\ge |z|^2/2-\epsilon^2 T^2\)，
\(T^2/s=1+|z|^2/s\)，最后一项用 \(\nu/2,2/\nu\) 的平方和上界，得
\[
 \nu E |X|^2 |a|^2
 \le \theta E|a|^2+\frac2\nu E|D_k a|^2 .                           \tag{10}
\]
这里 \(D_k\) 只对当前块求导。因
\(B\preceq(2\nu/T^2+6\nu|X|^2)I\)，对各块只用各自对应的向量分量，得到
\[
 H\succeq(1-\epsilon)I,\qquad
 \left|E\langle a,(H-I)b\rangle\right|
                  \le\eta\|a\|_{H^1(\mu)}\|b\|_{H^1(\mu)}.          \tag{11}
\]
在半正的径向部分用加权 Cauchy，其他部分用 \(\epsilon\) 范数上界。这里和以下 \(H^1\) 范数平方是函数与一阶导数二范数平方之和，不含除以维数的系数。

## 3　边界与两个分部积分式

对光滑紧支撑标量 \(h\) 和向量 \(a\) 有
\[
 \begin{split}
 \|Lh\|_2^2 &= \|D^2h\|_2^2+E\langle Dh,H Dh\rangle,\\
 \|D^*a\|_2^2
    &\le \|Da\|_2^2+E\langle a,H a\rangle .
 \end{split}                                                       \tag{12}
\]
第一式展开 \(DLh=L Dh+H Dh\)。第二式展开 \(D D^*\) 后一阶项是
\(\sum_{ij}E(\partial_i a_j)\overline{(\partial_j a_i)}\)，由平方和上界得到不等式。于是 (11) 给
\[
    \|Dh\|_{H^1}\le(1-\epsilon)^{-1/2}\|Lh\|_2,\qquad
       \|D^*a\|_2\le\sqrt{1+\eta}\|a\|_{H^1}.                       \tag{13}
\]

**稠密性。** \(L C_c^\infty(\Omega)\) 在中心化二范数空间中稠密。为说明边界没有引入隐含条件，设 \(h\in L^2(\mu)\) 与该像正交。记光滑正密度为 \(\varpi\)。在内部，
\(\Delta(\varpi h)=\operatorname{div}(h\nabla\varpi)\) 以分布成立，故 \(h\) 在内部局部 \(H^1\)。确实将等式乘紧支撑光滑截断，可把截断乘 \(\varpi h\) 的 Laplace 写成局部二范数向量的散度加二范数函数，延零后取 Fourier 变换即可。用 \(\chi^2 h\) 测试其弱方程，得
\[
             E|D(\chi h)|^2=E|D\chi|^2 |h|^2 .
\]
取 \(\chi=\prod_k\min(1,s_k/\delta)\)。先在每个 \(s_k\le t\) 处再截为零，在 \(t<s_k<2t\) 过渡，再令 \(t\downarrow0\)。对固定 \(\delta\)，因 \(\chi\le s_k/\delta\)，过渡误差由常数乘 \(\int_{s_k<2t}|h|^2d\mu\) 控制。于是上述恒等式及 (10) 可用于 \(\chi h\)。具体地，过渡截断的右边在二范数中收敛，对任两个截断之差也用同一恒等式，左边给 \(H^1\) 收敛。

由 \(|D\chi|^2\le4\chi^2\sum_k|X_k|^2\)，再逐个块用 (10)，
\[
 E|D(\chi h)|^2\le\frac4\nu\Big(\sum_k\theta_k\Big)E|h|^2
                                     +\frac8{\nu^2}E|D(\chi h)|^2 .
\]
此处只需块数有限，常数不进入 (9)。吸收后用 (10) 和 Fatou 得 \(\int\sum_k|X_k|^2|h|^2d\mu<\infty\)。因此 \(\delta\downarrow0\) 时原恒等式右侧按支配收敛趋零，\(Dh=0\)，证毕。

稠密性同样适用于给定 \(P_W z\) 后的每个非空内部球乘积。此时半径可很小，(10) 的 \(\theta_k\) 不需要统一。对任一光滑势在固定闭球上的有限梯度上界 \(M_k\)，把
\((n_k+T_k M_k)/s_k\) 上控为 \(C_k+(\nu/4)|X_k|^2\)，因为逼近边界时后者的二次极点更强。前述分部积分仍给 (10)，只将第一项的 \(\theta_k\) 换成有限常数。于是稠密性证明照行。由 (12) 第一式和 \(H\succeq(1-\epsilon)I\)，对任意光滑 \(F\) 配 \(Lh\) 后取上确界，得到每条条件纤维上的 Poincaré，常数 \(1/(1-\epsilon)\)。积分即
\[
        E\operatorname{Var}(F\mid P_W z)
                \le (1-\epsilon)^{-1} E|P_{W^\perp}DF|^2 .          \tag{14}
\]

## 4　首片投影到增量上的误差

由 (8)，有线性收缩 \(J:W\to V^\perp\)，满足 \(P_U J=P_U|_W\)。事实上对 \(u\in U\)，
\((I-P_V)u\mapsto P_W u\)
是收缩，定义良好，先在定义域正交补取零，再取伴随即可。

取任一中心化的平方可积增量读数 \(q(P_W z)\)。用第 3 节取 \(Lh\to q\)，其中各个 \(h\) 都光滑紧支撑。写 \(Y=Dh\)，\(Z=P_{W^\perp}Y\)。由于 \(D^*Z\) 与任意增量读数正交，(13) 给
\[
   E\langle Z,D Lh\rangle
      = \langle D^* Z,Lh-q\rangle\longrightarrow0 .
\]
另一方面，用 \(DLh=L Dh+H Dh\) 展开，右侧为
\(\|Z\|_{H^1}^2+E\langle Z,(H-I)Y\rangle\)。由 (11)、(13)，
\[
       \limsup \|Z\|_{H^1}\le
                        \eta(1-\epsilon)^{-1/2}\|q\|_2 .             \tag{15}
\]
对首片函数 \(f\)，\(Y-Z=P_WY\) 与 \(J P_WY\) 在 \(U\) 上的投影相同，且 \(J P_WY\) 取值于 \(V^\perp\)。故
\[
      \langle f,Lh\rangle
        =\langle f-g,D^*(J P_WY)\rangle+
                             \langle f-Ef,D^* Z\rangle .
\]
此式先按光滑片函数作分部积分，任意平方可积函数按各自的边缘律逼近。对 \(q\) 取单位球上确界得到
\[
 \sqrt{\operatorname{Var} E[f\mid P_W z]}
 \le \sqrt{\frac{1+\eta}{1-\epsilon}}\,
                     \big(\|f-g\|_2+\eta\sqrt{\operatorname{Var} f}\big).
                                                                    \tag{16}
\]
将 \(f\) 换回 \(F\) 只另收 \(\|F-f\|_2\)，且
\(\sqrt{\operatorname{Var}f}\le\sqrt{\operatorname{Var}F}+\|F-f\|_2\)。
保留这一项的 \(\eta\) 因子，平方后与 (14) 相加，把不超过
\(2\eta^2(1+\eta)/(1-\epsilon)\) 倍的 \(F\) 方差移到左边，即得 (9)。全程没有以 \(\|F\|_\infty\) 或 \(\|F\|_2\) 上控被放大的误差。
