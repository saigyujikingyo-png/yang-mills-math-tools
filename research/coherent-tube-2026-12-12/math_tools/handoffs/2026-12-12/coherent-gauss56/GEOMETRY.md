# 时间增量、共同导数和离散半阶负范数

采用[多层传播](../coherent-tube/BLOCK.md)的几何。本文先给有限维、纵横分离的高斯结果。[有界图上的延拓](BARRIER.md)和[原作用小盒](WILSON.md)另证。内积按实坐标，复函数可对实部和虚部分别求和。梯度均相对未乘 \(\sqrt\beta\) 的坐标。

## 1　无需加性的端片判据

令 \(X_0,\ldots,X_d\) 为同一空间 Hilbert 空间上的全秩联合高斯向量，\(d\ge1\)，均值任意。写 \(K\) 为联合协方差，\(K_{ij}\) 为各块，\(Pz=(z,\ldots,z)\)，并记
\[
 \Delta=(X_1-X_0,\ldots,X_d-X_{d-1}),\qquad
 C=(P^* K^{-1}P)^{-1},\qquad
 D_{\rm same}F=\sum_{t=0}^{d}\nabla_{X_t}F .
\]
允许另有与全部 \(X_t\) 独立的高斯坐标 \(Y\)，一并放进 \(\Delta\) 内。对任意平滑联合读数 \(F\)，若
\[
                   C\succeq K_{0d}K_{dd}^{-1}K_{d0},                 \tag{1}
\]
则对任意平方可积首末片读数 \(f(X_0),g(X_d)\) 有
\[
 \boxed{\quad
  \operatorname{Var} F\le E\langle D_{\rm same} F,C D_{\rm same}F\rangle
                     +\big(\|F-f\|_2+\|f-g\|_2\big)^2 .
 \quad}                                                            \tag{2}
\]
尤其 \(F\) 可逐层读相邻两片和其间的时间键，只需端片近似本身读单片。若 \(F\) 是片读数均值，各层读数彼此二范数距离至多 \(\delta\)，可取首末读数，(2) 的余项至多 \(4\delta^2\)。[真实块 (1)、(7)](../coherent-tube/BLOCK.md) 中也可取原首末预测或它们同时裁剪、中心化后的读数，若 \(C_0-C_d=O(da)\) 则余项是 \(O(da)\)。

证明。给定 \(\Delta\) 后只剩同列共同平移。将沿 \(Pz\) 的精度写出，剩余的共同高斯参数协方差即 \(C\)。沿该条件律用标准高斯 Poincaré，得到 (2) 的第一项。为控制
\(\operatorname{Var} E[F\mid\Delta]\)，把联合高斯向量白化成标准向量 \(Z\)。用 \(U,V,W\) 分别表示 \(X_0,X_d,\Delta\) 的线性观测在白化坐标中的行空间，\(P_U,P_V,P_W\) 为正交投影。条件预测 \(X_0\) 的两个协方差依次是
\[
  \operatorname{Cov} E[X_0\mid\Delta]=K_{00}-C,\qquad
  \operatorname{Cov} E[X_0\mid X_d]=K_{0d}K_{dd}^{-1}K_{d0}.
\]
在 \(X_0\) 的标准化坐标上，(1) 正是
\[
             P_U P_W P_U\ \preceq\ P_U(I-P_V)P_U .                 \tag{3}
\]
这说明两个预测所用线性信息的平方和不超过首片本身。

记 \(A=P_U P_W P_U,\ B=P_U P_V P_U\)，限于 \(U\)。对 \(m\) 阶齐次 Hermite 分量 \(f_m\)，两个条件投影的平方和对应算子
\(A^{\otimes m}+B^{\otimes m}\)。确实，条件期望送
\(\exp(\langle h,Z\rangle-\|h\|^2/2)\)
至同式中 \(h\) 投影到所留空间的版本。按 \(h\) 展开并极化即可。对 \(m\ge1\)，由 (3) 和正算子张量的单调性，
\[
        A^{\otimes m}+B^{\otimes m}
          \preceq (I-B)^{\otimes m}+B^{\otimes m}\preceq I.
\]
后一式按 \(B\) 自身的正交特征基计算，前一步不要求 \(A,B\) 对易。故
\[
 \operatorname{Var}E[f\mid\Delta]\le E\operatorname{Var}(f\mid X_d)
                                                \le\|f-g\|_2^2 .
\]
投影收缩和三角不等式证 (2)。独立盒的直积保留 (1)，故不收活跃盒数费用。

## 2　开链，允许两侧附加边界

设时间精度为 \(\beta(-\Delta_t+A)\)，\(A\) 是空间非负自伴矩阵，各时间层相同。在每个空间本征值 \(\lambda\) 下，记
\[
       \omega=\operatorname{arcosh}(1+\lambda/2).
\]
先取 \(\lambda>0\)。所读时间窗以外的两侧独立条件链积分后，可使窗口内该模的二次型（略去 \(\beta\)）为
\[
 \mathcal Q(z)=\sum_{t=0}^{d-1}\left[
 (z_{t+1}-z_t)^2+\frac{\lambda}2(z_t^2+z_{t+1}^2)\right]
       +\sinh\omega\,(l z_0^2+r z_d^2),\qquad l,r\ge0 .            \tag{4}
\]
包括两个固定端点外各有一格的 Dirichlet 链，此时
\(l=r=\coth\omega\)。若到两个固定端点的距离为 \(s_-,s_+\)，则分别为 \(\coth(s_-\omega),\coth(s_+\omega)\)。整条无限时间链对应 \(l=r=1\)。完整自由端点且每点各有 \(\lambda z_t^2\) 时 \(l=r=\tanh(\omega/2)\)。这些公式只涉及二次部分，冻结值带来的均值不用限制。

给定 \(z_0,z_d\)，内点的能量极小延拓按 \(\sinh((d-t)\omega)\) 和 \(\sinh(t\omega)\) 线性插值，分母 \(\sinh(d\omega)\)。代回得到端点精度为
\[
  \beta\sinh\omega
   \begin{pmatrix}
 l+\coth(d\omega)&-1/\sinh(d\omega)\\
 -1/\sinh(d\omega)&r+\coth(d\omega)
   \end{pmatrix}.
\]
故记 \(c=\cosh(d\omega),s=\sinh(d\omega)\)，有
\[
 \frac{C^{-1}}{\beta\sinh\omega}=l+r+2d\tanh(\omega/2),\qquad
 \frac{K_{00}^{-1}}{\beta\sinh\omega}
             =l+\frac{rc+s}{c+rs},\qquad
 \rho^2=\frac{K_{0d}^2}{K_{00}K_{dd}}
             =\frac1{(c+ls)(c+rs)} .
\]
因
\[
 (c+ls)\{(l+r)c+(1+lr)s\}
                  \ge l+r+d\omega\ge l+r+2d\tanh(\omega/2),
\]
有 \(C/K_{00}\ge\rho^2\)，即 (1)。零模且精度正定时可取连续极限。特别地当 \(l,r\ge1\)，
\[
        C\preceq \frac1\beta
           [d A+\sqrt{A(A+4I)}]^{-1}
             \preceq \frac1{2\beta} A^{-1/2}.                     \tag{5}
\]
式中先在每个模式核对标量次序。若 \(l=r=\coth\omega\)，更有精确式
\[
                           C=\frac1\beta[(d+1)A+2I]^{-1}.           \tag{6}
\]
其中两个单位来自未读的两侧固定层。注意 (5) 在任意自由边界下不自动成立。时间很短的自由端点零附近模可有量级 \(1/(\beta(d+1)\lambda)\)。

## 3　周期时间和非零空间模

时间圆长 \(L\)，\(1\le d\le L/2\)。对单个空间模，\(\lambda>0\)，写 \(a_0=\omega/2\)，则
\[
 K_{00}=\frac{\coth(L a_0)}{2\beta\sinh\omega},\qquad
 \rho=\frac{\cosh((L-2d)a_0)}{\cosh(L a_0)},\qquad
 C^{-1}=\beta\{d\lambda+2\sinh\omega\tanh((L-d)a_0)\}.
\]
端点协方差可将无限链核 \(e^{-\omega |t|}/(2\beta\sinh\omega)\) 作周期叠加，最后一式对剩下的 \(L-d\) 条边用 (4) 的固定同端值插值即得。取
\(v=\tanh(d a_0),u=\tanh((L-d)a_0)\)，有 \(0<v\le u<1\)，
\[
 \frac C{K_{00}}=\frac{u+v}{(1+uv)(u+d\tanh a_0)},\qquad
 \rho=\frac{1-uv}{1+uv}.
\]
由 \(d\tanh a_0\le\operatorname{artanh}v\le v/(1-v^2)\)，
\((1-uv)(u+d\tanh a_0)\le u+v\)，故
\(C/K_{00}\ge\rho\ge\rho^2\)，证明 (1)。在四轴等长的周期格上，若 \(A\) 是空间标量格 Laplace 在常数正交补上的限制，最小本征值 \(4\sin^2(\pi/L)\)。因此 \(L a_0\) 有绝对正下端，且
\[
          C\preceq K_{00}\preceq \frac{C_*}{\beta}A^{-1/2}.
\]
同样适用于与空间 Laplace 对易的无散度子空间。未去除的空间零模需按它自己的 \(C\) 付款，完全自由的四维整体零模没有归一高斯律。

## 4　逐列先取绝对值

取 Dirichlet 或无限时间，空间 \(A\) 为有非负热核的正矩阵，典型例子是标量格 Laplace 配至少一条 Dirichlet 轴。多个方向或颜色可逐项取同一空间几何。记
\(g_e=\sum_t|\nabla_{X_{t,e}}F|\)。若 \(F\) 只读空间场，任意联合 \(F\) 无需端片条件即有
\[
            \operatorname{Var} F\le\frac1{2\beta} E
                           \langle g,A^{-1/2}g\rangle .             \tag{7}
\]
用联合高斯 Poincaré，其逆精度由
\(\beta^{-1}\int_0^\infty e^{s\Delta_t}\otimes e^{-s A}\,ds\)
给出。被杀的时间游走核逐项不超过无限时间核，后者由 Fourier 积分不超过零距离值。剩下的空间核是
\((\beta\sqrt{A(A+4I)})^{-1}\) 的非负核。在逐列取模之后，再用算子次序得到 (7)。若先限制到与全精度对易的无散度子空间，可先用未限制的逆精度作二次型上界，再采用同一热核证明。周期空间去掉零模后，热核逐项正性会丢失，不沿用这个取模步骤。

## 5　为什么仍须处理长波

取空间周期 \(L=R/a\)，在非零横向模 \(k=(1,0,0)\) 上读归一首分量 \(Z_t=X_t/\sqrt{K_{00}}\)，或读同一空间模三种独立颜色的标准向量。三色读数
\[
            f_t=\cos(|Z_t|)-E\cos(|Z_t|)
\]
有固定非零方差、有界、对三色同时旋转不变。若 \(d=o(L)\)，则
\(\|f_t-f_s\|^2\le 6(1-\rho_{|t-s|})=O(d/L)\)，故均值 \(F\) 仍有固定正方差下端。另一方面，按该空间模的实正交归一方向逐边微分，三角不等式给
\[
       \beta^{-1} E\sum_e
          \left(\sum_{t=0}^d|\nabla_{X_{t,e}}F|\right)^2
           \le (\beta K_{00})^{-1}\le C/L=Ca/R .
\]
所以仅从这些高斯假设，去掉 \(A^{-1/2}\) 后不能有体积一致的 \(ca\) 下界。例中没有非线性 Wilson 的局部规范轨道，故这是对高斯输入强度的边界。实际原律小盒控制中的其余全局变量仍需独立论证。
