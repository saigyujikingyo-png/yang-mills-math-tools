# 原 Wilson 条件估计传到整格及全部边界相位

沿用 [CUBE](CUBE.md)。周期格最短周长 \(n\)，格点数 \(V\) 为四个格周期的乘积。
仍用原周期场及其原 Wilson 概率。只对**测试颜色数组**复化后放任意四个单位复边界相位
\(\theta=(\theta_1,\dots,\theta_4)\)，即在覆盖格上沿第 \(i\) 轴移一周期就乘 \(e^{i\theta_i}\)。
原场、原面价及其分布都不随 \(\theta\) 改变。
令 \(H_\theta\) 为相应的 \(C_U^* C_U+A_U A_U^*\)。除非注明，常数只依赖群和表示。

## 1　只用一个确定的回推方向

置 \(m(y)=\max_i|X_i(y)|\)，
\(h(y)=|C_U X(y)|+|A_U^*X(y)|\)。记七个前驱
\[
 {\cal P}(y)=\{y-i:1\le i\le4\}\ \cup\ \{y-1+j:2\le j\le4\},
\]
其中 \(1\) 作为位移时专指第一根轴。则有逐场估计
\[
             m(y)\le C\left[h(y)+h(y-1)+\max_{z\in{\cal P}(y)}m(z)\right].
                                                                    \tag{N24}
\]
在 \(y-1\) 的三张 \(1j\) 面中，分别解出 \(X_j(y),\ j=2,3,4\)。
其系数是正交搬运，其余三边都在所列前驱。
在 \(y\) 的散度式中解出 \(X_1(y)\)，即得 (N24)。
相位只出现在酉因子上，可直接按覆盖格使用。

给定整数 \(1\le r\le n-1\)，令
\[
                 u_r=c_0\beta^{-L}e^{-r},\qquad
                 B_r=\{y:\sigma_y<u_r\}.
\]
取 \(L\ge K/\alpha\) 用 [CUBE (N23)](CUBE.md) 的常数，取 \(0<c_0\le1\) 充分小。
称 \(y\) 为例外点，若存在从 \(y\) 开始、共 \(r\) 个点的前驱路径，所有点均在 \(B_r\)。
例外点集 \(E_r\) 只依赖原场，和相位及测试向量无关。存在 \(c,C>0\) 使
\[
 \boxed{\quad
 \Pr(y\in E_r)\le C e^{-c r^2},\qquad
 m(y)\le C\beta^L e^{Cr}\max_{|z-y|_1\le 2r+4} h(z)
                              \quad(y\notin E_r).\quad}             \tag{N25}
\]
确实，前驱路径在覆盖格使 \(2y_1+y_2+y_3+y_4\) 严格下降，每步各坐标至多变一，
路径点在本周期格上互异。24 边集的重叠图度数有固定上界，故至少固定比例的点具有两两不交的边集。
用 (N23) 的乘积界及每步至多七个选择即得第一式。
其余点若 \(m(y)\) 需由 (N24) 回推，每一步取达到前驱最大值的点。
至多 \(r-1\) 步就遇到 \(\sigma_z\ge u_r\)，在该点用 (N22) 的局部形式即可。
若一开始便有这一性质，无需回推。

## 2　体积一致的低谱计数

所有 \(X\) 满足
\[
 \sum_{y\notin E_r}\sum_i |X_i(y)|^2
                  \le C\beta^{2L} e^{Cr} \langle X,H_\theta X\rangle .
\]
因为半径 \(2r+4\) 的球重叠数至多 \(C(1+r)^4\)，可并入指数。
取 \(\lambda_r=c_1\beta^{-2L} e^{-C_1r}\) 使右端的系数至多 \(1/(2\lambda_r)\)。
低谱子空间内的向量若在所有例外点的出边为零，就只能是零。故
\[
 \boxed{\begin{aligned}
 E\sup_\theta \#\{\lambda(H_\theta)\le\lambda_r\}
      &\le 4D\,E|E_r|\le C V e^{-c r^2},\\
 \Pr\{\inf_\theta\lambda_{\min}(H_\theta)\le\lambda_r\}
      &\le C V e^{-c r^2}.
 \end{aligned}}                                                     \tag{N26}
\]
这含全部颜色、极化和重数。两个上端不依赖周期比。第一行除以 \(V\) 后无需先控制整格最差点。

还可在 \(r\le n-1\) 固定时把 \(u_r\) 进一步改成 \(u_re^{-t}\)，\(t\ge0\)。
同一证明使 \(\lambda_r\) 换成 \(\lambda_r e^{-2t}\)，两行上端再乘 \(e^{-crt}\)。
因此每个固定实数 \(p\ge1\) 都有
\[
 \frac1V E\sup_\theta\operatorname{Tr}H_\theta^{-p}
           \le C^p e^{C p^2}\beta^{2Lp}\qquad (n\ge C(1+p)).        \tag{N27}
\]
选 \(r=\lceil C'(1+p)\rceil\) 使 \(cr>2p+1\)，对低谱计数按 \(e^{2pt}\) 分层积分，
其余直接用 \(\lambda_r^{-p}\)。几乎处处可逆也由 (N22)、(N23) 直接得到。
这里没有用离散谱的平均局域近似。

## 3　细化后的热迹与对数行列式

设四个物理边长固定正数，\(a\to0,\ \beta\asymp\log(1/a)\)。
这包括十月普通调参在各个固定物理盒上的细化。则任意 \(t>0,\ P>0\) 有
\[
 \boxed{\begin{aligned}
     E\sup_\theta\operatorname{Tr}\exp[-t H_\theta/a^2]&=o(a^P),\\
     E\sup_\theta|\log\det H_\theta-\log\det H_0|&=o(a^P).
 \end{aligned}}                                                     \tag{N28}
\]
更具体地，给任意 \(P\)，取 \(r=\lceil K_P\sqrt{\log(1/a)}\rceil\)。
由 (N26)，除一个概率 \(o(a^{2P+12})\) 的事件之外，
全部 \(H_\theta\) 的最小本征值至少
\(\lambda_r=\exp[-O_P(\sqrt{\log(1/a)})]=a^{o(1)}\)。
直接乘 \(4DV=O(a^{-4})\) 得第一行。

取固定 \(B>\sup\|H_\theta\|\)，有这样的 \(B\) 因为每行列只有有界多个有界块。
展开
\[
 \log\det H_\theta=4DV\log B
         -\sum_{j\ge1}\frac1j\operatorname{Tr}(I-H_\theta/B)^j.
\]
以边起点记位置，一次 \(H_\theta\) 每坐标至多位移二。
故 \(j<n/2\) 时，迹中的所有闭路在覆盖格也闭合，所有相位抵消。
在上述好事件上，余项模长至多 \(CV\,\lambda_r^{-1}e^{-c n\lambda_r}\)，
小于任意幂。例外事件上
\(\sup_\theta|\log\det H_\theta|\le C V+\sup_\theta\operatorname{Tr}H_\theta^{-1}\)。
后项平方至多 \(4DV\sup_\theta\operatorname{Tr}H_\theta^{-2}\)，
用 (N27) 及 Cauchy 即得第二行。无须给最小本征值加质量。

同理，在任一给定普通场上，限制 \(C_U^* C_U\) 的型到
\(A_U^*X=0\) 的闭子空间，其计数和热迹也满足 (N26)–(N28) 中的相应上端，
因为它是 \(H_\theta\) 的压缩。不能对该压缩直接套用有限传播的对数行列式证明。
常数在 (N28) 中允许依赖固定物理盒，不能据此交换原提取的极限次序。

## 4　用途及边界

(N26) 排除了沿真实场的低能**协变一形式**靠稀有退化点在物理尺度幸存，
包括任意平坦边界相位。作用仍是普通 Wilson 作用，没有用小场条件。
(N28) 的行列式给出冻结该场后的一类高斯积分对绕行相位的响应。
它尚不比较两只不同周长、分别按原律积分的普通配分函数。
还须面对作用二阶导数的有符号项及配置空间上的变化。
[负方向](NEGATIVE.md) 给出同一生产参数上无法丢掉前一项的定量例子。
[原热迹](BRIDGE.md) 单独处理物理对象，不借此冻结近似。
