# 三维矩阵热迹的有限部分和过渡处的交叉

本页只使用矩阵热核 [LIMIT (L2)、(L3)](LIMIT.md) 和
[第 104 轮 §4.2、§12 的球面计算](../physical-curvature104/README.md)。
不让 (M2) 的 \(o(1)\) 与下文的小时间极限交换。

## 1　无量纲算子

\(D=3\) 时李括号为 \(\lambda>0\) 倍向量积。
在 (M1) 令 \(Q=(V_s\lambda)^{-1/3}X\)，取
\[
 {\cal H}_\times=\tfrac12\left(-\Delta_X+\sum_{i<j}|X_i\times X_j|^2\right),\qquad
 Z_\times(s)=\operatorname{Tr}_{L^2(\mathbb R^{3\times3})^{SO(3)}}
                                e^{-s{\cal H}_\times}.
\]
(M1) 每份与 \((\lambda^2/V_s)^{1/3}{\cal H}_\times\) 的相应限制酉等价。
由 \(C_{\rm ad}=2\lambda^2\) 和 \(c_G=11\lambda^2/(12\pi^2)\)，
在时间 \(u H^{1/3}t\) 上矩阵热迹的自变量为
\(s=t(12\pi^2/(11V_s))^{1/3}\)，各份相同，表示的颜色尺度相消。

令 \(\gamma_{\rm E}\) 为 Euler 常数。精确到常数项有
\[
 \boxed{\displaystyle
 Z_\times(s)=\frac{s^{-9/2}}{4\sqrt{2\pi}}\left[
          \frac34\log(1/s)+\frac{\gamma_{\rm E}+\log 2}{4}
                              +o(1)\right]\quad (s\downarrow0).}     \tag{T1}
\]
这里取整个 \(SO(3)\) 的同时旋转投影。
若仅用中心元作时间投影，所得算子没有该式的幂和常数。

## 2　内区和四向量积分

记 \(C(X)^2=\sum_{i<j}|X_i\times X_j|^2\)，对四列也用同样记法。
令 \(\varepsilon=s^{3/4}\)，取 \(3\times3\) 个独立单位偏差布朗桥 \(B(r)\)，\(0\le r\le1\)。
(L2) 中把起点缩放成 \(s^{-1/4}X\)，则
\[
\begin{split}
 Z_\times(s)&=(2\pi)^{-9/2}s^{-9/2} I(\varepsilon),\\
 I(\varepsilon)&=\varepsilon^{-3}\int dX\int_{SO(3)} dg\
       e^{-E^2/2}\,{\mathbb E}
       \exp\!\left[-\tfrac12\int_0^1 C(W(r))^2\,dr\right],\\
    E&=|(g-I)X|/\varepsilon,\qquad
    W(r)=X+r(g-I)X+\varepsilon B(r).
\end{split}                                                         \tag{T2}
\]
这里 \(|\cdot|\) 取 Frobenius 范数，\(dg\) 为概率 Haar。
先在最大奇异值 \(\|X\|_{\rm op}\le R_0\) 上固定 \(R_0\)。
令 \(g=\exp(\varepsilon Y\times)\)，\(|Y|\le\pi/\varepsilon\)。
在此球内 Haar 密度除 \(\varepsilon^3\) 为
\((8\pi^2)^{-1}\operatorname{sinc}^2(\varepsilon|Y|/2)\)，
且 \(E\ge c|Y\times X|\)，其中按列作叉积。
因每列在 \(Y^\perp\) 中有两个实方向，
\(\int_{\|X\|_{\rm op}\le R_0}e^{-c|Y\times X|^2}dX\le C_{R_0}(1+|Y|)^{-6}\)。
支配收敛给内区极限
\[
          \frac1{8\pi^2}
          \int_{\|X\|_{\rm op}\le R_0} e^{-C(X,Y)^2/2}\,dX\,dY.     \tag{T3}
\]

对四列共同半径 \(\rho=|(X,Y)|\)，先只取 \(\rho\le R_0\)。
第 104 轮 §4.2、§12 取向量积系数一给出其值
\[
 \frac{S_0}{8\pi^2}(\log R_0+\kappa_1+o(1)),\qquad
 S_0=32\pi^6,\quad
 \kappa_1=\tfrac14(\gamma_{\rm E}+\log 2)-1 ,
                       \qquad R_0\to\infty .
\]
还要加 \(\rho>R_0,\ \|X\|_{\rm op}\le R_0\) 的余段。
在 \(S^{11}\) 取有限测度
\[
 d\mu_\rho(\omega)=S_0^{-1}\rho^{12}e^{-\rho^4 C(\omega)^2/2}d\omega .
\]
同一球面计算给它弱收敛到 \(\omega=v a^\top\) 的概率，
\(v,a\) 独立均匀于 \(S^2,S^3\)。
设 \(f(\omega)\) 为前三列的算子范数。
余段除 \(S_0/(8\pi^2)\) 后等于
\(\int_1^\infty\mu_{R_0 h}\{f\le1/h\}\,dh/h\)。
在 \(h\ge4\) 的区域，最后一列长度至少 \(1/2\)。
以它的方向及另外三列为坐标，球面密度有界。
三列沿它的平行分量体积至多 \(C h^{-3}\)，
六个垂直分量由 \(C(\omega)^2\) 所含与末列的叉积给出 \(O(\rho^{-12})\) 的高斯体积。
故有 \(C h^{-3}\) 的可积支配。
极限为
\[
       {\mathbb E}_{a\in S^3}[-\tfrac12\log(1-a_4^2)]
                =\log 2-\tfrac12 .
\]
末式由 \(\int_0^\pi\sin^\alpha\theta\,d\theta\) 在 \(\alpha=2\) 求导得到。
所以 (T3) 为
\[
       4\pi^4(\log R_0+\kappa_1+\log2-\tfrac12+o(1)).             \tag{T4}
\]

## 3　外区沿最大奇异方向的坐标

除零测集，取唯一最大奇异值 \(R>R_0\)，
\[
          X=R v a^\top + R^{-1}Y,\qquad
      v,a\in S^2,\quad Y\in v^\perp\otimes a^\perp,\quad
      \|Y\|_{\rm op}< R^2 .
\]
方向对 \((v,a)\) 有同时负号的两重性。以各自正交基把 \(Y\) 写成 \(2\times2\) 阵。
(T2) 对左右旋转都不变，含右侧对列的旋转，因为 \(C^2\) 是二阶子式的平方和。
可固定 \(v=a=e_1\) 后取体积
\[
        8\pi^2 J_R(Y)\,dR\,dY,\qquad
        J_R(Y)=\det(I_2-R^{-4}Y^\top Y)\in[0,1].
\]
确实第一列和第一行的四个非对角分量对两方向的切向微分为
\(\left(\begin{smallmatrix}R I&-Y/R\\-Y^\top/R&R I\end{smallmatrix}\right)\)。
其行列式中的 \(R^4\) 被正常方向 \(dY\) 的 \(R^{-4}\) 抵消。
剩余角体积为 \(|S^2|^2/2\)。

令 \(g\) 先在 \(v^\perp\) 上转 \(O_\theta\)，再以最短旋转把 \(v\) 变成 \(gv\)。
第二次旋转用球面指数坐标 \(\varepsilon z/R\)，\(z\in\mathbb R^2\)。
记 \(q=\varepsilon R,\ \alpha=q|z|/R^2\)，\(0\le\alpha<\pi\)。
由 \(gv\) 球面均匀且剩下的圆周角均匀，
\[
        dg=\frac{\varepsilon^2}{8\pi^2 R^2}
                       \operatorname{sinc}(\alpha)\,dz\,d\theta .
\]
于是 (T2) 的外区为
\[
 \int_{R_0}^{\infty} F_\varepsilon(R)\frac{dR}{R},\qquad
 F_\varepsilon(R)=\frac1q
     \int J_R(Y)\operatorname{sinc}(\alpha)
       e^{-E^2/2}\,{\mathbb E}e^{-\frac12\int C(W)^2}\,dY\,dz\,d\theta .
                                                                  \tag{T5}
\]
积分域为上述 \(Y,z\) 的限制和 \(0\le\theta\le2\pi\)。

把 \(Y\) 的两列零扩张到 \(v^\perp\subset\mathbb R^3\)，记此嵌入为 \(U\)。
令
\[
 \begin{split}
       D_0^2&=|z|^2+|(O_\theta-I)Y|^2/q^2,\\
       Y_q(r)&=Y+r(O_\theta-I)Y+q B_\perp(r),
 \end{split}
\]
其中 \(B_\perp\) 是 \(B\) 的右下 \(2\times 2\) 块。
定义 \(F(q)\) 为 (T5) 中放开 \(Y,z\) 限制、将两 Jacobian 置一、
把 \(E^2,C(W)^2\) 换成 \(D_0^2,|Y_q|^2\) 后所得的函数。
下面证明
\[
 \int_{R_0}^\infty F_\varepsilon(R)\frac{dR}{R}
       =\int_{\varepsilon R_0}^\infty F(q)\frac{dq}{q}
                         +O(R_0^{-1})+o_{\varepsilon\downarrow0}(1). \tag{T6}
\]

## 4　误差在整个交界区可积

先证统一上端。第一列给 \(E\ge 2R\sin(\alpha/2)/\varepsilon\ge c|z|\)。
另外两列的端点差除 \(\varepsilon\) 后为 \((g UY-UY)/q\)，
与 \(U(O_\theta-I)Y/q\) 相差至多 \(C |z|\,|Y|/R^2\le C'|z|\)，
故 \(cD_0\le E\le C D_0\)。
记 \(M_B=\sup_{r\le1}|B(r)|\)。有
\[
     e^{-E^2/2}{\mathbb E}e^{-\frac12\int C(W)^2}
                 \le C \exp[-c(D_0^2+|Y|^2/(1+q^2))].             \tag{T7}
\]
确实 \(C(X)\ge |Y|\)，而
\[
 |C(W)-C(X)|\le C\big(q(E+M_B)+q^2(E+M_B)^2/R^2\big)
\]
是各叉积的双线性估计，\(C\) 取平方和的平方根。
若 \(q(E+M_B)\le c_1 |Y|\)，取 \(c_1\) 小，右侧至多 \(|Y|/2\)，
用 \(|Y|\le\sqrt 2 R^2\)。余下事件由端点的高斯和偏差桥最大值尾控制，
即证 (T7)。同样估计对替换后的积分成立，直接用
\(|Y_q(r)-Y|\le q(D_0+M_B)\)。

当 \(q\le1\)，角度的上端
\[
       q^{-1}\int_0^{2\pi}
           e^{-c\sin^2(\theta/2)|Y|^2/q^2}\,d\theta
                          \le C/|Y|
\]
在四维 \(Y\) 原点可积，结合 (T7) 得一致有限上端。
把 \(D_0+|Y|+M_B>R^{1/8}\) 的部分截去，只损失 \(C e^{-c R^{1/4}}\)。
对 \(M_B\) 大的事件可把 (T7) 与直接的偏差桥尾上端取几何平均，
故仍有同样的角度积分。保留域自动满足原来的 \(Y,z\) 限制。
其上两 Jacobian 的乘积与一相差 \(O(R^{-4+1/4})\)，
\(E^2-D_0^2=O(R^{-2+3/8})\)，第一列端点用
\(|z|^2\operatorname{sinc}^2(\alpha/2)\)。
路径第一列是 \(R v+O(R^{-1+1/8})\)，其余两列为 \(O(R^{-1+1/8})\)。
后两列在 \(v^\perp\) 上的投影乘 \(R\) 后为
\(Y_q(r)+O(R^{-2+2/8})\)，误差来自第二次旋转。
所以
\[
       C(W(r))^2=|Y_q(r)|^2+O(R^{-2+3/8}+R^{-4+4/8})
\]
对整条路径成立。良域的指数相对误差因而为 \(O(R^{-1})\)，
该域积分已有统一上端。得到
\(|F_\varepsilon(R)-F(q)|\le C/R\) 于 \(q\le1\)，可以积过全部交界区。

在 \(q\ge1\) 还需要对 \(q\) 的尾。先固定第一列的整条桥，它从 \(R v\) 到 \(R gv\)。
前 \(1/8\) 时间内，除概率 \(C e^{-c R^2/\varepsilon^2}\) 的事件，
这条列的模至少 \(R/2\)。对第二列仅保留与第一列的叉积势能。
同 [LIMIT §1](LIMIT.md)，第二列的自由桥乘它的端点因子
\(e^{-E_2^2/2}\) 在前 \(1/8\) 可按自由布朗运动作上端，余段的
\((2\pi\varepsilon^2)^{-3/2}\) 由端点核的归一抵消。
每个 \(1/q\) 长块的自由协方差为
\(\varepsilon^2\min(r,r')I_3\)，与叉积平方型的乘积迹至少为
\(c\varepsilon^2 R^2/q^2=c\)。
可按 (L1) 用任意等距细分点的配方证明，再取连续极限。
每块给固定小于一的上端，故 (T7) 左侧还至多 \(C e^{-cq}\)，
因为 \(R^2/\varepsilon^2\ge q\) 对 \(R\ge1,\ \varepsilon\le1\) 成立。
与 (T7) 取几何平均，积分得 \(F_\varepsilon(q/\varepsilon)\le C q^3 e^{-cq}\)。
对每个固定 \(q\ge1\)，由 (T7) 和逐点的路径展开可直接作支配收敛。
对 \(q\ge1\) 再积分，合并小 \(q\) 界，证 (T6)。

## 5　外积分的闭式

先积 \(z\) 得 \(2\pi\)。对 \(Y\) 的积分是四个实谐振子的扭迹乘自由核归一，
\[
 \begin{split}
 &\int_{\mathbb R^{2\times2}} e^{-|O_\theta Y-Y|^2/(2q^2)}
                 {\mathbb E}\exp[-\tfrac12\int_0^1 |Y_q(r)|^2dr]\,dY\\
 &\hspace{35mm}=\frac{(2\pi q^2)^2}{[2(\cosh q-\cos\theta)]^2}.
 \end{split}
\]
可直接验证单时长热核
\[
 (2\pi q\sinh q)^{-2}
   \exp\!\left(-\frac{(|Y|^2+|Y'|^2)\cosh q-2Y\cdot Y'}{2q\sinh q}\right)
\]
满足 \(-q^2\Delta/2+|Y|^2/2\) 的热方程及初值，
验证时把 \(\sinh q,\cosh q\) 内的 \(q\) 换成 \(qt\)。
取 \(Y'=O_\theta Y\) 后作普通高斯积分即得上式。
由 \(\int_0^{2\pi}(\cosh q-\cos\theta)^{-2}d\theta=2\pi\cosh q/\sinh^3 q\)，
\[
 \begin{split}
 F(q)&=4\pi^4 q^3\frac{\cosh q}{\sinh^3 q},\\
 \int_\xi^\infty F(q)\frac{dq}{q}
    &=4\pi^4\left[\frac{\xi^2}{2\sinh^2\xi}+\xi\coth\xi-\log(2\sinh\xi)\right]\\
    &=4\pi^4\big[\log(1/\xi)+\tfrac32-\log2+o(1)\big].
 \end{split}
\]
在 (T6) 取 \(\xi=\varepsilon R_0\)，加 (T4)，先 \(\varepsilon\downarrow0\)，
再 \(R_0\to\infty\)。两处截断常数
\((\log2-1/2)+(3/2-\log2)=1\)，故
\[
        I(\varepsilon)=4\pi^4[\log(1/\varepsilon)+\kappa_1+1+o(1)] .
\]
由 (T2) 即为 (T1)。

## 6　过渡的两时长费用

令 \(A_0=\log(33/(2\sqrt{32}))\)，
\(J_\times(s)=\tfrac12\log[Z_\times(s) Z_\times(32s)]-\log Z_\times(33s/2)\)。
有限份数和共同真空能都相消，(T1) 直接给
\[
   J_\times(s)=\tfrac92 A_0+
        \frac{A_0+o(1)}{\log(1/s)}\quad (s\downarrow0),\qquad
   J_\times(s)\longrightarrow0\quad (s\to\infty).                    \tag{T8}
\]
第二式由离散谱和有限基态重数。
若原格已取得 [LIMIT (L5)](LIMIT.md)，
在 \(r=tH^{1/3}\) 时的 \(J_u(r)\) 就趋于
\(J_\times(t(12\pi^2/(11V_s))^{1/3})\)。
而 [第 104 轮](../physical-curvature104/README.md) 的 \(J_M(r)\to9A_0/2\)。
故可取固定 \(0<t_-<t_+<\infty\)，在两端得到相反的严格符号，
并在 \([t_- H^{1/3},t_+H^{1/3}]\) 内有交叉。
不主张该区间内唯一交叉，也未排除更早的交叉。
这一推论只需先选两个固定的 \(t_\pm\)，无需把 (M2) 延到随 \(H\) 趋零的 \(\tau\)。

常数还有一项核对。将 \(s=t(12\pi^2/(11V_s))^{1/3}\) 代入 (T1) 括号，得
\[
   -\tfrac34\log t+\tfrac14\log V_s+
                   \tfrac14(\gamma_{\rm E}+\log(11/(6\pi^2)))+o(1).
\]
它与第 104 轮 (52)、(55) 的 \(P_0+c_r\) 中代入 \(r=tH^{1/3}\)
所得**表达式**相符。该轮 (54) 未覆盖这一增长率，本页没有从那里外推误差。

## 7　较高维时的原点主项

若 \(D>3\)，记 \(N_F\) 为 \(F\) 内两两交换的有序四元组数，
\(C(B)^2=\sum_{i<j}|[B_i,B_j]|^2\)，按列数取三或四个变量。
有
\[
 \boxed{\displaystyle
 \operatorname{Tr} e^{-s{\bf H}}
     \sim V_s^{D/2}s^{-3D/2}(2\pi)^{-3D/2}
                \frac{N_F}{\operatorname{vol}G}
                     \int_{\mathfrak g^4}e^{-C(B)^2/2}\,dB .}       \tag{T9}
\]
此积分的收敛用 [R91 VOLUME §§2、3](../../2026-12-13/physical-renorm91/VOLUME.md)。
这里的 \({\bf H}\) 用原度量和 (M1) 的体积，\(s\) 未改成 §1 三维的无量纲时间。

在 (L2) 令 \(Q=(sV_s)^{-1/4}X,\ \varepsilon=s^{3/4}V_s^{-1/4}\)。
每份的迹是 \(V_s^{D/2}s^{-3D/2}(2\pi)^{-3D/2}\) 乘
\[
  \int dX\,\varepsilon^{-D}
       \int_{K_f} e^{-E^2/2}\,{\mathbb E}
             \exp[-\tfrac12\int_0^1 C(W)^2]\,dg,
\]
\(E,W\) 如 (T2)，其中 \(g\) 的作用改成伴随作用，\(dg\) 为 \(K_f\) 概率 Haar。
令 \(q=\varepsilon|X|\)。由
\[
 |C(W)-C(X)|\le C\left[q(E+M_B)+\varepsilon^2(E+M_B)^2\right],
       \qquad C(X)\le C |X|^2,
\]
同 (T7) 可取上端 \(C e^{-c(E^2+C(X)^2/(1+q^2))}\)。
又在 \(q\ge1\) 取 \(X\) 的最长列，其范数 \(\ge |X|/\sqrt3\)，
与另一列作 §4 的前 \(1/8\) 分块。因
\(\operatorname{Tr}\operatorname{ad}(Y)^\dagger\operatorname{ad}(Y)\ge c|Y|^2\)，
另得 \(C e^{-c q}\) 上端。合并给任意 \(N\) 的
\(C_N e^{-c'E^2}(1+C(X)^2)^{-N}\)。

紧群上有一致界
\[
   \varepsilon^{-D}\int_{K_f} e^{-c' E^2}\,dg
         \le C\int_{\mathfrak g}e^{-c''|[Y,X]|^2}\,dY=:G_0(X).
\]
用有限个闭小球覆盖 \(K_f\)。每球取使
\(|\operatorname{Ad}g X-X|\) 最小的 \(g_*\)，
则 \(|\operatorname{Ad}(g_*^{-1}g)X-X|\le2|\operatorname{Ad}g X-X|\)。
剩下在恒等元邻域用 \(g_*^{-1}g=\exp(\varepsilon Y)\)，
位移至少为 \(c\varepsilon |[Y,X]|\)，得到此式。
\(G_0\) 为 \(-D\) 次齐次。由四列积分有限及缩放，
\(\int e^{-a C(X)^2}G_0(X)dX=C a^{-D/2}\)。
对 \(a>0\) 积 Gamma 权，得 \((1+C(X)^2)^{-N}G_0(X)\)
在 \(N>D/2\) 时可积。

几乎每个三元组 \(X\) 在 \(K_f\) 下的稳定子为 \(K_f\cap F\)。
确实在任意 \(g_0\notin F\) 附近，元素可写成
\(u g_0\exp Y\,u^{-1}\)，其中 \(Y\) 在 \(g_0\) 的李中心化子 \(\mathfrak k_0\) 内，
由共轭方向微分和中心化子方向的正交分解可知。
对小 \(Y\)，\(\operatorname{Ad}(g_0\exp Y)\) 的不动子空间包含于 \(\mathfrak k_0\)，
因为在正交补上原来离特征值一有正距离，且两伴随作用交换。
故这一区域中某个元素固定的三元组落在
\(\bigcup_u\operatorname{Ad}u\,\mathfrak k_0^3\)。
写 \(k_0=\dim\mathfrak k_0<D\)，用 \(G/C_G(g_0)\) 的局部截面参数化，
维数至多 \(D-k_0+3k_0<3D\)。可数覆盖即得断言。

因此对几乎每个固定 \(X\)，只有 \(K_f\cap F\) 的小邻域留下贡献。
各处 \(g=f'\exp(\varepsilon Y)\) 的极限密度为
\(dY/\operatorname{vol}K_f\)，用前述可积上端和局部位移下端得
\[
 \frac{|K_f\cap F|}{\operatorname{vol}K_f}
       \int_{\mathfrak g^4}e^{-C(B)^2/2}dB .
\]
最后 \([G:K_f]\) 是三元组轨道大小，
\(|K_f\cap F|\) 是整圈三元组给定后第四个有限元可选数目，
对 \([f]\) 求和得到 \(N_F/\operatorname{vol}G\)，证 (T9)。
