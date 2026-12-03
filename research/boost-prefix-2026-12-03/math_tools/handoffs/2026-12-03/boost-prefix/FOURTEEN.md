# 原 Wilson 两个近时距只需十四次面多项式

这是对[探索组高角色构造](../corner-team/seed25-explore.md)的降阶。无需更换真空、改作用或作强耦合展开。适用所有空间偶周期至少四、时间周期 \(2N\ge6\)、\(2\le\beta\le3\) 的普通各向同性四维 SU(2) Wilson 盒，Haar 概率、面作用 \(\beta\) 乘半迹。**固定格距**，所有常数与盒长无关。

## 1　同一个源与两把尺规

在 \(x=\pm1\) 的相同坐标各放一张 yz 面，半迹 \(B_\pm\)。令
\[
 w=B_+-B_-,\qquad \varepsilon=1/588,\qquad
 v=w+\varepsilon[T_{14}(B_+)-T_{14}(B_-)],\quad T_j(\cos u)=\cos(ju).
\]
这是普通面与同一面绕十四次的半迹差。因为 \(\sup|T'_{14}|=196\)，故 \(v/w\in[2/3,4/3]\)（在 w 为零处用连续延拓），且 \(|v|\le2+2\varepsilon\)。时间表 \(O=(v_1,v_2)\)，Y 是第 0、N 片全部空间链接，\(F_i=E[v_i\mid Y]\)，旧 A 读 Y 的负 x 闭半侧。定义 \(c_j=E[v_0v_j]\)，\(h=(v_0,F_1)\)。站点反射直接给
\[
 D=F^*F=\begin{pmatrix}c_2&c_3\\c_3&c_4\end{pmatrix},
 \qquad H=h^*F=\begin{pmatrix}c_1&c_2\\c_2&c_3\end{pmatrix}.
\]
\(F_1\) 是原作用给定两片的正臂积分。先用 \(F_1\) 时它只能探测一个方向，补入显式局域词 \(v_0\) 后，H 有与盒长无关的正最小特征值。次序也可交换。扣除整个旧半墙后仍然如此，见第 5 节。

## 2　键反射费用中消去指数体因子

沿用[键反射直积分](../corner-team/seed25-explore.md)的时间切口 \(t=1/2\)，记反射为 \(\vartheta\)。对第 1 至 N 片内部的规范不变 W 和第 1 片实多项式 r，有
\[
 |E[W r_1]|^2\le C_r E[\bar W\,\vartheta W],\qquad
 C_r=\sup_y\sum_\alpha\frac{|\partial^\alpha r(y)|^2}{\alpha!\beta^{|\alpha|}} . \tag{10}
\]
r 在八条边的四元数实坐标中选任一多项式延拓，y 在八个单位三球面上。实 W 即够用。证明中两切口的法向键用森林规约置一，保留第一切口八个因子 \(K(x,y)=\exp(\beta x\cdot y)\)，其余用高斯分解。相同未归一臂测度为 \(\mu_G\)。特征向量 \(\Psi\) 满足 \(\langle\Psi(x),\Psi(y)\rangle=K(x,y)\)。在**环境实坐标**上求导，取
\(L_{r,y}=r(\partial_y/\beta)\Psi(y)\)，有
\[
 \langle \Psi(x),L_{r,y}\rangle=r(x)K(x,y),\quad
 \langle L_{r,y},L_{r,z}\rangle
 =K(y,z)\sum_\alpha
   \frac{\partial^\alpha r(y)\partial^\alpha r(z)}{\alpha!\beta^{|\alpha|}} .
\]
第二式由两组辅助平移的生成函数 \(e^{a\cdot z+b\cdot y+a\cdot b/\beta}\) 直接取系数。于是
\(\|\int L_{r,y}d\mu_G\|^2\le C_r\iint K\,d\mu_Gd\mu_G\)。
再在全体 G 上对 \(\int W\Psi\,d\mu_G\) 作 Cauchy，恰好用原配分归一。这里先积分再取平方，避免以 K 的逐点极值作比较。

对 w，选每面通常的四元数乘法和共轭延拓。单面上指定 j 条不同边（1 ≤ j ≤ 4）的混合导数张量平方和为 \(4^{j-1}\)。固定前 j−1 个坐标单位，最后一条的线性函数是单位向量的内积。两面边不交，所以
\[
 C_w\le 4+\tfrac12[(1+4/\beta)^4-1]\le44.
\]
对十四绕行，直接把四边乘积的十四次幂取实部。每条边出现十四次。在一条边上 j 阶任一有序导数至多付 \((14)_j=14!/(14-j)!\)，因为每项仍是单位四元数乘积的实部。四条边合起来，按有序坐标求和再除阶乘，得
\[
  C_v\le C_*:=\left(7+2\varepsilon\left[\sum_{j=0}^{14}
                  (14)_j^2\,2^j/j!\right]^2\right)^2 .             \tag{11}
\]
这是取每个 y 的加权导数向量三角不等式。只用单位边上的值，延拓到球外不必等于以单一实变量写的切比雪夫多项式。

## 3　单边方差和低阶保留

单边条件律 \(e^{r q_1}\) 相对 Haar 归一，\(0\le r\le6\beta\)。若 \(A(r)=E q_1\)，球面积分分部给
\(A'=1-3A/r-A^2,\ A'(0)=1/4\)。协方差纵向为 \(A'\)，横向为 \(A/r\)。有 \(A\ge r/(4+r)\)，因为原方程右侧在该下屏障上比屏障导数大 \(5r/(4+r)^2\)，原点用奇展开起步。又在 \(A'=(4+r)^{-2}\) 上有
\(A''=3A/r^2-(3/r+2A)A'\ge(4+r)^{-2}>0\)。
所以协方差最小值至少 \((4+r)^{-2}\)。两面各取一条互不共面的边，给定其余边后条件独立，每个面是相应边的单位线性函数。故
\[
 E w^2\ge l=1/242,\quad c_0\ge 4l/9,\quad
 c_1\ge a=(2l/3)^2/44,\qquad
 \rho=c_1/c_0\ge r_*=l/(4\cdot44)=1/42592 .
\]
这里 (10) 取 \(W=v_1,r=w\)，再用 \(c_0\le(16/9)Ew^2\)。平稳性给 \(\rho\le1\)。

## 4　乘回正臂分母，十四阶已经足够

只变动第 0 片 B+ 的一根边，用面乘积 q 代替此边。其余 Y 固定，正臂中该边只有一个电面，片内磁面在条件归一中抵消。于是
\[
 F_1(q)=N(q)/Z(q),\quad Z(q)=\int e^{\beta q\cdot y}d\pi,\quad
 N(q)=\int v_1 e^{\beta q\cdot y}d\pi ,
\]
其中 \(\pi\) 为去掉这个电面后的正臂概率，与 q 无关，y 是依其余变量而定的单位四元数。B+ 就是 \(q_1=\cos\theta\)。第二类角色 \(U_j=\sin((j+1)\theta)/\sin\theta\) 的 Haar 范数为一。写
\[
 I_j^*=\frac{(3/2)^j}{j!}\frac1{1-9/[4(j+1)]},\qquad
 b_j=I_j^*+I_{j+2}^*\quad(j\ge2).
\]
对所有 y 有 \(|\int U_j e^{\beta q\cdot y}dq|\le b_j\)。确实先平均 \(q=(\cos\theta,\sin\theta\,n)\) 的 n 与 −n，角积分化成整圆上 \(\cos j\theta-\cos(j+2)\theta\) 的 Fourier 系数。指数振幅不超过 3，系数模由 \(\sum_{i\ge0}(3/2)^{j+2i}/[i!(j+i)!]\) 控制，以上有理数按几何级数上控。

因 \(2U_{14}T_{14}=U_{28}+1\)，且 \(\int Z\,dq\ge1\)，在固定其余 Y 的 Haar 积分中
\[
 \begin{split}
  \left|\int U_{14}(N-\rho v_0 Z)dq\right|
 &\ge \rho\left\{\tfrac{\varepsilon}2(1-b_{28})-\tfrac12(b_{13}+b_{15})
        -(1+\varepsilon)b_{14}-(2+2\varepsilon)b_{14}/r_*\right\}\\
 &\ge r_*/2000 .                                                  \tag{12}
 \end{split}
\]
中间用 \(2q_1 U_{14}=U_{13}+U_{15}\)，另一张面固定。花括号由[分数程序](check.py)验证。用 \(\|Z U_{14}\|_2\le \exp(\beta)\)（此处指数底为自然常数），真实单边密度至少 \(\exp(-12\beta)\)，可得
\[
 c_2-c_1^2/c_0=\|F_1-\rho v_0\|^2\ge
 j_*:=3^{-42}(r_*/2000)^2.
\]
这里的单边密度下端可先固定全部其他原链接，再将条件放宽到其余 Y。最后在 (10) 取 \(W=v_2-(c_2/c_1)v_1,\ r=v\)。同臂配对为 \(-(c_0c_2-c_1^2)/c_1\)，反射平方为 \(c_3-c_2^2/c_1\)。因 \(c_1\le c_0\)，得到
\[
 c_3-c_2^2/c_1\ge b_*:=j_*^2/C_*,\qquad
 \lambda_{\min}(H)\ge\lambda_*=ab_*/10 .                          \tag{13}
\]
最后用 \(\operatorname{tr}H\le10\) 与正行列式。

## 5　扣掉整张旧半墙，新增方向如何验收

令 Q 为 x 反射奇投影，\(S=QP_AQ|_{\rm odd}\)。由 [PROJECT (2)](PROJECT.md)，\(0\le S\le I/2\)。对 h 的每一列取
\(Z=(I-P_A)\sum_{j=0}^{J}S^j h\)。
于是 \(P_A Z=0\)，\(QZ=(I-S^{J+1})h\)。且 \(Z^*Z\preceq 2h^*h\preceq20I\)，因为 \((1-x)(\sum_{0}^Jx^j)^2\le2\) 在这个区间成立。响应与 H 的差范数至多 \(10\cdot2^{-J-1}\)，用 \(\|F\|,\|h\|\le\sqrt{10}\)。取固定 \(10\cdot2^{-J}\le\lambda_*\)，投影到 Z 两列有
\[
        F^*\Pi_Z F\succeq \lambda_*^2 I/80
                  \succeq (\lambda_*^2/800) D .                     \tag{14}
\]
第一把尺规的响应是非零行，对某个两时间组合严格为零。第二把先扣除第一把的正交投影，再加入，恰在那个方向给出 (14) 的下端。旧半墙本身未必在同一方向失明。若不扣 A，直接用 h，换序后局部词 \(v_0\) 即为新增词。所有公式是原作用有限条件积分，无需抽样平衡假设。有限次数校正仍调用真实条件期望，未声称单扫热浴可以顶替它。

(14) 覆盖全部上述格盒，常数极小。两时距是 a 和 2a，十四绕行改变了裸源。它不支付固定物理时距的传播矩阵，更不控制 \(\beta\to\infty\)。
