# 逐片坐标、Haar 体积与非零空间频率

沿用[总稿](README.md)、[FAR](FAR.md)。在 (F2) 的补集和
\(\rho(H)<\beta^{-\gamma}\) 上工作。记 \(j=0,\ldots,T-1\) 为时间，\(y\) 在本页的边公式中作空间格点。
\(\mathcal P\) 的意义不变。令
\[
       f_i(y)=f_i^{\mathbf 1_{y_i=L_i-1}},\qquad
       C(x)=([x_i,x_l])_{i<l}\in\mathfrak g^3 .
\]

## 1　中心图的存在和唯一性

空间整圈各自离 \(F\) 的最近元唯一。因 \(F\) 有限且整圈几乎交换，
三个最近元彼此交换。按时间矩形估计，每个时间片的三元组都给同一个轨道。
具体地先用 FAR 的时间规，任一片的固定根轴圈距零片的至多
\(\mathcal P\beta^{-1/6}\)。还原各片的规变后只多同时共轭。
在 \({\cal C}\) 里每个轨道选一个代表 \(f\)。在此轨道上有
\[
 \begin{split}
 U_i(y,j)&=\Omega_j(y)\exp(x_{i,j}+z_{i,j}(y)) f_i(y)
                                     \Omega_j(y+e_i)^{-1},\\
 U_4(y,j)&=\Omega_j(y)\exp A_j(y)\,k_j\,\Omega_{j+1}(y)^{-1},\\
 &\sum_y z_{i,j}(y)=0,\quad D_s^\dagger z_j=0,\quad \sum_y A_j(y)=0,
                                     \qquad k_j\in K_f .
 \end{split}                                                       \tag{S1}
\]
\(D_s\) 是普通空间梯度。\(x\) 是每边对数的均值，不是三根基圈的对数。
\(x,z,A\) 逐点至多 \(\mathcal P\beta^{-\gamma}\)。
空间图唯一到每片独立的常值 \(v_j\in K_f\)，即
\(\Omega_j\mapsto\Omega_j v_j^{-1}\)，
\(x,z,A\mapsto\operatorname{Ad}v_j(x,z,A)\)，
\(k_j\mapsto v_j k_j v_{j+1}^{-1}\)。

空间部分的证明可直接在 \(f\) 作逆函数定理。
每片先树规，再对准 \(f\)。由 FAR §1，所得所有边距 \(f_i(y)\) 至多
\(\mathcal P\beta^{-\gamma}\)。点规变在均值零的子空间上的微分为 \(-D_s\)，
最小奇异值 \(\ge c/n\)。余下是常值和零均值横向两组正交边变量。
微分的逆及二阶导数有固定多项式界，故这些场都在局部逆区间内。
若两组代表相同，在根点比较轴圈，相对规变必须把 \(f_i\) 共轭到距离
\(\mathcal P\beta^{-\gamma}\) 内，因 \(F\) 有限，它逐个固定 \(f_i\)。
沿空间树递推，所有相对规变都在同一个 \(K_f\) 元的
\(\mathcal P\beta^{-\gamma}\) 邻域。再乘近恒等的常值规变使对数平均为零，
局部逆给唯一性。用稍大半径 \(\beta^{-\gamma/2}\) 也有同样的唯一性。

闭合平移约定 \(U_i(y,T)=U_i(y+b,0)\)。令
\[
 h_b(y)=\prod_i f_i^{\lfloor(y_i+b_i)/L_i\rfloor}.
\]
取 \(b_i\in\{0,\ldots,L_i-1\}\)。则
\(h_b(y) f_i(y+b)h_b(y+e_i)^{-1}=f_i(y)\)，
故可取 \(\Omega_T(y)=\Omega_0(y+b)h_b(y)^{-1}\)，
\(x_T=x_0,\ z_T(y)=z_0(y+b)\)。
此处 \(f_i\) 可能不在全群中心，所用的是它们两两交换且与恒等分支逐元交换。
在空间规内比较相邻片，时间面小保证时间边沿树相差至多
\(\mathcal P\beta^{-\gamma}\)，在绕行处比较得到根时间边属于 \(K_f\)。
时间边因此近于同一常值，按均值零与常值的直和作逆函数定理得到 (S1) 第二行。
这也适用于带 \(h_b\) 的最后一片。

将每片残余 \(K_f\) 规变用于除最后一条外的所有 \(k_j\)，
只留 \(k=k_0\cdots k_{T-1}\)。在时间覆盖线上用
\[
 x_{j+T}=\operatorname{Ad}k\, x_j,\qquad
 z_{j+T}(y)=\operatorname{Ad}k\,z_j(y+b),\qquad
 A_{j+T}(y)=\operatorname{Ad}k\,A_j(y+b) .                           \tag{S2}
\]
这样所有时间步均可按无 \(k_j\) 的公式计算，含跨缝的路径也一样。
\(h_b\) 在所有小增量上的伴随作用恒等。
记 \(v=(z,A),\ e_j=x_{j+1}-x_j,\ c_j=C(x_j)\)，差分使用 (S2)。

## 2　体积

空间格 Laplace 正阵写作 \(\Delta_s=D_s^\dagger D_s\)，
\(\det'\) 指单色删常值，置 \(J_0=(\det'\Delta_s)^{D/2}\)。
在 (S1) 上概率 Haar 为
\[
 \prod_j\left[
 j_0^{3S} S^{3D/2} J_0\
 d\Omega_j\,dk_j\,dx_j\,dz_j\,dA_j\right]\,e^{E_{\rm Haar}},\qquad
 |E_{\rm Haar}|\le\mathcal P\left(T\|x\|_\infty^2+\|v\|_2^2\right).   \tag{S3}
\]
\(d\Omega_j\) 是各点概率 Haar，\(dk_j\) 是 \(K_f\) 的概率 Haar。
其余均用指定子空间的欧氏 Lebesgue。每个时间步的 \(v\) 维数为 \(3D(S-1)\)。

具体地，空间边给 \(j_0^{3S}\)，点规变改为概率 Haar 给 \(j_0^{-S}\)。
常值 \(K_f\) 纤维的体积是 \(S^{D/2}\operatorname{vol}K_f\)。
常值空间边给 \(S^{3D/2}\)，均值零的梯度给 \(J_0\)。
因此整片空间因子为 \(j_0^{2S} S^D J_0/\operatorname{vol}K_f\)。
时间边先左右平移，均值零部分和常值部分的 Jacobian 给
\(j_0^S S^{D/2}\operatorname{vol}K_f\)，两处的稳定子体积恰好抵消。
沿纤维 \(K_f\) 对小变量保 Euclidean 体积，故可回填全部点 Haar。
这也可按 [R91 SLICE §2](../../2026-12-13/physical-renorm91/SLICE.md) 的水平截面作。
在原点对数 Jacobian 的一阶导在每个李代数变量上为零，
因为同时 \(G^\circ\) 共轭保持微分体积，\(\mathfrak g\) 上无不变线性泛函。
二阶导用前段的逆微分、维数和光滑群运算估至 \(\mathcal P\)。这证明 (S3)。
固定 \(k_j\) 作 (S2) 的变量变换是正交变换，故 \(k\) 仍取一份 \(K_f\) 概率 Haar。

## 3　空间常值与横向分离

把全部直接面弦差和原颜色行合成向量 \(R(x,v)\)，系数如 FAR §2，
精确能量为 \(\beta\|R\|^2/2\)。置
\[
  R_0(x)=R(x,0),\quad L_{x,k,b}=\partial_v R(x,0),\qquad
  A_{x,k,b}=L_{x,k,b}^\dagger L_{x,k,b}.
\]
这里的算子 \(A_{x,k,b}\) 与时间边变量 \(A_j(y)\) 分开。
在空间常值背景下，\(R_0\) 各时刻都空间常值，\(L_{x,k,b}v\) 各时刻均值零。
因为 \(f_i\) 在小增量上作用恒等，(S2) 的平移保持均值，所有背景路径和差分保这两个子空间。
直接面即使用矩阵弦差也同样，闭小面中的有限扭转全部抵消。
故一次交叉项**精确为零**。

先只看直接面的无系数弦差 \(R^{\rm dir}\)。在 \(x=0\) 时，
\[
 \|\partial_v R^{\rm dir}(0,0)v\|^2
  =\|d_s z\|^2+\|\nabla_4 z-D_s A\|^2
  =\|d_s z\|^2+\|\nabla_4 z\|^2+\|D_s A\|^2
  \ge c n^{-2}\|v\|^2 .
\]
时间差分带 (S2)，仍保持空间散度零。改到 \(x\) 的算子差为
\(O(\mathcal P\|x\|_\infty)\)，对 \(v\) 的 Taylor 余项为
\(O(\mathcal P\|v\|_\infty\|v\|_2)\)。在本图内均可吸收。
常值面满足
\(\|R^{\rm dir}(x,0)\|^2\asymp S\sum_j (|e_j|^2+|c_j|^2)\)，
时间面用局部双 Lipschitz，空间面用
\(\log[\exp X,\exp Y]=[X,Y]+O((|X|+|Y|)|[X,Y]|)\)。
结合一次交叉项为零及 (F2) 得
\[
  \beta\Big(\|v\|_2^2+\|R_0\|_2^2+
                     S\sum_j(|e_j|^2+|c_j|^2)\Big)\le T\mathcal P,
      \qquad A_{x,k,b}\succeq c y^{-C} n^{-2} I.                     \tag{S4}
\]
行项的上端由路径字长预算和每次搬运为等距得到。

整个 \(R\) 的 Taylor 余项同样至多
\(\mathcal P\|v\|_\infty\|v\|_2\)。故在 (S4) 上有
\[
 \left|\tfrac\beta2\|R\|^2-\tfrac\beta2\|R_0\|^2
                          -\tfrac\beta2\langle v,A_{x,k,b} v\rangle\right|
                       \le T\mathcal P\|v\|_\infty .                \tag{S5}
\]
对定 \(x,k,b\) 按中心高斯
\(\mathcal N(0,\beta^{-1} A_{x,k,b}^{-1})\) 积分。
每个实坐标的标准差至多 \(\epsilon\mathcal P\)，共有 \(O(TS)\) 个。
由单坐标高斯尾作并集界，或把 \(u\mapsto e^{a u}\) 对尾积分，有
\[
       \mathbb E\big[\exp(T\mathcal P\|v\|_\infty)-1\big]=o(1).
\]
确实 \(T\epsilon\mathcal P\sqrt{\log(TS)}=o(1)\)，对任意上述固定多项式均成立。
(S3) 中 \(\mathcal P\|v\|_2^2\le T\mathcal P/\beta=o(1)\)。
故上端可直接放开 \(v\) 的限制，余项的 \(L^1\) 损失一致趋零。
下端只需在主质量上验证 (F2) 和面截断，见 [LIMIT §3](LIMIT.md)。
这里没有在长圆上把逐场可达 \(O(\mathcal P)\) 的 (S5) 当成一致小量。

## 4　行列式与时间扭转

设 \(r_x=\|x\|_\infty\)。有
\[
   \left|\log\det A_{x,k,b}-\log\det A_{0,k,b}\right|
         \le\mathcal P (r_x+T r_x^2).                              \tag{S6}
\]
把 \(x\) 改成 \(t x,\ 0\le t\le1\)。阵的第一和第二导数算子范数至多
\(\mathcal P r_x,\mathcal P r_x^2\)，因为每个搬运步都是等距，逐字求导后以字长矩求和。
(S4) 的逆界及维数给对数行列式的二阶上端 \(T\mathcal P r_x^2\)。
一阶在 \(k=1,b=0\) 的原点按 \(G^\circ\) 不变性为零。
从此点改到一般 \(k,b\)，只有靠缝 \(O(W+1)\) 层的输出行改变。
两组 Gram 阵、它们的一阶导及原点逆阵之差的秩均至多 \(C S(W+1)\)，
逆阵用 \(B^{-1}-A^{-1}=B^{-1}(A-B)A^{-1}\)。
故 \(\operatorname{Tr}(A^{-1}A')\) 的变化至多 \(\mathcal P r_x\)，证明 (S6)。

最后在 \(x=0\) 精确计算。非零空间频率 \(p_s=2\pi l/L\) 处，
\(v\) 是四方向边变量在 \((P_s,0)\) 的正交补上的压缩，\(P_s=(e^{ip_i}-1)_{i=1}^3\)。
若 \(\operatorname{Ad}k\) 的特征角为 \(\theta_\alpha\)，时间频率为
\(v_4=(2\pi m+\theta_\alpha+p_s\cdot b)/T\)。
同 FAR §3 的余子式计算，压缩 Gram 行列式等于
\(\Delta_s\det(d_p^\dagger M d_p+P P^\dagger)/\Delta^2\)。
由 \(J_0\) 恰补入 \(\sqrt{\Delta_s}\) 的因子，得
\[
 \begin{split}
 T\log J_0-\tfrac12\log\det A_{0,k,b}
   &=\sum_{\alpha,l\ne0,m} f_M(p_s,v_4)\\
   &=TD\sum_{l\ne0}\int f_M(2\pi l/L,v_4)\frac{dv_4}{2\pi}+o(1).
 \end{split}                                                       \tag{S7}
\]
这里 \(l\ne0\) 指空间频率不为零，\(\alpha\) 取所有颜色。
因 \(\Delta_s\ge c/n^2\)，时间的每个固定阶导都至多 \(\mathcal P\)。
时间格和的非零别名用两次以上分部积分即可，总误差对 \(k,b\) 一致趋零。
取复化只为算实 Gram 行列式，保留所有颜色及正负频率，无额外倍数。

合并 (S3)、(S5)–(S7)，已得到 (M3) 的非零空间频率和每步
\(j_0^{3S}(2\pi/\beta)^{3D(S-1)/2}\)。
剩下慢积分逐步使用
\[
          (S\beta/(2\pi))^{d/2}\,dx_j,\qquad d=3D.
\]
这样另提出的 \((2\pi/\beta)^{3D/2}\) 补足 (M3) 的每步高斯因子。
慢积分的指数为 \(-\beta\|R_0\|^2/2\)，允许对数误差
\(o(1)+\mathcal P(r_x+T r_x^2)\)。上端在 (S4) 上取，下端按 LIMIT 检验限制。
