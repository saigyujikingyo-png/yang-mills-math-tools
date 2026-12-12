# 同一个真实预测表的无损反向恒等式

采用 [CHAIN](CHAIN.md) 的原双切口和符号，\(f_j=E[U\mid X_j]\)，\(d_j=f_j-f_{j-1}\)，\(D_j=\beta^{-1/2}\nabla_{X_j}\)，\(J_j\) 是完整原场的联合散度。以下先写一列实或复源，所有同时线性的版本按极化得到 Gram 矩阵。记
\[
                 \mathcal D=\sum_{j=1}^n\|d_j\|^2
                       =\|f_0\|^2-\|f_n\|^2.
\]
同一列源从头到尾保持不变，无需等长两臂或转移真空。

## 1　局部高斯与正交余量

第 \(j\) 步把 \(X_j\) 搬入 \(X_{j-1}\) 的时间键框架，记内外原片为 \(X,Y\)。同样搬运其切向量。取任意 \(c>0\)，令
\[
   G_c=\sqrt\beta(cX+c^{-1}Y)+\xi,\quad
   H_j^c=E[f_{j-1}\mid G_c],\quad h_j^c=E_\xi H_j^c,\quad
   w_j^c=E_\xi[\xi H_j^c],\quad r_j^c=2h_j^c-f_{j-1}-f_j.
\]
\(\xi\) 为标准独立实高斯。\(h,w\) 是对真实相邻电面的函数，这里 \(w\) 特指第一阶 Hermite 系数。写 \(E_j^{c,\ge2}\) 为其余二阶及以上全部 Hermite 系数的平均平方和。两侧规范平均和时间键换框按 [CUT](../two-cut-gap/CUT.md) 处理。因 \(c\cdot c^{-1}=1\)，给定 \(G_c\) 内外弧条件独立，所以
\[
 \langle f_{j-1},h_j^c\rangle=\|H_j^c\|^2,\qquad
 E[h_j^c\mid X_j]=f_j,\quad E[r_j^c\mid X_j]=0 .
\]
\(r_j^c\) 只读两张相邻双片和连接它们的时间键，给定 \(X_j\) 后与外弧独立。因此不同 \(j\) 的 \(r_j^c\) 正交，允许各层自己选 \(c\)。直接展开有
\[
      \|r_j^c\|^2+4\|w_j^c\|^2+4 E_j^{c,\ge2}=\|d_j\|^2 .           \tag{33}
\]

## 2　联合散度与电面交叉逐项消去

取任意 \(X_j\) 上的向量场 \(V_j\)，令 \(V_0=V_n=0\)。在每条缝内记
\[
       P_j^c(V)=c V_{j-1}+c^{-1} V_j,\qquad
       J_\Sigma(V)=\sum_{1\le j<n}J_j V_j .
\]
这里 \(V_j\) 在 \(P_j^c\) 中按时间键搬入内框架，两个向量都作为环境实四维向量的复化相加，不先投影到另一端的切空间。由位置导数
\[
       D_{j-1}h_j^c=c\Pi_X w_j^c,\qquad D_j h_j^c=c^{-1}\Pi_Y w_j^c
\]
和 [CHAIN (25)](CHAIN.md)，
\[
 2\sum_j\operatorname{Re}\langle D_j f_j,V_j\rangle
   =2\sum_j\operatorname{Re}\langle w_j^c,P_j^c(V)\rangle
                  -\operatorname{Re}\left\langle\sum_jr_j^c,J_\Sigma(V)\right\rangle .
                                                                    \tag{34}
\]
确实 \(r_j^c\) 只和 \(J_{j-1},J_j\) 有配对。每个内层的 \(f_j\) 都在两张相邻缝各贡献一次。再由
\[
       \langle J_{j-1}V_{j-1},J_jV_j\rangle
                =-E\langle V_{j-1},V_j\rangle_{\text{同一缝框架}}
\]
得到每个 \(c>0\) 的精确抵消
\[
     \|J_\Sigma(V)\|^2+\sum_j\|P_j^c(V)\|^2
        =\sum_{1\le j<n}\left(
                 \|J_jV_j\|^2+(c^2+c^{-2})\|V_j\|^2\right).          \tag{35}
\]
复杂的时间键不改变负号，混合 Hessian 直接来自
\(1-\langle X,Y\rangle\)。这些恒等式从光滑向量场按 \(J_j\) 的图范数延拓。

## 3　最小形式及光滑版

记
\[
 T_j=B_j^\circ=J_j^*J_j+2I
 \quad\text{或}\quad
 T_j=B'_j=(4+2/\beta)I+\nabla^2 M_{\rm sp}(X_j)+\beta^{-1}\nabla^*\nabla .
\]
取 \(v_j=T_j^{-1}D_j f_j\)，端点补零，写
\[
     R=\sum_{1\le j<n}\langle D_j f_j,v_j\rangle,\quad
     N=\sum_j\|v_j\|^2,\qquad
     L_*=\sum_j\langle v_j,(T_j-B_j^\circ)v_j\rangle\ge0 .
\]
\(B_j^\circ\) 时 \(L_*=0\)。由 (33)–(35) 完全配方得
\[
 \boxed{\begin{split}
      \mathcal D-4R+4(c-c^{-1})^2N
       ={}&4L_*+4\sum_{j=1}^n E_j^{c,\ge2}
               +4\sum_{j=1}^n\|w_j^c-P_j^c(v)\|^2\\
          &+\left\|\sum_{j=1}^n r_j^c+2J_\Sigma(v)\right\|^2 .
 \end{split}}                                                       \tag{36}
\]
在 \(c=1\) 左侧就是四倍费用的全部余量。若各层用不同的 \(c_j>0\)，只需把 \(4(c-c^{-1})^2N\) 改为
\[
        4\sum_{1\le j<n}(c_j^{-2}+c_{j+1}^2-2)\|v_j\|^2 .
\]
右侧用各层相应的标号。等式中此改动可以有符号，整体仍非负。还可逐边选 \(c_{j,e}\)，只要其为事先给定且与框架搬运相容的标量。此时每个 \(c_{j,e}^{-2}+c_{j+1,e}^2-2\) 只乘对应的边向量平方。

光滑版的 \(L_*\) 可直接核查。记 \(Y_j,Z_j\) 为 \(X_j\) 两侧相邻链接，均搬进该片框架。由 [CHAIN (26)](CHAIN.md)，
\[
 \begin{split}
 L_*={}&E\sum_{j,e}
   (2-X_{j,e}\cdot Y_{j,e}-X_{j,e}\cdot Z_{j,e}) |v_{j,e}|^2\\
      &+\frac1{2\beta}\sum_j E
           \|\nabla v_j-(\nabla v_j)^{\mathsf T}\|_{\rm HS}^2 .       \tag{37}
 \end{split}
\]
两项都是非负的实际费用。转置指实切标号，不对颜色系数另加复共轭。由此可同时处理 \(X_j\) 上的光滑椭圆算子和只按联合散度闭包的最小形式。

## 4　交叉配对何时保正

设 \(c=1\) 的余量为 \(\delta=\mathcal D-4R\)，并写
\(\delta_c=\delta+4(c-c^{-1})^2N\)。则
\[
   \operatorname{Re}\sum_j\langle w_j^c,P_j^c(v)\rangle
       \ge \|P^c(v)\|^2-\tfrac12\sqrt{\delta_c}\,\|P^c(v)\| .         \tag{38}
\]
这里 \(\|\cdot\|\) 对全部缝平方求和。给定 \(c,d>0\)，若
\[
       \rho_c+\rho_d< (2-\sqrt2)\|P^1(v)\|,\qquad
       \rho_c=\tfrac12\sqrt{\delta_c}
                         +(|c-1|+|c^{-1}-1|)\sqrt N ,
\]
则两个真实第一阶高斯系数 \(w^c,w^d\) 的配对实部为正。确实两者到 \(P^1(v)\) 的距离分别至多为 \(\rho_c,\rho_d\)，取实部后由
\(\|P^1\|^2-(\rho_c+\rho_d)\|P^1\|-\rho_c\rho_d>0\) 即得。这是充分余量。若 \(P^1(v)\) 的总量趋零，不能单凭 \(\delta\) 小声称梯度交叉非零。

另有不含梯度的真实读数配对。令 \(A=\|f_{j-1}\|^2,\ B=\|f_j\|^2\)，\(t_c=\|H_j^c\|^2\)。因 \(\|h_j^c-f_j\|^2\le t_c-B\)，对任意 \(c,d\) 有
\[
       \operatorname{Re}\langle h_j^c,h_j^d\rangle
         \ge B-\sqrt{(t_c-B)(t_d-B)}\ge 2B-A .
\]
在真源的低损失层，这一读数层面的正配对不靠 (36) 接近等号。

## 5　相同源在连续 \(c\) 上的精确联合律

在单一缝上给定原 \(X,Y\)，令 \(B_r\) 为独立标准实向量 Brownian 运动。把不同 \(c\) 的噪声耦合成
\[
                Z_r=Y+rX+\beta^{-1/2}B_r,\qquad r=c^2 .
\]
则 \(Z_r=(c/\sqrt\beta)G_c\)。给定 \(Y\)，这是一条含固定未知漂移的观测路径。其整段至 \(r\) 的似然只依赖终点。还要注意 \(X\mid Y\) 的先验相对内侧原测度有 \(e^{\beta X\cdot Y}\) 因子，恰好抵消漂移似然中的 \(-\beta X\cdot Y\)。剩下的 \(-\beta r|X|^2/2\) 对给定 \(r\) 是常数。因此
\(H_j^c=E[f_{j-1}\mid Y,(Z_s)_{0\le s\le r}]\) 是沿 \(r\) 的同一个鞅。若 \(0<c<d\)，则 \(t_c\le t_d\)。记 \(W_{j,k}^c\) 为给定 \(X,Y\) 后对标准高斯噪声的第 \(k\) 阶归一 Hermite 系数向量，\(W_{j,0}^c=h_j^c,\ W_{j,1}^c=w_j^c\)。取 \(\rho=c/d\)，有
\[
 \begin{split}
       t_c&=\operatorname{Re}\langle h_j^c,h_j^d\rangle+
            \sum_{k\ge1}\rho^k\operatorname{Re}
                           \langle W_{j,k}^c,W_{j,k}^d\rangle,\\
 t_d-t_c&=\|h_j^d-h_j^c\|^2+
       \sum_{k\ge1}\Big[
          \rho^k\|W_{j,k}^d-W_{j,k}^c\|^2
            +(1-\rho^k)(\|W_{j,k}^c\|^2+\|W_{j,k}^d\|^2)\Big].
 \end{split}                                                        \tag{39}
\]
末步只用两份标准高斯的相关系数为 \(\rho\)，可由指数生成函数逐项比较。特别地，对每个固定 \(k\) 和任意选定的局部正交分量子集，若该子集上两份梯度平方和 \(A_{c,d}\) 大于 \(t_d-t_c\)，则其交叉配对实部至少为 \([A_{c,d}-(t_d-t_c)]/(2\rho^k)>0\)。不能将整段读数的正配对逐项转给任一阶梯度。

## 6　逐边优化后的时间变化费

记 \(m_{j,e}=\|v_{j,e}\|_2\)，端点 \(m_{0,e}=m_{n,e}=0\)。在 (36) 的逐边版本中，各个 \(c_{j,e}\) 的贡献别无耦合。用
\[
    \inf_{c>0}(c^2m_{j-1,e}^2+c^{-2}m_{j,e}^2)
                            =2m_{j-1,e}m_{j,e}
\]
并放掉全部高斯平方余项，有
\[
             \mathcal D-4R\ge
               4L_*+4\sum_{j,e}(m_{j,e}-m_{j-1,e})^2.              \tag{46}
\]
某一端的范数为零时取下确界即可。各个 \(c_{j,e}\) 在一张有限格、一列固定真实源上选择，故允许依赖该列的已积分范数。式 (46) 是标量方向结论，没有把方向依赖的最优标号提升为一张公共的矩阵。
