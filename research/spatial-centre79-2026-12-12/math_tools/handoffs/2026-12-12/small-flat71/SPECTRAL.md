# 三维协变频率和的严格损失

本页的空间连接 \(U\in{\cal X}\) 任取，不要求先平坦。用 [TRANSFER (1002)–(1003)](TRANSFER.md) 的作用与 \(\omega\)。令正向协变平移为 \(T_i f(x)=\operatorname{Ad}(U_i(x))f(x+\hat i)\)。记
\[
   A_U=(I-T_i)_i,\qquad \Delta_U=A_U^*A_U,\qquad
                 P_U=I-\Delta_U/12 .
\]
\(P_U\) 是带正交搬运的懒惰最近邻步。\(P_{\rm sc},\Delta\) 为普通实标量版。\(C_U\) 为面群积的左乘速度，用正交坐标读取。按 [HODGE (1)–(2)](../variance61/HODGE.md) 的同一逐面恒等式，在边右端点坐标下
\[
       C_U^*C_U+A_U A_U^*
              =\Delta_U^{\oplus3}+E_U,\qquad
       \|E_U\|\le C q(U),\qquad q(U)=\max_p|I-P_p(U)| .             \tag{1011}
\]
这里 \(P_p(U)\) 是第 \(p\) 张原空间面的群积。面导数为 \(X_i+T_iX_j-\operatorname{Ad}P_{ij}(X_j+T_jX_i)\)，且 \(\operatorname{Ad}P_{ij}T_j T_i=T_iT_j\)。若 \(X_i=T_i v_i\)，则将面微分左乘 \((T_iT_j)^*\) 后得到
\((T_j^*-I)v_i-(T_i^*-I)v_j\)。与顶点列相加后非对角项只是两个平移的交换子，每行每列有界次，块范数由相应面弦距控制。对角项为三份 \(\Delta_U\)。这是单位正交换标架，后文出现的 \(A_U A_U^*\) 和 \(C_U\) 一同换标架。

## 1　频率函数的两种次序

对 \(s>0\) 有
\[
  \omega'(s)=\frac1{\sqrt{s(s+4)}}=
         \int_0^4\frac{\nu(dt)}{t+s},\qquad
          \nu(dt)=\frac{dt}{\pi\sqrt{t(4-t)}} .
\]
以 \(t=2-2\cos\theta\) 再用半角变量积分即得。故
\(\omega(s)=\int\log(1+s/t)\,\nu(dt)\)。对任意同维正半定矩阵 \(D,F\)，
\[
        \operatorname{Tr}\omega(D+F)\le
                  \operatorname{Tr}\omega(D)+\operatorname{Tr}\omega(F).
                                                                    \tag{1012}
\]
确实在每个 \(t>0\)，两端对数行列式之差对应
\(I+F^{1/2}(t+D)^{-1}F^{1/2}\preceq I+F/t\)。取对数迹再积分，允许零特征值。

另在 \(s\in[0,12]\) 上，以 \(p=1-s/12\) 展开
\[
 \omega(s)=\omega(12)-\sum_{n\ge1}c_n p^n,\qquad
       c_n=\frac1n\int_0^4(12/(12+t))^n\nu(dt)\asymp n^{-3/2}.
\]
下界取 \(0<t<1/n\)，上界分成 \(t<2\) 及其余，前段用 \(e^{-c n t}\)。级数在 \(p=1\) 也收敛。因为 \(\Delta_U\) 的谱在 \([0,12]\)，
\[
   \mathcal D(U):=\operatorname{Tr}\omega(\Delta_U)-F_0
       =\sum_{n\ge1}c_n
           \big(d\operatorname{Tr}P_{\rm sc}^n-\operatorname{Tr}P_U^n\big)
       \ge0 .                                                       \tag{1013}
\]
每一项由闭路求和非负，正交搬运迹至多为 \(d\)。本式取的是所有以顶点为首尾的闭路，包括绕圈。

## 2　控制低谱及整轴角

写 \(\lambda_j\) 为 \(\Delta_U\) 的实特征值，升序含重数。若 \(H_i(x)\) 表从 \(x\) 绕第 \(i\) 轴正向一周的积，令
\[
  \Theta(U)=
     \max_i\left(V^{-1}\sum_x
                \|I-\operatorname{Ad}H_i(x)\|_{\rm HS}^2\right)^{1/2}.
\]
有统一上端 \(\Theta\le2\sqrt d\)。我们证明
\[
          \lambda_{d+1}\ge c/L^2,\qquad
          \lambda_d\ge c\Theta(U)^2/L^2,\qquad
          \mathcal D(U)\ge c\min(\sqrt{\lambda_d},1/L)
                                 \ge c'\Theta(U)/L .                \tag{1014}
\]
先取前 \(k=d\) 或 \(d+1\) 根正交归一本征向量作为实 \(d\times k\) 数组 \(F(x)\) 的列。记 \(e=\sum_{j\le k}\lambda_j\)。对任意单位 \(a\in\mathbb R^k\)，\(v_x=|F(x)a|\) 满足 \(\|v\|_2=1\) 及 \(\|\nabla v\|_2^2\le e\)。因普通标量非零模下端至少 \(c/L^2\)，
\[
              \sum_x (v_x-V^{-1/2})^2\le C L^2 e.
\]
左端为 \(2(1-\sqrt V\,\overline v)\)，至多是去均值平方和的两倍。固定单位球面的 \(1/8\) 网 \(\mathcal N_k\)，大小只依 \(d\)。对于实 \(d\times k\) 矩阵 \(M\)，令 \(b(M)=\max_{a\in\mathcal N_k}||Ma|-1|\)。由网点逼近二次型，
\(\|M^*M-I\|\le 2(\|M\|+1)b(M)\)。
当 \(\|M\|\ge2\) 时另有 \(b(M)\ge(7/8)\|M\|-1\)。故 \(k=d+1\) 时 \(b(M)\ge c\)，因为必有零奇异值。对 \(k=d\)，由奇异值分解可取正交 \(O\) 使 \(\|M-O\|_{\rm HS}\le C b(M)\)，包含奇异或大范数情形。将 \(M=\sqrt V F(x)\) 代入，对网上有限个 \(a\) 求和，前者给 \(1\le C L^2 e\)，后者给
\[
          \sum_x\|F(x)-V^{-1/2}O_x\|_{\rm HS}^2\le C L^2 e .
\]
这证明第一项。沿每个整轴望远镜后用 Cauchy，得到
\(\sum_x\|(I-\operatorname{Ad}H_i(x))F(x)\|_{\rm HS}^2\le L_i^2 e\)，
因为每根正边计 \(L_i\) 次。把 \(F(x)\) 换为 \(O_x/\sqrt V\) 后，右端至多 \(C L^2e\)，故第二项成立。这里没有假设在每个点的低模都可逆。

由闭路比较，
\[
      \operatorname{Tr}P_U^n
            \le d\operatorname{Tr}P_{\rm sc}^n
            \le C_d\prod_{i=1}^3(1+L_i/\sqrt n),\qquad n\ge1.
\]
末式用 \(1-\kappa^2/12\le e^{-\kappa^2/12}\) 和三个单轴 Gaussian 求和。若 \(\lambda_d>0\)，令
\(n_0=\lceil M\max(L^2,\lambda_d^{-1})\rceil\)，\(M\) 为足够大的固定数。对 \(n_0\le n\le2n_0\)，协变迹前 \(d-1\) 项至多 \(d-1\)，第 \(d\) 项至多 \(e^{-M/12}\)。后续项先用 \(\lfloor n/2\rfloor\) 步求迹，再用 \(\lambda_{d+1}\) 给剩余幂次指数衰减，总和至多 \(Ce^{-cM}\)。故 \(\operatorname{Tr}P_U^n\le d-1/2\)，而标量迹乘 \(d\) 至少为 \(d\)。代回 (1013) 得 \(\mathcal D(U)\ge c n_0^{-1/2}\)。若 \(\lambda_d=0\)，由 (1013) 即可。这证明 (1014)。

## 3　扣掉小的非平坦误差

记 \(W=V+L\log(2L)\)。对 \(u>0\) 有
\[
  \#\{\lambda_j\le u^2\}\le C\prod_i(1+L_i u),\qquad
       \sum_{j>d}\lambda_j^{-1/2}\le C W .                          \tag{1015}
\]
第一式在 \(u\le1\) 用 \(n=\lceil 1/u^2\rceil\) 的迹上端，因区间内 \((1-\lambda_j/12)^n\ge c\)，其余用总维数。第二式自 \(u\asymp1/L\) 起按二进壳求和，用 (1014) 的第一个下端。各壳上界为
\(C(u^{-1}+L+\sum_{i<j}L_iL_j u+V u^2)\)，相加即得。

若 \(\delta\ge0\)，置 \(D=(C_U^*C_U-\delta I)_+\)，正部按谱取。则
\[
 \tfrac12\operatorname{Tr}\omega(D)\ge
     \operatorname{Tr}\omega(\Delta_U)
                -C\big[W(\delta+q(U))+\sqrt{\delta+q(U)}\big].       \tag{1016}
\]
确实 \(D+A_U A_U^*\succeq\Delta_U^{\oplus3}-s I\)，\(s=\delta+Cq(U)\)。由非负性与逐个本征值的极小极大原理，再由 (1012) 和 \(A_U^* A_U=\Delta_U\)，
\[
    \operatorname{Tr}\omega(D)\ge
        3\sum_j\omega((\lambda_j-s)_+)-\sum_j\omega(\lambda_j).
\]
用 \(\omega(v)=2\operatorname{arsinh}(\sqrt v/2)\)，
\[
          0\le\omega(v)-\omega((v-s)_+)
                      \le\min(\sqrt s,s/\sqrt v)
\]
在 \(v=0\) 时只读第一项。前 \(d\) 个模用 \(\sqrt s\)，其余用 (1015)。这一步避开逐个估算 \(C_U\) 沿规方向的大量近零奇异值。未用矩阵序下正部的单调性。若 \(U\) 平坦且 \(\delta=0\)，协变平移两两交换，同时分块后每个非零动量的三方向旋度有两个同样的非零奇异值 \(\kappa\)，其余为零，故
\[
               \tfrac12\operatorname{Tr}\omega(C_U^* C_U)
                             =\operatorname{Tr}\omega(\Delta_U).   \tag{1017}
\]
这里同时对角化的是伴随平移算子，允许原群的平坦三元组不在共同极大环面。

## 4　任意中心的局部范数

取逐边半径至多 \(C' r\) 的指数图，中心为 \(U\)，\(q(U)\le C' r\)。对图内任意支架 \(\Omega\)，
\[
       \log\|1_\Omega B_\beta 1_\Omega\|
          \le -F_0-\mathcal D(U)+
                   C\left(W r+\sqrt r+V/\beta\right).               \tag{1018}
\]
零算子时取对数为负无穷。局部磁作用的 Hessian 在零点为 \(C_U^*C_U\) 加上 \(P_p-I\) 乘面二阶导的项，这里取实环境内积。每面只含四根边，每边仅属固定数的面，所以后项范数至多 \(Cq(U)\)。同一局部性在整个凸图上给 Hessian 与中心之差至多 \(Cr\)。取 \(\delta=Cr\) 使
\(S''\succeq C_U^* C_U-\delta I\)。
在 \(D=(C_U^* C_U-\delta I)_+\) 的核和正谱空间中写 \(x=z+v\)。固定 \(z\)，在图的闭凸截面上取 \(S\) 的极小点 \(c(z)\)。极小值非负，沿任一可行线段一次导数非负，因此
\( S(z+v)\ge\frac12\langle v-c(z),D(v-c(z))\rangle\)。
即使极小点在截面边界也成立。代入 (1007)、(1010) 和 (1016) 即得。只在这些电坐标内放宽到欧氏空间，没有把真实 \(S\) 在所有边上统一替换为以 \(U\) 为中心的无余项二次型。
