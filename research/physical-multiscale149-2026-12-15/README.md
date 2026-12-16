# 第 149 轮　原四维圆上多种宽度的局部更新与公共号

2026-12-16。式号 MS。保留 [CY §5–7](math_tools/handoffs/2026-12-15/physical-cylinder148/README.md) 的假设、量词与分支。特别每一层都只在一只 \(16^4\) 物理比例普通圆上工作。物理转移沿真实格步使用。下文的更新算子作用于这只圆上**所有四维原场**，不把更新时间认作物理热长。

## 1　两号之间的有限图

先用任意有限正格律。\(f,g\) 是取值在同一有限维实空间的两份有界读数。写 \(H=\sum_i c_i Q_i\)，\(c_i>0\)，\(Q_i\) 是自伴正收缩，要求对每个 \(i\) 至少有 \(Q_i f=0\) 或 \(Q_i g=0\)。例子为
\[
              Q_i=I-E_\rho[\,\cdot\mid U_{D_i^c}]
\]
及只在 \(D_i\) 上更新的可逆 Markov 核 \(K_i\) 给的 \((I-K_i)/2\)。不要求不同项可交换。

给出对称非负数 \(a_{ij}\)，对所有标量 \(v\)
\[
 \operatorname{Re}\langle Q_i v,Q_j v\rangle
 \ \ge\ -a_{ij}\sqrt{\langle v,Q_i v\rangle\langle v,Q_j v\rangle}.
                                                                     \tag{MS1}
\]
总可取一。交换的两个算子其乘积为正，可取零。对条件重抽有以下特别情形。

* 若 \(D_i,D_j\) 彼此包含，两个条件期望按塔式交换。
* 在原单面 Wilson 律上，若两集合不交且没有一张原面同时碰到两者，给共同外部后它们条件独立，两个条件期望交换。
* 一般只改原边的可逆核要单独检查 MS1。它可能读取遥远处的控制位，不能只看改动坐标。

取实角 \(\theta_i\)，有 \(Q_i f\ne0\) 时取零，有 \(Q_i g\ne0\) 时取 \(\pi\)。二者均为零时自由。定义对称矩阵及常数
\[
 C_{ij}=\sqrt{c_i c_j}\, a_{ij}(1-\cos(\theta_i-\theta_j)),\quad
 \kappa=\lambda_{\max}(C),\quad
 V=\sum_i c_i\cos\theta_i Q_i,\quad W=\sum_i c_i\sin\theta_i Q_i .
                                                                    \tag{MS2}
\]
则
\[
              V^2+W^2\ \preceq\ H^2+\kappa H.                    \tag{MS3}
\]
事实上展开左端，减 \(H^2\)，用 MS1 后恰由 \(C\) 对向量
\((\sqrt{c_i\langle v,Q_i v\rangle})_i\) 的二次型上控。也可以给各点任意实 Hilbert 空间单位向量，固定两端相反，\(\cos\theta_i\) 取第一坐标，\(\cos(\theta_i-\theta_j)\) 换成内积，余坐标逐个作平方。

令 \(u=(f+g)/2,\ v=(f-g)/2\)。由角的端值条件
\(Vu=Hv,\ Vv=Hu,\ Wu=Wv=0\)。由 MS3 得
\[
 \boxed{\quad
 \left\langle u,{H\over H+\kappa}u\right\rangle
                      \le\|v\|^2 .
 \quad}                                                            \tag{MS4}
\]
核上取零，\(\kappa=0\) 时商为正谱投影。确实以 \(H^2+\kappa H+\epsilon I\) 的负半次幂左乘 \(V\) 得到收缩算子，用在 \(v\) 上，再让 \(\epsilon\downarrow0\)。没有要求逆有界。对 \(\kappa>0\) 令 \(h=\kappa(H+\kappa)^{-1}u\)，可得
\[
 \begin{split}
  \|h-u\|^2+\kappa^{-1}\langle h,Hh\rangle
   &=\inf_z\{\|z-u\|^2+\kappa^{-1}\langle z,Hz\rangle\}
                 \le\tfrac14\|f-g\|^2,\\
 \|{\bf1}_{(\delta,\infty)}(H) f\|^2
   &\le\tfrac14(1+\sqrt{1+\kappa/\delta})^2\|f-g\|^2 .           \tag{MS5}
 \end{split}
\]
第一行系数 \(1/4\) 和第二行的预因子直接保留向量值，不对标签数估计。半群保正且保常数时，预解为指数时间平均，\(h\) 仍取值在 \(u\) 值域的闭凸包。若 \(\kappa=0\)，取 \(h=P_{\ker H}u\) 即可。

另有适合相关不接近一的版本。写 \(D=\kappa(H+\kappa)^{-1}\)，\(\kappa=0\) 时用核投影。展开 MS4 得
\[
 \langle u,D u\rangle\ge\operatorname{Re}\langle f,g\rangle .
                                                                    \tag{MS6}
\]
若两份读数在保持 \(H\) 的对称下互换，由 Cauchy 左侧至多 \(\langle f,D f\rangle\)。这只在左端放一次读数。若某一端相关为负，可先把 \(g\) 变号。

## 2　跨不同宽度的交叉，先将正项合并

用两个正半定算子 \(S,T\) 替代 MS1 的单个项。若 \(S\) 是投影，\(T\) 是任意非负算子，\(\operatorname{Re}\langle S u,T u\rangle\) 的负部不超过
\(\|S u\|\sqrt{\langle u,T u\rangle}\sqrt{\|S T S\|}\)。
直接把一只大块附近的全部小块当作 \(T\) 仍不够。它们在同一方向上的最大谱值可达相接的小块个数。下面保留这部分的整项平方。

设 \(Q=I-P\) 为大块的亏投影，\(P f\) 是给块外的条件期望。小块 \(j\) 全部列入，同时按大块中心相位收费。固定 \(u\)，把小块作用于 \(P u\) 的和写成
\[
 Q\sum_j d_j Q_j P u,\qquad d_j\ge0.
\]
若 \(D_j\subseteq D\) 或两者不接触，相应项为零。不同的 \(j\) 各自有靠近 \(D\) 边界的作用区，即使它们不相交，也不能以正交为由把平方和拆开。这里换用真正的**整层**条件期望。

### 2.1　把一色归到一个投影

取不相交、互不共面的 \(D_j\)，令 \(H_{\rm col}=\sum_j Q_j\)，
\(Q_{\rm col}=I-\prod_j(I-Q_j)\)。同色的条件期望可交换。因而在给色外原场后，
\[
         Q_{\rm col}\preceq H_{\rm col},\qquad
         H_{\rm col}^2\succeq H_{\rm col}.
\]
前一方向不能直接把 \(Q_{\rm col}\) 的慢模式交还给 \(H_{\rm col}\)。可以让同时收费的对象就是 \(Q_{\rm col}\)，或采用下一节的局部估计。

### 2.2　给冲突定向，只数每个小块附近的大块

设 \(\mathcal E\) 是无向边集，图外 MS1 可取零。给图内每边任选一个方向，以下写 \(i\to j\)。通常从大块指向小块。令
\[
 w_{ij}=1-\cos(\theta_i-\theta_j),\qquad
 d=\max_j\sum_{i\to j}c_i,\qquad
 d_2=\max_j\sum_{i\to j}c_i w_{ij}^2 .                            \tag{MS7}
\]
**没有出度上界**。对任意 \(\eta>0\) 有
\[
 \boxed{\quad V^2+W^2\preceq(1+\eta) H^2+
                \big(4\sqrt{d\,d_2}+d_2/\eta\big)H .\quad}       \tag{MS8}
\]

为见此点，取任意 \(u\)，置 \(z_i=Q_i u,\ E=\langle u,Hu\rangle,\ S=\|Hu\|\)，
\[
  A^2=\sum_{j,k} c_jc_k
       \left(\operatorname{Re}\langle z_j,z_k\rangle\right)_+ .
\]
\(A^2-S^2\) 只来自图内的负交叉。对每个 \(i\) 只保留 \(i\to j\) 且内积为负的 \(j\)，记作 \(N_i\)，则
\[
 \begin{split}
 T(w)&=-2\sum_i c_i\operatorname{Re}
                    \Big\langle z_i,\sum_{j\in N_i} c_j w_{ij}z_j\Big\rangle\\
 &\le 2\sqrt{E}\left(\sum_i c_i
                         \Big\|\sum_{j\in N_i}c_jw_{ij}z_j\Big\|^2\right)^{1/2}
 \le 2\sqrt{E\,d_2}\ A .                                          \tag{MS9}
 \end{split}
\]
第一步用 \(\sum c_i\|z_i\|^2\le E\)。第二步在平方内只舍负项，然后对每对 \(j,k\) 以
\(\sum_{i\to j,i\to k} c_i w_{ij}w_{ik}\le d_2\) 收口。特别 \(A^2-S^2=T(1)\le2\sqrt{Ed}\,A\)，推出 \(A\le S+2\sqrt{Ed}\)。MS3 的左端减 \(S^2\) 至多 \(T(w)\)。代入并将 \(2\sqrt{Ed_2}\,S\) 吸收到 \(\eta S^2+Ed_2/\eta\)，得 MS8。这个证明需要把展开后的**所有**正交叉放回 \(A^2\)，包括图外那些对。

因此 MS4–5 的右边至多多一个 \(1+\eta\)（MS5 第二行先乘到根号下相应位置），取
\[
           \kappa={4\sqrt{d\,d_2}+d_2/\eta\over1+\eta}.           \tag{MS10}
\]
MS6 的下端相应减去 \(\eta\|v\|^2\)。例如 \(\eta=1\) 时不用任何阈值匹配，且 \(d_2\le4d\)。还可让主系数趋于一。若 \(d>0\)，对 MS9 用平方根精确解得
\[
       \|V u\|^2+\|W u\|^2
       \le S^2+2\sqrt{Ed_2}\big(\sqrt{Ed}+\sqrt{S^2+Ed}\big)
       \le (1+\sqrt{d_2/d}) S^2+4\sqrt{d d_2}\,E .
\]
这在各直接接触的角差都小的时候使右端主系数接近一。

**从允许的速率中取量。** 对每个矩形公共方向，以 \(0\) 至 \(\pi\) 的固定 Lipschitz 函数将两端在格距 \(b\) 的量级上隔开。宽 \(w\le b\) 的不定长块族若只在中心的 \(O(w)\) 邻域内相接，取
\[
 d_j(r)=\sum_{i\to j:\,w_i=r}c_i,\qquad
 \kappa\ \le\ {C\over b^2}
       \sqrt{\sup_j\sum_r d_j(r)}\sqrt{\sup_j\sum_r r^4d_j(r)}.
                                                                    \tag{MS11}
\]
此处宽按相接两块中较大的一方计，分组时至少取一。MS11 用 MS10 的 \(\eta=1\)，以及 \(w_{ij}\le C w_i^2/b^2\)。不接触的块其角差无需小。下一节去掉四次矩的要求。

## 3　保留小块之间的抵消，只用宽度二次矩

下面给出本轮的主要比较。它还允许同时加上原场扩散，**不需要**逐边或逐双边好补集估计。对每个块取一个位置 \(\xi_i\)，先用整数时间圆上的位置，距离为较短圆距。正边的时间用起点。给宽度 \(r_i\) 为不小于一的二幂。假定只要
\[
           {\rm dist}(\xi_i,\xi_j)>a\max(r_i,r_j)
\]
就有 \(\operatorname{Re}\langle Q_i z,Q_j z\rangle\ge0\)。这里 \(a\ge1\) 固定，与本节之外的格距无关。若块含于各自中心半径 \(r_i\) 的圆段内，对原热浴可取 \(a=3\)。同理可用四维环面上的最大圆距，或固定维数的坐标子集。

**扩散项。** 还可在 \(H\) 中同时保留
\[
              H_0=\sum_e L_e,\qquad
      L_e={\nu_e\over\beta}\,\nabla_e^*\nabla_e,\qquad
               0\le\nu_e\le\nu .
\]
系数是预定的实数。\(L_e\) 位于边起点，半径视作一。只需证明光滑函数上的估计。以下用 \(\nu_e\) 全正或全零，使整算子有该核心，零与正混合可先在零边加 \(\epsilon/\beta\)，用闭型或预解极限。对块 \(i\) 与 \(e\) 不相交且无共面时，\(Q_i=I-P_{D_i}\) 与 \(L_e\) 在光滑函数上交换，交叉非负。对一般 \(Q_i\) 则把这类远距非负性列作条件。

不同原边 \(e,e'\)，两次分部给
\[
 \begin{split}
 \operatorname{Re}\langle L_e z,L_{e'} z\rangle
    ={\nu_e\nu_{e'}\over\beta^2}
       E_\rho\left[ |\nabla_e\nabla_{e'}z|^2+
            \operatorname{Re}\langle \nabla_e z,
             (\nabla_e\nabla_{e'}S)\nabla_{e'}z\rangle\right].
 \end{split}                                                       \tag{MS12}
\]
对实标量按积三球度量，向量值逐列相加。四维各向同性单面 Wilson 作用含 \(\beta\)。混合 Hessian 的范数至多 \(C\beta\)，非共面时为零。于是若只计扩散与扩散，MS3 中对任意单位向量权之间的交叉亏损至多 \(C\nu E/\ell^2\)，其中 \(1/\ell\) 是单位向量权关于位置的 Lipschitz 常数，\(E=\langle z,Hz\rangle\)。同一位置可容纳任意多根边，因每根边处的共面数有界。

**二次矩。** 只对有界块（不含 \(L_e\)）定义
\[
 D_r=\sup_{\xi}\sum_{\substack{i:\ r_i=r\\
                     {\rm dist}(\xi_i,\xi)\le r}}c_i,\qquad
                B=\nu+\sum_{r} r^2D_r .                           \tag{MS13}
\]
以下 \(C\) 仅依赖位置维数、\(a\) 和 MS12 的常数。给全部位置附单位向量 \(\Phi(\xi)\)，允许值域为任意有限维实 Hilbert 空间。写
\[
 H_\Phi z=\sum_i \Phi(\xi_i)\otimes c_i Q_i z+
                    \sum_e\Phi(\xi_e)\otimes L_e z .
\]
则
\[
 \boxed{\qquad
        \|H_\Phi z\|^2\le 2\|Hz\|^2+
             C B\,{\rm Lip}(\Phi)^2\langle z,Hz\rangle .
 \qquad}                                                          \tag{MS14}
\]
对于常向量左端恰为 \(\|Hz\|^2\)。MS14 也可将二换成 \(1+\eta\)，\(C\) 可依赖 \(\eta>0\)。最值得强调的是二次矩只数**同宽度同邻域**的速率。不能先把细块全部归到最宽的大块，再以最大相碰数估计。

### 3.1　局部总和的自洽估计

固定光滑 \(z\)。对有界块写 \(f_i=c_i Q_i z\)，其余写 \(f_e=L_e z\)，把后者视作小于所有宽度的最底一层。记 \(S_*=\|Hz\|,\ E=\langle z,Hz\rangle,\ P=\sqrt{B E}\)，
\[
 E_r=\sum_{r_i=r}c_i\langle z,Q_i z\rangle,\quad
 \sum_r E_r\le E,\qquad
 \sum_{r_i=r}\|f_i\|^2/c_i\le E_r.
\]
\(E=0\) 时各项为零。否则 \(S_*>0\)。在这个固定格与固定 \(z\) 上定义
\[
             M=\sup_\Phi{\|H_\Phi z\|\over S_*+P\,{\rm Lip}(\Phi)} .
                                                                    \tag{MS15}
\]
遍历所有单位球面值映射和所有有限维目标空间。由于只有有限个 \(f_i,f_e\)，初始的 \(1\le M<\infty\) 无须任何统一性。

令 \(\Psi\) 为范数至多一的向量值映射。把 \(\Psi/2\) 加上末坐标 \((1-\|\Psi\|^2/4)^{1/2}\) 后用 MS15，得
\[
           \|H_\Psi z\|\le C M(S_*+P\,{\rm Lip}(\Psi)).            \tag{MS16}
\]
可将多组权先作**正交直和**，只要每点范数和总 Lipschitz 常数有界。范数由一改成固定常数也只改 \(C\)。

每个 \(r\) 取中心的极大 \(r\)-分离网。设 \(\alpha_k\) 是中心 \(\xi_k^*\) 半径 \(2r\) 内的非负单位分解，\(\chi_k\) 是从半径 \((2+a)r\) 内的一线性降到 \((3+a)r\) 外的零的截断。位置用最大圆距。每点只碰有界多个球，因为 \(r/2\) 开球不交且最大圆距的球体积倍增常数只依赖维数。可将 \((2-{\rm dist}(\xi,\xi_k^*)/r)_+\) 除以它们的和给 \(\alpha_k\)，分母至少一。此处只需有限位置上的 Lipschitz 截断。于是
\[
 0\le\sum_k\alpha_k(\xi)\chi_k(\xi')\le1,\qquad
 \sum_k\alpha_k(\xi)\chi_k(\xi')=1
                         \quad({\rm dist}(\xi,\xi')\le ar).
\]

若权 \(\Psi_k\) 支撑在这些扩大球上，一致有界，正交直和的 Lipschitz 常数至多 \(C l\)，则
\[
 \begin{split}
 \left(\sum_k\left\|\sum_{j<r}\Psi_k(\xi_j)\otimes f_j\right\|^2
       \right)^{1/2}
                \le C M\{ S_*+P(l+1/r)\}.                        \tag{MS17}
 \end{split}
\]
这里 \(j<r\) 表示所有更细级，**含全部扩散项**。证明先用 MS16 估全和，再减掉 \(R\ge r\) 的项。每个球内后者的速率和至多
\(C\sum_{R\ge r}D_R\le CB/r^2\)，由 \(\xi_i\) 的位置计，不数块的全部内部点。对球内和用带速率 Cauchy，再用球的重数上端，增量至多 \(CP/r\)。若保留 \(R=r\) 的项同样适用。特别地，单层有
\[
          \sum_k\left(\sum_{i:\,r_i=r}
                      \alpha_k(\xi_i)\|f_i\|\right)^2\le C D_r E_r .
                                                                    \tag{MS18}
\]

### 3.2　闭合 MS15

在 \(\|H_\Phi z\|^2-S_*^2\) 中，除了 MS12 已控的双扩散外，交叉项为负号乘
\[
 w_{ij}\operatorname{Re}\langle f_i,f_j\rangle,\qquad
 w_{ij}=\tfrac12|\Phi(\xi_i)-\Phi(\xi_j)|^2 .
\]
令 \(l={\rm Lip}(\Phi)>0\)，\(a_r=\min(1,rl)\)。同层两块只保留中心距至多 \(ar\) 的项即可上控总差，绝对值求和至多 \(C a_r^2 D_r E_r\)。这是按相碰两块的同宽速率和作 Schur，或由 MS18 得到。不同级时令 \(r_i=r\) 为较粗一级。此时**先乘**
\(\sum_k\alpha_k(\xi_i)\chi_k(\xi_j)\)
后再取每个球内整和的绝对值。乘这个因子给的是上端，因为去掉的全是减号后的非正项。没有把靠近界面的正部逐对删掉。

写 \(\phi_{ik}=(\Phi(\xi_i)-\Phi(\xi_k^*))/a_r\)，在 \(\alpha_k\) 或 \(\chi_k\) 的支持内有界。每个球内
\[
         2w_{ij}/a_r^2=
           \|\phi_{ik}\|^2+\|\phi_{jk}\|^2-2\langle\phi_{ik},\phi_{jk}\rangle .
\]
右端对 \(j\) 的三组权乘 \(\chi_k\)，其直和范数有界，Lipschitz 常数至多 \(C(1/r+l)\)，因为 \(l/a_r\le1/r+l\)。靠近球外时用截断本身的变化即可。以 MS17 估三组 \(j\) 端细项整和，MS18 估 \(i\) 端粗项，故交叉增量至多
\[
 C M\sum_r a_r^2\sqrt{D_r E_r}
                 \{S_*+P(l+1/r)\}\le C M\,lP(S_*+lP).
                                                                    \tag{MS19}
\]
最后用 \(\sum_r r\sqrt{D_r E_r}\le P,\ a_r^2\le rl,\ a_r^2/r\le r l^2\)。MS12 和同层两块的和至多 \(Cl^2P^2\)。于是
\[
     \|H_\Phi z\|^2
       \le S_*^2+C l^2P^2+C M\,lP(S_*+lP).
\]
除以 \((S_*+lP)^2\) 取上确界得 \(M^2\le C(1+M)\)。故 \(M\) 统一有界。把此值代回上式，交叉项用 Young，得到 MS14。若 \(l=0\) 则直接取等。这个论证对任意固定格上的读数都成立，并没有假设局部壳内的原场接近积律。

### 3.3　为什么要保留小块的有符号和

若只用 MS7–11，激活两级边长 \(1,R\) 的四维立方块，逐平移的速率分别为 \(1,R^{-6}\)，则 MS13 的 \(B\) 有界。只要一个单边接触 \(O(R^3)\) 个大块边界，直接把 MS7 的 \((1-\cos)^2\) 求和就可能得到 \(R/b^4\) 而非 \(O(1/b^4)\)。统一用中心距放大时可能达到 \(R^2/b^4\)。MS17–19 的上端在这种情况没有 \(R\) 的幂损失。不把 MS11 上端大理解成实际动力学快。

## 4　同一读数同时适用所有尺度

取有限四维周期格，整圈长度 \(16b\)，四轴相同。再使用第 148 轮 CY20–23 的两个号 \(A,A'\)，分别读时间 \(-2b,2b\) 处的两片以及时间 \(6b,10b\) 处的两片。写
\[
        f=e_A,\quad g=e_{A'},\quad
        u=(f+g)/2,\quad v=(f-g)/2,\quad e=\Pr(A\ne A') .
\]
\(e_A\) 是标准基，\(e=O(1/X)\)，\(m=X+O(1)\) 个标签，\(\rho(A=i)=p_i\in[3/(4m),5/(4m)]\)。先固定所在的物理层与容差，再取足够晚的外盒和足够细的本层相容格，最后送物理层。同样的证明也可用于任意给定的两份读数，只要它们的支撑相隔固定正比例，且按真实联合律估计失配。这里不从热谱独自推断公共号，实际使用 [B1–12](math_tools/handoffs/2026-12-15/physical-bands140/README.md) 的正短时输入。原场非负整数步的地方无须补假设任意实幂均为正核。

对 \(1\le R\le b\)，取所有平移的**完整**立方块 \(D_R(x)\)。为使方向反射不改变约定，取两个端点均在以 \(x\) 为中心、最大圆距不超过 \(R\) 的闭立方中的所有原边。令
\[
   H_R=R^{-4}\sum_x Q_{D_R(x)},\quad
   Q_D=I-E_\rho[\cdot\mid U_{D^c}],\qquad
   H_{\boldsymbol\lambda}=\mathcal L/\beta+
                    \sum_{R=1}^{b}\lambda_R R^{-2} H_R,\qquad
               \lambda_R\ge0,\quad\sum_R\lambda_R=1 .             \tag{MS20}
\]
\(\mathcal L\) 是 \(\rho\) 下所有原边的 \(\nabla^*\nabla\)。高斯动量未加进 \(\rho\)。这里 \(R\) 是裸格步宽，不是热周期。

取四维位置。每个块向上进最小的二幂 \(r\ge R\)，故
\(D_r\le C\sum_{r/2<R\le r}\lambda_R/R^2\)，MS13 的 \(B\le C\)（此处 \(D_r\) 是速率上端，勿与 \(D_R(x)\) 混同）。对两端片集合取角。离初端任一片时间距 \(\le b\) 处角零，离末端任一片 \(\le b\) 处角 \(\pi\)，其间线性插值。则 \({\rm Lip}(\Phi)\le\pi/(2b)\)。令 \(V\) 是 \(H_\Phi\) 第一坐标。对非光滑 \(f,g\) 和任意光滑 \(z\) 仍有
\[
                  \langle u,H_{\boldsymbol\lambda}z\rangle
                              =\langle v,Vz\rangle .               \tag{MS21}
\]
实际每一个 \(L_e\) 在不读该边的一端与试量配对为零，由条件分部即可，勿求硬指示的导数。

与 MS4 相同，在 MS14 使用 \(1+\eta\) 版本，故对 \(\kappa=C_\eta/b^2\)
\[
 \inf_h\left\{\|h-u\|^2+\kappa^{-1}
                \langle h,H_{\boldsymbol\lambda}h\rangle\right\}
        \le(1+\eta)e/2 .                                          \tag{MS22}
\]
只需把 MS21 的 \(z\) 换成 \((H_{\boldsymbol\lambda}+\kappa)^{-1}u\)，或先在光滑核心上逼近。因为
\(\|V z\|^2\le(1+\eta)\langle z,H_{\boldsymbol\lambda}(H_{\boldsymbol\lambda}+\kappa)z\rangle\)，左端与 \(u\) 的内积由后一个二次型和 \(\|v\|\) 上控。MS5 第一行的变分公式给结论。

**找同一份 \(h\)。** 有单纯形值、规不变的 \(h\) 使
\[
 \boxed{\quad
 \|h-u\|^2+\kappa^{-1}\left\{ \beta^{-1} E|\nabla h|^2+
                 \max_{1\le R\le b}R^{-2}\langle h,H_R h\rangle\right\}
                        \le (1+\eta)e/2 .
 \quad}                                                            \tag{MS23}
\]
可直接取在概率单纯形上最大化 MS22 左端的 \(\boldsymbol\lambda\)，再取相应的唯一
\(h=\kappa(H_{\boldsymbol\lambda}+\kappa)^{-1}u\)。
确实有限格所有 \(H_R\) 有界，预解恒等式保证连续性，沿任一单纯形线段的单侧导数是
\[
      \kappa^{-1}\sum_R \dot\lambda_R R^{-2}
                               \langle h,H_R h\rangle .
\]
取线段向任意顶点的方向，导数非正，说明极大点的加权均值已经不低于所有单项。扩散和每一热浴均保持单纯形值与规变不变性，故预解也保持。也可按投影到闭凸集不增加梯度、条件方差和距 \(u\) 的平方来证明。进一步
\[
 E\|h-e_A\|_1=2(1-\langle h,f\rangle)=O_\eta(e).
                                                                    \tag{MS24}
\]
上式左边是向量一范数，内积包含原场积分。因
\(1-\langle h,u\rangle=\|v\|^2+\langle u,u-h\rangle\le(2+\eta)e/2\)，且 \(1-\langle h,g\rangle\ge0\)。这一阶没有开平方。

## 5　完全对称的同一组指示与逐块六次幂

从现在起取 \(\eta=1\)。将 \(h\) 在所有原格平移上平均，再对四向中心翻转和超立方点群取平均，得 \(h^\circ\)。紧接 [CY29](math_tools/handoffs/2026-12-15/physical-cylinder148/README.md) 的证明。设后一个有限群的阶 \(D\le16\cdot384\)，
\(Z=D^{-1}\sum_\gamma e_{A(\gamma\omega)}\)，\(J\) 为 \(Z\) 的第一个非零坐标。仍有
\[
 E\|h^\circ-Z\|_1\le C/X,\qquad \Pr(J=i)\le D p_i .
\]
这里只对原先的 \(A\) 取群平均，平移误差由 [B11](math_tools/handoffs/2026-12-15/physical-bands140/README.md)、[CP2–3](math_tools/handoffs/2026-12-15/physical-compression129/README.md) 与 CY23 后两段的两次切向比较支付。\(J\) 本身可以不平移不变。整块 \(H_R\) 对所有对称不变。故 \(h^\circ\) 的每一个能量上端仍成立。

按 CY30 的同一首命中函数，由 \(h^\circ\) 得 \(G=(G_0,G_1,\ldots,G_m)\)。其在单纯形上取单纯形值，Lipschitz 常数仅依赖 \(D\)，不随 \(m\) 变。在 \(Z\) 的 \(1/(3D)\) 一范数邻域内它是 \(e_J\)。条件方差写成两份条件独立根之差的均方的一半，可逐块使用 Lipschitz。得
\[
 \begin{split}
 &\rho(G\ne e_J)\le C/X,\qquad
     \max_{i\ge0}E G_i\le C/X,\qquad
     \sum_i \rho(\nabla G_i\ne0)\le C/X,\\
 &E|\nabla G|^2\le C\beta/(b^2 X),\qquad
   \sum_i E|\nabla G_i|\le C\sqrt\beta/(bX),\\
 &\sup_{1\le R\le b}R^{-2}\langle G,H_R G\rangle
                                            \le C/(b^2 X).
 \end{split}                                                       \tag{MS25}
\]
梯度按弱导数理解。等于常数的水平集上弱导数几乎处处为零。至多 \(3D+1\) 个分量可同时变化。与 CY31–32 同样由余面积公式，存在超过 \(cX\) 个互不交的全对称事件，质量在 \([c/X,C/X]\) 内，每个周界至多 \(C\sqrt\beta/(bX^2)\)。

**单个更新。** 由平移给每一个 \(x\) 相同能量。对任意 \(1\le R\le b\)，任意 \(D'\subseteq D_R(x)\)，
\[
 \begin{split}
 \boxed{\quad
       E\,\operatorname{Var}(G\mid U_{(D')^c})
                 \le {C\over X}(R/b)^6 .
       \ }                                                        \tag{MS26}
 \end{split}
\]
因为最大块的左边恰是 \(R^4\langle G,H_R G\rangle/(16b)^4\)。\(G\) 为所有块共用，条件方差是求迹后的方差。对固定 \(D'\) 上任何只改该集合、保整圆平衡的更新，给外部的首末边缘均是原条件律，故改变量的均方至多 MS26 右侧四倍。这不要求可逆。取最小宽度一，包括单边和有公共端面的任意一对边。MS26 能直接给 CY34–35 的量级，去掉局部隙和裸斜率的额外前提。这里依赖的仍是 CY20 上游高秩历史。

**事后选址。** 直接将 MS26 逐点用于选中的 \(x\) 一般不成立。用任意两份边缘均为 \(\rho\) 的原场 \(\omega,\omega'\)，令 \(\mathcal D\) 为所有取值有变化的原边。定义
\[
 R_*(\omega,\omega')=
 \min\{R\ge1:\exists x,\ \mathcal D\subseteq D_R(x)\}.
\]
若无变化则另取零。无需假设选择者可测于哪一侧，不要求在选中块上按条件核更新。对 \(1\le R\le b/3\)
\[
 \boxed{\quad
 E\big[|G(\omega)-G(\omega')|^2\,{\bf1}_{R_*\le R}\big]
                          \le {C\over X}(R/b)^2 .
       \ }                                                        \tag{MS27}
\]
取中心的极大 \(R\)-分离网，总数 \(O((b/R)^4)\)。每个小块都在一个半径 \(2R\) 的网点块之内。对每个网点，给这只较大块以外的所有边取 \(G\) 的条件均值 \(m\)。若改变局限在块内，两场用的是同一个 \(m\)。取严格正有限格原积分给的版本，或在两根的零测集外用同一代表。于是这份平方在该事件上的期望至多
\(2E|G(\omega)-m|^2+2E|G(\omega')-m|^2\)，两笔都按完整边缘算，不用选址后的分母。MS26 对网点求和即得。多尺度形式为
\[
 E\left[ (b/R_*)^{2-\alpha}|G(\omega)-G(\omega')|^2
                   {\bf1}_{0<R_*\le b/3}\right]\le C_\alpha/X
                     \qquad(0<\alpha<2),                         \tag{MS28}
\]
由二进分层累加。

**同时改很多处。** 预定 \(D'\) 可分为互不交且无共面的一批集合 \(D_j\subset D_{R_j}(x_j)\) 时，给 \(D'\) 外条件独立，在每个外场按乘积方差不等式再积分，得到
\[
          E\,{\rm Var}(G\mid U_{(D')^c})
                        \le {C\over X}\sum_j(R_j/b)^6.            \tag{MS29}
\]
若使用多个预定模板，允许看完整对后再挑一个。仿 MS27 的同一条件均值法，按全部模板的右边总和乘四上控变化平方。不能将这一步改成只付所挑模板的代价。尤其每一尺度上固定有限色的分块同时全重抽，只需 \(O((R/b)^2/X)\)，即使给定块外后首末各块的更新随机性相互有关。两端的条件边缘必须正确。

## 6　一串自适应更新的可测下端

**小过渡区消掉一次开方。** 在任意两根同边缘联合律 \(\pi\) 上的事件 \(\mathcal A\)，置 \(u_{\mathcal A}=E_\pi[|G-G'|^2{\bf1}_{\mathcal A}]\)。MS25 给
\[
 E_\pi[|G-G'|{\bf1}_{\mathcal A}]
             \le u_{\mathcal A}/\sqrt2+C\sqrt{u_{\mathcal A}/X}.
                                                                    \tag{MS30}
\]
两个端点都满足 \(G=e_J\) 时距离只可能为零或 \(\sqrt2\)，其余质量至多 \(C/X\)。因而以
\[
 B_{\mathcal A}=\begin{cases}
 (R/b)^3 &\text{指定一处块},\\
 R/b &\text{事后选一处块，或有限色全铺的一次选色},\\
 (\sum_j(R_j/b)^6)^{1/2} &\text{MS29 的一个预定表}
 \end{cases}
\]
计，每次变化的一阶矩至多 \(C B_{\mathcal A}/X\)。对大于一的 \(B_{\mathcal A}\) 仍可用 \(C(B_{\mathcal A}+B_{\mathcal A}^2)/X\)，限 \(B_{\mathcal A}\le1\) 时前一简式适用。指定一处的事件表示所有改动在该块内，事件本身不必是预定的。同样不需要满足任何核平衡，只用两边缘。

取任意有限序列 \((\omega_0,\ldots,\omega_M)\)，每一个时刻边缘均为 \(\rho\)，允许时序不齐次、有记忆或不可逆。为每一步预定一组允许变化的模板和一项例外概率 \(\eta_j\)。若除去例外，都可在对应 MS26、27、29 或这些模板的有限并内发生（有限并先以平方预算相加），则
\[
 \Pr\{J(\omega_M)\ne J(\omega_0)\}\le
      {C\over X}\left[1+\sum_{j=1}^M(B_j+B_j^2)\right]
                 +\sum_j\eta_j .                                  \tag{MS31}
\]
由首末至多 \(C/X\) 的例外、逐步三角不等式及 MS30 即得。若只看一个原始小事件而边缘在预定各时刻不同，不能直接以 MS31 代入。

特别是，首末距独立 TV 至多 \(1-\epsilon\)，\(\sum\eta_j\le\epsilon/2\)，每一步 \(B_j\le1\) 时，
\[
       \boxed{\ \ \sum_{j=1}^M B_j\ge c_\epsilon X .\ \ }          \tag{MS32}
\]
只要首末有固定的改号率，也可用同一结论。单次预算等宽时，热平衡从已知坐标任取半径 \(R\le b/3\) 的块，要至少 \(c_\epsilon X b/R\) 步；若每一步的块位置预定，则要至少 \(c_\epsilon X(b/R)^3\) 步。全铺交替若用固定数目的颜色分开、每次同时改一色，每轮仍要在 \(b/R\) 的尺度上计时。若模型中程允许跳跃与 Hamilton 连续段交替，可用 MS25 的一阶梯度界把连续段的 \(\sqrt\beta\,\ell/b\) 加到 \(\sum B_j\)，其中 \(\ell\) 取 [CY27](math_tools/handoffs/2026-12-15/physical-cylinder148/README.md) 的平衡条件速度积分。条件方向速度、分组表和误差均可直接检验，不针对给定模拟器预设接受率。

**可逆合成。** 对固定可逆链按一步变化平方计，谱不等式 \(1-x^M\le M(1-x)\) 对 \([-1,1]\) 成立，故 MS32 可把 \(M B\) 换成 \(M B^2\)。对不同时刻的可逆核也可保留平方。具体地，令 \(P_j\) 是每个时刻的 Markov 算子，均保 \(\rho\)、自伴且 \(P_j\ge-\xi I\)（\(\xi<1\)），令 \(u_M=G,\ u_{j-1}=P_j u_j\)。则
\[
 \begin{split}
 D&=E|G(\omega_0)-G(\omega_M)|^2
     =2\sum_j\langle G,(I-P_j)u_j\rangle,\\
 \sum_j\langle u_j,(I-P_j)u_j\rangle
  &\le { \|G\|^2-\|u_0\|^2\over 1-\xi}
   \le {D\over1-\xi},\\
 D&\le {2\over1-\xi}\sum_j E|G(\omega_j)-G(\omega_{j-1})|^2 .        \tag{MS33}
 \end{split}
\]
这里使用预定核按 Markov 次序合成。第一行用预定序列，第二行最后一步扣去了 \(\|G-u_0\|^2\)，第三行用全和的 Cauchy。于是若无例外，末端有上述独立程度，必须 \(\sum B_j^2\ge c_\epsilon (1-\xi)X\)。若只有平均意义的坏步，右侧再逐步加 \(2\eta_j\) 计单步平方。每步是真条件热浴可取 \(\xi=0\)，不能由每一整轮的可逆性代掉每步的负谱条件。

## 7　允许每一类各自挑选最难的尺度

如只用 MS25，每个 \(R\) 可以有不同的坏号。接下来的标量构造给出**同一批** \(\gtrsim X\) 个非负试量，在每个位置、每个宽度上都有六次幂界。它们允许极小的重叠。下节用这些量作正密度，届时无须先把重叠消掉。

在 MS20 的证明中只对第 \(i\) 个号作方程，记
\[
 \epsilon_i=E(f_i-g_i)^2,\quad
 \delta_i=E_\tau\Pr(f_i\circ\tau\ne f_i),\quad
              d_i=\epsilon_i+\delta_i .
\]
\(\tau\) 是均匀的四向格平移。\(\sum_i d_i\le C/X\)，因为一次改号只改变两个指示。令 \(\boldsymbol\lambda_i\) 分别最大化各自的 MS22，得 \([0,1]\) 值解 \(h_i\)，不再要求各解相加为一。由于算子保持均值，\(E h_i=p_i\)。并且
\[
 E|h_i-f_i|=2(p_i-\langle h_i,f_i\rangle)
                        \le C\epsilon_i.                         \tag{MS34}
\]
理由是 \(p_i-\langle h_i,u_i\rangle=\|v_i\|^2+\langle u_i,u_i-h_i\rangle\)，用 MS22，再用 \(\langle h_i,g_i\rangle\le p_i\)。按 §5 取对称平均，记作 \(a_i\)。于是
\[
 \begin{gathered}
 E|a_i-Z_i|\le C d_i,\qquad E a_i=p_i,\qquad
             \sum_i d_i\le C/X,\\
 E|\nabla a_i|^2\le C\beta d_i/b^2,\qquad
        E\,{\rm Var}(a_i\mid U_{D_R(x)^c})\le C d_i(R/b)^6 .
                                                                    \tag{MS35}
 \end{gathered}
\]
\(Z_i\) 是 §5 的群平均。\(H_R\) 是全平移组的和，故先平均读数得到的每个块上界对这个位置同时成立。没有给每个 \(x\) 单独再优化一次。

固定 \(\eta>0\)，删去 \(d_i>C_\eta/X^2\) 的号。被删数至多 \(\eta X\)，所占真质量至多 \(C\eta\)。其余号取
\[
       A_i=\psi(a_i),\qquad B_i={\bf1}_{Z_i>0},
       \qquad p_i\le E B_i\le Dp_i .
\]
用 CY30 的 \(\psi\)。在 \(A_i\ne B_i\) 或有非零导数之处必有 \(|a_i-Z_i|\ge1/(3D)\)。故
\[
 \boxed{\begin{split}
 \rho(A_i\ne B_i)&\le C_\eta X^{-2},\qquad A_i\in[0,1],\\
 E|\nabla A_i|^2 &\le C_\eta\beta/(b^2X^2),\qquad
 E|\nabla A_i|\le C_\eta\sqrt\beta/(b X^2),\\
 E\,{\rm Var}(A_i\mid U_{D_R(x)^c})
              &\le C_\eta(R/b)^6/X^2
                 \qquad(\forall x,\ 1\le R\le b).
 \end{split}}                                                     \tag{MS36}
\]
有界重叠指 \(B_i\) 每点至多 \(D\) 项为一。\(A_i\) 可能在例外点重叠更多，但全部例外并的质量是 \(O_\eta(1/X)\)。本式没有把 MS25 的 \(G_i\) 换成任意一套重叠试量。对同一 \(A_i\) 可以同时控制任意预定 \(D'\) 或事后挑选的位置，按 MS27 的证明将六次幂改为二次幂。

### 7.1　一次费用控制全部观察时刻

设 \(\omega_0,\ldots,\omega_M\) 是平稳边缘为 \(\rho\) 的时变 Markov 链，每一步核 \(P_j\) 预定、可逆且谱在 \([-\xi,1]\)，\(\xi<1\)。对任意实向量读数 \(F\)，记
\(a_j=E|F(\omega_j)-F(\omega_{j-1})|^2\)。则有
\[
 \boxed{\quad
 E\max_{0\le k\le M}|F(\omega_k)-F(\omega_0)|^2
                \le {40\over1-\xi}\sum_{j=1}^M a_j .
 \quad}                                                          \tag{MS37}
\]
证法是让每一步独自反演一步和算子，勿用不齐次链的单一扩展生成元。取 \(f_j=(I+P_j)^{-1}F\)，则
\[
 F(\omega_j)-F(\omega_{j-1})=
 [f_j(\omega_j)-P_j f_j(\omega_{j-1})]
       -[f_j(\omega_{j-1})-P_j f_j(\omega_j)] .
\]
两方括号按正、反时序各为鞅差。二阶矩相等，均为
\(\langle F,(I-P_j)(I+P_j)^{-1}F\rangle\le a_j/(2(1-\xi))\)。
向前部分用鞅极大平方界的系数四，向后部分的前缀为总和减去后缀，极大值可用反向极大值的两倍。相加给 \(20/(1-\xi)\)，因而 MS37 留有余量。每步核只需知道同一边缘下的一步变化量。特别对固定条件正交投影可取 \(\xi=0\)。若想核验极大平方界，在首次范数过 \(t\) 时停，得 \(t\Pr(\max|M_j|>t)\le E|M_M|{\bf1}_{\max|M_j|>t}\)，积分后用 Cauchy 即可。

MS36 的每个好号取 \(\mathcal A_i=\{A_i=1\}\)，\(\rho(\mathcal A_i)\asymp X^{-1}\)。以上一步步用 MS26–29 的标量版。没有模板外例外时，
\[
 \Pr_{\rho(\cdot\mid\mathcal A_i)}
     \left\{\min_{j\le M} A_i(\omega_j)<1/2\right\}
       \le {C_\eta\over(1-\xi)X}\sum_j B_j^2.                     \tag{MS38}
\]
先在真平衡起点上作 MS37，然后只除一次真实质量。起点稀有，**没有**把途中各步的条件律当作 \(\rho\)。任何中途按场值选定的停时也同时受控，核表仍预定。若一条扫描可在任何这些好号上以固定概率离开广义区域 \(\{A_i\ge1/2\}\)，则其平方预算必达 \(c_\eta(1-\xi)X\)。例如每步在指定小块内作保正谱的更新，\(\sum_j (R_j/b)^6\) 就是该预算。

## 8　稀有起点，两条完整扫描路径无对数损失

现在把 MS35–36 接到 [SW34–37](math_tools/handoffs/2026-12-15/physical-sweep137/README.md) 的换律问题。下面的估计不要求找出一个对所有块都有统一似然比的正密度，比较的量是整条路径的 Hellinger 距离。

先任取概率律 \(\rho\)，非负 \(F\in L^2(\rho)\)，\(a=E F^2>0,\ \pi=F^2\rho/a\)。给定 \(M\) 个条件期望 \(P_1,\ldots,P_M\)，按这个预定顺序各重抽一次。两条路径都以 \(\pi\) 起步。记 \(\mathbb P\) 为每步用 \(\rho\) 的条件律，\(\mathbb Q\) 为每步用 \(\pi\) 的相应条件律。对全部 \(M+1\) 个坐标的真正联合律有
\[
 \boxed{\quad
 \int(\sqrt{d\mathbb P}-\sqrt{d\mathbb Q})^2
      \le {20\over a}\sum_{j=1}^M\langle F,(I-P_j)F\rangle .
 \quad}                                                           \tag{MS39}
\]
无须条件密度下端，可以有零。两边的重抽步骤条件在同一类坐标或更一般相同子 \(\sigma\) 域上，所用概率空间取标准 Borel。两条链可共享独立的预选扫描表，保留表后再平均。**不是**逐时拿两个路径边缘作条件比较。

证明令 \(\mathbb R\) 为从 \(\rho\) 起步以 \(P_j\) 更新的原平衡路径，\(x_j\) 是各时完整场。用未归一测度
\[
 d\mathbb M= F(x_0)F(x_M)\,d\mathbb R/a,\qquad \mathbb M(1)\le1.
\]
对单步置
\[
     B_j w= {\sqrt F\,P_j(\sqrt F w)\over\sqrt{P_j(F^2)}} ,
\]
分母零时取零。每一条件纤维内 \(B_j\) 都是非负秩至多一的算子，唯一可能的非零根 \(P_jF/\sqrt{P_j(F^2)}\le1\)。且
\[
 \begin{split}
 \langle F,(I-B_j)F\rangle
 &=E\left[P_j F^2-
             { \big(P_j(F^{3/2})\big)^2\over\sqrt{P_j F^2}}\right]\\
 &\le \tfrac32\langle F,(I-P_j)F\rangle .
 \end{split}                                                       \tag{MS40}
\]
在每个纤维用 \(s=\sqrt{P_j F^2}\)，\(r=P_j F/s\)，由 Jensen 得方括号至多 \(s^2(1-r^3)\le(3/2)s^2(1-r^2)\)。上式首个 \(P_j F^2\) 均指 \(P_j(F^2)\)。

沿 \(\mathbb R\) 给定原根和每步保留的外部，\(\pi\) 的每个条件权比为 \(F(x_j)^2/P_j(F^2)(x_{j-1})\)。给权比零的历史作吸收约定即可。两测度逐点开根得
\[
 \int \sqrt{d\mathbb M\,d\mathbb Q}
                  =a^{-1}\langle F,B_1 B_2\cdots B_M F\rangle .
                                                                    \tag{MS41}
\]
确实根权积在两个端点各含 \(F^{3/2}\)，在每个内点含 \(F\)。直接将 \(\mathbb M\) 换成 \(\mathbb P\) 会改动两头的幂次。

对任意正半定自伴收缩 \(T_j\)，
\[
    \|F\|^2-\operatorname{Re}\langle F,T_1\cdots T_M F\rangle
        \le2\sum_j\langle F,(I-T_j)F\rangle .                     \tag{MS42}
\]
逐项令 \(u_{j-1}=T_j u_j,\ u_M=F\) 后用 MS33 的两步 Cauchy 即证，无须 \(T_j\) 保常数。故 \(H^2(\mathbb M,\mathbb Q)\le6\sum_j\mathcal E_j/a\)，其中 \(\mathcal E_j=\langle F,(I-P_j)F\rangle\)。又 \(d\mathbb P=F(x_0)^2d\mathbb R/a\)，对非负数 \(|s-\sqrt{st}|\le|s-t|\)。再次用 MS42 得
\[
 H^2(\mathbb P,\mathbb M)\le E_{\mathbb R}(F(x_0)-F(x_M))^2/a
                    \le4\sum_j\mathcal E_j/a .
\]
用 \(L^2\) 三角或平方的二倍上界即得 MS39。

### 8.1　只对一条路径计费的通用版本

两份路径律 \(\mathbb Q,\mathbb P\) 有相同起点分布，令 \(h_j^2\) 是给共同过去时的两步核平方 Hellinger 距离，定义用 \(\int(\sqrt p-\sqrt q)^2\)。可有记忆，允许一步条件律不同支撑。则
\[
 H^2(\mathbb P,\mathbb Q)\le 10\sum_j E_{\mathbb Q} h_j^2.          \tag{MS43}
\]
这里给一份无需谱投影的证明。沿 \(\mathbb Q\) 看前缀密度比的根
\(R_j=\sqrt{d\mathbb P_{\le j}^{\,ac}/d\mathbb Q_{\le j}}\)。
其条件期望为 \(R_{j-1}(1-h_j^2/2)\)，且平方条件期望至多 \(R_{j-1}^2\)。令 \(\sigma\) 为首次 \(R_j\ge2\)，或未达时取末时。故
\[
   d=1-E_{\mathbb Q}R_\sigma\le\sum_j E_{\mathbb Q}h_j^2,\qquad
   E_{\mathbb Q}(R_\sigma-1)^2\le2d .
\]
在触达阈值时 \(R_\sigma\le2(R_\sigma-1)^2\)。即使以后全部损失，\(1-E_{\mathbb Q}R_M\le d+4d\)，即 MS43。绝对连续部分取零的历史以后保持零，奇异部分不可能在保留全部过去时重新相交。此式还适用于按公共判据停止的记录。每一步在 \(\mathbb Q\) 下自己计费，不假设在原平衡起点上的单步平均照旧适用。

对条件重抽，\(\mathbb Q\) 平稳，右端的单步项恰为
\(2E[s^2(1-r)]/a\le2\mathcal E_j/a\)。这独立给出 MS39。更一般，若只求以小量伪装一条完整路径，允许用不相等的辅助条件核和看过过去后选择下一块，MS43 使用的是实际辅助路径下的单步量。

### 8.2　相对熵、正密度和观察期限

取 MS36 中任一好号，置
\[
        F=A_i+X^{-1},\qquad
        a=E F^2,\qquad d\pi_i=F^2 d\rho/a .
\]
则 \(a\asymp X^{-1},\quad 0<d\pi_i/d\rho\le C X\)，且
\[
 \begin{split}
 &D(\pi_i\Vert\rho)=\log X+O_\eta(1),\qquad
     \pi_i\{A_i\ne1\}=O_\eta(1/X),\\
 &E_{\pi_i}|\nabla\log(d\pi_i/d\rho)|^2
                            \le C_\eta\beta/(b^2 X),\\
 &E_{\pi_i}\,H^2(\pi_i(\cdot\mid U_{D^c}),\rho(\cdot\mid U_{D^c}))
                           \le {C_\eta\over X}(R/b)^6 ,
                  \qquad D\subseteq D_R(x).                       \tag{MS44}
 \end{split}
\]
第一行用 \(A_i\) 与 \(B_i\) 之差只在质量 \(O_\eta(X^{-2})\) 上出现，其余场 \(F\) 恰为 \(1+X^{-1}\) 或 \(X^{-1}\)，再用二点熵。第二行用 \(4E|\nabla F|^2/a\)。第三行用 MS43 后的单步式和 MS36。若仍用 [SW34](math_tools/handoffs/2026-12-15/physical-sweep137/README.md) 的条件双向 KL，上端可乘 \(C\log(2X)\)，因为所用条件似然比介于 \((1+X)^{\pm2}\)，对 \(r\) 在此范围内有 \((r-1)\log r\le C\log(2X)(\sqrt r-1)^2\)。

取同一个 \(\pi_i\)，对于任一预定次序的真条件热浴序列，或给一份与原根独立的随机表，MS39 得
\[
      H^2(\mathbb P,\mathbb Q)
                        \le {C_\eta\over X}\sum_j B_j^2 .          \tag{MS45}
\]
用的是每次真实给定外部的热浴，\(B_j\) 取预定块或 MS29 的同次多块。若 \(\sum B_j^2=o(X)\)，两份**完整路径**的 TV 趋零。与 SW37 的指定块形相比，本式对同一正密度付全部尺度，并用 \(1/X\)；它依赖的是 B11 的强配对，且整路径结论用 Hellinger 距离。不能从小 Hellinger 推无上界的 KL。

## 9　对整个四维格只报伴随边

以下新增的输入是基本表示 \(SU(2)\) **原** Wilson 权，普通偶周期 \(16b\)，以及
\(\beta\ge c_0\log b,\ c_0>0\)。同 [CY35](math_tools/handoffs/2026-12-15/physical-cylinder148/README.md)，在每个固定物理层先细化，\(X\) 固定，所以上述对数下界可用同一个 \(c_0\)。本节不主张对随裸格任意增长的 \(X\) 一致。令 \(F=G,\ \epsilon=X^{-1}\)，或 \(F=A_i,\ \epsilon=C_\eta X^{-2}\)，其本质上界均为一。记
\[
        C_e={\rm Ad}(U_e),\quad \widehat F(C)=E_\rho[F(U)\mid C],
        \qquad \rho_0={\cal L}_\rho(C).
\]
在全部中心扭转以及逐点规变下 \(F\) 不变。等价地，若两份提升之差是模二的闭一上链，它们给出同一个 \(F\)。因为扣去四个周期基圈上的取值后，沿路积分是单值的顶点号。可先在零测例外集上选取对称代表。

**结论。** 在同一普通圆上，任给 \(P>0\) 有
\[
 \boxed{\begin{split}
 E_\rho |F-\widehat F|^2
             &\le C_P\epsilon/b^2+O_P(b^{-P}),\\
 E_{\rho_0}{\rm Var}(\widehat F\mid C_{D_R(x)^c})
             &\le C_P\epsilon(R/b)^6+O_P(b^{-P})
                    \quad(1\le R\le b).
 \end{split}}                                                     \tag{MS46}
\]
第二行**没有**第一行的 \(b^{-2}\) 项。特别取 \(P>6\)，充分细后仅留右端第一项乘常数。第二行允许只知道盒外的 \({\rm Ad}\) 投影。它比将 \(F\) 做 \(L^2\) 逼近后套三角不等式强。这里 \(\rho_0\) 沿用原权的推送，不能改成 \(SO(3)\) 伴随 Wilson 权，也不把推送看成严格有限程。相同推进适用于任一满足 MS26 型逐块界的有界中心和规变不变读数。

### 9.1　相对负号的连通分量

先给所有 \(C\)，抽两份条件独立原提升 \(U,V\)，写 \(V_e=(-1)^{h_e}U_e\)，\(h\in C^1(\mathbb F_2)\)。下面也用只给 \(C_{D^c}\) 的版本，此时给定该外部后抽两份独立完整原场，只在 \(D^c\) 定义 \(h\)，在 \(D\) 延为零。触及 \(D\) 的面统称为内面。在外面上
\[
 S=dh,\qquad P_p(V)=(-1)^{S_p}P_p(U),\qquad P_p={\textstyle\frac12}{\rm Re\,tr}\ U_p .
\]
在内面上也令 \(S=dh\)，不使用半迹等式。取 \(S=1\) 的面，以同属一个三胞为邻。每个连通分量 \(S_j\) 都闭，因为在每个三胞上所有入射的标记面必属同一个分量，且 \(d^2=0\)。

任一预定 \(k\) 张外面组成的集合 \(T\)，
\[
 \Pr(T\subseteq{\rm supp}\,S)\le
 e^{-t\beta k} E_\rho\exp\{t\beta\sum_{p\in T}(1-P_p)\}
                        \le [e^{-t\beta}(1-t)^{-C}]^k,\quad 0<t<1.       \tag{MS47}
\]
第一步在事件上两份作用相加为 \(2k\)，然后对两份**边缘**用 Cauchy，第二步是 [RING (14)](math_tools/handoffs/2026-12-14/physical-holonomy108/RING.md)。未假设给定异常壁后仍有同一指数矩。每个面至多二十个邻居，按生成树的深度优先游走，指定初面后连通的 \(k\) 面集至多 \(20^{2k}\) 种。取 \(t=1/2\)，再取只依赖 \(P,c_0\) 的固定 \(k\)，可使外面诱导的任一连通分量含至少 \(k\) 张面的概率为 \(O_P(b^{-P})\)。以下在这个坏事件上指定所有翻转都不动，直接付有界振幅。

好的时候每个完全由外面构成的分量可取一个固定的局部填充 \(a_j\)，满足 \(da_j=S_j\)。具体把该分量提升到普适覆盖的边长 \(O(k)\) 的对偶立方内，闭二上链对应模二二循环，立方可缩，故可在同一对偶立方内填三链，再取原格一上链。沿四轴依次压到立方一角、每次扫出棱柱即可。在 \(D=D_R(x)\) 的版本，所有触及内面的分量的并都落在 \(D_{R+Ck}(x)\) 对应的面区，因去掉内面后每条外部连通支路都短于 \(k\)。该并也有支撑在扩大 \(Ck\) 后的局部填充。这里及下文的 \(C\) 可按需增大，所用立方宽小于一个周期。

### 9.2　只改一项期望中的提升

给一个只由 \(h\) 决定的外面分量集，在 \(U,V\) 上**同步**乘以对应的填充之和。此变换 \(T\) 是保联合律的对合，还逐点保持两份完整伴随场。确实 \(h\) 不变，沿每一符号纤维是置换。两份作用只在所选面上互换，和不变，即使填充在边上相交也成立。给外部后两份条件权的分母只依赖已给的伴随场。还可再给两份完整伴随场，条件于它们时两套提升各自只按本套原权抽。

先取 \(D=\varnothing\)。每个分量以字典序第一张面为锚。对每个可能的锚 \(y\) 有一个对合 \(T_y\)，未启用时为恒等。它们相互交换，作为对函数的拉回是自伴酉算子，故
\[
    I-\prod_y T_y\preceq\sum_y(I-T_y).
\]
只需同时对角化，左侧非零时至少有一项取值二。取 \(f(U,V)=F(U)\)。好场上翻完全部后 \(U,V\) 差一个闭一上链，所以
\[
 \begin{split}
 E|F-\widehat F|^2
    &={\textstyle\frac12}E|F(U)-F(V)|^2\\
    &\le{\textstyle\frac12}\sum_y E|f-T_y f|^2+O_P(b^{-P})
      \le C_P b^4\epsilon\, b^{-6}+O_P(b^{-P}).                   \tag{MS48}
 \end{split}
\]
末步每个锚只动以该面为中心的固定块，两端均为平衡根，按 MS26 或 MS36 的四倍界。这里可以逐场选填充，但不能把每个选中锚上的条件律直接换成无条件律。

再取 \(D=D_R(x)\)，令 \(T\) 同时翻完所有完全由外面构成的分量。记两份伴随场为 \(C,C'\)，第一份翻后的根为 \(\widetilde U\)。保律给出
\[
   \widehat F(C)-\widehat F(C')
           = E[F(\widetilde U)-F(V)\mid C,C'].                   \tag{MS49}
\]
右侧第二项仍取**未动**的 \(V\)。这是条件均值的线性，不声称 \((\widetilde U,V)\) 与 \((U,V)\) 同律。好场上 \(\widetilde U,V\) 在 \(D_{R+Ck}(x)\) 外相差一个全格闭一上链，因为用触内分量的局部填充补齐后得到闭链。取 \(F_{\rm out}\) 为 \(F\) 给该扩大块外全部原边的条件均值。它在所有全格闭一上链对外部的限制下不变，故在两套外部上相等。两边分别减去它，按两端原平衡边缘使用 MS26 或 MS36，得
\[
  {\textstyle\frac12}E|\widehat F(C)-\widehat F(C')|^2
      \le 2E\,{\rm Var}(F\mid U_{D_{R+Ck}(x)^c})+O_P(b^{-P}).
                                                                    \tag{MS50}
\]
这也避免按自适应规变后不再均匀的原边缘估计。若 \(b<R+Ck<2b-1\)，用以 \(x\) 为共同原点的 \(e_J\) 或 \(B_i\) 代替条件均值。对称化所读各片到 \(x\) 的相应法向距离都是 \(2b\)，故这些量均只读外部。MS25、36 给均方误差 \(O(\epsilon)\)，因平移不变性对每个指定 \(x\) 都成立。这完成 MS46。

### 9.3　精确投影的梯度会多付一阶

将 \(\widehat F\) 拉回到原群后求导，按 \(S^3\) 单边度量。相应地在商群使用局部等距的度量。先给出对精确条件期望的直接界
\[
             E_\rho|\nabla\widehat F|^2
              \le C_P\beta^2\epsilon/b^2+O_P(\beta b^{-P}).          \tag{MS51}
\]
证法如下。每条边写 \(s_e=\nabla_e\log\rho\)，左平移到同一切空间。在有限覆盖的局部坐标中求导，得
\[
 \nabla_e\widehat F=E[\nabla_e F\mid C]+D_e,\quad
 D_e={\textstyle\frac12}E[(F(U)-F(V))\otimes
                          (s_e(U)-s_e(V))\mid C].
\]
有限格的提升权正且光滑，故弱导数也适用。用 \(D=\varnothing\) 的两份提升，对除去与 \(e\) 入射面相交的分量之外的全部分量作同步翻转。翻转对 \(s_e(U),s_e(V)\) 均无影响，因为只看见入射面上的乘积符号。按 MS49 仅在第一项换元。好场上仅余触及 \(e\) 入射面的分量，均能在以 \(e\) 起点为中心、固定半径 \(Ck\) 的立方 \(D_e'\) 填掉。仍减去同一个外部条件均值 \(F_e^0\)。由 \(|s_e|\le6\beta\) 和 MS50 的相同论证，\(E|D_e|^2\le C_P\beta^2 b^{-6}\epsilon+O_P(\beta b^{-4-P})\)，把坏集的指数取足即可，MS47 中可保留小量 \(e^{-c\beta}\) 吸收多余的 \(\beta\)。对所有边求和即得 MS51。把力的最大值直接换成其边缘二阶矩在这里没有依据。下一节对另一个只读伴随边的试量消去这一损失。

## 10　加一次伴随噪声再取回，同时保住梯度与六次幂

在上一节的条件下，每根伴随边发一个独立观测 \(Y_e\)，中心 \(C_e\)，半径 \(\sigma=\sigma_0/\sqrt\beta\)。取相对于 Haar 的双不变径向光滑平移核，支撑在测地球内，其平移得分二次矩矩阵不超过 \(C/\sigma^2\)。例如用测地坐标中的固定光滑径向凸帽函数平方按半径缩放再归一，在球边界各阶消失。这里说双不变指距离双不变，即核在两点的共同左移、共同右移下不变。取充分小的固定 \(\sigma_0>0\)。定义
\[
             F_Y=E[F\mid Y],\qquad F^\circ(C)=E[F_Y\mid C].
\]
后一式是对同一给定 \(C\) 按原噪声重读的均值。对所有充分细的相容格有
\[
 \boxed{\begin{split}
 E|F-F_Y|^2 &\le C_P\epsilon/b^2+O_P(b^{-P}),\\
 E|F-F^\circ|^2+\beta^{-1}E|\nabla F^\circ|^2
          &\le C_P\epsilon/b^2+O_P(b^{-P}),\\
 E\,{\rm Var}(F_Y\mid Y_{D_R(x)^c})+
 E\,{\rm Var}(F^\circ\mid C_{D_R(x)^c})
          &\le C_P\epsilon(R/b)^6+O_P(b^{-P}) .
 \end{split}}                                                     \tag{MS52}
\]
梯度仍按原场拉回。各层条件期望保持读数值域的闭凸包。确定的 \(F^\circ\) 保留原平移、点群及规变对称性，且每条原边单独乘中心元都不影响结果。这里是真实噪声配合未截断的原 Wilson 权，参照 [FL7–11](math_tools/handoffs/2026-12-15/physical-flux134/README.md) 的局部分离法，改为只在**两份**条件根同时出现后才分离面权。

### 10.1　两根作用怎样拆

同样取 \(D=\varnothing\) 或 \(D=D_R(x)\)。只给 \(Y_{D^c}\)，再抽两份独立完整根 \(U,V\)，包括未给出的内部报告。对每条外边选定报告中心的一个可测提升，写
\(U_e=s_e u_e,\ V_e=t_e v_e\)，\(s_e,t_e=\pm1\)，\(u_e,v_e\) 均在该中心的 \(\sigma\) 球内。外部号 \(h_e\) 满足 \((-1)^{h_e}=s_e t_e\)，内部延为零。仍写 \(S=dh\)。外面两根的共同面因子是
\[
       W_p=\exp\{\beta[s_p P_p(u)+t_p P_p(v)]\},
                 \qquad s_p=\prod_{e\in p}s_e,\quad t_p=\prod_{e\in p}t_e.
\]
常数略去。以下只在外面上设独立标志，条件于两根和报告。

* \(S_p=1\) 则必活动。
* \(S_p=0\) 时取 \(m_p\) 为对这四条边的 \(u_e,v_e\) 任意独立互换后 \(W_p\) 的最小值，付 \(m_p\) 时不活动，付 \(W_p-m_p\) 时活动。即活动概率为 \(1-m_p/W_p\le C\beta\sigma^2=\xi\)，\(\xi\) 可预取任意小正数。

最后一界只用多重线性。沿同一边取逆是四元数共轭，故将每对输入写成中点加减半差时，奇次半差项全部抵消，留下至少两个半差因子才会改变。**不活动因子**在四条边任意互换近中心的连续变量、同时两面号各保持不变时相同。**活动因子**在整个面上互换连续变量与两面号时相同。其余量和每边两份观测密度之积都允许同边两近中心变量交换。这种拆法不需要给报告者原提升的号，也不要求报告中的每个单场都能使面权因式分解。

按共边或同属一个三胞相邻，外部活动面分连通块。每个外部块 \(J\) 用 \(|J|\) 记面数。称块可换，如果它在不绕周期的小立方中，且整座填充盒连同一格邻域不触及 \(D\)。具体取以最小锚面为心、半径 \(10|J|+10\) 的盒，要求半径 \(\le b\) 且以上不接触条件成立。该块中的 \(S=1\) 子集必闭，因为所有入射同一三胞的异号外面都活动，且不可能遇到内面。按 MS48 的办法在盒中选一局部填充。

每个可换块的操作是，互换该块所有面涉及的每条边上的 \(u_e,v_e\)，每边只换一次。两根符号则同时乘该填充。块内各面号相互交换，其余各面号不变。不同活动块没有公共边，故其余会碰到连续互换的面只能是不活动面。由上述因子规则，联合密度在此操作下不变。底 Haar 积也不变，因给定报告、\(h\) 及活动集后，所作选择已经固定，且这些条件量在操作下都不变。对于没有碰到任何活动外面或内面的外边，再设单独的一边交换，只交换 \(u_e,v_e\)。这些对合彼此交换，均保联合律。特别在 \(D=\varnothing\) 且全部可换时，全部操作后，第一根与原第二根仅相差闭一上链。

### 10.2　按锚点计费

若 \(S_p=1\) 则两份 \(P_p\) 的和至多 \(8\sigma\)，故 MS47 的 \(e^{-t\beta k}\) 可换成 \(e^{-t\beta k(1-4\sigma)}\)。以下固定 \(t=1/2\)。令 \(A_0\) 为固定面的锚计数常数，即含该面、大小 \(l\) 的连通面集至多 \(A_0^l\)，由有界度数可取。给定 \(P\)，只要 \(k_0\) 充分大，下列例外有联合概率 \(O_P(b^{-P})\)。
\[
  \text{某个大小 }l\ge k_0\text{ 的连通外面集，至少 }l/2
                        \text{ 张面异号。}                         \tag{MS53}
\]
确实逐个预定子集用上式，再付 \(C b^4(2 A_0)^l\) 并求和。例外只看 \(h\)，所有对合均保持它。**在其补上，给定两份完整场和已有的报告**，一个指定的 \(l\ge k_0\) 张面连通集全部活动的概率至多 \(\xi^{l/2}\)。令 \(q=A_0\sqrt\xi<1\)。因此对指定锚，其块大小至少 \(l\) 的条件概率在 \(l\ge k_0\) 时至多 \(q^l\)，只须在块中取一个含锚、大小恰为 \(l\) 的连通子集。这个条件上界正是联合使用小块费用所需的，单有未给定根的坏块概率不够。对 \(l< k_0\) 增大固定前因子。

先取 \(D=\varnothing\)。在好场上以 \(q^l\) 求并，尚有不可换大块的概率至多 \(C_P b^4 q^{c b}\)。其余按 MS48 的对合不等式。固定锚、大小 \(l\) 的翻转对积分的贡献，先减以锚为中心的半径 \(10l+10\) 盒外条件均值。事件和减项均在这一对合下不变，故改变量的均方在此事件上至多
\[
     4 E\big[{\bf1}_{\rm 好,\ 锚,\ 可换,\ 大小\ l}
                           |F(U)-F^0_{\rm 锚,l}(U)|^2\big]
               \ \le\ C_P q^l\epsilon ((l+1)/b)^6 .                \tag{MS54}
\]
最后一步先积活动位，再用 MS26 或 MS36。独立一边按 \(l=0\)。对所有锚和大小求和给 MS52 第一行。用的是无条件的原场均方界乘上**条件**稀疏率，因而没有按最大块大小付 \((\log b)^6\)。

再取 \(D=D_R(x)\)。翻完所有可换块和单边后，保留所有报告。给定两套完整报告 \(Y,Y'\)，各自提升仍按各自整套报告的条件律，故
\[
        F_Y-F_{Y'}=E[F(\widetilde U)-F(V)\mid Y,Y'] .              \tag{MS55}
\]
令 \(L_*\) 为未换活动块的最大面数，无则取零。给两根和报告、且 MS53 未发生时，
\[
 \Pr(L_*\ge l\mid U,V,Y,Y')\le
 C_P \sum_{j\ge l}\big[(R+j+1)^4+b^4{\bf1}_{j\ge c b}\big]q^j
                                              \quad(l\ge1).        \tag{MS56}
\]
因为任一未换块或太大，或其锚距 \(x\) 至多 \(R+C(j+1)\)。当 \(L_*\le c' b\) 且 \(c'\) 为充分小的常数时，未换的连续变量和剩余异号面都在 \(D_{R+C(L_*+1)}(x)\) 内。剩余异号面为全格闭二上链，包含触内面部分，故可在略扩大后的立方内填掉。于是仍可如 MS50 减外部条件均值。对 \(L_*\le R+k_0\) 并且 \(R\) 足够小于 \(b\) 取一个共同的 \(O(R+k_0)\) 盒，得到 \(C_P\epsilon (R/b)^6\)。对更大 \(L_*=l\le c'b\) 按 MS54，先用对合不变性将 \(\widetilde U\) 的误差项换回 \(U\)，再用 MS56 付 \(C_P(l+1)^4 q^l\) 乘上 \(C\epsilon((l+1)/b)^6\)。若 \(R\) 已是 \(b\) 的固定正比例，可一律以 \(L_*\le c'b\) 的共同扩大盒并用 MS50 末段的原点比较。对 \(L_*>c' b\) 及 MS53 的例外付 \(O_P(b^{-P})\)。Jensen 由 MS55 给报告版的最后一行。

对 \(F^\circ\) 版，取预测 \(E[F_Y\mid Y_{D^c}]\) 再按给定 \(C\) 的独立噪声平均，结果只读 \(C_{D^c}\)。Jensen 给相同的平方界。MS52 第二行的第一项直接用 Jensen。最后，给 \(U\) 时各噪声的平移得分为独立中心向量，直和协方差算子至多 \(C\beta I\)，**不带边数**。将 \(F^\circ\) 对输入求导，先从 \(F_Y\) 中减去固定值 \(F(U)\) 再配得分，得到
\[
                 E|\nabla F^\circ|^2\le C\beta E|F_Y-F(U)|^2 .
                                                                    \tag{MS57}
\]
向量读数按分量求和。至此并未估计任意两个报告输入之间的点态 Lipschitz 常数。

### 10.3　可以把慢位放到哪一张表上

在 MS52 对 \(G\) 作上节同一种从单纯形到单纯形的平滑选择，这次在 \(G^\circ\) 距任一顶点小于 \(1/8\) 的二范数球中取该顶点，在距离大于 \(1/4\) 时令相应分量为零，未分配的量归入零号。球两两不交，Lipschitz 常数与号数无关。记结果 \(Z^0(C)\)。对每个给定 \(\eta\) 的好号，另把 \(A_i^\circ\) 在 \(1/4\) 以下压成零，在 \(3/4\) 以上压成一，记为 \(A_i^0\)。由 MS52
\[
 \begin{split}
 \rho(Z^0\ne e_J)&\le C/X,\qquad
 \rho(A_i^0\ne B_i)\le C_\eta/X^2,\\
 E|\nabla Z^0|^2+ X E|\nabla A_i^0|^2
      &\le C_\eta \beta/(b^2 X),\\
 E\,{\rm Var}(Z^0\mid C_{D_R(x)^c})+
 X E\,{\rm Var}(A_i^0\mid C_{D_R(x)^c})
      &\le C_\eta(R/b)^6/X.                                      \tag{MS58}
 \end{split}
\]
曲面周界与 MS44–45 的推论于是可在推送 \(\rho_0\) 上重作，MS45 首先只取每步一个指定盒。MS29 所用的严格条件独立没有自动下降到伴随表。另一方面对**原场**的同一 \(Z^0,A_i^0\)，给原外部只会进一步减少平均方差，故 MS29 仍可用。

这排除了一个特定情形。在该高秩分支上，不能由中心扇区及四维场的离散提升选择独自承担所有慢号。在全部伴随原边上已经有同一量级的对称不相交小周界事件。由 MS58 和小过渡区，从 \(\gtrsim X\) 个质量 \(\asymp1/X\) 的坐标挑一批能量 \(\le C\beta/(b^2 X^2)\) 的坐标即可，支持互不交，零号除外。若对不同尺度的整块同时取任意 MS20 凸组合，在 \(\rho_0\) 上还可对每个固定组合同时计入块的能量。对不交支撑的条件方差二次型，任意线性组合的能量至多是各项按系数平方加权后之和的两倍，由两份条件独立根上至多两个指标非零。梯度项按点逐一相加。因而由极小极大，去常数后仍有至少 \(cX\) 根不超过 \(C/(b^2 X)\)。这个判据的时钟是辅助的平衡动力学。若能在与本节相同的历史及同一上游下，证明某一组合在全对称伴随读数上的该窄窗为 \(o(X)\)，即可排这一高秩分支。

## 11　另外三项检验、反例与边界

* [LY](math_tools/handoffs/2026-12-15/physical-layer149/README.md) 在四室原端口上给固定通过质量的慢方向。固定正时间宽版至少一室达到 \(c_\epsilon X^{1/4-\epsilon}\) 个方向，奇异值亏损 \(O(1/X)\)。原几何和缩小时宽的例外层另算，优先核 LY24、27、30。
* [AL](math_tools/handoffs/2026-12-15/physical-atomlaw149/README.md) 研究活跃大原子。AL45、51–53 把不同收缩字母下的正能副本分离，并对同时约束三个整数余标的热窗给出本征值等于一的计数条件。需原文的真实换轴、原子与短时输入。重点复核 AL39–49 接触点与四点换序。
* [DA](math_tools/handoffs/2026-12-15/physical-audit149/README.md) 复审 DF 的力差，将无源短时比较推进到任意固定 \(\gamma<1/2,\ R\le\beta^\gamma\)，另给静态中心扭缝的面积代价和长物理宽扭缝的区间均方估计。重点复核 DA53、79–85。这里的 \(R\) 指裸热长，在对数斜率上 \(aR\to0\)。扭缝力差和指定裸点普通冷热长度的力差仍有区别。三份稿件均作为本轮可独立审查的推导，MS 不以它们的结论为前提。

**适用域。** MS 不从局部耦合或反射正性推出 B11。MS46–58 用的是离散中心、四维闭二上链的局部填充、基本表示的面权和实配对；对紧致 \(U(1)\) 或三色 Maxwell，取伴随投影会丢掉连续方向，不能作此推理。自由纵模 \(E=2\pi/x\)，在 \(x=Y\) 有 \(YE=2\pi\)，在固定 \(Y\) 后 \(x\to\infty\) 则趋零。对四维共形窗口，包括 Banks–Zaks 和热边界 \(\mathcal N=4\)，没有从共形输入导出所需的高秩短时前提和原纯规范提升权。对 \(Z=Z_c\) 的 3D Ising 解禁闭临界点，固定一短边后的慢动力学不受这项四向同比例必要条件排除。单有伴随张量或李括号无法判定正隙。本轮未证原物理盒 \(Y e_*\ge32\)，也没有证明所需快混合、\(X_n J_n=O(1)\) 或 \(b_n\to0\)。

**复算。** [check.py](math_tools/handoffs/2026-12-15/physical-multiscale149/check.py) 用有重叠的区间、原精度列生成的高斯热浴投影、平衡路径及有理分支检查有限算式，保留所有跨层有符号项。还检验两种不能省的损失。对交替的高斯反射，真实线性读数在 \(m\) 对反射后反号，逐次平方变化之和可趋零，不能取消 MS33 的负谱限制。独立 \(n\) 个概率 \(1/(2n)\) 的稀有位中，把公共零态与每个单例态做等流交换，其余不动，单次只改一位，但事后选址的费用比固定位置大线性因子。最后枚举小型提升和四维格上两个局部分量。数值检查不验证无穷盒或细化的一致常数。同步查阅既有来源追踪，未引入新的外部定理作物理前提，未改封箱的 Lean 库，未新增生产样本。
