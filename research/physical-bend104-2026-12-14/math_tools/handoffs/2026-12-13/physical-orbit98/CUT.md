# 从共享标号到原热圆的加权交换

在四维普通 Wilson 模型的一个固定有限格上，令 \(T\) 为走半个时间圆的转移，
\(K=\operatorname{tr}T^2\)，此处 \(T\) 可带任意共同正标量。
目标是首根归一迹 \(K_*=\operatorname{tr}T^2/\|T\|^2\)，有
\[
   \omega=T^2/K,\qquad p=\operatorname{tr}\omega^2,\qquad
                 1/\sqrt p\le K_*\le1/p .                           \tag{24}
\]
不把特征标系数当成概率。以下比较均保留两条弧及其原权。换接带来正的积分，
与[多温度热谱的欧氏距离](../physical-tensor96/README.md)用的几何对象不同。

## 1　仅用代数价格会丢什么

令 \(G_A\) 为按边集 \(A\) 与补集分出的边界顶点上的规范群之积。
在空间边的 \(L^2\) 空间中，先投掉两侧内部 Gauss 作用。Peter–Weyl 给出
\[
 \mathcal H_A=\bigoplus_\lambda V_\lambda\otimes M_\lambda,\qquad
 \mathcal H_{A^c}=\bigoplus_\lambda V_\lambda^*\otimes N_\lambda .
\]
索引允许有零重数。物理空间同构于
\(\bigoplus_\lambda M_\lambda\otimes N_\lambda\)，嵌入时每一块再乘
\(\Phi_\lambda=\sum_i e_i\otimes\bar e_i/\sqrt{d_\lambda}\)。
这里 \(d_\lambda=\dim V_\lambda\) 是各边界顶点维数的积。
本页所有矩阵元都可先在有限表示表上证，再由有界算子收敛得到。
一个 \(q\) 值的共享标号在两个欧氏点的代数价格是距离乘 \(\log_2 q\)。
但这个价格对可逆的单腿缩放不变。即使每根共享线都放在相同几何位置，
任意满秩的两端纯振幅在有限维的价格相同，而其归一 Schmidt 权可以任意指定。
例如每空间位置一份严格正的二态核，有特征值 \(1,r\)，\(0<r<1\)。
在 \(M\) 个位置上，半圆取 \(n\) 步，则
\(K_*=(1+r^{2n})^M\)。取 \(r^{2n}=M^{-2}\) 或 \(1/2\) 得到完全不同的
热标度。两张半圆振幅由每位置单独的可逆线性变换互化。
这个例子只检验代数价格推论，未声称满足原 Wilson 作用或指定相。

## 2　把非阿贝尔表示放回交换

两份物理空间上，用 \(\mathcal P\) 表全规范投影。\(S_A\) 在原张量积
上交换两副本 \(A\) 中的全部空间边。则有
\[
 \left.\mathcal P^{\otimes2}S_A\mathcal P^{\otimes2}
        \right|_{\lambda,\mu}
       =1_{\lambda=\mu}\,{S_{M_\lambda}\over d_\lambda},             \tag{25}
\]
右边在两个 \(N_\lambda\) 位置为恒等。的确，换后留下的两组非零表示
必须仍能各自和其补集收成平凡型，迫使两个原标签相同。
对相同标签，四个 \(\Phi_\lambda\) 首尾收缩成一圈，因子为
\(d_\lambda/d_\lambda^2\)。这是整个边界只计一次。
形式上把 (25) 的 \(1/d_\lambda\) 换成任意 \(w_\lambda\in[0,1]\)，
得到物理空间的自伴收缩 \(R_A\)。记
\[
   r_\lambda=\operatorname{tr}\omega_{\lambda\lambda},\qquad
   \omega_\lambda=\omega_{\lambda\lambda}/r_\lambda
\]
（零重块跳过）。那么
\[
 \operatorname{tr}[(\omega\otimes\omega)R_A]
    =\sum_\lambda w_\lambda r_\lambda^2
                       \operatorname{tr}[(\operatorname{Tr}_{N_\lambda}
                                               \omega_\lambda)^2].  \tag{26}
\]
互补切按对偶类型取同一 \(w_\lambda\)，有 \(R_{A^c}=S_{\rm all}R_A\)。
取 \(w=1\) 可去掉几何边界维数损失，得到的物理算子不再保证
在原场坐标有正核。取 \(w=d_\lambda^{-1}\) 时，下面给出原作用的正读法。
对 \(U(1)\) 二者相同，对 \(SU(2)\) 二者一般不同。

任一物理纯态在 (26) 的两侧互补切给出相同值，因每个非零条件块都纯，
两偏迹有相同的非零谱。这就说明不能把单个 \(1/d_\lambda\) 当成
热激发的压低因子。事实上一个纯态可只在一个任意大的边界类型中取值，
令两重数位置取积态，则 (26) 在原权下恰为 \(1/d_\lambda\)，
而 \(K_*=1\)。若计熵，
\[
 S(\operatorname{Tr}_{A^c}\omega)
 =H(r)+\sum_\lambda r_\lambda[
          \log d_\lambda + S(\operatorname{Tr}_{N_\lambda}\omega_\lambda)] .
\]
这是标准的切边熵分解。两侧取差时前两笔完全抵消，包含混合态。
在熵有限时可直接相减，否则先在有限支持上使用。

## 3　只收费跨时间的混合项

\(U=T\otimes T\)。按任意次序将空间边分成 \(l\) 批，用 \(A_i\)
表示前 \(i\) 批的并，\(A_0=\varnothing\)。令
\[
 Z_{ij}=\operatorname{tr}(S_{A_i}U S_{A_j}U)/K^2
       =K^{-2}\langle U^{1/2}S_{A_i} U^{1/2},
                      U^{1/2}S_{A_j} U^{1/2}\rangle_{\rm HS}.
\]
因此 \(Z\) 为 Gram，且每项严格正，因为原转移核为正，交换为变量置换。
同时对两侧用全部换序，\(Z_{00}=Z_{ll}=1\)，\(Z_{l0}=Z_{0l}=p\)。
由 (25)，这里每一步都是含群别费用的压缩交换。
归一到单位向量 \(v_i=U^{1/2}S_{A_i}U^{1/2}/(K\sqrt{Z_{ii}})\)，则
\[
 \begin{split}
 D_{ij}&=\log{Z_{ij}Z_{i-1,j-1}\over Z_{i,j-1}Z_{i-1,j}},\\
      2\log(1/p)&=\sum_{i,j=1}^l D_{ij},\\
 D_{ii}&=-2\log\langle v_{i-1},v_i\rangle\ge0,\qquad
           \arccos p\le\sum_i\arccos e^{-D_{ii}/2}
                      \le\sum_i\sqrt{D_{ii}} .                      \tag{27}
 \end{split}
\]
第一行逐次望远镜，末行用单位球三角及 \(-\log\cos u\ge u^2/2\)。
只关心 \(p\ge5/9\) 时，全部有符号数之和至多 \(2\log(9/5)\)
或最后的角和至多 \(\arccos(5/9)\)，任一即够。
此为有限盒条件，应用于所需物理形状和提取仍须另外证明。

(27) 对任意 \(Z_{ij}\mapsto a_i b_j Z_{ij}\) 的行列因子保持交叉比。
当 \(T\) 为秩一时，所有 \(D_{ij}=0\)，包括有任意大的边界表示维数的情形。
若用 (25) 的替代收缩，给两个端点保留原空交换和全交换，
中间 \(R_i\) 只需 \(U^{1/2}R_iU^{1/2}\ne0\)。
此时球三角仍成立，若邻项内积非正只用反余弦版本。
任意符号的中间试表都不能借用原场的正权算法。

## 4　不用未知配分的局部读数

在两对径片切开两份普通圆，各有两段。位置 \((i-1,j-1)\)
按对应的排列重接每张切口的两侧。保留每段两端各自的半磁作用。
令 \(W\) 为这四段的原 Boltzmann 密度乘积，以 Haar 为底，
\(r_i\) 是仅在第一切口加换第 \(i\) 批后的密度与旧密度之比，
\(s_j\) 是仅在第二切口加换第 \(j\) 批后的比。
若两切口不共面元，每个比只需该切口相邻的电面与该侧半磁面，
有
\[
      D_{ij}=\log\left(1+
        {\operatorname{Cov}_W(r_i,s_j)\over E_Wr_i\,E_Ws_j}\right).   \tag{28}
\]
因为同时加换恰乘 \(r_i s_j\)。时间半长至少两格可用此式。
\(W\) 必须按本步两处已换的真律归一，不能在未换的普通圆上直接逐行读取。
若一批为单边，有限耦合下对数权差只含固定数目的面。即使如此，
总和有体积平方项，且沿细化单项的最坏比仍可增长。
任何先验共同支配的逐对上端可用于 (27)，目前没有物理统一的上端。
