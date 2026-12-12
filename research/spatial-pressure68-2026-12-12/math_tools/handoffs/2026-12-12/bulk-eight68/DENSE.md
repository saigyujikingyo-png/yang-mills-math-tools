# 整层稠密报告的条件相对熵

设 \(k\) 固定，群和记号沿用 [POSTERIOR](POSTERIOR.md)。横截面的站点数为 \(V\)，全部 \(H_z\) 组成向量 \(H\)。定义
\[
     \lambda_3(q)=4\sum_{j=1}^3\sin^2(q_j/2),\qquad
     L_3=\int_{[-\pi,\pi]^3}\log\lambda_3(q)\,\frac{d^3q}{(2\pi)^3}.
\]
原概率下 \(H\) 是独立 Haar 表，且分别与 \(X_0\) 和 \(X_k\) 独立。前者由只在上端逐顶点作自由规变、固定下片可见，后者交换端点即可。两片**一起**却报告了以下信息，
\[
 \boxed{\quad
  \frac1V I(H\,;\,X_0,X_k)
        =\tfrac{d_G}2\log(\beta/k)+\log{\rm vol}(G)
             -\tfrac{d_G}2\log(2\pi e)+\tfrac{d_G}2 L_3+o(1).
        \quad}                                                      \tag{892}
\]
等式使用归一 Haar 及 nats，全部极限先取固定 \(k\)。不要求横片横向比长固定。下面还给出条件后验的一份显式比较律。

## 1　商群

将三维横格按站点切成边长各在 \([B,2B]\) 的矩形盒 \(D\)，固定 \(B\) 后各周期足够大即可。取盒内下片根和固定树，\(g_z\) 为从根至 \(z\) 的真实下片树路。给定 \(\mathcal H_k\) 后，以
\[
        u_z=\bar g_z\bar H_z P_z^{-1}\bar g_z^{-1},\qquad
             H_D^{\rm ref}=k^{-1}\Lambda_D\otimes I_{\mathfrak g}
\]
为比较坐标与比较精度。取各盒独立、密度为 [BLOCK (879)](BLOCK.md) 中 \(\bar G\) 上 \(b=0\)、精度 \(H_D^{\rm ref}\) 的概率，按上述已知坐标拉回，记 \(\mathcal Q\)。若 \(\nu={\cal L}(\bar H\mid\mathcal H_k)\)，则
\[
        0\le \limsup_{\beta\to\infty}
                    \frac1V E D_{\rm KL}(\nu\Vert\mathcal Q)
                                     \le C_G/B .                   \tag{893}
\]
这是每站相对熵，没有将总变差在增长体积上说成小量。

先用 (884) 在每个固定盒上计算交叉熵。真律下比较能量的期望是
\[
       E\,\beta\Psi_{H_D^{\rm ref}}(u)
           =\tfrac{d_G}{2}\operatorname{Tr}
                          \big(\Lambda_D[\mathscr G_3]_{D,D}\big)+o_{B,k}(1).
\]
在小邻域外，(885) 给 \(\beta\) 倍的例外概率 \(o_{B,k}(1)\)，足以使用有界的全局 \(\Psi\)。在内部使用 (884) 的二次矩即可。无限格 Poisson 方程给精确余项
\[
    \operatorname{Tr}(\Lambda_D[\mathscr G_3]_{D,D})
            =|D|+\sum_{x\in D,\,y\notin D,\,x\sim y}\mathscr G_3(y-x)
            =|D|+O(|D|/B).
\]
由 (879)，每盒的平均交叉熵因而等于
\[
   A_D(\bar G)=
       |D|\left[-\tfrac{d_G}2\log(\beta/k)-\log{\rm vol}(\bar G)
                                  +\tfrac{d_G}2\log(2\pi e)\right]
                               -\tfrac{d_G}2\log\det\Lambda_D
                                                                     \tag{894}
\]
加至多 \(C_G|D|/B+o_{B,k}(1)\)。

另一方面，真实联合条件熵至少为每盒在给定 \(\mathcal O_D\) 后的条件熵之和。\(\mathcal O_D\) 含盒外的真实原场及全部横片，只留下该盒 \(k\) 层垂直边未知。按盒链式法则，\(\mathcal O_D\) 包含两端片与所有先前盒的乘积表，故这个方向成立。由 (880)–(882)，每盒真条件熵为 \(A_D(\bar G)+o_{B,k}(1)\)。平移不变及固定 \(B\) 的有限种形状使余项按站仍为 \(o_{B,k}(1)\)，这就给 (893)。

对任一盒形的 \(|D|^{-1}\log\det\Lambda_D\)，正弦基的频率为 \(q_j=\pi n_j/(b_j+1)\)，\(1\le n_j\le b_j\)，\(b_j\) 为边长。由 Riemann 和收敛于 \(L_3\)。零点附近 \(\lambda_3\asymp|q|^2\)，用半径 \(2^{-s}\) 的二进壳，归一计数至多 \(C2^{-3s}\)，故对数尾可一致压小。先固定 \(B\) 再送 \(B\to\infty\)，得到商群版本的条件熵。

## 2　所有真实 lift

把 \(Z\) 的元素数记为 \(m\)。若 \(m>1\)，给定 \(\bar H,X_0,X_k\) 后，在一个全横格的根处等概率选其 \(m\) 个 lift 之一。对任一固定横向生成树，每次从父站 \(v\) 到子站 \(w\)，以
\[
               (X_0)_{vw}^{-1} H_v (X_k)_{vw}
\]
为参照，从 \(\bar H_w\) 的 \(m\) 个 lift 中取最近元。相同距离时按固定编号选，保证父 lift 乘某中心元时子 lift 也同乘该元，例如先用父站相对截面编号的逆元归一化，再做选择。把真实子 lift 相对这个预测的中心乘子写为 \(e_{vw}\)。于是 \(Z^V\) 与根编号及各树边 \(e_{vw}\) 一一对应。

存在 \(c_k>0\) 使
\[
                 \Pr\{e_{vw}\ne 1\}\le e^{-c_k\beta}.
                                                                     \tag{895}
\]
若该条带的 \(k\) 个真实基本面弦长都不超过足够小的固定阈值，则真实值距参照至多 \(C_G k\) 倍阈值，小于不同 lift 间距离的一半。余下事件用 [任意面集删面 (168)](../variance64/CENTER.md) 的单面版和并合。各边误差可以相关。

给定两片和 \(\bar H\) 后，真实根编号因共同中心变换而精确均匀。即使再给定全部相对误差，根编号仍精确均匀。比较律 \(\mathcal Q^{\rm full}\) 先按 \(\mathcal Q\) 生成商群表，再取均匀根和独立树边误差，误差为单位的概率 \(1-e^{-c_k\beta/2}\)，其余等分。由于真实相对误差的交叉熵每根至多 \(C e^{-c_k\beta/2}+C_k\beta e^{-c_k\beta}\)，链式相对熵给
\[
 \begin{split}
 E D_{\rm KL}({\cal L}(H\mid\mathcal H_k)\Vert\mathcal Q^{\rm full})
  &\le E D_{\rm KL}(\nu\Vert\mathcal Q)
                               +C_k V(1+\beta)e^{-c_k\beta/2},\\
 \log m\ \le\
      H(\text{lift 编号}\mid\bar H,\mathcal H_k)
  &\le \log m+C_k V(1+\beta)e^{-c_k\beta/2}.
 \end{split}                                                       \tag{896}
\]
中心平凡时两式按无误差解释。没有要求在整个可能指数大的横格上全部 lift 预测同时正确。用 (881)，\(V^{-1}h(H\mid\mathcal H_k)\) 即把 (894) 中的总体积换回 \({\rm vol}(G)\) 并取极限。因 \(h(H)=0\) 就得 (892)。

## 3　两整片和多层

设 \(\widetilde X_k\) 为用 \(H_z\) 自上而下搬回的整片，每条边为
\(H_v(X_k)_{vw}H_w^{-1}\)。在上端独立规变后，\((X_0,\widetilde X_k)\) 不动而 \(H\) 的分布沿全部右平移不变。因此 \(H\) 与这个二元表独立。给定 \(H\) 时，从 \(X_k\) 到 \(\widetilde X_k\) 是已知的双射，得到精确链式等式
\[
       I(X_0\,;\,\widetilde X_k)
             = I(X_0\,;\,X_k)+ I(H\,;\,X_0,X_k).
                                                                     \tag{897}
\]
[两片信息](SLICES.md) 将计算右端的第一项。保留实际搬运的观测和只保留未对齐的两片，其信息差为整个 (892)。

若报告了全部横片 \(\mathcal X\)，则各层 \(h_l\) 给定 \(\mathcal X\) 后独立，每一层只依相邻两片。对任意预选层集，哪怕层数增长，使用 \(k=1\) 的 (893)、(896) 按层取乘积，平均条件 KL 除以总受测站点数仍有同一上端。若层集为时间圆的真子集，垂直边集合沿每个站点都是森林，未条件时这些边独立 Haar，因而信息也逐层相加。全圆时会多出整条时间环的依赖，不使用后一条断言。以上均保留真实横片之间的全部相关。
