# 从左右两臂是否继续同号读取物理方差和对数改进条件

2026-12-17，EC43–51。沿 [EC1–9](SETUP.md)、[EC16–25](PROPAGATION.md)。本页把逐号主向量的物理方差改写为同一原方盒上的三次计数。它还给出能多得整幂对数的条件互信息阈值。

## 1　两条延长臂

沿用 EC5 的 \(m,N,b,\sigma,d,s\)。令 \(K=16mN\)，
\[
       \delta=\tfrac12-Kd/2,\qquad t=\tfrac12-Nd .
\]
这里 \(0\le\delta=O(1/L)\)，两者都是实际整步。以任一组中心为零，两侧各从中心向外连续铺 \(K/2\) 个胞。到相对端还各有 \(\delta\) 的余弧。每侧前 \(N\) 个胞合在一起正是 EC6 的中心组。延长臂各 \(K/2-N\) 个胞，左右分别记为 \(-,+\)。每个胞仍只读相距 \(2b\) 步的两张完整片。三组真正读到的片之间有至少 \(2b\) 的空隙，即使 \(\delta=0\) 也是如此。

设 \(T_j\) 为中心报 \(j\) 的概率，\(U_j\) 为中心和右臂全部报 \(j\) 的概率，\(V_j\) 为整圈所铺的胞全部报 \(j\) 的概率。左臂对应的概率也为 \(U_j\)。在中心报 \(j\ge1\) 的条件下，令 \(Y_\pm=1\) 表示该侧延长臂至少有一个胞没报 \(j\)。两位的边缘失败率和协方差为
\[
 q_j=1-U_j/T_j,\qquad
 c_j=\operatorname{Cov}(Y_-,Y_+\mid B_0=j)
                      =V_j/T_j-(U_j/T_j)^2 .
 \tag{EC43}
\]
以下只对 \(T_j>0\) 使用条件量，其他号在平均中记零。定义两段半周核
\[
        A_j=H_j^N W_t,\qquad D_j=H_j^{K/2} W_\delta.
\]
当 \(\delta=0\) 时取单位。原迹给
\[
 X_c T_j=\|A_j\|_{\mathrm{HS}}^2,\qquad
 X_c U_j=\langle A_j,D_j\rangle_{\mathrm{HS}},\qquad
 X_c V_j=\|D_j\|_{\mathrm{HS}}^2 .
 \tag{EC44}
\]
例如中项是 \(\operatorname{Tr}H_j^{N+K/2}W_{t+\delta}\)。因此 \(c_j\ge0\) 在每一格严格成立，且
\[
 X_c(T_j-U_j^2/V_j)=\min_{a\in\mathbb R}\|A_j-a D_j\|_{\mathrm{HS}}^2
                     = X_cT_j\,c_j/(V_j/T_j).
 \tag{EC45}
\]
最后一式只取 \(V_j>0\)。这里扣掉了按两臂各自命中率得到的独立部分。

## 2　为什么它量到了同一个方差

取 \(L\ge X^{D+3}\)，按原限序做到。对 \(J_0\) 上的号，EC8 给 \(X_c T_j\asymp1\)。由 EC9 和 EC44，若无主根会有 \(X_cT_j\le C X^{-\eta(N-1)}\)，故这些号均有主根。并且 \(\nu_j^{K}=1+o(1)\)，
\[
  \|(W_\delta-I)f_j\|\le C\delta .
\]
后式先用 \(f_j=\nu_j^{-1}W_\sigma G_j W_\sigma f_j\)，再用
\(\|(W_\delta-I)W_\sigma\|_{\rm op}\le C_\sigma\delta\)，
其中 \(G_j\) 为 EC9 证明中的核。这里若直接对未平滑的全空间取算子范数，结论会失效。

在 EC45 的范数中，用
\(\nu_j^NP_j W_t,\ \nu_j^{K/2}P_j\)
分别替代 \(A_j,D_j\)。两个误差的平方之和至多 \(C(X^{-\eta(N-1)}+\delta^2)\)。新旧第二个向量的范数均有固定正下端，第一向量的范数有固定上端，故两次最佳系数均有界。分别代入对方的最小化式，平方三角给双向比较。替代后的最小值精确等于
\(\nu_j^{2N}\min_a\|(W_t-a)f_j\|^2\)。
它与 EC17 的 \(v_j\) 同阶。一个方向由 EC18，另一个方向在 \(x=e^{t\lambda}\) 上用 \(x^{1/(2t)}\) 的有界导数，比较到其在均值处的值即可。又由 EC44 及上述估计，\(X_c V_j\asymp1\)。因此有
\[
 \boxed{\qquad
     v_j\le C c_j+C X^{-D-2},\qquad
     c_j\le C v_j+C X^{-D-2}\qquad (j\in J_0).
 \qquad}
 \tag{EC46}
\]
可以直接用三种真实计数，不要求在数值上先求 \(f_j\)。这个读数与 [EC26](ECHO.md) 的区别在于，它允许两侧错成不同号，还扣去了两侧单独失败率的乘积。

## 3　条件互信息多小时下界能改进

用自然对数，定义原圆上可计算的
\[
 {\cal I}=\sum_{j\ge1} T_j
  D_{\rm KL}\big(\mathcal L(Y_-,Y_+\mid B_0=j)\,\big\|\,
         \mathcal L(Y_-\mid B_0=j)\otimes\mathcal L(Y_+\mid B_0=j)\big).
 \tag{EC47}
\]
若中心不一致，这两位都置零。EC47 就是 \(I(Y_-;Y_+\mid B_0)\)。它只用 EC43 的三种频率。B12 的有限并给
\(\sum_j T_j q_j\le C/X\)。
用二元熵凹性，\({\cal I}\le C\ell/X\)。这一上端尚未改进 EC25。

给定任意小的固定 \(\omega>0\)，删去 \(J_0\) 中 \(q_j>C_\omega/X\) 的号，余集 \(J\) 满足
\(p(J^c)\le\omega+O(X^{-1+\eta})\)。
因为 \(T_j\asymp p_j\) 于 \(J_0\)。设
\[
       U=\sum_{j\in J} T_j c_j,\qquad A=\sum_{j\in J} T_j q_j^2
            \le C_\omega/X^2,\qquad u=XU.
\]
KL 只保留两位都失败的事件，联合概率 \(q_j^2+c_j\)，独立概率 \(q_j^2\)。补事件用 \(x\log(x/y)\ge x-y\)，再对保留事件作对数和不等式，得
\[
 {\cal I}\ge (A+U)\log(1+U/A)-U
       \ge \tfrac12 U\log(1+U/A).
 \tag{EC48}
\]
第二式因 \((1+x/2)\log(1+x)\ge x\)，可一次求导再用 \(\log(1+x)\ge x/(1+x)\) 校验。\(A=0\) 时 \(U=0\)。从而
\[
 {\cal V}(J)\le C u+C X^{-D-1},\qquad
 u\log(1+c_\omega X u)\le 2X{\cal I}.
 \tag{EC49}
\]
对 \(x\ge0\)，函数 \(x\log(1+x)\) 在 \(x\le1\) 时与 \(x^2\) 同阶，在 \(x\ge1\) 时与 \(x\log(2+x)\) 同阶。后一段还有
\(\log(2+x\log(1+x))\le C\log(1+x)\)。
因此取 \(\omega<1/10\)，EC25 给
\[
 \boxed{\quad
 m_A\ge {c XL^2\ell\over
      \sqrt{\mathcal I}+
      X{\cal I}/\log(2+X^2{\cal I})+X^{-D}} .
 \quad}
 \tag{EC50}
\]
例如 \({\cal I}\le C/X\) 给 \(m_A\ge c XL^2\ell^2\)，
\({\cal I}\le C/X^2\) 给 \(m_A\ge c X^2L^2\ell\)。
对任意固定 \(a\ge0\)，若 \({\cal I}\le C/(X\ell^a)\)，则 \(m_A\ge c XL^2\ell^{2+a}\)。额外一幂来自两个罕见事件同时出现时的真实似然比。EC11 对同一后验只用了一次。

反向若 \(m_A\le C_0 XL^2\ell\)，则 \(u\ge c>0\)，有
\[
                   c\ell/X\le{\cal I}\le C\ell/X .
 \tag{EC51}
\]
在 EC25 后的分位数论证中只需把这里的 \(\omega\) 固定得更小，即有 \(cX\) 个原号同时满足
\(q_j\asymp c_j\asymp v_j\asymp 1/X\)。
下端用 \(c_j\le q_j(1-q_j)\)，上端用筛选和 EC46。各自双失败概率达 \(1/X\) 阶，独立时才 \(1/X^2\) 阶。若还要 [EC34](ECHO.md) 的不同持续对手，在那个分位数论证前先同样删掉大 \(q_j\) 即可。

## 4　与带条件相关的关系

把中心、左臂、右臂的胞号表分别记 \(D,L',R'\)，取中心任一胞的号 \(C\)。在 \(B_0=j\ge1\) 时 \(C=j\)。由链式法则和数据处理，
\[
 {\cal I}\le I(L';R'\mid B_0,C)
 \le I(D,L';R'\mid C)
 \le {\rm TC}(D,L',R'\mid C).
\]
第一步在每个非零中心号上分别作，零中心号的两位是常数。最后一项是条件联合律相对条件边缘积的平均 KL。若能在这份几何、这份短号上把右边压到 \(O(1/X)\)，EC50 即给第二个对数。[B16–17](../physical-bands140/README.md) 的平方 Hellinger 和总变差界不能直接作这样的 KL 上界。[W39 及其前式](../physical-wide119/README.md) 允许次幂损失，所用号也须另核。本文没有把这些结果当成 \({\cal I}=O(1/X)\)。
