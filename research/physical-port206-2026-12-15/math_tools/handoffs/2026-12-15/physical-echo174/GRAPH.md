# 一张原硬号转移表上的全部二次型

2026-12-17，EC35–42。这里用[EC5](SETUP.md) 的各组首胞 \(C_h\)，没有零号。此页和[EC25](PROPAGATION.md)的试函数分别构造。EC25 检查典型单号寿命，本页另外辨别若干号之间的换号是否只发生在很少的方向上。

## 1　两张真实的图

记 \(z=(z_1,\ldots,z_M)\in\mathbb R^M\)，\(z_A=z(A)\)，\(\|z\|_p^2=\sum p_j z_j^2\)。定义
\[
 \begin{split}
 {\cal E}(z)&=\sum_{h<l}E_\rho|z(C_h)-z(C_l)|^2,\\
 {\cal B}(z)&=\sum_h E_\rho|z(C_h)-z_A|^2,\\
 Q_{jk}(v)&=\Pr_\rho\{A(U_0)=j,\ A(U_v)=k\}.
 \end{split}
 \tag{EC35}
\]
前两表来自一个原场上的物理读数。第三表用原场的平稳辅助扩散，详细平衡给 \(Q_{jk}=Q_{kj}\)。

固定 \(0<\eta<1,\ D\ge1\)。要求
\[
 \frac{5\eta}{48}(m/2-1)\ge D+2,\qquad
             \frac{3\eta}{16}(m-1)\ge D+2 .
\]
可在 EC16 选带数时同时做到。存在与 \(v\) 无关的实线性子空间 \(V\)，余维 \(\le C X^{2\eta/3}\)。又存在单个号集 \(J_s\)，删号数 \(\le C X^{1-\eta/2}\)。下式对 \(z\in V\) 成立，也对每个支撑在 \(J_s\) 内且至多有 \(X^{1-\eta}\) 个非零坐标的 \(z\) 成立，后者无需属于 \(V\)。
\[
 \boxed{\quad
 {1\over2}\sum_{j,k}Q_{jk}(v)(z_j-z_k)^2
 \le C\left[{\cal B}(z)+
       \left(1+{v\over L^2\ell}\right)
                      \big({\cal E}(z)+X^{-D}\|z\|_p^2\big)\right].
 \quad}
 \tag{EC36}
\]
这里没有把原读数误差 \({\cal B}\) 乘上 \(v\)。即使两个大号群之间的读数很少相混，群内换号仍可很快，故不能只检查整张表的迹。

## 2　同一线性试验

用 [EC12–14](BRIDGE.md) 在 \(C_h\) 上构造 \(w_{hj}\)，取 \(\gamma=\eta/8\)。记 \(N_h=1-\sum_jw_{hj}\ge0\)，按固定次序取
\[
 F(z)=\sum_{h=0}^{m-1}\Big(\prod_{l<h}N_l\Big)\sum_jw_{hj}z_j,
 \qquad R_h(z)=E_\rho z(C_h)^2\prod_{l\ne h}N_l .
\]
若所有组都没给足权，余下权落在值零上。只微分第 \(h\) 组时，其后同式组成的函数记 \(F_{>h}(z)\)。该部分导数为
\[
 \Big(\prod_{l<h}N_l\Big)\sum_j(z_j-F_{>h}(z)){\cal D}w_{hj}.
\]
系数只读其他组，故可用 EC13。在 \(F_{>h}\) 的凸组合上用 Jensen。每个非零号的项至多
\(E\sum_k w_{lk}(z(C_h)-z_k)^2\)，
由 EC13 第二式至多 \(2E|z(C_h)-z(C_l)|^2\)。余项保留前序乘积，平方用 \(N_l^2\le N_l\)，即得 \(R_h\)。组间梯度支撑相离，因此
\[
 \begin{split}
 L^2\ell\|{\cal D}F(z)\|^2&\le C[{\cal E}(z)+\sum_hR_h(z)],\\
 \|F(z)-z_A\|^2&\le C[{\cal B}(z)+{\cal E}(z)+\sum_hR_h(z)].
 \end{split}
 \tag{EC37}
\]
第二行先与 \(z(C_0)\) 比，再用 \({\cal B}\)。第零组的 \(w_{0j}\) 不能直接配本组 \(z(C_0)\) 作外权，先插入 \(z(C_1)\)，其余各组直接用 EC13。全无票的余项由 \(R_0\) 控制。

## 3　每一条稀疏试验都可用

置
\[
 a_j=\sum_h\big(X E|{\bf1}_{C_h=j}-I_j|^2+b_z({\bf1}_{C_h=j})\big)
\]
其中 \(b_z\) 的下标指 EC8 的外壁宽度 \(2o/L\)，与向量 \(z\) 无关。取 \(J_s=\{j:a_j\le X^{-1+\eta/2}\}\)。EC3、EC4 给 \(\sum a_j\le C\)。任意 \(S\subset J_s,\ |S|\le X^{1-\eta}\) 都满足
\[
 \|K_{N_l{\bf1}_{C_l\in S}}\|_{\mathrm{HS}}^2
 \le C X^{\eta/8}\sum_{j\in S}a_j\le C X^{-3\eta/8}.
 \tag{EC38}
\]
这里要用 EC14 中的**一次**漏报上端。它由同一证明直接得
\(E[{\bf1}_{C_l=j}(1-w_{lj})]\le E[\pi_j(1-\pi_j)]/\epsilon\)。
若 \(z\) 支撑于 \(S\)，则 \(R_h(z)\) 中一旦有另一组 \(C_l\notin S\)，该项可由相应的图差支付。所有别组都在 \(S\) 时，用 EC38 在真迹中取 \(m-1\) 个因子，并用 \(\max_j z_j^2\le C X\|z\|_p^2\)。于是
\[
             R_h(z)\le {\cal E}(z)+C X^{-D}\|z\|_p^2 .
 \tag{EC39}
\]
对不同的 \(S\) 使用同一 \(J_s\)，没有按集合个数取并。

## 4　大维共同空间

现在 \(z\) 任意。令 \(\bar h=h+m/2\pmod m\)，先从 \(R_h\) 去掉 \(N_{\bar h}\)。用 \(a^2\le(a-b)^2+2ab\)，有
\[
 R_h(z)\le {\cal E}(z)+2\,E z(C_h)z(C_{\bar h})
                                  \prod_{l\ne h,\bar h}N_l .
 \tag{EC40}
\]
交叉项保留符号。对每个 \(l\)，EC3、EC14 给 \(\|K_{N_l}\|_{\mathrm{HS}}^2\le C X^{\eta/8}\)。两组之间沿两边的传递分别记 \(R_1,R_2\)，各含 \(m/2-1\) 个这样的因子。按 [EC31](ECHO.md) 的奇异值计数，可各取秩 \(\le a=\lceil X^{\eta/3}\rceil\) 的截断 \(R_i^a\)，有
\[
 \|R_i-R_i^a\|_{\rm op}\le
 C X^{-(\eta/6-\eta/16)(m/2-1)}\le C X^{-D-2}.
\]
原 \(R_i\) 和截断各有固定算子范数上界。对带符号的插入 \(K_{z(C_h)}\)，以条件 Jensen 后按号使用 EC3，得
\(\|K_{z(C_h)}\|_{\mathrm{HS}}^2\le C\sum_j z_j^2\le C X\|z\|_p^2\)。
将 EC40 中两段同时截断，按两端 Hilbert–Schmidt 配对、除以 \(X_c\)，误差至多 \(CX^{-D-2}\|z\|_p^2\)。

截断后把两端系数分别记为 \(z,z'\)。双线性式
\[
 X_c^{-1}\operatorname{Tr}(K_{z(C_h)} R_1^a K_{z'(C_{\bar h})} R_2^a)
\]
的系数矩阵秩至多 \(a^2\)，展开两个秩分解即见。对每个 \(h\) 取它在第一变量的核，再取共同交，得到所需 \(V\)。于是 EC39 在 \(V\) 上也成立。代入 EC37，对 \(1-e^{-vH_0}\) 使用 EC25 的谱比较，得到 EC36。

## 5　逐对和整个谱的读法

任意不超过上述大小的 \(S\subset J_s\)，EC36 代 \(z={\bf1}_S\) 直接控制真实出群概率。若要控制单对 \(Q_{jk}(v)\)，可在 EC36 右边对支撑于 \(S\)、\(z_j-z_k=1\) 的向量取下确界。左边已含 \(Q_{jk}(v)\)，这给带漏项的有效电导上端。允许 \(k\notin S\)。

另取 \({\cal E}\) 相对于 \(\|\cdot\|_p^2\) 的谱，设不超过 \(\lambda\) 的方向有 \(d_\lambda\) 维。对任意固定 \(\omega>0\) 再删 \(O(\omega X)\) 个号，可使
\({\cal B}(z)+{\cal E}(z)\le C\|z\|_p^2/(\omega X)\)。
确实各次错号按两端的 \(z_j^2\) 收，端点错配总概率 \(O(1/X)\)，删掉端点错率除以 \(p_j\) 大于 \(1/(\omega X)\) 的号。将这批坐标空间与 \(V\) 及前述低谱相交，EC37 的线性像在充分大 \(X\) 上保范数下端。极小极大原理给
\[
 \#\{\lambda(H_0)\le C(\lambda+X^{-D})/(L^2\ell)\}
       \ge d_\lambda-C X^{2\eta/3}-C\omega X .
 \tag{EC41}
\]
计重，含常数。若要求全平移不变，另把 FO1 平移平均的各号错率纳入同一删号阈值，像向量先作平移平均再用上式即可。零均值再扣一维。

例如若整张图在一批 \(d\) 个块指示的张成空间上满足
\[
                  {\cal E}(z)\le {C\over X(\log X)^a}\|z\|_p^2 ,
                  \qquad a>0 ,
 \tag{EC42}
\]
取 \(D>1\)，便有 \(d-O(X^{2\eta/3}+\omega X)-1\) 条非常数方向的时间尺度至少为 \(cXL^2(\log X)^{1+a}\)。须查张成空间上的同一二次型。仅凭原标签各自的方差或联合错率，不能推出 EC42。
