# 只检查相邻的 K 个位置

本页适用于有限格。选择同一真实的两片条件均值 m 和范数平方 D，见[第十轮探索稿第 3 节](../corner-team/seed10-explore.md)。也可以在更大 Hilbert 空间中取同一等距像。\(D>0\)，\(u=m/\sqrt D\)，U 是一格或一段的空间平移。保留 K 个不同位置，记
\[
 u_j=U^j u,\quad V e_j=u_j,\qquad
 G=V^*V,\quad G_{ij}=C(j-i)/D,\quad 0\le i,j<K .
\]
对物理带，只要求 K 个试验满足
\[
 A_j\ge0,\qquad \sum_{0\le j<K}A_j\le I,\qquad
 \alpha_j=\langle u_j,A_j u_j\rangle.                              \tag{1}
\]
这允许把带以外的所有结果丢掉。各位置可以预先设置不同试词。取平移族 \(A_j=U^j A U^{-j}\) 时各项为同一个 \(\alpha\)。

## 1　从一次位移提高到全部平移 Gram

对任意 \(w_j\ge0,\ \sum w_j=1,\ W=\operatorname{diag}(w)\)，
\[
 \boxed{\sum_j w_j\sqrt{\alpha_j}\ \le\
          \operatorname{tr}\sqrt{WGW}.}                            \tag{2}
\]
事实上取 \(v_j=A_j u_j/\sqrt{\alpha_j}\)，零分母处取零。Cauchy 给
\(|v_j\rangle\langle v_j|\le A_j\)。故列阵 B 的 \(BB^*\le I\)，
\(\sum w_j\sqrt{\alpha_j}=\operatorname{Re\,tr} B^*VW\le\|VW\|_1\)。
特别地平移族的
\[
 \alpha\le \left(\frac{\operatorname{tr}\sqrt G}{K}\right)^2.
\]
这里 1 范数指奇异值的和。即使 G 奇异，上式仍成立。

当允许任意满足 (1) 的试验时，最大最小命中率恰为
\[
  H_K(G):=\max_{(1)}\min_j\alpha_j
    =\left(\min_{w\in\mathrm{Prob}_K}\operatorname{tr}\sqrt{WGW}\right)^2.  \tag{3}
\]
理由是可把每个试验换为上述一个秩一算子且保持命中率。反过来，任意列收缩 B 给出合法的秩一试验，列相位可以调成配对非负。把 B 投影到 V 的有限维列空间，取实部，对 \(\operatorname{Re\,tr}B^*VW\) 的两个紧凸集合用有限维极小极大定理即得。这个最大值允许全局非局域试验。若要求试词支撑预先限定或严格互为平移，(2) 仍然适用，(3) 只提供上端。

例如 K=2、\(|G_{12}|=r\)，\(H_2=(1+\sqrt{1-r^2})/2\)。两列完全相同时正好为 \(1/2\)。一般 K 若所有源相同则为 \(1/K\)，正交时为 1。相关的平方根测量见 [Eldar–Forney](https://dsp-group.mit.edu/wp-content/uploads/2024/11/OnQuantumDet.pdf)。那里几何均匀态的平均成功率与这里截取有限区间的最差位置成功率有不同优化条件，(2)–(3) 已单独给出证明。

## 2　无需任何非整数矩的两端证书

若只用一阶位移 \(\delta=1-\operatorname{Re}G_{01}\)，则
\[
  \alpha \le K^{-1}
       \left[1+\sqrt{(K^2-1)\delta/3}\right]^2 .                    \tag{4}
\]
这里假定共同命中率或各个位置的命中率都至少为 \(\alpha\)。令 \(L\) 为 K 个点的路径 Laplace 阵，端点对角为 1，邻项为 −1。记正交余弦基 \(e_n\)，本征值
\(\lambda_n=4\sin^2(\pi n/(2K))\)。第零方向贡献至多 \(\sqrt K\)，其余列的范数和由 Cauchy 至多
\(\sqrt{2(K-1)\delta\sum_{n\ge1}1/\lambda_n}\)。
\(\operatorname{tr}L^\dagger=(K^2-1)/6\) 也可由任意两点间有效电阻等于距离，求和后除以 K 得到。用 \(K-1\le K\) 即得 (4)。这个推导只需要所有相邻差的平均，并无长距平稳性要求。

若保留全 G，对任何严格正矩阵 X，
\[
 (\alpha)^{1/2}\le\tfrac12\operatorname{tr}(X+X^{-1} WGW).
\]
这来自极分解和加权 Cauchy，在 \(X=\sqrt{WGW}+\epsilon I\) 的极限锐。它是一行带常数的有理 Gram 上端。反方向取任意列阵 \(Z=(Z_j)\)，\(Z^*Z\le I\)，则
\[
 H_K(G)\ge\min_j |\langle Z_j,u_j\rangle|^2 .                       \tag{5}
\]
可用真实外部空间词或其他有限列 \(Y\)，写 \(Z=YA\)。约束只要 \(A^*(Y^*Y)A\le I\)，响应只要 \(A^*Y^*V\) 的对角。若全体 Y 与未归一 m 同时除以 \(\sqrt D\)，两边同乘 D 就得到齐次 Gram 行。对已定的有理 \(A\)、实数 \(b>0\)，只须 \(A^*Y_{\rm raw}^*Y_{\rm raw}A\le D I\) 和每个实部 \(\operatorname{Re}(A^*Y_{\rm raw}^*V_{\rm raw})_{jj}\ge bD\)。因此可按同一格、同一分母接受，不用对未知矩作非线性反演。实部定向必须事先确定。一般同时置信的输入也要覆盖成本和所有响应。

## 3　两种读取方式

第一种用[第十轮式 (4)–(7)](../corner-team/seed10-explore.md)。固定宽度的各带取互不重叠的揭示增量，增量是嵌套投影之差，平均起点后仍为正。有限热浴解算子的一组差同样望远镜到正收缩。第二种用[原场局部试验](../corner-team/seed11-explore.md)的相邻互斥事件，只要求相邻 K 项的和受控。任意原格 Gram 行亦可代入 (5)，但一个独立波函数的成功不代表稠密表的加权总量成功。联合源须保留全部标签分量与同一个真空消去。

[下一页](LIMIT.md)处理 \(K\) 随晚时增长的极限。先固定 K 和布局，按原次序细化、扩盒。只有在这之后才让 K 随物理时间增大。
