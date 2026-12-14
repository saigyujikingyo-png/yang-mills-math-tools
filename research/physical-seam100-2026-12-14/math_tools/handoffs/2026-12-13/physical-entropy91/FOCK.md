# 相干态与逐模热试验

## 3　联合指数矩

在[上一页](ENCODING.md)的有限表记号下取列 \(f=(f_i)\)，\(G=E_\pi ff^\top\)，
\(D=(D_{ij})\) 为 (2) 中把差平方按两列极化的 Gram。
先假设
\[
          E_\pi e^{b^\top f}\le e^{\|b\|^2/2}
                            \qquad (b\in\mathbb R^M).             \tag{5}
\]
联合表可旋转。若原界为 \(b^\top C b/2\) 则在 \(C\) 支撑上先白化。
选 \(0\le Q<I\) 并在它的特征基内编码，正特征值 \(q_i\) 的模用 \(u_i=q_i/2\)。
得到以下无独立性要求的下端
\[
 S\ge-\tfrac12\operatorname{tr}(GQ\log Q),\qquad
 \log K(s)\ge-\tfrac12\operatorname{tr}(GQ\log Q+sDQ)-s\mathcal E_0-o(1).
                                                                    \tag{6}
\]
后式按 (3)–(4) 的条件和顺序取极限，\(q=0\) 的贡献取零。

**证明。** 仅计正特征值。设几何分布乘积的密度矩阵为
\(\tau_{\mathbf n}=\prod_i(1-q_i)q_i^{n_i}\)，
\(x,y\) 为由 \(\pi\) 独立取两份读数后得的相干振幅。
按非负二次型求和有
\[
 \operatorname{Tr}(\rho\tau^{-1/2}\rho\tau^{-1/2})
 = \frac{E\exp[-|x|^2-|y|^2+2\sum_i x_i y_i/\sqrt{q_i}]}{\prod_i(1-q_i)}.
\]
右侧分子先去掉 \(-|y|^2\)，固定 \(x\) 用 (5)，得上端 1。
这也控制了取无穷矩阵的合法性。具体可先对 \(\tau^{-1/2}\) 取从零起的有限数目投影，
在 \(\rho\) 的本征基取矩阵元的平方和，极限由相干态的绝对级数控制。
若读数无界，应用 Tonelli 时可先对振幅作有界事件限制，再由两份独立向量和
\(\sum |x_i y_i|/\sqrt{q_i}\) 的正负号有限展开控制绝对值，最后扩大事件。

在 \(\rho\) 本征向量 \(e_i\)、正本征值 \(p_i\) 下，只保留上迹的对角部分。
先以 \(p_i\) 作权在标量对数内 Jensen，再对
\(\langle e_i,\tau^{-1/2}e_i\rangle\) 作同样比较，得到
\[
 \log\operatorname{Tr}(\rho\tau^{-1/2}\rho\tau^{-1/2})
 \ \ge\ \sum_i p_i\log(p_i\langle e_i,\tau^{-1/2}e_i\rangle^2)
 \ \ge\ -S-\operatorname{Tr}(\rho\log\tau).
\]
几何分布的数目均值项给 (6)。这里甚至不必假设 (5)，只要在 (6) 右端再扣第一式分子
的对数即可。与[夹心 Rényi 相对熵的比较](https://arxiv.org/abs/1306.5358)
相容，本页用到的不等式已直接证明。

## 4　非对易表与基准

在 \(G\) 的支撑内解
\[
      GA+AG=2D,\qquad A=2\int_0^\infty e^{-rG}D e^{-rG}dr\ge0 .
\]
对给定的有限表，零方差方向先去掉。取 \(Q=e^{-I-sA}\) 直接代入 (6)，得
\[
          \log K(s)+s\mathcal E_0
             \ \ge\ \frac1{2e}\operatorname{tr}(G e^{-sA})-o(1).
                                                                    \tag{7}
\]
只用了 \(\operatorname{tr}(DQ)=\operatorname{tr}(GAQ)\)。
可在其它任一正交基上各取 \(q_i=e^{-1-sD_{ii}/G_{ii}}\)，
得 \((2e)^{-1}\sum_i G_{ii}e^{-sD_{ii}/G_{ii}}\)。
(7) 是其中一把试验。不能用合同变换把 \(G,D\) 同时化为单位阵和对角阵后仍沿用 (5)。

**单份基态有便宜的对照。** 使用真实 Markov 核 \(K_{s/2}^{\Omega}\)，
在整格时距上 \(K(s)=1+\chi^2\) 为其平稳两片联合律相对边缘积的二阶矩。
互信息至多 \(\log K(s)\)。以第一片的 \(f\) 和第二片给出的最优线性系数作熵变分，
用 (5) 得 \(\log K(s)\ge\frac12\sum_i\|K_{s/2}^{\Omega}f_i\|^2\)。
沿谱用凸性，在 \(s/a\ge1\) 时每项下端为
\(G_{ii}(1-aD_{ii}/G_{ii})^{s/a}\)。
因此在这个专门情形已有更好的常数。双份真圆、有限截断，以及下页的逐位置条件
不依赖这里的联合指数矩比较。
