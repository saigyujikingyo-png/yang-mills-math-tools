# 阶段十四　从一个方格到三维立方盒，最慢标量态逐渐变轻

在连续时间下，取三个空间方向各 \(N\) 个立方胞元的开放盒，边界链接也参与动力学。设 \(P_p=\operatorname{Tr}(U_p)/2,\ V=\sum_pP_p,\ H_\lambda=-\tfrac12\sum_e\Delta_e-\lambda V\)，时间沿用阶段十三的无量纲单位。共有 \(N_p=3N^2(N+1)\) 个面，\(V\) 在盒的全部立方对称下不变。记 \(C_{\lambda,N}\) 为 \(V\) 的真空连通自关联，用盒平均 \(V/N_p\) 时下面的归一化关联相同。先固定 \(N\) 取 \(\lambda\to\infty\)，令 \(u=\sqrt\lambda\, t\)。这个次序可以精确算出能隙与探针看到的谱权，还能继续对所得函数取大体积极限。

| \(N\) | 每个色分量的横向振子数 | \(\lim_{\lambda\to\infty}(E_1-E_0)/\sqrt\lambda\) | \(V\) 的最低激发群归一化谱权极限 |
|---:|---:|---:|---:|
| 1 | 5 | 4.00000 | 0.5 |
| 2 | 28 | 2.82843 | 0.0416667 |
| 4 | 176 | 1.74806 | 0.00238729 |
| 8 | 1216 | 0.98230 | 0.000104700 |
| 16 | 8960 | 0.52195 | 0.00000391243 |

谱权对趋于同一谐振子频率的整个能级群求和，允许有限 \(\lambda\) 时简并分裂。[频率与权重的复算](box_modes.py) · [直接从立方盒边、面组装旋度矩阵的独立测试](../test_interface.py)

## 从非线性 Hamiltonian 到受 Gauss 约束的振子

沿生成树固定规范，只固定根顶点以外的规范自由度。余下空间是光滑紧流形 \(SU(2)^{E-\#\mathrm{vertices}+1}\)，根上的共同共轭仍须投影到不变函数。电能通过二次型给此流形上的光滑椭圆算子。每个树上链接都能由唯一路径消去，因此取商映射处处满秩，电能在商上的主符号处处正定。势缺额 \(W=N_p-V\ge0\)。因盒子单连通，所有小方格等于单位元的联络都能沿路径一致地规范化为单位元。这在根固定的商上给唯一零点。

取单位元附近的 Lie 代数坐标 \(U_e=\exp(i A_e\cdot\sigma)\)，令 \(d_0\) 为顶点至边的差分，\(d_1\) 为边至面的有向旋度。商度量在原点的正交代表为 \(\ker d_0^*\)，而
\[
 W=\tfrac12\sum_p|(d_1 A)_p|^2+O_N(|A|^3).
\]
盒上 \(\ker d_1=\mathrm{im}\,d_0\)，因此在横向空间中极小点非退化。置 \(Y=\lambda^{1/4}A\)，从 \(H_\lambda\) 中减掉经典底能 \(-\lambda N_p\)，再除以 \(\sqrt\lambda\)。每个固定低能级的极限由横向二次算子
\[
 -\tfrac12\Delta_Y+\tfrac12\|d_1Y\|^2
\]
给出，再对三个色分量的共同 \(SO(3)\) 旋转取单态。固定盒子的证明可用局部二次型收敛。紧支撑振子试探函数经缩放给上界，割去极小点邻域以外时，正势的能量下界随 \(\sqrt\lambda\) 发散。邻域内缩放后的势从下控制 \(|Y|^2\)，椭圆动能给局部 \(H^1\) 紧性，故任意有界谱窗的归一化态可取强 \(L^2\) 收敛子列。极小极大原理给下界及与极限简并簇相应的投影收敛。局部图、度量和割函数均可选为根上共轭等变，因而可直接在单态子空间做此论证。常数允许依赖 \(N\)。[Simon 的非退化极小值半经典分析](https://www.numdam.org/item/AIHPA_1983__38_3_295_0/) · [格点规范 Hamiltonian 的生成树坐标](https://arxiv.org/abs/hep-lat/0001028)

标量插入的平方范数也必须收敛。设 \(w=\sqrt\lambda W\)，\(\psi\) 为缩放后的真空。紧流形上 \(|\nabla W|^2\le C_N W\)，这在极小点附近来自非退化二次界，其余处来自紧性。把 \(f=(1+w)^{k/2}\) 乘到基态方程上，以电能度量作分部积分，有
\[
 \langle f\psi,(\widetilde H-\widetilde E)f\psi\rangle
 =\frac{1}{2\sqrt\lambda}\langle |\nabla f|^2\rangle_\psi .
\]
因为 \(|\nabla w|^2/\sqrt\lambda\le C_N w\)，取 \(k=0,1,2\) 依次上界 \(\langle w\rangle,\langle w^2\rangle,\langle w^3\rangle\)。这使 \(w\psi\) 的平方范数尾部一致可积。在缩放坐标中 \(w\) 趋于 \(\|d_1Y\|^2/2\)，故中心化标量作用于真空后的向量及其在孤立振子能级群上的谱权一起收敛。极限向量只涉及有限个两量子能级，因而总谱权也得到控制。

## 空间频率、色单态与最低谱权

一维 \(N\) 边路径的顶点 Laplacian 有 \(k=0,\ldots,N\) 模，边上只有 \(k=1,\ldots,N\) 模，公共非零本征值是 \(b_k=4\sin^2[\pi k/(2(N+1))]\)。三维复形是三条路径的张量积。在模式 \({\bf k}\) 上，若有 \(r\) 个非零坐标，则有 \(r\) 个边方向。梯度是向量 \((\sqrt{b_{k_i}})\) 的方向，旋度是与它作外积。在正交补上
\[
 s_{\bf k}=\sqrt{\textstyle\sum_i b_{k_i}},\qquad
 \text{重数 } d_{\bf k}=(r-1)_+ .
\]
横向振子数 \(\sum d_{\bf k}=3N(N+1)^2-(N+1)^3+1\)。以下用 \(\alpha\) 遍历含重数的横模。每模有三个等频色振子。一个量子为色向量，投影到单态后消失。最低模的两个量子可以用色指标的 Kronecker 张量收缩为单态。因此整个物理空间的最小非零能量在弱耦合端给 \(2s_{\min}\)。[Bauer 等的 \(SU(2)\) 弱耦合基底](https://arxiv.org/abs/2307.11829) · [GitHub 中三个空间取向的 Wilson 磁面](https://github.com/Sunbin1478/ed-lgt/blob/6534d9af87dcba1653b64c824a07ce293abe059f/edlgt/models/SU2_model.py#L319)

极限探针是 \(\tfrac12\sum_{\alpha,a}s_\alpha^2Y_{\alpha a}^2\)，其中 \(a=1,2,3\)。扣去均值后，它只产生同模两量子的色单态，每个横模的谱权为 \(3s_\alpha^2/8\)。\(\sum_\alpha s_\alpha^2=\operatorname{Tr}(d_1^*d_1)=4N_p\)，因为每张面的边界有四项。这给出完整的弱耦合归一化关联
\[
 \lim_{\lambda\to\infty}\lambda C_{\lambda,N}(0)=3N_p/2,\qquad
 R_N(u)=\lim_{\lambda\to\infty}\frac{C_{\lambda,N}(u/\sqrt\lambda)}{C_{\lambda,N}(0)}
 =\frac{\sum_\alpha s_\alpha^2e^{-2s_\alpha u}}{4N_p}.
\]
最低模式的三个波矢是 \((1,1,0)\) 的置换，方向重数各一。故
\[
 g_N=4\sqrt2\sin\frac{\pi}{2(N+1)}
 \sim \frac{2\sqrt2\,\pi}{N+1},\qquad
 w_N=\frac{2\sin^2[\pi/(2(N+1))]}{N^2(N+1)}
 \sim\frac{\pi^2}{2N^5}.
\]

## 两种时间尺度的结果

先在固定 \(u\) 令 \(N\to\infty\)。令 \(s(k)=2\sqrt{\sum_i\sin^2(k_i/2)}\)，立方格第一八分区中几乎处处有两个横向极化。连续函数的 Riemann 和给
\[
 R_\infty(u)=\frac1{6\pi^3}\int_{[0,\pi]^3}s(k)^2 e^{-2s(k)u}\,d^3k,
 \qquad R_\infty(u)\sim\frac{1}{16\pi^2 u^5}\quad(u\to\infty).
\]
最后一式用 \(s(k)=|k|+O(|k|^3)\) 和 \(s(k)\ge 2|k|/\pi\)。令 \(k=y/u\)，径向积分为 \((\pi/2)\int_0^\infty r^4e^{-2r}dr=3\pi/8\)。同样得到 \(-\partial_u\log R_\infty(u)\sim5/u\)。这里出现的是归一化空间总磁能的自由振子极限。自由规范场复合算子的谱密度已有相应的微扰分析。[Meyer 的纯规范理论两点谱函数](https://arxiv.org/abs/0806.3914)

若时间跟着盒宽同时改变，固定 \(v>0\)，则
\[
 (N+1)^5 R_N((N+1)v)\ \longrightarrow\
 \Phi(v)=\frac{\pi^2}{12}\sum_{{\bf n}\in\mathbb Z_{\ge0}^3}
 d_{\bf n}|{\bf n}|^2 e^{-2\pi |{\bf n}|v}.
\]
确实 \(2|{\bf n}|\le(N+1)s_{\bf n}\le\pi|{\bf n}|\)，给可求和的一致控制。最低三模贡献 \(\tfrac{\pi^2}{2}e^{-2\pi\sqrt2\,v}\)。在 \(v=1/2\) 时，右侧数值约 \(0.12851\)。正时间之间的比值 \(R_N((N+1)(v+w))/R_N((N+1)v)\to\Phi(v+w)/\Phi(v)\) 会消去共同的 \(N^{-5}\) 因子。

**阶段判断。** 一个单格的能隙和很大的最低谱权，拼接后都可发生定量变化。这里得到的 \(u^{-5}\) 需要先在每个固定盒上取弱耦合极限，然后取无限盒，最后才取长时间。Wilson 四维标度轨迹上盒宽和裸耦合共同变化，现有局部半经典余项没有这种一致性。已验证的结果支持用两个正物理时间处的真空连通关联作比，从而消去标量乘法归一化和等时方差。针对同一标度轨迹，仍需在每次增加固定物理厚度时，对大时间比值给出一致小于一的上界，并追踪其到[连续纯相的重构](../columns/hamiltonian.md)。在谐振子无限盒基准里，固定 \(w\) 的 \(R_\infty(u+w)/R_\infty(u)\to1\)，可用来检验候选估计是否真正利用了非线性动力学。

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.box_modes
~~~
