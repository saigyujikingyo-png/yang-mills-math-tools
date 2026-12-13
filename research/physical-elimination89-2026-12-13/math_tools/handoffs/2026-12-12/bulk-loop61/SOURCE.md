# 十月构造的输入与末步参数

本目录引用 [OpenAI-YM-20261028 的指定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。只用下面列出的接口。新增的有限格推导为纸面证明，未在 Lean 中形式化。取 [uv53 §2](../uv53/README.md) 的同一条轨迹，不改变核、标签或各层的 \(\beta\)。

## 1　一步读取

按 [Patch 第 29–99 行][patch]、[Block 第 19–59 行][block]，从细层到相邻粗层的奇块长记为 \(L\ge3\)，此处 \(L\) 不是原格周期。记 \(J\ge4\)，\(H=(J+3)L\)，粗站点 \(s\) 直接嵌入细格，粗边 \(b=(s,i)\) 终点 \(t=s+L\hat i\)。站点补丁 \(P_s=s+[-H,H]^4\)。核权 \(w(x)\) 是 \(J\) 个独立均匀偏移之和的分布，单个偏移均匀于四维格盒 \([-(L-1)/2,(L-1)/2]^4\)。这里独立只指构造此**确定权重**的卷积。真实原场从未按这些偏移复制。

采用 [Box 第 34–44 行][route] 的轴序直段及 [MatrixGroup 第 111–119 行][price] 的归一 Hilbert–Schmidt 弦长和面价格 \(s_G(U)=|U-I|^2/2\)。
[Patch 第 99–185 行][branch] 的第一分支要求从中心出发经 \(x\) 至 \(y\) 再到中心的全部指定轴序路线的弦长小于固定正阈值。满足时，站点框架 \(h_s(x)\)，\(h_s(0)=I\)，最小化
\[
            {\rm avg}_{x,y,\pi}\ s_G(h_s(x)U_{s;x,y,\pi}h_s(y)^{-1}) .
\]
这里 \(x,y\) 均匀于整补丁的相对坐标，\(\pi\) 为均匀轴序，\(U_{s;x,y,\pi}\) 沿按轴序的直段路线，\(s_G\) 为原归一面价格。粗键连接子和预测为
\[
 Z_{b,x}=h_s(x)\left(\prod_{r=0}^{L-1}U_{s+x+r\hat i,i}\right)h_t(x)^{-1},
 \qquad
          Q_b=\arg\min_q\sum_x w(x)s_G(Z_{b,x}q^{-1})              \tag{215}
\]
在第二个最小值小于固定预测阈值时用这个最优预测。两种最小值的唯一性由 [History 第 120–134 行][levels] 的原分支条件给出。两种最优分支上，相应的站和键标签各自为均匀分布，值不再依赖该标签。其他区有原本的备选路线、资格筛选和键标签。本文在受扰动补丁之外保留它们的**完整原律**。

[Block 第 49–150 行][noise] 给定输入 \(U\) 后，先按实际联合标签律抽所有站标签与键标签，记预测为 \(Q\)。随后对每条粗边独立抽 \(n_b\)，令 \(V_b=n_b Q_b\)。各噪声在概率 Haar 上的归一密度为
\[
                         c_{\kappa}\exp(-\kappa s_G(n_b)),
                  \qquad \kappa=b_0\beta_{\rm fine},
\]
\(b_0>0\) 是原固定惩罚系数。共享同一站标签的相邻预测在一般分支上不能宣称独立。令 \(\mathcal K^* F(U)=E[F(V)\mid U]\)，历史中的 [backTo 递推][back] 恰为这种原一步条件期望的复合。

## 2　轨迹与最细一步的尺度

[History 第 64–128 行][calendar] 规定 \(J=J(j)\)、\(L=\mathrm{block}(j-1)\) 在细层 \(j\) 的取值。由其中的对数价格条件和 \(\mathrm{columns}\ge1\)，有 \(\log L\ge J^2\log2\)，故 \(J\le C\sqrt{\log L}\)，且 \(J(j)\to\infty\)。另有原周期足以容纳半宽 \(H\) 补丁的条件。固定物理周期后，最细一步 \(j=N\to\infty\)，以 \(\beta=\beta_{N,p}(N)\) 记原 Wilson 参数。按 [History 第 204–242 行][history]，\(\beta\) 与层的对数尺度可用共同正倍数比较。在同一条历史上有 [Run.again][again] 和 [uv53 §2](../uv53/README.md) 所述的 Tabs。由 [Tabs 第 15–18 行][tabs] 及 [CalendarPrices 第 56–79 行][fiat] 中 \(\mathrm{fiat}\ge1\)，
\[
     (L\,\mathrm{coverSize}(N-1)^2)^4=o(\beta),\qquad
       \mathrm{coverSize}(N-1)^2
                      \ge\tfrac12 \mathrm{coverSize}(N)^2 .
\]
而 \(\mathrm{coverSize}(N)=\lceil(\log\widehat\beta_N)^2\rceil\)，所以
\[
          L=o(\beta^{1/4}\ell^{-4}),\qquad J\le C\sqrt\ell,
                   \qquad \ell=\log(2+\beta) .                     \tag{216}
\]
还可由 \(\mathrm{fiat}\ge c_G\ell\) 多得 \(\ell^{-1/4}\)，本文主要断言不需要这一加强。只使用 \(\beta\asymp\log(\text{原格周期})\) 的原律输入时均限定在最细层。对任意中间层作代数估计时保留推送律，不能直接重用原 Wilson 密度。

## 3　精确条件期望链

给定 \(N,p\)，在一个概率空间上先抽原 Wilson 场 \(U_N\)，再由 [History 第 223–240 行][history] 的同一正核依次抽 \(U_{N-1},\ldots,U_k\)。令 \(B_k\) 为固定粗层的有界规范不变 Borel 读数，\(B_j=\mathcal K_j^* B_{j-1}\)，则
\[
            B_j(U_j)=E[B_k(U_k)\mid U_j,\ldots,U_N].
\]
各 \(B_j\) 仍规范不变，且有共同振幅上端，由 [History 的规范等变][levels] 与 [backTo_bound][back]。给定 \(U_j\) 的粗层方差
\(D_j(U_j)=\operatorname{Var}(B_{j-1}(U_{j-1})\mid U_j)\)
满足
\[
               \sum_{j=k+1}^N E D_j=E|B_k|^2-E|B_N|^2 .             \tag{217}
\]
这里只用同一联合律的条件方差分解。对 [uv53 (14)](../uv53/README.md) 所给固定图上的有限有界字典及同一体积、同一细化层的线性组合也适用。标签、核、历史取值不因测试不同而另选。

[patch]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Patch.lean#L29-L99
[branch]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Patch.lean#L99-L185
[block]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L19-L59
[noise]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L49-L150
[back]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Iterate.lean#L19-L73
[levels]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L120-L134
[calendar]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L64-L128
[history]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L204-L242
[tabs]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Overlay/Prior.lean#L15-L18
[fiat]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/CalendarPrices.lean#L56-L79
[again]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L62-L75
[route]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Box.lean#L34-L44
[price]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L111-L119
